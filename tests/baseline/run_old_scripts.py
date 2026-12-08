#!/usr/bin/env python
"""Run the shipped example scripts (and the RnD stable runner) the way old user code runs them.

Purpose (reorg plan, Phase 4 step 4.0): prove that scripts written for v1.7 keep working after the package
is reorganised. Each script is copied to ``OUT/<case>/`` together with its inputs and run **with its code
unchanged** except for a fixed list of size reductions (fewer photons, 1 thread, a 40x40 grid, 2 VHSE
loops), so a case takes a few minutes. Running the same harness before and after a change and comparing
the two output trees with ``compare_baseline.py OUT_A/<case> OUT_B/<case>`` shows whether old code still
gives the same numbers (1 thread -> the Monte Carlo is reproducible).

Usage
-----
    python run_old_scripts.py --out DIR [--cases simple_1ms,p5ms,rnd_stable,cli_stable] [--optool PATH]

``--optool`` (or ``$DISKMINT_OPTOOL``) is an optool executable; its folder is put on PATH for the
subprocess only. Cases that need optool are skipped without one. ``--rnd`` (or ``$DISKMINT_RND_DIR``) points at the RnD
repository for the ``rnd_stable`` case, which is skipped without it. ``cli_stable`` runs the same CSV and inputs
with ``python -m diskmint run`` (v1.8 CLI); ``compare_baseline.py OUT/rnd_stable/... OUT/cli_stable/...`` checks
that the CLI reproduces the RnD runner.
"""

import argparse
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
EXAMPLES = os.path.join(REPO, 'examples', 'example_diskmint_models')

# text substitutions applied to the copied script: (pattern, replacement, required)
SCRIPT_SUBS = [
    (r'edit_parameter\("nphot", new_value=1e7\)', 'edit_parameter("nphot", new_value=1e5)', True),
    (r'edit_parameter\("nthreads", new_value=24\)', 'edit_parameter("nthreads", new_value=1)', True),
    (r'n_vhse_loop(\s*)= int\(20\)', r'n_vhse_loop\1= int(2)', True),
]
# parameter-CSV values set in the copied CSV (only rows that exist are changed)
CSV_VALUES = {
    'nr': '40', 'ntheta': '40', 'nr_cyl_LIME': '40', 'nz_cyl_LIME': '40',
    'nphot': '1e5', 'nthreads': '1', 'run_n_vhse_loop': '2',
}

OPTIONAL_PLOT_MODULES = ('tqdm', 'cmasher', 'bettermoments')

CASES = {
    # name: (folder, script, csv files to edit, needs optool, run as)
    'simple_1ms': ('example_simple_test_1ms_star', '0-model_test_1Msolar.py', ['model_1msolar_parameters.csv'],
                   False, 'script'),
    'p5ms': ('example_diskmint_model_0p5ms_star', '0-model_0p5ms_star_example.py',
             ['model_parameters_0p5ms_star.csv'], True, 'script'),
    # example_RULup is not included: its stellar spectrum (RULupSpecModel_wuv.inp) and WD01_amax0p3cm
    # opacities are not shipped, so it cannot run from the repo (only its imports are checked, by
    # tests/test_legacy_names.py).
    'rnd_stable': (None, 'run_model_stable.py', ['model_parameters_stable_template.csv'], False, 'stable'),
    # the same CSV and inputs through `python -m diskmint run` (step 4.4); compare with rnd_stable
    'cli_stable': (None, None, ['model_parameters_stable_template.csv'], False, 'cli'),
}


def edit_csv(path, extra=None):
    values = dict(CSV_VALUES, **(extra or {}))
    lines = open(path).read().split('\n')
    out = []
    for line in lines:
        name = line.split(',', 1)[0].strip()
        if name in values and not line.lstrip().startswith('#') and ',' in line:
            parts = line.split(',')
            parts[1] = ' ' + values[name] + ' '
            line = ','.join(parts)
        out.append(line)
    open(path, 'w').write('\n'.join(out))


def edit_script(path):
    text = open(path).read()
    applied = []
    for pat, rep, required in SCRIPT_SUBS:
        text, n = re.subn(pat, rep, text)
        if n:
            applied.append(pat)
        elif required:
            raise RuntimeError('%s: expected pattern not found: %s' % (path, pat))
    open(path, 'w').write(text)
    return applied


def run_case(name, out_root, optool, rnd_root):
    folder, script, csvs, needs_optool, kind = CASES[name]
    if needs_optool and not optool:
        return {'status': 'skipped', 'reason': 'needs optool'}
    case_root = os.path.join(out_root, name)
    if os.path.exists(case_root):
        shutil.rmtree(case_root)
    ignore = shutil.ignore_patterns('data', 'output', 'model_outputs', '__pycache__', '*.ipynb')
    if kind in ('stable', 'cli'):
        # same layout as the RnD repo: the runner finds <RnD>/0-Utils two folders above itself
        src = os.path.join(rnd_root or '', '1-model_grids', '1-3-stable_model_interface')
        if not rnd_root or not os.path.isdir(src):
            return {'status': 'skipped', 'reason': 'RnD repo not found'}
        case_dir = os.path.join(case_root, '1-model_grids', '1-3-stable_model_interface')
        shutil.copytree(src, case_dir, ignore=shutil.ignore_patterns('output', 'data', '__pycache__', 'notebooks',
                                                                     '*.log'))
        shutil.copytree(os.path.join(rnd_root, '0-Utils'), os.path.join(case_root, '0-Utils'), ignore=ignore)
    else:
        # same layout as the repo: examples/example_diskmint_models/<case>, examples/example_utils
        case_dir = os.path.join(case_root, 'example_diskmint_models', folder)
        shutil.copytree(os.path.join(EXAMPLES, folder), case_dir, ignore=ignore)
        shutil.copytree(os.path.join(REPO, 'examples', 'example_utils'), os.path.join(case_root, 'example_utils'),
                        ignore=ignore)
    extra = {}
    if kind in ('stable', 'cli'):
        # The RnD 0-Utils/diskmint_utils.py (needed only to make opacities with optool) sets its package path
        # for two named hosts only and fails elsewhere; use the runner's other mode instead: shipped opacities
        # + size-distribution files from the 1 Msun example in input/.
        extra = {'run_make_dustkappa': 'False', 'dustopacname_1': 'optool_20250122'}
        src_in = os.path.join(EXAMPLES, 'example_simple_test_1ms_star', 'input')
        for f in os.listdir(src_in):
            if f.startswith('dustkappa_optool_20250122_') or f in ('aave.inp', 'fracs.inp', 'fracs_numb.inp',
                                                                    'ndsd.inp'):
                shutil.copy(os.path.join(src_in, f), os.path.join(case_dir, 'input'))
    for c in csvs:
        edit_csv(os.path.join(case_dir, c), extra)
    applied = edit_script(os.path.join(case_dir, script)) if kind == 'script' else []

    env = dict(os.environ)
    # the RnD 0-Utils/diskmint_utils.py imports tqdm, cmasher and bettermoments at the top, although only a
    # few plotting helpers use them and none is a DiskMINT dependency. Missing ones get a stand-in module that
    # raises ImportError as soon as anything is used from it, so a run that really needs them still fails.
    missing = [m for m in OPTIONAL_PLOT_MODULES if importlib.util.find_spec(m) is None]
    if missing:
        stub = os.path.join(out_root, '_stubs')
        os.makedirs(stub, exist_ok=True)
        for m in missing:
            with open(os.path.join(stub, m + '.py'), 'w') as f:
                f.write('"""Stand-in for %s (run_old_scripts.py): not installed."""\n'
                        'def __getattr__(name):\n'
                        '    raise ImportError("%s is not installed (stand-in from run_old_scripts.py)")\n' % (m, m))
        env['PYTHONPATH'] = stub + os.pathsep + env.get('PYTHONPATH', '')
    if optool:
        env['PATH'] = os.path.dirname(os.path.abspath(optool)) + os.pathsep + env['PATH']
        env['DISKMINT_OPTOOL'] = os.path.abspath(optool)
    if kind == 'cli':
        cmd = [sys.executable, '-m', 'diskmint', 'run', csvs[0]]
    else:
        cmd = [sys.executable, script] + ([csvs[0]] if kind == 'stable' else [])
    t0 = time.time()
    with open(os.path.join(case_dir, 'run_old_script.log'), 'w') as log:
        proc = subprocess.run(cmd, cwd=case_dir, env=env, stdout=log, stderr=subprocess.STDOUT)
    return {'status': 'ok' if proc.returncode == 0 else 'failed', 'returncode': proc.returncode,
            'minutes': round((time.time() - t0) / 60, 2), 'script_edits': applied}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', required=True)
    ap.add_argument('--cases', default=','.join(CASES))
    ap.add_argument('--optool', default=os.environ.get('DISKMINT_OPTOOL') or shutil.which('optool'))
    ap.add_argument('--rnd', default=os.environ.get('DISKMINT_RND_DIR'))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    git = subprocess.run(['git', '-C', REPO, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True)
    info = {'repo': REPO, 'git': git.stdout.strip(), 'python': sys.executable, 'optool': a.optool, 'cases': {}}
    for name in a.cases.split(','):
        print('== %s' % name, flush=True)
        info['cases'][name] = run_case(name, os.path.abspath(a.out), a.optool, a.rnd)
        print('   %s' % info['cases'][name], flush=True)
    json.dump(info, open(os.path.join(a.out, 'run_old_scripts.json'), 'w'), indent=1)
    return 0 if all(c['status'] != 'failed' for c in info['cases'].values()) else 1


if __name__ == '__main__':
    sys.exit(main())
