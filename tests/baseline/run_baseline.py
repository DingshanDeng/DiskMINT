#!/usr/bin/env python
"""Run the small reference ("baseline") DiskMINT model used for regression checks.

WARNING: this is a SOFTWARE REGRESSION TEST, not a physical model. The grid is
coarse, nphot is low and only 3 VHSE iterations are run, so the VHSE solution is
NOT converged (mean delta_rho/rho ~ 0.2 after the last iteration). Do not use
its outputs for science or as an example of a converged DiskMINT model. Its
only purpose is to check that code changes reproduce the same numbers.

The model is the 1 Msun example (``examples/example_diskmint_models/
example_simple_test_1ms_star``) on a reduced grid so that it finishes in
minutes. RADMC-3D runs single-threaded so that the Monte Carlo result is
reproducible (RADMC-3D uses a fixed default seed; multi-threaded runs are not
bit-reproducible).

Only the long-standing public API is used (``model.Parameters``,
``model.Mint``, ``execute.runmodel``), so the same script runs against
DiskMINT v1.7.0 and against the reorganized package.

Usage
-----
    python run_baseline.py --out ~/diskmint_baselines/v1.7.0_1ms

Then compare two runs with ``compare_baseline.py``.
"""

import argparse
import glob
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLE_DIR = os.path.abspath(os.path.join(
    HERE, '..', '..', 'examples', 'example_diskmint_models',
    'example_simple_test_1ms_star'))
PARAMETER_FILE = 'model_1msolar_parameters'
MODEL_NAME = 'baseline_1ms'

# Reduced-cost overrides applied on top of the example CSV.
OVERRIDES = {
    'nphot': 1.0e6,
    'nthreads': 1,
    'nr': 100,
    'ntheta': 100,
    'nr_cyl_LIME': 80,
    'nz_cyl_LIME': 80,
}
N_VHSE_LOOP = 3
# --grid paper: the radial grid of the DiskMINT grid paper (model_parameters_<M>Msolar.csv: 30 log cells from
# 0.05 au, linear 5 au steps beyond), where the arithmetic and geometric radial centres differ most (1.4 %)
GRID_PAPER = {'nr': 30, 'r_step_max': 5.0, 'rin': 0.05, 'rout': 1000.0}

WARNING_TEXT = """\
# WARNING: NOT A PHYSICAL MODEL

This directory was produced by `tests/baseline/run_baseline.py` as a **software
regression test** for DiskMINT. It is NOT a converged or science-grade model:

- reduced grid (nr = ntheta = 100), low photon number (nphot = 1e6),
  single thread, reduced chemistry grid (80 x 80);
- only %d VHSE iterations: the vertical hydrostatic equilibrium is
  **NOT converged** (mean delta_rho/rho ~ 0.2 after the last iteration).

Do not use these outputs for science, figures, or as an example of a DiskMINT
model. Their only purpose is to verify that code changes reproduce the same
numbers (see `compare_baseline.py`).
""" % N_VHSE_LOOP

WARNING_BANNER = ('*' * 72 + '\n'
                  '* WARNING: regression-test run only -- NOT a physical model.\n'
                  '* VHSE is NOT converged (%d iterations, coarse grid, low nphot).\n'
                  '* Do not use these outputs for science.\n' % N_VHSE_LOOP
                  + '*' * 72)


def _md5(path):
    """Return the md5 hex digest of a file, or None if it does not exist."""
    if path is None or not os.path.isfile(path):
        return None
    h = hashlib.md5()
    with open(path, 'rb') as f:
        h.update(f.read())
    return h.hexdigest()


def _git_describe(path):
    """Return 'branch@hash' (+'-dirty') of the git checkout containing path."""
    try:
        def run(*a):
            return subprocess.run(['git', '-C', path, *a], capture_output=True,
                                  text=True, check=True).stdout.strip()
        dirty = '-dirty' if run('status', '--porcelain', '--untracked-files=no') else ''
        return '%s@%s%s' % (run('rev-parse', '--abbrev-ref', 'HEAD'),
                            run('rev-parse', '--short', 'HEAD'), dirty)
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None


def main():
    """Set up and run the baseline model; write run_info.json next to it.

    Args:
        (command line) --out: output directory (must not exist unless --force).
        (command line) --force: delete an existing output directory first.
        (command line) --n-vhse-loop: VHSE iterations (default N_VHSE_LOOP).
    Outputs:
        <out>/WARNING_NOT_A_PHYSICAL_MODEL.md  states that the run is a test only
        <out>/data/      RADMC-3D working directory (all model files)
        <out>/output/    DiskMINT saved model (chemical_save_dir)
        <out>/run_info.json  provenance: diskmint path/version/git, binaries, timing
        <out>/run.log    full stdout/stderr of the run
    """
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', required=True, help='output directory')
    ap.add_argument('--force', action='store_true',
                    help='remove the output directory if it exists')
    ap.add_argument('--n-vhse-loop', type=int, default=N_VHSE_LOOP,
                    help='VHSE iterations (default %d; use 20 for the converged-VHSE case)' % N_VHSE_LOOP)
    ap.add_argument('--radial-centre', choices=['geometric', 'arithmetic'], default=None,
                    help="radial cell centre (default: the package default, 'geometric' since v1.8.0b1; "
                         "'arithmetic' reproduces v1.7 and the v1.8.0-phase3 reference)")
    ap.add_argument('--cell-volume', choices=['exact', 'legacy_approximate'], default=None,
                    help="cell volumes for the mass normalisation (default: the package default, 'exact' since "
                         "v1.8.0b1; 'legacy_approximate' reproduces v1.7 and the v1.8.0-phase3 reference)")
    ap.add_argument('--nr', type=int, default=None,
                    help='override the number of log radial cells (resolution tests; with --grid paper the 5 au '
                         'linear steps beyond stay)')
    ap.add_argument('--iseed', type=int, default=None,
                    help='RADMC-3D random seed (radmc3d_iseed); another seed gives a noise-only rerun')
    ap.add_argument('--grid', choices=['benchmark', 'paper'], default='benchmark',
                    help='benchmark grid (nr=100) or the grid-paper radial grid (nr=30, r_step_max=5 au)')
    args = ap.parse_args()

    out = os.path.abspath(os.path.expanduser(args.out))
    if os.path.exists(out):
        if not args.force:
            sys.exit('output dir exists: %s (use --force)' % out)
        shutil.rmtree(out)
    data_dir = os.path.join(out, 'data')
    save_dir = os.path.join(out, 'output')
    os.makedirs(data_dir)
    os.makedirs(save_dir)
    with open(os.path.join(out, 'WARNING_NOT_A_PHYSICAL_MODEL.md'), 'w') as f:
        f.write(WARNING_TEXT)
    print(WARNING_BANNER)

    import diskmint
    import diskmint.model as model
    import diskmint.execute as exe

    para = model.Parameters()
    para.read_parameters_from_csv(filename=PARAMETER_FILE, directory=EXAMPLE_DIR,
                                  extension='.csv')
    for name, value in OVERRIDES.items():
        para.edit_parameter(name, new_value=value)
    if args.grid == 'paper':
        for name, value in GRID_PAPER.items():
            para.edit_parameter(name, new_value=value)
    if args.nr is not None:
        para.edit_parameter('nr', new_value=args.nr)
    if args.radial_centre is not None:
        para.radial_centre = args.radial_centre
    if args.cell_volume is not None:
        para.cell_volume = args.cell_volume
    if args.iseed is not None:
        para.set_parameter('radmc3d_iseed', args.iseed, None, 'RADMC-3D random seed', valuetype='int')
    para.edit_parameter('chemical_save_dir', new_value=save_dir)
    para.edit_parameter('chemical_save_name', new_value=MODEL_NAME)

    # stage the input files exactly as the example does
    input_dir = os.path.join(EXAMPLE_DIR, 'input')
    patterns = [para.fmodel_filename,
                'dustkappa_%s_*' % para.dustopacname_1,
                'dustkappa_%s_*' % para.dustopacname_2,
                'aave.inp', 'fracs.inp', 'fracs_numb.inp', 'ndsd.inp']
    for pattern in patterns:
        for src in glob.glob(os.path.join(input_dir, pattern)):
            shutil.copy(src, data_dir)

    mint = model.Mint(para, file_dir=data_dir)
    mint.bool_MakeDustKappa = True
    mint.bool_SED = True
    mint.bool_VHSE = True
    mint.n_vhse_loop = args.n_vhse_loop
    mint.bool_dust_settling = True
    mint.bool_chemistry = True
    mint.bool_savemodel = True
    mint.chem_code_dir = 'reducedRGH22'

    pkg_dir = os.path.dirname(os.path.abspath(diskmint.__file__))
    try:
        import diskmint.disk_density as dd
        _, bin_main, bin_extract = dd.get_chemistry_paths('reducedRGH22')
    except Exception as exc:  # recorded only; the run itself will fail loudly
        bin_main = bin_extract = None
        print('could not resolve chemistry binaries: %s' % exc)
    radmc3d = shutil.which('radmc3d')

    info = {
        'purpose': ('REGRESSION TEST ONLY - not a physical model; VHSE NOT converged '
                    '(%d iterations, coarse grid, low nphot)' % args.n_vhse_loop),
        'diskmint_version': getattr(diskmint, '__version__', None),
        'radial_centre': para.get_parameter_value('radial_centre'),
        'cell_volume': para.get_parameter_value('cell_volume'),
        'radmc3d_iseed': para.get_parameter_value('radmc3d_iseed'),
        'grid': args.grid,
        'nr': para.get_parameter_value('nr'),
        'diskmint_path': pkg_dir,
        'diskmint_git': _git_describe(pkg_dir),
        'python': sys.version.split()[0],
        'platform': platform.platform(),
        'conda_env': os.environ.get('CONDA_DEFAULT_ENV'),
        'radmc3d': radmc3d,
        'radmc3d_md5': _md5(os.path.realpath(radmc3d) if radmc3d else None),
        'disk_main': bin_main,
        'disk_main_md5': _md5(bin_main),
        'disk_extract': bin_extract,
        'disk_extract_md5': _md5(bin_extract),
        'overrides': OVERRIDES,
        'n_vhse_loop': args.n_vhse_loop,
        'started': time.strftime('%Y-%m-%d %H:%M:%S'),
    }

    cwd = os.getcwd()
    t0 = time.time()
    try:
        exe.runmodel(mint, test_alliteration=False)
    finally:
        os.chdir(cwd)  # runmodel changes directory and does not restore it
        info['runtime_min'] = round((time.time() - t0) / 60.0, 2)
        with open(os.path.join(out, 'run_info.json'), 'w') as f:
            json.dump(info, f, indent=2)
    print('baseline finished in %.1f min -> %s' % (info['runtime_min'], out))
    print(WARNING_BANNER)


if __name__ == '__main__':
    main()
