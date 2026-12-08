#!/usr/bin/env python
"""Pinning cases: fixed, fast computations whose results are frozen from v1.7.0.

These lock in the *current* numerical behaviour of DiskMINT so that the v1.8
reorganization (plans/diskmint_v1.8_reorg_plan.md, step 0.4) can be checked to
change nothing by accident. They do NOT need RADMC-3D or the chemistry binaries
and run in a few seconds.

Covered:
  * ``model.Mint`` construction on a small grid (grid, initial densities,
    g2d, volumes, wavelengths, masses) + ``Mint.setup_dust_info``
  * ``disk_density.problem_setup``: every file it writes
  * ``disk_density.sph2cyl`` -> ``cyl2sph`` on the model's gas density

The reference values live in ``tests/data/pinning_reference_v1.7.0.npz`` and are
generated with DiskMINT v1.7.0 (``DiskMINT/`` on ``main``, env
``diskmint_stable``) by running this file directly:

    python tests/pinning_cases.py --out tests/data/pinning_reference_v1.7.0.npz

Only regenerate the reference on purpose (e.g. after an intended, documented
behaviour change), never to make a failing test pass.
"""

import argparse
import contextlib
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXAMPLE_DIR = os.path.join(ROOT, 'examples', 'example_diskmint_models',
                           'example_simple_test_1ms_star')
PARAMETER_FILE = 'model_1msolar_parameters'
REFERENCE_FILE = os.path.join(HERE, 'data', 'pinning_reference_v1.7.0.npz')

# small grid so that construction + problem_setup take ~1 s
OVERRIDES = {'nr': 40, 'ntheta': 40, 'nthreads': 1, 'nphot': 1.0e5}
# size of the cylindrical grid for the sph<->cyl round trip
N_CYL = 60

# Mint attributes that are frozen (numeric arrays or scalars)
MINT_ATTRIBUTES = [
    'ri', 'thetai', 'phii', 'rc', 'thetac', 'phic', 'vol',
    'sigmad', 'hp', 'rhod', 'rhod_1', 'rhod_2', 'rhogas', 'ratio_g2d',
    'lam', 'Fnu', 'nr', 'ntheta', 'nphi', 'nlam',
    'mdiskd_setup', 'mdiskd_setup_1', 'mdiskd_setup_2', 'mdiskg_setup',
    'nr_cyl_insitu', 'ntheta_cyl_insitu',
    # set by setup_dust_info
    'a_ave', 'fracs', 'fracs_nb', 'ndsd', 'dust_spec_nr',
]


@contextlib.contextmanager
def working_directory(path):
    """Temporarily change the working directory (DiskMINT writes some files to cwd)."""
    old = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


def read_numbers(path):
    """Return all numeric tokens of a text file as a float64 array.

    Args:
        path: text file (RADMC-3D input or numpy savetxt output).
    Returns:
        1D float64 array of every token that parses as a float, in file order.
    """
    values = []
    with open(path) as f:
        for tok in f.read().split():
            try:
                values.append(float(tok))
            except ValueError:
                pass
    return np.asarray(values, dtype=np.float64)


def load_parameters():
    """Return the example 1 Msun ``model.Parameters`` with the small-grid overrides."""
    import diskmint.model as model
    para = model.Parameters()
    para.read_parameters_from_csv(filename=PARAMETER_FILE, directory=EXAMPLE_DIR,
                                  extension='.csv')
    for name, value in OVERRIDES.items():
        para.edit_parameter(name, new_value=value)
    # the reference was made with v1.7.0: arithmetic radial centres and approximate cell volumes. Since
    # v1.8.0b1 the defaults are geometric / exact, and the legacy options must reproduce v1.7 exactly (this
    # is that check)
    if hasattr(type(para), 'radial_centre'):
        para.radial_centre = 'arithmetic'
    if hasattr(type(para), 'cell_volume'):
        para.cell_volume = 'legacy_approximate'
    return para


def build_mint(workdir):
    """Construct the small test model in ``workdir`` and set up dust info.

    Args:
        workdir: empty directory; the stellar spectrum is copied into it.
    Returns:
        the ``model.Mint`` object (after ``setup_dust_info``).
    """
    import diskmint.model as model
    para = load_parameters()
    shutil.copy(os.path.join(EXAMPLE_DIR, 'input', para.fmodel_filename), workdir)
    with working_directory(workdir):
        mint = model.Mint(para, file_dir=workdir)
        mint.setup_dust_info(para)
    return mint


def compute_cases(workdir):
    """Run all pinning cases and return their results as a flat dict of arrays.

    Args:
        workdir: empty scratch directory.
    Returns:
        dict mapping '<case>/<name>' to numpy arrays.
    """
    import diskmint.constants as const
    import diskmint.disk_density as dd

    out = {}
    mint = build_mint(workdir)

    # 1. Mint construction
    for name in MINT_ATTRIBUTES:
        value = getattr(mint, name, None)
        if value is None:
            continue
        out['mint/' + name] = np.asarray(value, dtype=np.float64)

    # 2. problem_setup: every file it writes
    before = set(os.listdir(workdir))
    with working_directory(workdir):
        dd.problem_setup(mint)
    for name in sorted(set(os.listdir(workdir)) - before):
        out['problem_setup/' + name] = read_numbers(os.path.join(workdir, name))

    # 3. sph -> cyl -> sph round trip on the gas density (+ a smooth Tgas)
    rhogas = mint.rhogas.copy()
    rhogas[rhogas <= const.mu] = const.mu
    tgas = 100.0 * (mint.rr / const.au) ** -0.5
    rc_cyl, zrc_cyl, qq_cyl, rho_cyl, t_cyl = dd.sph2cyl(
        mint.rc, mint.thetac, mint.phic, rhogas, tgas, nr_cyl=N_CYL, nz_cyl=N_CYL)
    rho_back, t_back = dd.cyl2sph(mint.rc, mint.thetac, mint.phic,
                                  qq_cyl[0], qq_cyl[1], rho_cyl, t_cyl)
    out['sphcyl/rhogas_in'] = rhogas
    out['sphcyl/tgas_in'] = tgas
    out['sphcyl/rc_cyl'] = np.asarray(rc_cyl)
    out['sphcyl/zrc_cyl'] = np.asarray(zrc_cyl)
    out['sphcyl/rhogas_cyl'] = rho_cyl
    out['sphcyl/tgas_cyl'] = t_cyl
    out['sphcyl/rhogas_back'] = rho_back
    out['sphcyl/tgas_back'] = t_back
    return out


def main():
    """Generate the reference file (run with the DiskMINT version to freeze)."""
    import tempfile
    import diskmint

    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default=REFERENCE_FILE)
    args = ap.parse_args()

    with tempfile.TemporaryDirectory() as tmp:
        results = compute_cases(tmp)
    meta = 'diskmint %s from %s' % (getattr(diskmint, '__version__', '?'),
                                    os.path.dirname(os.path.abspath(diskmint.__file__)))
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    np.savez_compressed(args.out, __meta__=np.array(meta), **results)
    print('wrote %d arrays to %s (%s)' % (len(results), args.out, meta))
    for key in sorted(results):
        print('  %-45s %s' % (key, results[key].shape))


if __name__ == '__main__':
    sys.exit(main())
