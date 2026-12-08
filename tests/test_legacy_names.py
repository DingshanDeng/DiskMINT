"""Old (v1.7) names keep working through the Phase 4 reorganisation (layout plan §5).

- every v1.7 public name still imports from its old module;
- once a function has moved, the old name is the *same object* as the new one (``NEW_HOMES``, filled in as
  Phase 4 moves code);
- every name that real code uses (examples, docs, RnD scripts; ``data/legacy_usage_v17.json``) is covered;
- replacing a function through the old module (``dd.get_new_dust_density = f``) still changes what the
  package calls, as the RnD ``5-tgas-predictor`` scripts rely on.
"""

import glob
import importlib
import json
import os
import shutil
import sys
import types
from pathlib import Path

import pytest

import diskmint
from diskmint import _legacy

import pinning_cases as pc

# v1.7 public names per old module (the full public surface, not only what the scan found)
LEGACY_NAMES = {
    'diskmint.disk_density': [
        'save_3dgrid_to_dat', 'load_3dgrid_from_dat', 'grid_refine_inner_edge', 'grid_radial_profile',
        'grid_vertical_layer', 'place_ratio_g2d', 'clean_rhodust_array', 'place_rhodust_all',
        'place_surface_density', 'problem_setup', 'func_Tgas', 'func_Tgas_visc', 'func_ext', 'extend_insphr',
        'sph2cyl', 'cyl2sph', 'extend_insphr_dust', 'sph2cyl_dust', 'cyl2sph_dust', 'calc_tau_new',
        'set_dusttemp_at_midplane', 'run_radmc3d', 'get_new_dust_temperature', 'smooth_gas_temp',
        'solve_gastemp', 'get_new_dust_density', 'fill_nan_in_2d_array_inlog', 'set_dust_settling_cyl',
        'read_in_rhodust', 'write_parametric_gas_temperature', 'set_dust_settling', 'add_dust_rim',
        'chemistry_setup', 'copy_files_with_extension', 'savemodel', 'write_chem_input', 'write_chem_output',
        'get_chemistry_paths', 'runchemistry',
    ],
    'diskmint.execute': ['runmodel'],
    'diskmint.model': ['Parameters', 'Mint'],
    'diskmint.modelgrid': ['readData', 'radmc3dGrid', 'radmc3dData'],
    'diskmint.dustopac': ['radmc3dDustOpac'],
    'diskmint.constants': ['au', 'ms', 'mu', 'GG', 'gg', 'cc', 'clum', 'eV', 'hh', 'kk', 'rs', 'sigma_SB', 'pc'],
}

# names that did not exist in v1.7 but that old scripts call; added by a later Phase 4 step
MISSING_UNTIL = {
    ('diskmint.disk_density', 'runmodel'): '4.2a (dd.runmodel left disk_density before v1.7)',
}

# old (module, name) -> (new module, new name); filled in by the Phase 4 steps as functions move
NEW_HOMES = {
    # step 4.1a: diskmint.grid
    ('diskmint.disk_density', 'grid_refine_inner_edge'): ('diskmint.grid.spherical', 'refine_inner_edge'),
    ('diskmint.disk_density', 'grid_radial_profile'): ('diskmint.grid.spherical', 'radial_walls'),
    ('diskmint.disk_density', 'grid_vertical_layer'): ('diskmint.grid.spherical', 'theta_walls'),
    ('diskmint.disk_density', 'func_ext'): ('diskmint.grid.transforms', '_linear'),
    ('diskmint.disk_density', 'extend_insphr'): ('diskmint.grid.transforms', 'extend_inner_sph'),
    ('diskmint.disk_density', 'extend_insphr_dust'): ('diskmint.grid.transforms', 'extend_inner_sph_dust'),
    ('diskmint.disk_density', 'sph2cyl'): ('diskmint.grid.transforms', 'sph2cyl'),
    ('diskmint.disk_density', 'cyl2sph'): ('diskmint.grid.transforms', 'cyl2sph'),
    ('diskmint.disk_density', 'sph2cyl_dust'): ('diskmint.grid.transforms', 'sph2cyl_dust'),
    ('diskmint.disk_density', 'cyl2sph_dust'): ('diskmint.grid.transforms', 'cyl2sph_dust'),
    ('diskmint.disk_density', 'fill_nan_in_2d_array_inlog'): ('diskmint.grid.transforms', 'fill_nan_log'),
}

USAGE = json.load(open(Path(__file__).parent / 'data' / 'legacy_usage_v17.json'))['names']


def _all_old_names():
    for mod, names in LEGACY_NAMES.items():
        for n in names:
            yield mod, n


@pytest.mark.parametrize('mod,name', list(_all_old_names()))
def test_old_name_imports(mod, name):
    module = importlib.import_module(mod)
    assert hasattr(module, name), '%s.%s is gone' % (mod, name)
    if (mod, name) in NEW_HOMES:
        new_mod, new_name = NEW_HOMES[(mod, name)]
        assert getattr(module, name) is getattr(importlib.import_module(new_mod), new_name)


@pytest.mark.parametrize('mod,name', sorted(MISSING_UNTIL))
def test_names_still_to_add(mod, name):
    if not hasattr(importlib.import_module(mod), name):
        pytest.xfail('added in step %s' % MISSING_UNTIL[(mod, name)])


def test_scanned_usage_is_covered():
    """Every name used by the examples, docs and RnD is in LEGACY_NAMES (or explicitly still to add)."""
    covered = {(m, n) for m, n in _all_old_names()} | set(MISSING_UNTIL)
    missing = [(m, n) for m, names in USAGE.items() for n in names if ('diskmint.' + m, n) not in covered]
    assert missing == []


def test_new_homes_are_old_names():
    assert set(NEW_HOMES) <= set(_all_old_names()) | set(MISSING_UNTIL)


def test_legacy_folder_on_package_path():
    assert _legacy.LEGACY_DIR in list(diskmint.__path__)
    # not a regular package: diskmint.legacy.* is not a public import path
    assert not os.path.exists(os.path.join(_legacy.LEGACY_DIR, '__init__.py'))


def test_forward_assignments(monkeypatch):
    new = types.ModuleType('_dm_test_new')
    new.solve = lambda: 'new'
    old = types.ModuleType('_dm_test_old')
    old.old_solve = new.solve
    monkeypatch.setitem(sys.modules, '_dm_test_new', new)
    monkeypatch.setitem(sys.modules, '_dm_test_old', old)
    _legacy.forward_assignments('_dm_test_old', {'old_solve': ('_dm_test_new', 'solve')})

    def patched():
        return 'patched'
    original = old.old_solve
    old.old_solve = patched
    assert new.solve is patched and old.old_solve is patched
    old.old_solve = original
    assert new.solve is original
    old.other = 1                       # names that are not forwarded behave normally
    assert old.other == 1 and not hasattr(new, 'other')


# --- replacing functions through the old module changes what the package runs ----------------------------

class _Called(Exception):
    pass


def _raise_called(*args, **kwargs):
    raise _Called


def _small_vhse_mint(tmp_path):
    import diskmint.model as model
    para = pc.load_parameters()
    para.edit_parameter('chemical_save_dir', new_value=str(tmp_path / 'out'))
    para.edit_parameter('chemical_save_name', new_value='t')
    for f in glob.glob(os.path.join(pc.EXAMPLE_DIR, 'input', 'dustkappa_*')):
        shutil.copy(f, tmp_path)
    shutil.copy(os.path.join(pc.EXAMPLE_DIR, 'input', para.fmodel_filename), tmp_path)
    mint = model.Mint(para, file_dir=str(tmp_path))
    mint.bool_MakeDustKappa = True
    mint.bool_SED = mint.bool_chemistry = mint.bool_savemodel = False
    mint.bool_VHSE = True
    mint.bool_dust_settling = False
    mint.n_vhse_loop = 2
    return mint


def test_replacing_problem_setup_is_seen_by_runmodel(tmp_path, monkeypatch):
    """two_temp_initial_guess.py: dd.problem_setup = ..."""
    import diskmint.disk_density as dd
    import diskmint.execute as exe
    mint = _small_vhse_mint(tmp_path)
    monkeypatch.setattr(dd, 'problem_setup', _raise_called)
    with pytest.raises(_Called):
        exe.runmodel(mint)


needs_radmc3d = pytest.mark.skipif(shutil.which('radmc3d') is None, reason='radmc3d not on PATH')


@needs_radmc3d
def test_replacing_get_new_dust_density_is_seen_by_runmodel(tmp_path, monkeypatch):
    """vhse_density_relaxation.py: dd.get_new_dust_density = ..."""
    import diskmint.disk_density as dd
    import diskmint.execute as exe
    mint = _small_vhse_mint(tmp_path)
    monkeypatch.setattr(dd, 'get_new_dust_density', _raise_called)
    with pytest.raises(_Called):
        exe.runmodel(mint)


@needs_radmc3d
def test_replacing_solve_gastemp_is_seen_by_runmodel(tmp_path, monkeypatch):
    """vhse_hybrid_solver.py: dd.solve_gastemp = ... (called from inside the VHSE step)."""
    import diskmint.disk_density as dd
    import diskmint.execute as exe
    mint = _small_vhse_mint(tmp_path)
    monkeypatch.setattr(dd, 'solve_gastemp', _raise_called)
    with pytest.raises(_Called):
        exe.runmodel(mint)


def test_grid_patch_through_old_name_reaches_callers(monkeypatch):
    """dd.sph2cyl = f must change what the package's own callers (still in disk_density) use."""
    import diskmint.disk_density as dd
    from diskmint.grid import transforms
    sentinel = object()
    monkeypatch.setattr(dd, 'sph2cyl', lambda *a, **k: sentinel)
    assert transforms.sph2cyl(0) is sentinel
    assert dd.sph2cyl is transforms.sph2cyl


def test_mint_grid_methods_delegate(tmp_path):
    """Mint.setup_radmc3d_grid / calculate_volume give the same arrays as the grid functions."""
    import numpy as np
    from diskmint.grid import spherical
    sys.path.insert(0, str(Path(__file__).parent))
    import pinning_cases
    para = pinning_cases.load_parameters()
    (tmp_path / 'a').mkdir(); (tmp_path / 'b').mkdir()
    a = pinning_cases.build_mint(str(tmp_path / 'a'))
    b = pinning_cases.build_mint(str(tmp_path / 'b'))
    a.setup_radmc3d_grid(para); a.calculate_volume()
    spherical.build_grid(b, para); spherical.cell_volumes(b)
    for k in ('ri', 'thetai', 'phii', 'rc', 'thetac', 'rr', 'tt', 'zr', 'vol'):
        assert np.array_equal(getattr(a, k), getattr(b, k)), k
