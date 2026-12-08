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
import re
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
        'get_chemistry_paths', 'runchemistry', '_is_binary_dir', 'runmodel',
    ],
    'diskmint.execute': ['runmodel'],
    'diskmint.model': ['Parameters', 'Mint'],
    'diskmint.modelgrid': ['readData', 'radmc3dGrid', 'radmc3dData'],
    'diskmint.dustopac': ['radmc3dDustOpac'],
    'diskmint.constants': ['au', 'ms', 'mu', 'GG', 'gg', 'cc', 'clum', 'eV', 'hh', 'kk', 'rs', 'sigma_SB', 'pc'],
}

# names that did not exist in v1.7 but that old scripts call; added by a later Phase 4 step
MISSING_UNTIL = {}  # (empty since 4.2a added dd.runmodel back)

# old (module, name) -> (new module, new name); filled in by the Phase 4 steps as functions move
NEW_HOMES = {
    ('diskmint.disk_density', 'runmodel'): ('diskmint.pipeline', 'run_model'),
    ('diskmint.execute', 'runmodel'): ('diskmint.pipeline', 'run_model'),
    ('diskmint.model', 'Parameters'): ('diskmint.parameters', 'Parameters'),
    # v1.7 disk_density -> topic modules (steps 4.1a-4.1h)
    ('diskmint.disk_density', 'chemistry_setup'): ('diskmint.chemistry.grid', 'write_chemistry_grid'),
    ('diskmint.disk_density', '_is_binary_dir'): ('diskmint.chemistry.network', '_is_binary_dir'),
    ('diskmint.disk_density', 'get_chemistry_paths'): ('diskmint.chemistry.network', 'get_chemistry_paths'),
    ('diskmint.disk_density', 'runchemistry'): ('diskmint.chemistry.network', 'run_chemistry'),
    ('diskmint.disk_density', 'write_chem_input'): ('diskmint.chemistry.network', 'write_network_inputs'),
    ('diskmint.disk_density', 'write_chem_output'): ('diskmint.chemistry.network', 'collect_network_outputs'),
    ('diskmint.disk_density', 'clean_rhodust_array'): ('diskmint.density.density_2d', 'clean_dust_density'),
    ('diskmint.disk_density', 'place_ratio_g2d'): ('diskmint.density.density_2d', 'place_ratio_g2d'),
    ('diskmint.disk_density', 'place_rhodust_all'): ('diskmint.density.density_2d', 'place_dust_sizes'),
    ('diskmint.disk_density', 'place_surface_density'): ('diskmint.density.surface_density', 'place_surface_density'),
    ('diskmint.disk_density', 'get_new_dust_density'): ('diskmint.density.vertical_structure', 'solve_vhse'),
    ('diskmint.disk_density', 'read_in_rhodust'): ('diskmint.density.vertical_structure', '_read_rhodust_probset'),
    ('diskmint.disk_density', 'set_dust_settling'): ('diskmint.density.vertical_structure', 'apply_dust_settling'),
    ('diskmint.disk_density', 'set_dust_settling_cyl'): ('diskmint.density.vertical_structure', '_settle_cyl'),
    ('diskmint.disk_density', 'add_dust_rim'): ('diskmint.experimental.inner_rim', 'add_inner_rim'),
    ('diskmint.disk_density', 'func_Tgas_visc'): ('diskmint.experimental.temperature_decoupling', '_heat_balance_viscous'),
    ('diskmint.disk_density', 'grid_radial_profile'): ('diskmint.grid.spherical', 'radial_walls'),
    ('diskmint.disk_density', 'grid_refine_inner_edge'): ('diskmint.grid.spherical', 'refine_inner_edge'),
    ('diskmint.disk_density', 'grid_vertical_layer'): ('diskmint.grid.spherical', 'theta_walls'),
    ('diskmint.disk_density', 'cyl2sph'): ('diskmint.grid.transforms', 'cyl2sph'),
    ('diskmint.disk_density', 'cyl2sph_dust'): ('diskmint.grid.transforms', 'cyl2sph_dust'),
    ('diskmint.disk_density', 'extend_insphr'): ('diskmint.grid.transforms', 'extend_inner_sph'),
    ('diskmint.disk_density', 'extend_insphr_dust'): ('diskmint.grid.transforms', 'extend_inner_sph_dust'),
    ('diskmint.disk_density', 'fill_nan_in_2d_array_inlog'): ('diskmint.grid.transforms', 'fill_nan_log'),
    ('diskmint.disk_density', 'func_ext'): ('diskmint.grid.transforms', '_linear'),
    ('diskmint.disk_density', 'sph2cyl'): ('diskmint.grid.transforms', 'sph2cyl'),
    ('diskmint.disk_density', 'sph2cyl_dust'): ('diskmint.grid.transforms', 'sph2cyl_dust'),
    ('diskmint.disk_density', 'copy_files_with_extension'): ('diskmint.io.model_dir', '_copy_by_extension'),
    ('diskmint.disk_density', 'savemodel'): ('diskmint.io.model_dir', 'save_model'),
    ('diskmint.disk_density', 'load_3dgrid_from_dat'): ('diskmint.io.radmc', 'read_grid3d'),
    ('diskmint.disk_density', 'save_3dgrid_to_dat'): ('diskmint.io.radmc', 'write_grid3d'),
    ('diskmint.disk_density', 'problem_setup'): ('diskmint.radmc3d_wrapper.inputs', 'write_radmc3d_inputs'),
    ('diskmint.disk_density', 'run_radmc3d'): ('diskmint.radmc3d_wrapper.runner', 'run_radmc3d'),
    ('diskmint.disk_density', 'get_new_dust_temperature'): ('diskmint.thermal.dust_temperature', 'compute_dust_temperature'),
    ('diskmint.disk_density', 'set_dusttemp_at_midplane'): ('diskmint.thermal.dust_temperature', 'clean_midplane_temperature'),
    ('diskmint.disk_density', 'func_Tgas'): ('diskmint.thermal.gas_temperature', '_heat_balance'),
    ('diskmint.disk_density', 'smooth_gas_temp'): ('diskmint.thermal.gas_temperature', 'smooth_gas_temperature'),
    ('diskmint.disk_density', 'solve_gastemp'): ('diskmint.thermal.gas_temperature', 'solve_gas_temperature'),
    ('diskmint.disk_density', 'write_parametric_gas_temperature'): ('diskmint.thermal.gas_temperature', 'write_parametric_gas_temperature'),
    ('diskmint.disk_density', 'calc_tau_new'): ('diskmint.thermal.optical_depth', 'optical_depth_cyl'),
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


def test_every_old_dd_name_has_a_new_home():
    assert {n for (m, n) in NEW_HOMES if m == 'diskmint.disk_density'} == set(LEGACY_NAMES['diskmint.disk_density'])


@pytest.mark.parametrize('old,new', [('diskmint.modelgrid', 'diskmint.radmc3d_wrapper._radmc3dpy'),
                                     ('diskmint.dustopac', 'diskmint.dust_properties.opacity')])
def test_renamed_modules_are_the_same_object(old, new):
    """modelgrid/dustopac kept every name, so the old module name is the new module itself."""
    assert importlib.import_module(old) is importlib.import_module(new)


def test_package_does_not_use_legacy_names():
    """Code inside the package calls the new homes, never diskmint.disk_density / modelgrid / dustopac."""
    pkg = Path(diskmint.__file__).parent
    offenders = []
    for path in pkg.rglob('*.py'):
        if 'legacy' in path.parts:
            continue
        for i, line in enumerate(path.read_text().splitlines(), 1):
            code = line.split('#')[0]
            if re.search(r'import disk_density|import modelgrid\b|import dustopac\b|from \.(disk_density|modelgrid|dustopac)\b', code):
                offenders.append('%s:%d' % (path.relative_to(pkg), i))
    assert offenders == []
