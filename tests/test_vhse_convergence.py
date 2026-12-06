"""VHSE stop rules are settings of the Mint (plan step 2.4, bug B4)."""

import glob
import os
import shutil

import pytest

import diskmint.execute as exe
import diskmint.model as model

import pinning_cases as pc

pytestmark = pytest.mark.skipif(shutil.which("radmc3d") is None, reason="radmc3d not on PATH")


def _run_vhse(tmp_path, **settings):
    para = pc.load_parameters()
    para.edit_parameter("chemical_save_dir", new_value=str(tmp_path / "out"))
    para.edit_parameter("chemical_save_name", new_value="t")
    for f in glob.glob(os.path.join(pc.EXAMPLE_DIR, "input", "dustkappa_*")):
        shutil.copy(f, tmp_path)
    shutil.copy(os.path.join(pc.EXAMPLE_DIR, "input", para.fmodel_filename), tmp_path)
    mint = model.Mint(para, file_dir=str(tmp_path))
    mint.bool_MakeDustKappa = True
    mint.bool_SED = mint.bool_chemistry = mint.bool_savemodel = False
    mint.bool_VHSE = True
    mint.bool_dust_settling = False
    for k, v in settings.items():
        setattr(mint, k, v)
    assert exe.runmodel(mint) is True
    return sorted(int(f.split("_")[-1][:-4])
                  for f in glob.glob(str(tmp_path / "dust_density_mdust_VHSE_*.dat")))


def test_default_settings_match_v17(tmp_path):
    mint = pc.build_mint(str(tmp_path))
    assert mint.vhse_criterion == 0.05
    assert mint.vhse_stagnation_tol == 0.0
    assert mint.vhse_run_all_iterations is False


def test_loose_criterion_stops_at_first_eligible_iteration(tmp_path):
    # iterations 0 and 1 never count; with a huge criterion iteration 2 converges
    iters = _run_vhse(tmp_path, n_vhse_loop=6, vhse_criterion=1e10)
    assert iters == [0, 1, 2]


def test_run_all_iterations(tmp_path):
    iters = _run_vhse(tmp_path, n_vhse_loop=4, vhse_criterion=1e10, vhse_run_all_iterations=True)
    assert iters == [0, 1, 2, 3, 4]


def test_large_stagnation_tol_never_stops_early(tmp_path):
    # unreachable criterion + no stagnation stop -> runs to n_vhse_loop
    iters = _run_vhse(tmp_path, n_vhse_loop=4, vhse_criterion=0.0, vhse_stagnation_tol=1e10)
    assert iters == [0, 1, 2, 3, 4]
