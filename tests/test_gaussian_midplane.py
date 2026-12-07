"""The initial (Gaussian) thermal run cleans the optically thick midplane like every later run."""

import glob
import os
import shutil

import numpy as np
import pytest

import diskmint.execute as exe
import diskmint.model as model
from diskmint import disk_density as dd
from diskmint import modelgrid

import pinning_cases as pc

pytestmark = pytest.mark.skipif(shutil.which("radmc3d") is None, reason="radmc3d not on PATH")


def _run(tmp_path, **settings):
    para = pc.load_parameters()
    para.edit_parameter("chemical_save_dir", new_value=str(tmp_path / "out"))
    para.edit_parameter("chemical_save_name", new_value="t")
    for f in glob.glob(os.path.join(pc.EXAMPLE_DIR, "input", "dustkappa_*")):
        shutil.copy(f, tmp_path)
    shutil.copy(os.path.join(pc.EXAMPLE_DIR, "input", para.fmodel_filename), tmp_path)
    mint = model.Mint(para, file_dir=str(tmp_path))
    mint.bool_MakeDustKappa = True
    mint.bool_SED = mint.bool_chemistry = mint.bool_savemodel = False
    mint.bool_VHSE = False
    mint.bool_dust_settling = False
    for k, v in settings.items():
        setattr(mint, k, v)
    assert exe.runmodel(mint) is True
    return mint


def test_gaussian_only_run_cleans_midplane(tmp_path, monkeypatch):
    mint = _run(tmp_path)
    assert (tmp_path / "dust_temperature_originalmidplane.dat").is_file()

    # dust_temperature.dat is exactly the cleaned version of the original
    monkeypatch.chdir(tmp_path)
    shutil.copy("dust_temperature.dat", "cleaned.dat")
    shutil.copy("dust_temperature_originalmidplane.dat", "dust_temperature.dat")
    d = modelgrid.readData(dtemp=True, ddens=True)
    expected = dd.set_dusttemp_at_midplane(mint, d, d.dusttemp.copy())
    shutil.copy("cleaned.dat", "dust_temperature.dat")
    got = modelgrid.readData(dtemp=True).dusttemp
    np.testing.assert_allclose(got, expected, rtol=1e-6)  # file holds 7 significant digits


def test_gaussian_only_run_without_cleaning(tmp_path):
    _run(tmp_path, bool_clean_dusttemp_midplane=False)
    assert (tmp_path / "dust_temperature.dat").is_file()
    assert not (tmp_path / "dust_temperature_originalmidplane.dat").exists()


def test_vhse_keeps_gaussian_original_midplane(tmp_path):
    _run(tmp_path, bool_VHSE=True, n_vhse_loop=1, vhse_run_all_iterations=True)
    assert (tmp_path / "dust_temperature_originalmidplane_mdust_VHSE_0.dat").is_file()
