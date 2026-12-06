"""Single dust population and parametric (no-VHSE) mode: plan step 2.5 (B6, B14, B15).

The fast tests need no RADMC-3D. ``test_gaussian_run_with_settling`` runs the
small pinning model through ``runmodel`` without VHSE (about a minute) and is
skipped when ``radmc3d`` is not on PATH.
"""

import glob
import logging
import os
import shutil

import numpy as np
import pytest

import diskmint.constants as const
import diskmint.disk_density as dd
import diskmint.model as model

import pinning_cases as pc


def _params(**edits):
    para = pc.load_parameters()
    for name, value in edits.items():
        para.edit_parameter(name, new_value=value)
    return para


def _mint(tmp_path, para):
    shutil.copy(os.path.join(pc.EXAMPLE_DIR, "input", para.fmodel_filename), tmp_path)
    with pc.working_directory(str(tmp_path)):
        mint = model.Mint(para, file_dir=str(tmp_path))
        mint.setup_dust_info(para)
    return mint


def _dustopac_names(path):
    lines = open(path).read().splitlines()
    return int(lines[1].split()[0]), [l.split()[0] for l in lines if "Extension of name" in l]


# --------------------------------------------------------------------------
# B15: derived dust_spec_nr / amin_all / amax_all
# --------------------------------------------------------------------------

def test_dust_populations_skips_empty_population():
    pops = _params().dust_populations()  # example: nr_dust_2 = 0
    assert [p["nr"] for p in pops] == [20]


def test_dust_spec_nr_is_derived_and_corrected(caplog):
    para = _params(nr_dust_1=5)  # dust_spec_nr in the CSV is still 20
    with caplog.at_level(logging.WARNING, logger="diskmint"):
        assert para.dust_spec_nr == 5
    assert "dust_spec_nr" in caplog.text
    assert para.get_parameter_value("dust_spec_nr") == 5  # stored value corrected
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="diskmint"):
        assert para.dust_spec_nr == 5
    assert caplog.text == ""  # warns only once


def test_amin_amax_all_from_populations_in_use():
    para = _params(nr_dust_2=3, dustopacname_2="other", amin_2=1e-7, amax_2=1.0)
    assert para.amin_all == pytest.approx(1e-7)
    assert para.amax_all == pytest.approx(1.0)
    para.edit_parameter("nr_dust_2", new_value=0)
    assert para.amin_all == pytest.approx(para.amin_1)
    assert para.amax_all == pytest.approx(para.amax_1)


# --------------------------------------------------------------------------
# B6: single population is first-class
# --------------------------------------------------------------------------

@pytest.mark.parametrize("amin_2", [0.0, -1.0])
def test_second_population_parameters_ignored_when_unused(tmp_path, amin_2):
    mint = _mint(tmp_path, _params(amin_2=amin_2, amax_2=0.0))
    assert len(mint.fracs) == 20
    assert np.sum(mint.fracs) == pytest.approx(1.0, rel=1e-12)


def test_single_size_bin(tmp_path):
    para = _params(nr_dust_1=1)
    mint = _mint(tmp_path, para)
    assert mint.fracs == pytest.approx([1.0])
    with pc.working_directory(str(tmp_path)):
        dd.problem_setup(mint)
    n_header, names = _dustopac_names(tmp_path / "dustopac.inp")
    assert n_header == 1 and names == ["%s_0" % para.dustopacname_1]
    assert open(tmp_path / "dust_density.inp").read().split()[2] == "1"


def test_dustopac_lists_each_species_once(tmp_path):
    para = _params()  # dustopacname_2 == dustopacname_1, nr_dust_2 = 0
    mint = _mint(tmp_path, para)
    with pc.working_directory(str(tmp_path)):
        dd.problem_setup(mint)
    n_header, names = _dustopac_names(tmp_path / "dustopac.inp")
    assert n_header == 20
    assert names == ["%s_%d" % (para.dustopacname_1, j) for j in range(20)]


def test_two_populations_with_same_opacity_name_rejected(tmp_path):
    para = _params(nr_dust_2=5)  # dustopacname_2 == dustopacname_1 in the example
    mint = _mint(tmp_path, para)
    with pc.working_directory(str(tmp_path)), pytest.raises(ValueError, match="same opacity name"):
        dd.problem_setup(mint)


# --------------------------------------------------------------------------
# B14: settling without VHSE
# --------------------------------------------------------------------------

def test_parametric_gas_temperature_matches_scale_height(tmp_path):
    para = _params()
    mint = _mint(tmp_path, para)
    tgas = dd.write_parametric_gas_temperature(mint)
    rcyl = mint.rr * np.cos(mint.zr)
    omega = np.sqrt(const.gg * para.mstar / rcyl ** 3)
    # c_s / Omega must give back the Gaussian scale height
    hp_back = np.sqrt(const.kk * tgas / const.mu) / omega
    np.testing.assert_allclose(hp_back, mint.hp_1, rtol=1e-12)
    values = np.array(open(tmp_path / "gas_temperature.inp").read().split(), dtype=float)
    assert values[1] == tgas.size
    np.testing.assert_allclose(values[2:], tgas.ravel(order="F"), rtol=1e-6)


@pytest.mark.skipif(shutil.which("radmc3d") is None, reason="radmc3d not on PATH")
def test_gaussian_run_with_settling(tmp_path):
    """bool_VHSE=False + bool_dust_settling=True crashed in v1.7.0 (B14)."""
    import diskmint.execute as exe

    para = _params(chemical_save_dir=str(tmp_path / "out"), chemical_save_name="t")
    for f in glob.glob(os.path.join(pc.EXAMPLE_DIR, "input", "dustkappa_*")):
        shutil.copy(f, tmp_path)
    shutil.copy(os.path.join(pc.EXAMPLE_DIR, "input", para.fmodel_filename), tmp_path)
    mint = model.Mint(para, file_dir=str(tmp_path))
    mint.bool_MakeDustKappa = True
    mint.bool_SED = mint.bool_VHSE = mint.bool_chemistry = mint.bool_savemodel = False
    mint.bool_dust_settling = True
    cwd = os.getcwd()
    try:
        exe.runmodel(mint, test_alliteration=False)
    finally:
        os.chdir(cwd)
    before = np.array(open(tmp_path / "dust_density_mdust_GS_final_before_dustset.dat").read().split(),
                      dtype=float)
    after = np.array(open(tmp_path / "dust_density.inp").read().split(), dtype=float)
    assert before.shape == after.shape
    # settling moved dust (densities are ~1e-15 g/cm^3: compare relatively, atol=0)
    assert not np.allclose(before[3:], after[3:], rtol=1e-3, atol=0)
    # ... while keeping the dust mass (same total within the renormalisation accuracy)
    vol = np.tile(mint.vol.ravel(order='F'), int(before[2]))
    assert (after[3:] * vol).sum() == pytest.approx((before[3:] * vol).sum(), rel=1e-2)
    assert (tmp_path / "dust_temperature.dat").exists()  # mctherm ran after settling
