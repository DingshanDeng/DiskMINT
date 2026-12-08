"""Plan step 3.1: parameter CSV reader/writer (B9, B10, B11, bool), unit aliases, RADMC-3D seed (B13)."""

import filecmp
import glob
import os
import shutil
import warnings

import numpy as np
import pytest

import diskmint.execute as exe
import diskmint.model as model
from diskmint import parameters as params
from diskmint.constants import au, ms

import pinning_cases as pc


def _write(tmp_path, text, name="p"):
    (tmp_path / f"{name}.csv").write_text(text)
    return name


# ---------------------------------------------------------------- reader

def test_reader_keeps_descriptions_with_commas(tmp_path):
    name = _write(tmp_path,
                  "# comment\n"
                  "\n"
                  "a , 1.5 , au , float64 , old style, unquoted, with commas\n"
                  'b , 2 , None , int , "quoted, by the new writer"\n'
                  "c , x , , str ,\n")
    rows = {r[0]: r for r in params.read_parameter_rows(name, str(tmp_path), ".csv")}
    assert rows["a"][1] == np.float64(1.5) and rows["a"][2] == "au"
    assert rows["a"][4] == "old style, unquoted, with commas"
    assert rows["b"][1] == 2 and isinstance(rows["b"][1], int)
    assert rows["b"][2] is None                      # B10
    assert rows["b"][4] == "quoted, by the new writer"
    assert rows["c"][1] == "x" and rows["c"][2] is None and rows["c"][4] is None


@pytest.mark.parametrize("text,want", [("True", True), ("false", False), ("1", True), ("no", False)])
def test_reader_bool(tmp_path, text, want):
    name = _write(tmp_path, f"run_x , {text} , None , bool , a flag\n")
    (row,) = params.read_parameter_rows(name, str(tmp_path), ".csv")
    assert row[1] is want


def test_reader_bad_bool_and_short_row(tmp_path):
    name = _write(tmp_path, "run_x , maybe , None , bool , a flag\n")
    with pytest.raises(ValueError, match="bool"):
        params.read_parameter_rows(name, str(tmp_path), ".csv")
    name = _write(tmp_path, "a , 1\n", name="q")
    with pytest.raises(ValueError, match="expected"):
        params.read_parameter_rows(name, str(tmp_path), ".csv")


def test_empty_stand_alone_file_reads_silently(tmp_path):
    """B11: the 0-byte sigmad_ref file of an unset sigmad_ref gives [] and no numpy warning."""
    para = pc.load_parameters()
    para.write_parameters_to_csv("m", directory=str(tmp_path), extension=".csv")
    assert os.path.getsize(tmp_path / "m_sigmad_ref.dat") == 0  # still written, for older readers
    back = model.Parameters()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        back.read_parameters_from_csv("m", directory=str(tmp_path), extension=".csv")
    assert len(back.sigmad_ref) == 0


def test_stand_alone_file_found_from_row_when_name_has_extension(tmp_path):
    """Passing 'm.csv' as the name (no extension arg) used to look for m_csv_sigmad_ref.dat."""
    para = pc.load_parameters()
    para.sigmad_ref = np.array([[1.0, 2.0], [3.0, 4.0]])
    para.write_parameters_to_csv("m", directory=str(tmp_path), extension=".csv")
    back = model.Parameters()
    back.read_parameters_from_csv("m.csv", directory=str(tmp_path))
    np.testing.assert_array_equal(back.sigmad_ref, para.sigmad_ref)


# ---------------------------------------------------------------- writer

def test_writer_output_is_v17_format_when_no_commas(tmp_path):
    """Rows without commas/quotes are written exactly as the v1.7 f-string writer did."""
    para = model.Parameters()
    para.parameters = {}
    para.set_parameter("chemical_save_name", "x", None, "name", valuetype="str")
    para.set_parameter("nr", np.float64(100), None, "Number of grid in r")
    para.set_parameter("rin", np.float64(0.035), "au", "Inner edge")
    para.write_parameters_to_csv("w", directory=str(tmp_path), extension=".csv")
    assert (tmp_path / "w.csv").read_text() == (
        "# the model parameters of\n# x \n"
        "# name(str),value(str/float),units(str),valuetype(str),description(str)\n"
        "chemical_save_name,x,None,str,name\n"
        "nr,100.0,None,float64,Number of grid in r\n"
        "rin,0.035,au,float64,Inner edge\n")


def test_full_round_trip_of_default_parameters(tmp_path):
    para = pc.load_parameters()
    para.write_parameters_to_csv("m", directory=str(tmp_path), extension=".csv")
    back = model.Parameters()
    back.parameters = {}
    back.read_parameters_from_csv("m", directory=str(tmp_path), extension=".csv")
    assert list(back.parameters) == list(para.parameters)
    for k, info in para.parameters.items():
        got = back.parameters[k]
        assert got["description"] == info["description"], k
        assert got["units"] == info["units"], k
        if isinstance(info["value"], str):
            assert got["value"] == info["value"], k
        else:
            np.testing.assert_array_equal(np.asarray(got["value"]), np.asarray(info["value"]), err_msg=k)


# ---------------------------------------------------------------- unit aliases

def test_unit_table_covers_every_converting_property():
    """Every plain property that returns value * factor is in params.UNIT_PARAMETERS, and vice versa."""
    para = pc.load_parameters()
    converting = set()
    for name in list(para.parameters):
        if not isinstance(getattr(type(para), name, None), property):
            continue
        para.edit_parameter(name, new_value=np.float64(2.0))
        try:
            got = getattr(para, name)
        except Exception:
            continue
        if isinstance(got, (float, np.floating)) and got != 2.0:
            converting.add(name)
    assert converting == set(params.UNIT_PARAMETERS)


@pytest.mark.parametrize("name", sorted(params.UNIT_PARAMETERS))
def test_unit_aliases(name):
    suffix, factor = params.UNIT_PARAMETERS[name]
    para = pc.load_parameters()
    para.edit_parameter(name, new_value=np.float64(2.5))
    assert getattr(para, f"{name}_{suffix}") == 2.5
    assert getattr(para, f"{name}_cgs") == getattr(para, name)
    assert np.isclose(getattr(para, name), 2.5 * factor, rtol=1e-14)
    setattr(para, f"{name}_cgs", 7.0 * factor)
    assert np.isclose(getattr(para, f"{name}_{suffix}"), 7.0, rtol=1e-14)
    setattr(para, f"{name}_{suffix}", 3.0)
    assert np.isclose(getattr(para, name), 3.0 * factor, rtol=1e-14)


def test_alias_examples():
    para = pc.load_parameters()
    para.rin_au = 0.1
    assert para.rin == para.rin_cgs == 0.1 * au
    para.mstar_cgs = 2 * ms
    assert para.mstar_msun == 2.0


# ---------------------------------------------------------------- B13 seed

def _gaussian_tdust(tmp_path, seed=None):
    para = pc.load_parameters()
    if seed is not None:
        para.edit_parameter("radmc3d_iseed", new_value=seed, new_valuetype="int")
    for f in glob.glob(os.path.join(pc.EXAMPLE_DIR, "input", "dustkappa_*")):
        shutil.copy(f, tmp_path)
    shutil.copy(os.path.join(pc.EXAMPLE_DIR, "input", para.fmodel_filename), tmp_path)
    mint = model.Mint(para, file_dir=str(tmp_path))
    mint.bool_MakeDustKappa = True
    mint.bool_SED = mint.bool_chemistry = mint.bool_savemodel = False
    mint.bool_VHSE = mint.bool_dust_settling = False
    mint.bool_clean_dusttemp_midplane = False
    assert exe.runmodel(mint) is True
    return (tmp_path / "radmc3d.inp").read_text(), str(tmp_path / "dust_temperature.dat")


@pytest.mark.skipif(shutil.which("radmc3d") is None, reason="radmc3d not on PATH")
def test_radmc3d_seed(tmp_path):
    runs = {}
    for label, seed in [("none", None), ("default", -17933201), ("other", -12345), ("other2", -12345)]:
        d = tmp_path / label
        d.mkdir()
        runs[label] = _gaussian_tdust(d, seed)
    assert "iseed" not in runs["none"][0]
    assert "iseed = -12345" in runs["other"][0]
    same = lambda a, b: filecmp.cmp(runs[a][1], runs[b][1], shallow=False)
    assert same("none", "default")       # RADMC-3D's own default seed
    assert same("other", "other2")       # a fixed seed is reproducible (1 thread)
    assert not same("none", "other")     # and is really used
