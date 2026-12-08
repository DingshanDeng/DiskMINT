"""Plan step 3.2: diskmint.dust_properties.optool (optool opacity builder) and its runmodel hook."""

import glob
import os
import re
import shutil
import stat

import numpy as np
import pytest

import diskmint.execute as exe
import diskmint.model as model
from diskmint.dust_properties import optool
from diskmint.errors import OptoolError

import pinning_cases as pc

SHIPPED = os.path.join(pc.EXAMPLE_DIR, "input")


def _recorded_command(path):
    """The optool command recorded in the header of a shipped dustkappa file (without 'optool')."""
    text = open(path).read()
    block = text.split("# Command:", 1)[1].split("#====", 1)[0]
    words = re.sub(r"[#\\\n]", " ", block).split()
    return words[1:]


# ---------------------------------------------------------------- arguments (no optool needed)

@pytest.mark.parametrize("label,i0,i1", [("0", 0, 1), ("5", 5, 6), ("19", 19, 20), ("combined", 0, 20)])
def test_legacy_rounding_reproduces_shipped_commands(label, i0, i1):
    edges = optool.size_bin_edges(1e-6, 0.1, 20)
    args = optool.optool_args(edges[i0], edges[i1], 3.5, 1e-6, 10.0, 500, legacy_rounding=True)
    assert args == _recorded_command(os.path.join(SHIPPED, f"dustkappa_optool_20250122_{label}.inp"))


def test_exact_edges_and_mantles():
    edges = optool.size_bin_edges(1e-6, 0.1, 20)
    args = optool.optool_args(edges[0], edges[1], 3.5, 1e-6, 10.0, 300,
                              mantles=[("h2o-w", 0.1), ("co2-w", 0.05)], method="dhs")
    assert args[:4] == ["pyr-mg70", "0.87", "c", "0.13"]
    # one -m per mantle material (a single -m with two materials puts the second into the core)
    assert args[4:10] == ["-m", "h2o-w", "0.1", "-m", "co2-w", "0.05"]
    a = args.index("-a")
    assert float(args[a + 1]) == pytest.approx(0.01, rel=1e-7)
    assert float(args[a + 2]) == pytest.approx(edges[1] * 1e4, rel=1e-7)   # 0.017782794, not 0.02
    assert "-mie" not in args and args[-1] == "-radmc"


def test_wavelength_file_and_bad_method():
    args = optool.optool_args(1e-5, 1e-4, 3.5, "lam.dat", None, None)
    assert args[args.index("-l") + 1] == "lam.dat"
    with pytest.raises(ValueError, match="method"):
        optool.optool_args(1e-5, 1e-4, 3.5, 1e-6, 10.0, 100, method="ddA")


def test_size_bins_match_mint():
    """The opacity bins are the bins Mint.setup_dust_info uses for fracs/aave/ndsd."""
    para = pc.load_parameters()
    (pop,) = [p for p in para.dust_populations()][:1]
    edges = optool.size_bin_edges(pop["amin"], pop["amax"], pop["nr"])
    assert np.array_equal(edges, np.logspace(np.log10(pop["amin"]), np.log10(pop["amax"]), pop["nr"] + 1))


# ---------------------------------------------------------------- running (fake optool)

def _fake_optool(tmp_path, body):
    path = tmp_path / "fake_optool"
    path.write_text("#!/bin/sh\n"
                    'if [ "$1" = "--version" ]; then echo " OpTool version 0.0-fake"; exit 0; fi\n' + body)
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return str(path)


def test_missing_optool(monkeypatch, tmp_path):
    monkeypatch.setenv("DISKMINT_OPTOOL", str(tmp_path / "nope"))
    with pytest.raises(OptoolError, match="not found"):
        optool.find_optool()


def test_optool_failure_raises(tmp_path):
    bad = _fake_optool(tmp_path, 'echo "ERROR: unknown material" >&2; exit 3\n')
    with pytest.raises(OptoolError, match="exit 3"):
        optool.make_dust_opacities(str(tmp_path / "out"), "x", 1e-5, 1e-4, 2, exe=bad)
    silent = _fake_optool(tmp_path, "exit 0\n")
    with pytest.raises(OptoolError, match="exit 0"):
        optool.make_dust_opacities(str(tmp_path / "out"), "x", 1e-5, 1e-4, 2, exe=silent)


def _copying_optool(tmp_path):
    src = os.path.join(SHIPPED, "dustkappa_optool_20250122_0.inp")
    return _fake_optool(tmp_path, f'cp "{src}" dustkappa.inp\n')


def test_files_and_log_written(tmp_path):
    fake = _copying_optool(tmp_path)
    out = tmp_path / "out"
    written = optool.make_dust_opacities(str(out), "mine", 1e-5, 1e-3, 3, exe=fake)
    assert [os.path.basename(w) for w in written] == [
        "dustkappa_mine_0.inp", "dustkappa_mine_1.inp", "dustkappa_mine_2.inp", "dustkappa_mine_combined.inp"]
    log = (out / "optool_mine.log").read_text()
    assert "OpTool version 0.0-fake" in log and log.count("optool ") == 4
    assert not glob.glob(str(tmp_path / "dustkappa.inp"))  # optool ran in a temp folder


def _mint(tmp_path):
    para = pc.load_parameters()
    shutil.copy(os.path.join(SHIPPED, para.fmodel_filename), tmp_path)
    mint = model.Mint(para, file_dir=str(tmp_path))
    mint.bool_SED = mint.bool_chemistry = mint.bool_savemodel = False
    mint.bool_VHSE = mint.bool_dust_settling = False
    return mint


def test_runmodel_needs_make_dust_kappa(tmp_path):
    mint = _mint(tmp_path)
    mint.make_dustkappa_with_optool = True
    mint.bool_MakeDustKappa = False
    with pytest.raises(ValueError, match="bool_MakeDustKappa"):
        exe.runmodel(mint)


@pytest.mark.skipif(shutil.which("radmc3d") is None, reason="radmc3d not on PATH")
def test_runmodel_builds_opacities(tmp_path):
    work = tmp_path / "model"
    work.mkdir()
    mint = _mint(work)
    mint.bool_MakeDustKappa = True
    mint.make_dustkappa_with_optool = True
    mint.optool_options = {"exe": _copying_optool(tmp_path), "combined": False}
    assert not glob.glob(str(work / "dustkappa_*.inp"))
    assert exe.runmodel(mint) is True
    nr = sum(p["nr"] for p in mint.parameters.dust_populations())
    assert len(glob.glob(str(work / "dustkappa_*.inp"))) == nr
    assert (work / "dust_temperature.dat").is_file()


# ---------------------------------------------------------------- real optool

def _real_optool():
    try:
        return optool.find_optool()
    except OptoolError:
        return None


@pytest.mark.skipif(_real_optool() is None, reason="optool not installed (set DISKMINT_OPTOOL or PATH)")
def test_real_optool_two_bins(tmp_path):
    written = optool.make_dust_opacities(str(tmp_path), "t", 1e-5, 1e-3, 2, lmin=1e-4, lmax=1.0, nlam=30,
                                         mantles=[("h2o-w", 0.1)])
    edges = optool.size_bin_edges(1e-5, 1e-3, 2)
    for i, path in enumerate(written[:2]):
        head = open(path).read()
        m = re.search(r"amin \[um\]=\s*([\d.]+) amax \[um\]=\s*([\d.]+)", head)
        assert float(m.group(1)) == pytest.approx(edges[i] * 1e4, abs=1e-3)
        assert float(m.group(2)) == pytest.approx(edges[i + 1] * 1e4, abs=1e-3)
        assert "mantle" in head and "h2o-w" in head
        rows = [l.split() for l in open(path) if not l.lstrip().startswith("#")]
        assert int(rows[1][0]) == 30 and len(rows) >= 32
