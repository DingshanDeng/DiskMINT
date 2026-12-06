"""Failures stop the run loudly (plan steps 2.2 / 2.5b, bugs B8, B16)."""

import os
import stat

import pytest

import diskmint
from diskmint import disk_density as dd
from diskmint import execute as exe
from diskmint import model

import pinning_cases as pc


def _fake_radmc3d(bin_dir, exit_code):
    """Put a fake ``radmc3d`` that prints and exits with *exit_code* on a fresh dir."""
    bin_dir.mkdir()
    f = bin_dir / "radmc3d"
    f.write_text(f"#!/bin/sh\necho fake radmc3d \"$@\"\nexit {exit_code}\n")
    f.chmod(f.stat().st_mode | stat.S_IXUSR)
    return bin_dir


def test_run_radmc3d_raises_on_nonzero_exit(tmp_path, monkeypatch):
    bins = _fake_radmc3d(tmp_path / "bin", exit_code=3)
    monkeypatch.setenv("PATH", f"{bins}{os.pathsep}{os.environ['PATH']}")
    with pytest.raises(diskmint.RADMC3DError, match="exit status 3"):
        dd.run_radmc3d("radmc3d mctherm", cwd=str(tmp_path))


def test_run_radmc3d_raises_when_missing(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))  # no radmc3d anywhere
    with pytest.raises(diskmint.RADMC3DError, match="Could not run"):
        dd.run_radmc3d("radmc3d mctherm")


def test_get_new_dust_temperature_raises_instead_of_returning_0(tmp_path, monkeypatch):
    bins = _fake_radmc3d(tmp_path / "bin", exit_code=1)
    monkeypatch.setenv("PATH", f"{bins}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.chdir(tmp_path)
    with pytest.raises(diskmint.RADMC3DError):
        dd.get_new_dust_temperature(None, bool_clean_dusttemp_midplane=False)


def test_get_new_dust_temperature_raises_without_output(tmp_path, monkeypatch):
    bins = _fake_radmc3d(tmp_path / "bin", exit_code=0)  # "succeeds" but writes nothing
    monkeypatch.setenv("PATH", f"{bins}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.chdir(tmp_path)
    with pytest.raises(diskmint.RADMC3DError, match="dust_temperature.dat"):
        dd.get_new_dust_temperature(None, bool_clean_dusttemp_midplane=False)


def test_runmodel_raises_and_restores_cwd(tmp_path, monkeypatch):
    """B16: a failing RADMC-3D used to log an error and return normally."""
    workdir = tmp_path / "model"
    workdir.mkdir()
    mint = pc.build_mint(str(workdir))
    mint.bool_MakeDustKappa = True
    mint.bool_chemistry = False
    mint.bool_savemodel = False
    bins = _fake_radmc3d(tmp_path / "bin", exit_code=1)
    monkeypatch.setenv("PATH", f"{bins}{os.pathsep}{os.environ['PATH']}")
    start = tmp_path / "elsewhere"
    start.mkdir()
    monkeypatch.chdir(start)
    with pytest.raises(diskmint.RADMC3DError):
        exe.runmodel(mint)
    assert os.getcwd() == str(start)


def test_mint_file_dir_defaults_to_cwd_at_call_time(tmp_path, monkeypatch):
    workdir = tmp_path / "model"
    workdir.mkdir()
    mint0 = pc.build_mint(str(workdir))
    monkeypatch.chdir(workdir)
    mint = model.Mint(mint0.parameters)
    assert mint.file_dir == os.getcwd()
    rel = model.Mint(mint0.parameters, file_dir=".")
    assert os.path.isabs(rel.file_dir)


def test_problem_setup_writes_into_file_dir(tmp_path, monkeypatch):
    """B8: rhodust_probset.inp used to go to the current directory."""
    workdir = tmp_path / "model"
    workdir.mkdir()
    mint = pc.build_mint(str(workdir))
    other = tmp_path / "other"
    other.mkdir()
    monkeypatch.chdir(other)
    dd.problem_setup(mint)
    assert (workdir / "rhodust_probset.inp").is_file()
    assert not (other / "rhodust_probset.inp").exists()
