"""Chemistry network / binary resolution (plan step 2.1, bug B1)."""

import os
import stat

import pytest

from diskmint import disk_density as dd
from diskmint import model

import pinning_cases as pc

PKG_DIR = os.path.dirname(os.path.abspath(model.__file__))


def _fake_bin_dir(path):
    path.mkdir()
    for name in ("disk_main", "disk_extract"):
        f = path / name
        f.write_text("#!/bin/sh\n")
        f.chmod(f.stat().st_mode | stat.S_IXUSR)
    return path


def test_default_mint_uses_shipped_network(monkeypatch, tmp_path):
    monkeypatch.delenv("DISKMINT_BIN_DIR", raising=False)
    mint = pc.build_mint(str(tmp_path))
    assert mint.chem_code_dir == "reducedRGH22"
    assert mint.chem_bin_dir is None


def test_env_var_sets_bin_dir_not_network(monkeypatch, tmp_path):
    monkeypatch.setenv("DISKMINT_BIN_DIR", "/some/bin")
    mint = pc.build_mint(str(tmp_path))
    assert mint.chem_code_dir == "reducedRGH22"
    assert mint.chem_bin_dir == "/some/bin"


@pytest.mark.parametrize("net", ["reducedRGH22", "with_CO2_ice", "without_CO2_ice"])
def test_shipped_networks_resolve_with_explicit_bin_dir(tmp_path, net):
    bins = _fake_bin_dir(tmp_path / "bin")
    chem_dir, bin_main, bin_extract = dd.get_chemistry_paths(net, bin_dir=str(bins))
    assert os.path.samefile(chem_dir, os.path.join(PKG_DIR, "data", "chem", net))
    assert bin_main == str(bins / "disk_main")
    assert bin_extract == str(bins / "disk_extract")


def test_explicit_bin_dir_missing_binary_raises(tmp_path):
    (tmp_path / "bin").mkdir()
    with pytest.raises(FileNotFoundError, match="disk_main"):
        dd.get_chemistry_paths("reducedRGH22", bin_dir=str(tmp_path / "bin"))


def test_legacy_bin_dir_as_chem_code_dir(tmp_path, caplog):
    """v1.7 default: chem_code_dir pointed at chemistry/bin. Now accepted with a warning."""
    bins = _fake_bin_dir(tmp_path / "bin")
    with caplog.at_level("WARNING", logger="diskmint"):
        chem_dir, bin_main, _ = dd.get_chemistry_paths(str(bins))
    assert os.path.samefile(chem_dir, os.path.join(PKG_DIR, "data", "chem", "reducedRGH22"))
    assert bin_main == str(bins / "disk_main")
    assert "binary folder" in caplog.text


def test_custom_network_path(tmp_path):
    net = tmp_path / "mynet"
    (net / "data" / "chem").mkdir(parents=True)
    bins = _fake_bin_dir(tmp_path / "bin")
    chem_dir, _, _ = dd.get_chemistry_paths(str(net), bin_dir=str(bins))
    assert chem_dir == str(net)


def test_old_repo_network_path_falls_back_to_shipped(tmp_path):
    """v1.7 scripts pass <repo>/chemistry/reducedRGH22, removed in v1.8 (step 1.3)."""
    bins = _fake_bin_dir(tmp_path / "bin")
    old = str(tmp_path / "DiskMINT" / "chemistry" / "reducedRGH22")
    chem_dir, _, _ = dd.get_chemistry_paths(old, bin_dir=str(bins))
    assert os.path.samefile(chem_dir, os.path.join(PKG_DIR, "data", "chem", "reducedRGH22"))
