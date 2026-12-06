"""Pinning tests: lock in DiskMINT v1.7.0 behaviour for the v1.8 reorganization.

See ``pinning_cases.py`` for what is computed and how the frozen reference
(``data/pinning_reference_v1.7.0.npz``) was generated. These tests need no
RADMC-3D and run in seconds.

If a test here fails after a change that is *meant* to alter results (a bug
fix in Phase 2 of the plan), document the change, then regenerate the
reference deliberately. Never regenerate just to make a failure go away.
"""

from __future__ import annotations

import glob
import os

import numpy as np
import pytest

import diskmint.constants as const
import diskmint.disk_density as dd
import diskmint.model as model

import pinning_cases as pc

RTOL = 1e-12


def _drop_duplicate_dustopac_entries(ref):
    """v1.7.0 listed population 1 twice when dustopacname_2 == dustopacname_1
    (numbers: format, n_species, then (1, 0) per listed entry). Keep the first
    n_species entries."""
    return ref[:2 + 2 * int(ref[1])]


# Intended behaviour changes since v1.7.0 (plan Phase 2). The frozen reference
# is never edited; each entry says how the v1.7.0 values map to the expected ones.
INTENDED_CHANGES = {
    "problem_setup/dustopac.inp": ("2.5 / B6", _drop_duplicate_dustopac_entries),
}


@pytest.fixture(scope="module")
def reference():
    """The frozen v1.7.0 results, as a dict of arrays."""
    with np.load(pc.REFERENCE_FILE) as ref:
        return {k: ref[k] for k in ref.files}


@pytest.fixture(scope="module")
def computed(tmp_path_factory):
    """The same cases computed with the code under test."""
    return pc.compute_cases(str(tmp_path_factory.mktemp("pinning")))


# --------------------------------------------------------------------------
# 1. exact agreement with the frozen v1.7.0 reference
# --------------------------------------------------------------------------

def test_reference_was_made_with_v170(reference):
    assert "diskmint 1.7.0" in str(reference["__meta__"])


def test_same_set_of_results(reference, computed):
    """No case (e.g. a problem_setup output file) appeared or disappeared."""
    expected = set(reference) - {"__meta__"}
    assert set(computed) == expected


def _keys():
    with np.load(pc.REFERENCE_FILE) as ref:
        return sorted(k for k in ref.files if k != "__meta__")


@pytest.mark.parametrize("key", _keys())
def test_matches_v170_reference(key, reference, computed):
    got, want = computed[key], reference[key]
    if key in INTENDED_CHANGES:
        want = INTENDED_CHANGES[key][1](want)
    assert got.shape == want.shape, f"{key}: shape {got.shape} != {want.shape}"
    np.testing.assert_allclose(got, want, rtol=RTOL, atol=0, equal_nan=True,
                               err_msg=key)


# --------------------------------------------------------------------------
# 2. physical invariants (independent of the reference)
# --------------------------------------------------------------------------

def test_dust_mass_matches_input(computed):
    para = pc.load_parameters()
    mass = 2.0 * (computed["mint/rhod"] * computed["mint/vol"]).sum()  # two hemispheres
    assert mass == pytest.approx(para.mdiskd, rel=1e-10)
    assert float(computed["mint/mdiskd_setup"]) == pytest.approx(para.mdiskd, rel=1e-10)


def test_gas_to_dust_ratio_matches_input(computed):
    para = pc.load_parameters()
    g2d = float(computed["mint/mdiskg_setup"] / computed["mint/mdiskd_setup"])
    assert g2d == pytest.approx(para.ratio_g2d_global, rel=1e-10)


def test_grain_size_fractions_sum_to_one(computed):
    assert computed["mint/fracs"].sum() == pytest.approx(1.0, rel=1e-12)


def test_grids_are_monotonic(computed):
    for key in ("mint/ri", "mint/rc", "mint/thetai", "mint/thetac", "mint/lam"):
        assert np.all(np.diff(computed[key]) > 0), key


def test_sph_cyl_round_trip_is_close(computed):
    """Interpolation loses some accuracy, but the bulk must survive the round trip."""
    rho_in, rho_back = computed["sphcyl/rhogas_in"], computed["sphcyl/rhogas_back"]
    dlog = np.abs(np.log10(rho_back / rho_in))
    assert np.all(np.isfinite(rho_back))
    assert np.median(dlog) < 0.02
    assert np.percentile(dlog, 90) < 0.05
    t_in, t_back = computed["sphcyl/tgas_in"], computed["sphcyl/tgas_back"]
    assert np.median(np.abs(t_back / t_in - 1)) < 1e-3


# --------------------------------------------------------------------------
# 3. parameter CSV round trip for every example parameter file
# --------------------------------------------------------------------------

EXAMPLE_CSVS = sorted(
    p for p in glob.glob(os.path.join(pc.ROOT, "examples", "**", "*parameters*.csv"),
                         recursive=True)
)
CSV_IDS = [os.path.relpath(p, os.path.join(pc.ROOT, "examples")) for p in EXAMPLE_CSVS]


def _round_trip(csv_path, tmp_path):
    """Read an example CSV, write it out, read it back; return both Parameters."""
    directory, name = os.path.split(csv_path)
    first = model.Parameters()
    first.read_parameters_from_csv(filename=name[:-4], directory=directory, extension=".csv")
    first.write_parameters_to_csv(filename="roundtrip", directory=str(tmp_path), extension=".csv")
    second = model.Parameters()
    second.read_parameters_from_csv(filename="roundtrip", directory=str(tmp_path), extension=".csv")
    return first, second


def test_example_csvs_found():
    assert len(EXAMPLE_CSVS) >= 10


@pytest.mark.filterwarnings("ignore:loadtxt. input contained no data")
@pytest.mark.parametrize("csv_path", EXAMPLE_CSVS, ids=CSV_IDS)
def test_parameter_csv_round_trip_values(csv_path, tmp_path):
    """Names, values, units and value types survive write -> read."""
    first, second = _round_trip(csv_path, tmp_path)
    assert list(second.parameters) == list(first.parameters)
    for key, info in first.parameters.items():
        a, b = info["value"], second.parameters[key]["value"]
        if isinstance(a, str):
            assert a == b, key
        else:
            np.testing.assert_array_equal(np.asarray(a), np.asarray(b), err_msg=key)
        for field in ("units", "valuetype"):
            # v1.7.0 writes a units value of None as the text 'None' (default of
            # rdisk_in); treat them as equal here. Tidy up in plan step 3.1.
            want = "None" if info[field] is None else info[field]
            assert second.parameters[key][field] == want, (key, field)


@pytest.mark.xfail(strict=True, reason=(
    "KNOWN BUG (v1.7.0): read_parameters_from_csv splits on ',' so descriptions "
    "containing commas (e.g. the default sigmad_ref description) are truncated. "
    "To be fixed in plan step 3.1; remove this marker then."))
@pytest.mark.filterwarnings("ignore:loadtxt. input contained no data")
def test_parameter_csv_round_trip_descriptions(tmp_path):
    first, second = _round_trip(EXAMPLE_CSVS[0], tmp_path)
    for key, info in first.parameters.items():
        assert second.parameters[key]["description"] == info["description"], key


# --------------------------------------------------------------------------
# 4. chemistry template / binary resolution
# --------------------------------------------------------------------------

def test_chemistry_template_resolves_to_package_data():
    pkg_dir = os.path.dirname(os.path.abspath(model.__file__))
    try:
        chem_dir, bin_main, bin_extract = dd.get_chemistry_paths("reducedRGH22")
    except FileNotFoundError as exc:
        if "Binaries" in str(exc):
            pytest.skip("chemistry binaries not compiled")
        raise
    assert os.path.samefile(chem_dir, os.path.join(pkg_dir, "data", "chem", "reducedRGH22"))
    assert os.path.isdir(os.path.join(chem_dir, "data", "chem"))
    assert os.access(bin_main, os.X_OK) and os.access(bin_extract, os.X_OK)


def test_unknown_chemistry_template_raises():
    with pytest.raises(FileNotFoundError):
        dd.get_chemistry_paths("no_such_network_xyz")
