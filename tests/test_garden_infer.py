from __future__ import annotations

import importlib.util

import pytest

from diskmint.garden import infer


def _has_garden_deps() -> bool:
    return all(
        importlib.util.find_spec(name) is not None
        for name in ("pandas", "astropy", "joblib", "sklearn", "xgboost")
    )


def test_bundled_model_paths_exist():
    assert infer.get_model_path("band6").name == "diskmint_xgb_band6_meta.json"
    assert infer.get_model_path("band7").name == "diskmint_xgb_band7_meta.json"
    assert infer.get_model_path("band6", fmt="joblib").name == "diskmint_xgb_band6.joblib"
    for band in ("band6", "band7"):
        assert infer.get_model_path(band).is_file()
        assert infer.get_model_path(band, fmt="joblib").is_file()
    with pytest.raises(ValueError, match="Unknown model format"):
        infer.get_model_path("band6", fmt="pickle")


def test_invalid_band_name_raises():
    with pytest.raises(ValueError, match="Unknown GARDEN band"):
        infer.get_model_path("band8")


@pytest.mark.skipif(
    importlib.util.find_spec("xgboost") is not None,
    reason="only relevant when xgboost is absent",
)
def test_load_model_reports_missing_xgboost():
    with pytest.raises(infer.GardenDependencyError, match="diskmint\\[garden\\]"):
        infer.load_model("band6")


@pytest.mark.skipif(not _has_garden_deps(), reason="requires diskmint[garden] dependencies")
def test_loads_bundled_models():
    model_b6 = infer.load_model("band6")
    model_b7 = infer.load_model("band7")
    assert model_b6["method"] == "xgb"
    assert model_b7["method"] == "xgb"
    assert model_b6["meta"]["obs_cols"] == ("Lmm_model", "LC18O_model", "R90dust_model")
    assert model_b7["meta"]["obs_cols"] == ("Lmm_model", "LC18O_model", "R90dust_model")


@pytest.mark.skipif(not _has_garden_deps(), reason="requires diskmint[garden] dependencies")
def test_from_observations_smoke_band6():
    result = infer.from_observations(
        flux_mm=120.0,
        flux_c18o=850.0,
        distance=140.0,
        mstar=0.8,
        rdust_90=80.0,
        band="band6",
    )
    for key in ("Mgas_pred_Msun", "Mdust_pred_Msun", "gtd_pred_dimless", "Rc_pred_au"):
        assert key in result
        assert result[key] > 0
    assert "is_outside_grid" in result
    assert "outside_features" in result


@pytest.mark.skipif(not _has_garden_deps(), reason="requires diskmint[garden] dependencies")
def test_from_dataframe_requires_columns():
    import pandas as pd

    with pytest.raises(ValueError, match="Missing required column"):
        infer.from_dataframe(pd.DataFrame({"flux_mm_mjy": [120.0]}))


@pytest.mark.skipif(not _has_garden_deps(), reason="requires diskmint[garden] dependencies")
@pytest.mark.parametrize("band", ["band6", "band7"])
def test_native_models_match_joblib(band):
    """B12: the XGBoost-format models predict exactly what the v1.7 pickles did."""
    import warnings

    import numpy as np

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        native = infer.load_model(band)
    assert not [w for w in caught if "older version of XGBoost" in str(w.message)]
    old = infer.load_model(band, fmt="joblib")
    x = native["meta"]["X_train_domain"]
    rng = np.random.default_rng(0)
    x = np.vstack([x, rng.uniform(native["meta"]["X_min"], native["meta"]["X_max"], size=(500, x.shape[1]))])
    assert np.array_equal(native["reg"].predict(x), old["reg"].predict(x))
    for key in ("obs_cols", "param_cols", "include_mstar", "log_obs", "param_log_flags"):
        assert native["meta"][key] == old["meta"][key]
    for key in ("X_min", "X_max", "Y_q01", "Y_q99", "X_train_domain"):
        assert np.array_equal(native["meta"][key], old["meta"][key])
    assert native["test_r2"] == old["test_r2"]


@pytest.mark.skipif(not _has_garden_deps(), reason="requires diskmint[garden] dependencies")
def test_observables_from_fluxes_errors():
    import numpy as np
    import pandas as pd

    obs = pd.DataFrame(
        {
            "flux_mm_mjy": [120.0], "err_flux_mm_mjy": [12.0],
            "flux_c18o_mjy_kms": [850.0], "err_flux_c18o_mjy_kms": [85.0],
            "distance_pc": [140.0], "mstar_msun": [0.8], "Rdust_90_au": [80.0], "err_Rdust_90_au": [8.0],
        }
    )
    out = infer.observables_from_fluxes(obs)
    assert np.isclose(out["err_Lmm_Lsun"][0] / out["Lmm_Lsun"][0], 0.1)
    assert np.isclose(out["err_LC18O_Lsun"][0] / out["LC18O_Lsun"][0], 0.1)
    assert out["err_Rdust_90_au"][0] == 8.0
    assert "err_mstar_msun" not in out
    pred = infer.from_dataframe(obs)
    assert np.isclose(pred["Lmm_Lsun"][0], out["Lmm_Lsun"][0])
