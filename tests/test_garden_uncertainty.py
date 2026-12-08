"""DiskMINT-GARDEN training, ensembles and uncertainties (plan step 5.2)."""

from __future__ import annotations

import importlib.util

import numpy as np
import pytest

pytestmark = pytest.mark.skipif(
    not all(importlib.util.find_spec(m) for m in ("pandas", "astropy", "sklearn", "xgboost")),
    reason="needs diskmint[garden]",
)

FAST = dict(n_estimators=40, early_stopping_rounds=10)


@pytest.fixture(scope="module")
def obs():
    import pandas as pd

    from diskmint.garden import infer

    table = pd.DataFrame(
        {
            "flux_mm_mjy": [120.0, 45.0, 10.0],
            "err_flux_mm_mjy": [12.0, 4.5, 1.0],
            "flux_c18o_mjy_kms": [850.0, 180.0, 60.0],
            "err_flux_c18o_mjy_kms": [85.0, 18.0, 12.0],
            "distance_pc": [140.0, 160.0, 150.0],
            "mstar_msun": [0.8, 0.4, 0.2],
            "Rdust_90_au": [80.0, 35.0, 20.0],
            "err_Rdust_90_au": [8.0, 3.5, 2.0],
        },
        index=["a", "b", "c"],
    )
    return infer.observables_from_fluxes(table)


@pytest.fixture(scope="module")
def ensemble():
    from diskmint.garden import train

    return train.bootstrap_ensemble_models(B=3, **FAST)


def test_train_model_defaults_match_bundled_setup():
    from diskmint.garden import infer, train

    model = train.train_model(**FAST)
    bundled = infer.load_model("band6")
    for key in ("obs_cols", "param_cols", "include_mstar", "log_obs", "param_log_flags"):
        assert model["meta"][key] == bundled["meta"][key]
    assert model["meta"]["clip_X_to_grid"] and model["meta"]["clip_Y_to_grid"]
    assert 0.5 < model["test_r2"] <= 1.0


def test_ensemble_members_differ(ensemble):
    assert [m["bootstrap_id"] for m in ensemble] == [0, 1, 2]
    x = ensemble[0]["meta"]["X_train_domain"]
    assert not np.array_equal(ensemble[0]["reg"].predict(x), ensemble[1]["reg"].predict(x))


def test_predict_with_ensemble(ensemble, obs):
    from diskmint.garden import uncertainty

    out, cube = uncertainty.predict_with_ensemble(ensemble, obs, return_cube=True)
    assert cube.shape == (3, 3, 4)  # mdisk, mdust, rc + derived gtd
    assert list(out.index) == ["a", "b", "c"]
    for p in ("mdisk", "mdust", "rc", "gtd"):
        assert (out[f"{p}_p16"] <= out[f"{p}_p50"]).all()
        assert (out[f"{p}_p50"] <= out[f"{p}_p84"]).all()
        assert (out[f"{p}_err_lo"] >= 0).all() and (out[f"{p}_err_hi"] >= 0).all()
    assert np.allclose(cube[:, :, 3], cube[:, :, 0] / cube[:, :, 1])
    assert "is_outside_grid" in out


def test_obs_error_mc_single_bundled_model(obs):
    from diskmint.garden import infer, uncertainty

    model = infer.load_model("band6")
    out1 = uncertainty.predict_with_ensemble_and_obs_unc(model, obs, Nmc=30, seed=1)
    out2 = uncertainty.predict_with_ensemble_and_obs_unc(model, obs, Nmc=30, seed=1)
    out3 = uncertainty.predict_with_ensemble_and_obs_unc(model, obs, Nmc=30, seed=2)
    assert np.array_equal(out1["mdisk_p50"], out2["mdisk_p50"])
    assert not np.array_equal(out1["mdisk_p84"], out3["mdisk_p84"])
    assert (out1["mdisk_err_hi"] + out1["mdisk_err_lo"] > 0).all()
    # without errors the spread vanishes and the median is the point prediction
    no_err = obs.drop(columns=[c for c in obs.columns if c.startswith("err_")])
    out0 = uncertainty.predict_with_ensemble_and_obs_unc(model, no_err, Nmc=5)
    point = infer.predict_params(model, no_err)
    assert np.allclose(out0["mdisk_p50"], point["mdisk_pred"])
    assert np.allclose(out0["mdisk_err_hi"], 0)


def test_lognormal_draw_keeps_mean():
    from diskmint.garden.uncertainty import _draw_lognormal_from_val_err

    rng = np.random.default_rng(0)
    d = _draw_lognormal_from_val_err(np.full(200000, 10.0), np.full(200000, 1.0), rng)
    assert (d > 0).all()
    assert abs(d.mean() / 10.0 - 1) < 2e-3
    same = _draw_lognormal_from_val_err(np.array([5.0]), np.array([0.0]), rng)
    assert same[0] == 5.0


def test_ensemble_save_load_roundtrip(ensemble, obs, tmp_path):
    from diskmint.garden import train, uncertainty

    train.save_ensemble(ensemble, tmp_path, "ens")
    loaded = train.load_ensemble(tmp_path, "ens")
    assert len(loaded) == 3
    a = uncertainty.predict_with_ensemble(ensemble, obs)
    b = uncertainty.predict_with_ensemble(loaded, obs)
    assert np.array_equal(a["mdisk_p50"], b["mdisk_p50"])
    assert loaded[0]["meta"]["clip_X_to_grid"] is True


def test_conditional_clip(obs):
    from diskmint.garden import grid, infer, uncertainty

    pred = infer.predict_params(infer.load_model("band6"), obs)
    out = uncertainty.clip_predictions_to_conditional_grid(pred)
    assert set(out["mdisk_pred_clip_flag"]) <= {-1, 0, 1, 2}
    env = uncertainty.grid_envelopes(grid.select_band(grid.load_grid(), "band6"))
    assert sorted(env) == [0.1, 0.3, 0.5, 0.7, 1.0, 2.0]
    # every clipped mass lies inside the Mgas range of its track
    tracks = np.array(sorted(env))
    for m, clipped in zip(out["mstar_msun"], out["mdisk_pred_clipped"]):
        x = env[tracks[np.argmin(abs(tracks - m))]][0]
        assert x.min() * (1 - 1e-9) <= clipped <= x.max() * (1 + 1e-9)
    # a source far below the grid is clipped to the lowest mass of its track
    low = pred.iloc[:1].copy()
    low["mdisk_pred"] = 1e-12
    clipped = uncertainty.clip_predictions_to_conditional_grid(low)
    assert clipped["mdisk_pred_clip_flag"].iloc[0] == 1
    lowest = env[0.7][0].min()  # mstar 0.8 snaps to the 0.7 Msun track
    assert np.isclose(clipped["mdisk_pred_clipped"].iloc[0], lowest)
    upd = uncertainty.clip_and_update_uncertainty(low)
    assert np.isclose(upd["mdisk_pred"].iloc[0], lowest)
