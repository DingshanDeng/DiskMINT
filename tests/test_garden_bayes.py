"""DiskMINT-GARDEN Bayesian grid inference (plan step 5.3)."""

from __future__ import annotations

import importlib.util

import numpy as np
import pytest

pytestmark = pytest.mark.skipif(importlib.util.find_spec("pandas") is None, reason="needs pandas")


@pytest.fixture(scope="module")
def infer_obj():
    from diskmint.garden import bayes

    return bayes.BayesGridInfer.from_packaged_grid(band="band6", dense_n=20)


def _grid_row(i):
    from diskmint.garden import grid

    return grid.select_band(grid.load_grid(), "band6").iloc[i]


def test_recovers_a_grid_model(infer_obj):
    row = _grid_row(250)  # a mid-grid model
    obs = {c: row[c] for c in infer_obj.obs_cols}
    err = {c: 0.1 * row[c] for c in infer_obj.obs_cols}
    res = infer_obj.infer_one(obs, err, mstar=row["mstar"], gtd_display="mdust", return_samples=True)
    s = res["summary"]
    for p in ("mdisk", "gtd", "rc"):
        assert s[p]["lo"] <= s[p]["median"] <= s[p]["hi"]
        # within 0.5 dex of the true value (dense_n=20, 10 % errors)
        assert abs(np.log10(s[p]["median"] / row[p])) < 0.5, p
    assert np.isclose(s["mdust"]["median_log"], np.log10(s["mdisk"]["median"]) - np.log10(s["gtd"]["median"]), atol=0.3)
    assert np.isclose(res["weights"].sum(), 1.0)
    assert res["N_dense"] == 20**3


def test_needs_mstar_when_it_is_an_axis(infer_obj):
    row = _grid_row(10)
    obs = {c: row[c] for c in infer_obj.obs_cols}
    with pytest.raises(ValueError, match="mstar"):
        infer_obj.infer_one(obs, obs, mstar=None)


def test_infer_df_with_string_index(infer_obj):
    import pandas as pd

    rows = [_grid_row(i) for i in (100, 300)]
    df = pd.DataFrame(
        {
            "Lmm_Lsun": [r["Lmm_model"] for r in rows],
            "LC18O_Lsun": [r["LC18O_model"] for r in rows],
            "Rdust_90_au": [r["R90dust_model"] for r in rows],
            "mstar_msun": [r["mstar"] for r in rows],
        },
        index=["src1", "src2"],
    )
    out = infer_obj.infer_df(df, gtd_display="dtg")
    assert list(out.index) == ["src1", "src2"]
    for p in ("mdisk", "gtd", "rc", "dtg"):
        assert out[f"{p}_bayes"].notna().all()
    assert np.allclose(out["dtg_bayes"] * out["gtd_bayes"], 1.0, rtol=0.3)


def test_run_bayes_inference_wrapper():
    import pandas as pd

    from diskmint.garden import bayes

    row = _grid_row(200)
    df = pd.DataFrame({"Lmm_Lsun": [row["Lmm_model"]], "LC18O_Lsun": [row["LC18O_model"]],
                       "Rdust_90_au": [row["R90dust_model"]], "mstar_msun": [row["mstar"]]})
    out, obj = bayes.run_bayes_inference(None, df, dense_n=15, gtd_display="mdust", clean=True)
    assert len(obj._df_grid_clean) == 300
    for col in ("Mgas_bayes_Msun", "Rc_bayes_au", "Mdust_bayes_Msun"):
        assert out[col].notna().all()


@pytest.mark.skipif(importlib.util.find_spec("matplotlib") is None, reason="needs matplotlib")
def test_plots(infer_obj, tmp_path):
    import matplotlib

    matplotlib.use("Agg")
    row = _grid_row(250)
    obs = {c: row[c] for c in infer_obj.obs_cols}
    err = {c: 0.1 * row[c] for c in infer_obj.obs_cols}
    res = infer_obj.infer_one(obs, err, mstar=row["mstar"], gtd_display="mdust", return_samples=True)
    infer_obj.plot_posteriors(res, savefile=str(tmp_path / "corner.png"), show=False)
    infer_obj.plot_obs_fit(res, savefile=str(tmp_path / "obs.png"), show=False)
    assert (tmp_path / "corner.png").is_file() and (tmp_path / "obs.png").is_file()
