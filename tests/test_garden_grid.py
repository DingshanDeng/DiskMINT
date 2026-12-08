"""Packaged DiskMINT-GARDEN grid table (plan step 5.1)."""

from __future__ import annotations

import importlib.util

import pytest

pytestmark = pytest.mark.skipif(importlib.util.find_spec("pandas") is None, reason="needs pandas")

from diskmint.garden import grid  # noqa: E402


def test_grid_file_is_packaged():
    path = grid.get_grid_path()
    assert path.name == grid.GRID_FILE
    assert path.is_file()


def test_load_grid_columns_and_size():
    df = grid.load_grid()
    assert df.shape == (480, 44)
    for col in ("mstar", "mdisk", "mdust", "gtd", "rc", "Lmm_model", "LC18O_model", "R90dust_model",
                "LC18O_model_band7", *grid.CLEAN_FLAGS):
        assert col in df.columns
    assert sorted(df["mstar"].unique()) == [0.1, 0.3, 0.5, 0.7, 1.0, 2.0]
    assert (df.groupby("mstar").size() == 80).all()
    # Mdust_grid = mdisk / gtd exactly; mdust is rounded to 2 significant digits
    assert ((df["mdisk"] / df["gtd"] / df["Mdust_grid"] - 1).abs() < 1e-12).all()
    assert ((df["mdust"] / df["Mdust_grid"] - 1).abs() < 0.03).all()


def test_clean_drops_flagged_rows():
    df = grid.load_grid()
    clean = grid.load_grid(clean=True)
    bad = df[list(grid.CLEAN_FLAGS)].any(axis=1)
    assert len(clean) == int((~bad).sum()) == 300
    assert not clean[list(grid.CLEAN_FLAGS)].any(axis=None)
    only_gi = grid.load_grid(clean=True, flags=("is_GI",))
    assert len(only_gi) == 480 - int(df["is_GI"].sum())
    with pytest.raises(ValueError, match="Unknown flag"):
        grid.load_grid(clean=True, flags=("not_a_flag",))


def test_select_band():
    df = grid.load_grid()
    b6 = grid.select_band(df, "band6")
    b7 = grid.select_band(df, "c18o32")
    assert (b6["LC18O_model"] == df["LC18O_model"]).all()
    assert (b7["LC18O_model"] == df["LC18O_model_band7"]).all()
    # the bundled band7 model uses the Band 6 continuum and dust radius
    assert (b7["Lmm_model"] == df["Lmm_model"]).all()
    assert (b7["R90dust_model"] == df["R90dust_model"]).all()
    assert (df["LC18O_model"] == grid.load_grid()["LC18O_model"]).all()  # input untouched
    with pytest.raises(ValueError, match="Unknown GARDEN band"):
        grid.select_band(df, "band3")


@pytest.mark.skipif(
    not all(importlib.util.find_spec(m) for m in ("sklearn", "xgboost")), reason="needs diskmint[garden]"
)
@pytest.mark.parametrize("band", ["band6", "band7"])
def test_bundled_models_were_trained_on_this_grid(band):
    import numpy as np

    from diskmint.garden import infer, train

    model = infer.load_model(band)
    X, _, _ = train.prepare_training_data(grid.select_band(grid.load_grid(), band))
    Xt = model["meta"]["X_train_domain"]
    assert X.shape == Xt.shape
    assert np.allclose(np.sort(X, axis=0), np.sort(Xt, axis=0), rtol=0, atol=1e-12)
