"""Train DiskMINT-GARDEN regressors on the grid table (ported from the RnD
``utils_regressor.py``, plan item P9).

The bundled models were trained with :func:`train_model` and its defaults
(``method="xgb"``, observables ``Lmm_model``, ``LC18O_model``,
``R90dust_model`` plus ``mstar``, parameters ``mdisk``, ``mdust``, ``rc``,
all in log10, 10 % held out, ``random_state=26``) on all 480 grid rows, in
the row order stored in their metadata (``training.grid_row_order`` in
``data/diskmint_xgb_<band>_meta.json``). Retraining that way with xgboost
3.4 gives the same test R2 to 3e-4 but not bit-identical trees (they were
trained with an older xgboost); the bundled files stay the reference. :func:`bootstrap_ensemble_models` trains many
such models on bootstrap resamples; ``garden.uncertainty`` turns their
spread into error bars.

Needs ``pip install 'diskmint[garden]'`` (pandas, scikit-learn, xgboost).

Differences from the RnD version:

- the defaults are those of the bundled models (RnD defaults: ``rf``, two
  observables, ``gtd`` instead of ``mdust``, no mstar);
- models get ``meta["clip_X_to_grid"] = meta["clip_Y_to_grid"] = True``,
  as the bundled models are used (RnD ``predict_params_for_df_prop``
  defaulted to no clipping); set ``clip_x`` / ``clip_y`` to change it;
- ``xgb`` in a bootstrap ensemble uses the held-out split for early stopping
  (in RnD only ``train_model`` did; the bootstrap loop failed for ``xgb``);
- the methods are ``xgb``, ``rf``, ``gbrt`` and ``sgd`` (``gp`` and
  ``tabpfn`` stay in RnD).
"""

from __future__ import annotations

from typing import Any

import numpy as np

DEFAULT_OBS_COLS = ("Lmm_model", "LC18O_model", "R90dust_model")
DEFAULT_PARAM_COLS = ("mdisk", "mdust", "rc")
METHODS = ("xgb", "rf", "gbrt", "sgd")


def _safe_log10(x, eps: float = 1e-40):
    return np.log10(np.clip(np.asarray(x, dtype=float), eps, None))


def _grid_or_default(df_grid, band: str):
    if df_grid is not None:
        return df_grid
    from . import grid

    return grid.select_band(grid.load_grid(), band)


def prepare_training_data(
    df_grid,
    obs_cols=DEFAULT_OBS_COLS,
    param_cols=DEFAULT_PARAM_COLS,
    include_mstar: bool = True,
    mstar_col: str = "mstar",
    log_obs: bool = True,
    log_params: bool = True,
    param_log_flags: dict | None = None,
    dropna: bool = True,
):
    """Build the feature matrix X and target matrix Y from a grid table.

    Args:
        df_grid: grid table (``grid.select_band(grid.load_grid(), band)``).
        obs_cols: observable columns (features).
        param_cols: parameter columns (targets).
        include_mstar: append the stellar mass (linear) as a feature.
        log_obs: use log10 of the observables.
        log_params, param_log_flags: use log10 of the targets (per parameter
            via ``param_log_flags``).
        dropna: drop rows with NaN/inf in the used columns.

    Returns:
        (X, Y, meta)
    """
    df = df_grid.copy()
    required = list(obs_cols) + list(param_cols) + ([mstar_col] if include_mstar else [])
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in df_grid: {missing}")
    if dropna:
        df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=required).reset_index(drop=True)

    x_list = []
    for col in obs_cols:
        arr = df[col].to_numpy(dtype=float)
        x_list.append(_safe_log10(arr) if log_obs else arr)
    if include_mstar:
        x_list.append(df[mstar_col].to_numpy(dtype=float))
    X = np.column_stack(x_list)

    flags = {p: log_params for p in param_cols}
    if param_log_flags is not None:
        flags.update(param_log_flags)
    Y = np.column_stack(
        [_safe_log10(df[p]) if flags[p] else df[p].to_numpy(dtype=float) for p in param_cols]
    )
    meta = dict(
        obs_cols=tuple(obs_cols),
        param_cols=tuple(param_cols),
        include_mstar=include_mstar,
        mstar_col=mstar_col,
        log_obs=log_obs,
        log_params=log_params,
        param_log_flags=flags,
        dropna=dropna,
    )
    return X, Y, meta


def make_regressor(method: str = "xgb", random_state: int = 6, **kwargs):
    """Return one single-output regressor (wrapped later per parameter).

    ``xgb`` uses the fixed hyperparameters of the bundled models (2000 trees,
    learning rate 0.02, depth 5, min_child_weight 15, L1 = L2 = 1, early
    stopping after 50 rounds; ``kwargs`` override them). ``rf``, ``gbrt`` and
    ``sgd`` take the RnD defaults, also overridable through ``kwargs``.
    """
    method = method.lower()
    if method == "xgb":
        from xgboost import XGBRegressor

        params = dict(
            n_estimators=2000, learning_rate=0.02, max_depth=5, min_child_weight=15,
            reg_alpha=1.0, reg_lambda=1.0, early_stopping_rounds=50, n_jobs=-1,
        )
        params.update(kwargs)
        return XGBRegressor(random_state=random_state, **params)
    if method == "rf":
        from sklearn.ensemble import RandomForestRegressor

        return RandomForestRegressor(
            n_estimators=kwargs.get("n_estimators", 400),
            max_depth=kwargs.get("max_depth", None),
            random_state=random_state,
            n_jobs=kwargs.get("n_jobs", -1),
        )
    if method == "gbrt":
        from sklearn.ensemble import GradientBoostingRegressor

        return GradientBoostingRegressor(
            n_estimators=kwargs.get("n_estimators", 500),
            learning_rate=kwargs.get("learning_rate", 0.05),
            max_depth=kwargs.get("max_depth", 4),
            subsample=kwargs.get("subsample", 0.8),
            max_features=kwargs.get("max_features", 0.8),
            min_samples_leaf=kwargs.get("min_samples_leaf", 5),
            random_state=random_state,
            n_iter_no_change=20,
            validation_fraction=0.1,
            tol=1e-4,
        )
    if method == "sgd":
        from sklearn.linear_model import SGDRegressor
        from sklearn.pipeline import Pipeline
        from sklearn.preprocessing import StandardScaler

        sgd = SGDRegressor(
            loss=kwargs.get("loss", "huber"),
            penalty=kwargs.get("penalty", "elasticnet"),
            l1_ratio=kwargs.get("l1_ratio", 0.15),
            alpha=kwargs.get("alpha", 1e-4),
            max_iter=kwargs.get("max_iter", 20000),
            tol=kwargs.get("tol", 1e-6),
            learning_rate=kwargs.get("learning_rate", "adaptive"),
            eta0=kwargs.get("eta0", 0.01),
            early_stopping=kwargs.get("early_stopping", True),
            validation_fraction=kwargs.get("validation_fraction", 0.1),
            n_iter_no_change=kwargs.get("n_iter_no_change", 20),
            random_state=random_state,
        )
        return Pipeline([("scaler", StandardScaler()), ("sgd", sgd)])
    raise ValueError(f"Unknown method='{method}'. Use one of: {', '.join(METHODS)}.")


def _fit_multi(method, base_est, X_train, Y_train, X_eval=None, Y_eval=None):
    from sklearn.base import clone
    from sklearn.multioutput import MultiOutputRegressor

    reg = MultiOutputRegressor(base_est)
    if method == "xgb":
        if X_eval is None:
            raise ValueError("xgb needs a held-out set for early stopping (test_size > 0).")
        estimators = []
        for i in range(Y_train.shape[1]):
            est = clone(base_est)
            est.fit(X_train, Y_train[:, i], eval_set=[(X_eval, Y_eval[:, i])], verbose=False)
            estimators.append(est)
        reg.estimators_ = estimators
        reg.n_features_in_ = X_train.shape[1]
    else:
        reg.fit(X_train, Y_train)
    return reg


def _bounds(meta, X, Y):
    meta["Y_min"] = np.nanmin(Y, axis=0)
    meta["Y_max"] = np.nanmax(Y, axis=0)
    meta["Y_q01"] = np.nanquantile(Y, 0.01, axis=0)
    meta["Y_q99"] = np.nanquantile(Y, 0.99, axis=0)
    meta["X_min"] = np.nanmin(X, axis=0)
    meta["X_max"] = np.nanmax(X, axis=0)
    meta["X_q01"] = np.nanquantile(X, 0.01, axis=0)
    meta["X_q99"] = np.nanquantile(X, 0.99, axis=0)
    meta["X_train_domain"] = X.copy()
    return meta


def train_model(
    df_grid=None,
    *,
    band: str = "band6",
    method: str = "xgb",
    obs_cols=DEFAULT_OBS_COLS,
    param_cols=DEFAULT_PARAM_COLS,
    include_mstar: bool = True,
    mstar_col: str = "mstar",
    log_obs: bool = True,
    log_params: bool = True,
    param_log_flags: dict | None = None,
    test_size: float = 0.1,
    random_state: int = 26,
    clip_x: bool = True,
    clip_y: bool = True,
    dropna: bool = True,
    verbose: bool = False,
    **reg_kwargs,
) -> dict[str, Any]:
    """Train one GARDEN model (one regressor per parameter).

    Args:
        df_grid: grid table; default: the packaged grid (all 480 rows, flags
            not applied, as for the bundled models) for ``band``.
        band: ``band6`` or ``band7`` (only used when ``df_grid`` is None).
        method: ``xgb`` (default), ``rf``, ``gbrt`` or ``sgd``.
        test_size, random_state: held-out split (also the early-stopping set
            for ``xgb``).
        clip_x, clip_y: stored in ``meta``; clip features to the grid range
            and predictions to the 1-99 % grid quantiles at prediction time.
        reg_kwargs: passed to :func:`make_regressor`.

    Returns:
        GARDEN model dict ``{"reg", "meta", "method", "train_r2",
        "test_r2"}``, usable with ``infer.predict_params`` and
        ``model_io.save_model``.
    """
    from sklearn.metrics import r2_score
    from sklearn.model_selection import train_test_split

    df_grid = _grid_or_default(df_grid, band)
    X, Y, meta = prepare_training_data(
        df_grid, obs_cols=obs_cols, param_cols=param_cols, include_mstar=include_mstar,
        mstar_col=mstar_col, log_obs=log_obs, log_params=log_params,
        param_log_flags=param_log_flags, dropna=dropna,
    )
    meta["method"] = method
    meta = _bounds(meta, X, Y)
    meta["clip_X_to_grid"] = bool(clip_x)
    meta["clip_Y_to_grid"] = bool(clip_y)

    X_train, X_test, Y_train, Y_test = train_test_split(X, Y, test_size=test_size, random_state=random_state)
    base = make_regressor(method=method, random_state=random_state, **reg_kwargs)
    reg = _fit_multi(method, base, X_train, Y_train, X_test, Y_test)

    train_r2 = r2_score(Y_train, reg.predict(X_train), multioutput="uniform_average")
    test_r2 = r2_score(Y_test, reg.predict(X_test), multioutput="uniform_average")
    if verbose:
        print(f"Trained method='{method}' with obs_cols={tuple(obs_cols)}")
        print(f"  R2 train (avg over targets): {train_r2:.3f}")
        print(f"  R2 test  (avg over targets): {test_r2:.3f}")
    return dict(reg=reg, meta=meta, train_r2=float(train_r2), test_r2=float(test_r2), method=method)


def bootstrap_ensemble_models(
    df_grid=None,
    *,
    band: str = "band6",
    B: int = 50,
    method: str = "xgb",
    obs_cols=DEFAULT_OBS_COLS,
    param_cols=DEFAULT_PARAM_COLS,
    include_mstar: bool = True,
    mstar_col: str = "mstar",
    log_obs: bool = True,
    log_params: bool = True,
    param_log_flags: dict | None = None,
    test_size: float = 0.1,
    random_state: int = 26,
    clip_x: bool = True,
    clip_y: bool = True,
    dropna: bool = True,
    verbose: bool = False,
    **reg_kwargs,
) -> list[dict[str, Any]]:
    """Train ``B`` models on bootstrap resamples of the training split.

    The split into training and held-out rows is fixed (``random_state``);
    member ``b`` is trained on a resample (with replacement) of the training
    rows, with regressor seed ``random_state + b``. Each member stores its
    own grid bounds and its R2 on the held-out rows.

    Args: as :func:`train_model`, plus ``B`` (number of members).

    Returns:
        List of GARDEN model dicts (each with ``bootstrap_id``).
    """
    from sklearn.metrics import r2_score
    from sklearn.model_selection import train_test_split

    df_grid = _grid_or_default(df_grid, band)
    X, Y, meta0 = prepare_training_data(
        df_grid, obs_cols=obs_cols, param_cols=param_cols, include_mstar=include_mstar,
        mstar_col=mstar_col, log_obs=log_obs, log_params=log_params,
        param_log_flags=param_log_flags, dropna=dropna,
    )
    idx_train, idx_test = train_test_split(np.arange(len(X)), test_size=test_size, random_state=random_state)
    X_train0, Y_train0 = X[idx_train], Y[idx_train]
    X_test0, Y_test0 = X[idx_test], Y[idx_test]

    models = []
    rng = np.random.default_rng(random_state)
    for b in range(B):
        boot = rng.choice(len(X_train0), size=len(X_train0), replace=True)
        Xb, Yb = X_train0[boot], Y_train0[boot]
        meta = _bounds(dict(meta0), Xb, Yb)
        meta["method"] = method
        meta["clip_X_to_grid"] = bool(clip_x)
        meta["clip_Y_to_grid"] = bool(clip_y)
        base = make_regressor(method=method, random_state=random_state + b, **reg_kwargs)
        reg = _fit_multi(method, base, Xb, Yb, X_test0, Y_test0)
        test_r2 = r2_score(Y_test0, reg.predict(X_test0), multioutput="uniform_average")
        models.append(dict(reg=reg, meta=meta, method=method, test_r2=float(test_r2), bootstrap_id=b))
        if verbose:
            print(f"  member {b + 1}/{B}: test R2 = {test_r2:.3f}")
    return models


def save_ensemble(models, directory, name: str = "garden_ensemble"):
    """Save an ensemble of XGBoost models (``<name>_<b>_*`` files)."""
    from .model_io import save_model

    written = []
    for b, m in enumerate(models):
        written += save_model(m, directory, f"{name}_{b:03d}")
    return written


def load_ensemble(directory, name: str = "garden_ensemble"):
    """Load an ensemble saved with :func:`save_ensemble`."""
    from pathlib import Path

    from .model_io import load_model_files

    paths = sorted(Path(directory).glob(f"{name}_[0-9][0-9][0-9]_meta.json"))
    if not paths:
        raise FileNotFoundError(f"No '{name}_NNN_meta.json' files in {directory}.")
    return [load_model_files(p) for p in paths]
