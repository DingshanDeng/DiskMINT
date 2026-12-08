"""Uncertainties for DiskMINT-GARDEN predictions (ported from the RnD
``utils_regressor.py``, plan item P9).

Two sources of uncertainty, which can be combined:

- **model (ensemble) spread**: train ``B`` models on bootstrap resamples of
  the grid (``train.bootstrap_ensemble_models``) and look at the spread of
  their predictions (:func:`predict_with_ensemble`);
- **observational errors**: draw the observables from their errors (Monte
  Carlo, ``n_mc`` draws) and predict each draw
  (:func:`predict_with_ensemble_and_obs_unc`). Works with one model too,
  e.g. the bundled one: ``predict_with_ensemble_and_obs_unc(infer.load_model("band6"), obs)``.

Both return the 16/50/84 percentiles per parameter (``<p>_p16``, ``<p>_p50``,
``<p>_p84``, ``<p>_err_lo``, ``<p>_err_hi``). When the model predicts
``mdisk`` and ``mdust`` (the bundled models), the gas-to-dust ratio
``gtd = mdisk / mdust`` is summarised from the same samples.

:func:`clip_predictions_to_conditional_grid` clips predicted gas masses to
the (Mgas, L_C18O) envelope of the grid for the source's stellar mass.

The observable table uses the column names of ``infer.observables_from_fluxes``:
``Lmm_Lsun``, ``LC18O_Lsun``, ``Rdust_90_au``, ``mstar_msun`` and their
``err_`` columns.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .infer import _domain_check, build_features, predict_features


def _as_list(models) -> list[dict[str, Any]]:
    if isinstance(models, dict):
        return [models]
    models = list(models)
    if not models:
        raise ValueError("models list is empty")
    return models


def _column(df, name, n):
    if name is not None and name in df.columns:
        return df[name].to_numpy(dtype=float)
    return None


def _predict_cube(models, n_rows, draws):
    """Predict every model for every draw.

    ``draws``: list of dicts of observable arrays (one per MC draw), each of
    length ``n_rows``. Returns (n_draws * n_models, n_rows, n_params).
    """
    params = models[0]["meta"]["param_cols"]
    cube = np.full((len(draws) * len(models), n_rows, len(params)), np.nan)
    t = 0
    for d in draws:
        for m in models:
            x, _ = build_features(m["meta"], **d)
            cube[t] = predict_features(m, x)
            t += 1
    return cube


def _summarise(df_out, cube, params, q, prefix):
    params = list(params)
    if "mdisk" in params and "mdust" in params and "gtd" not in params:
        gtd = cube[:, :, params.index("mdisk")] / cube[:, :, params.index("mdust")]
        cube = np.concatenate([cube, gtd[:, :, None]], axis=2)
        params.append("gtd")
    elif "mdisk" in params and "gtd" in params and "mdust" not in params:
        mdust = cube[:, :, params.index("mdisk")] / cube[:, :, params.index("gtd")]
        cube = np.concatenate([cube, mdust[:, :, None]], axis=2)
        params.append("mdust")
    qvals = np.nanquantile(cube, np.asarray(q, dtype=float) / 100.0, axis=0)
    lo, mid, hi = (int(v) for v in q)
    for j, p in enumerate(params):
        df_out[f"{prefix}{p}_p{mid}"] = qvals[1, :, j]
        df_out[f"{prefix}{p}_p{lo}"] = qvals[0, :, j]
        df_out[f"{prefix}{p}_p{hi}"] = qvals[2, :, j]
        df_out[f"{prefix}{p}_err_lo"] = qvals[1, :, j] - qvals[0, :, j]
        df_out[f"{prefix}{p}_err_hi"] = qvals[2, :, j] - qvals[1, :, j]
    return df_out, cube


def _domain_columns(df_out, model, obs):
    x, names = build_features(model["meta"], **obs)
    flags = _domain_check(model["meta"], x, names)
    df_out["is_outside_grid"] = [f["is_outside_grid"] for f in flags]
    df_out["outside_features"] = [f["outside_features"] for f in flags]
    df_out["nn_dist"] = [f["nn_dist"] for f in flags]
    return df_out


def predict_with_ensemble(
    models,
    df_prop,
    *,
    Lmm_col: str = "Lmm_Lsun",
    LC18O_col: str = "LC18O_Lsun",
    R90CO_col: str = "Rgas_90_au",
    R90dust_col: str = "Rdust_90_au",
    mstar_col: str = "mstar_msun",
    q=(16, 50, 84),
    prefix: str = "",
    return_cube: bool = False,
):
    """Median and percentiles of the predictions of an ensemble.

    Args:
        models: list of GARDEN models (``train.bootstrap_ensemble_models``).
        df_prop: observable table (luminosities in Lsun, radii in au, mstar).
        q: percentiles (low, middle, high).
        prefix: prefix for the output columns.
        return_cube: also return the (n_models, n_rows, n_params) samples.

    Returns:
        Copy of ``df_prop`` with ``<p>_p16/_p50/_p84/_err_lo/_err_hi``
        (linear units) and the domain flags of the first member.
    """
    models = _as_list(models)
    n = len(df_prop)
    obs = dict(
        lmm=_column(df_prop, Lmm_col, n), lc18o=_column(df_prop, LC18O_col, n),
        rdust=_column(df_prop, R90dust_col, n), rgas=_column(df_prop, R90CO_col, n),
        mstar=_column(df_prop, mstar_col, n),
    )
    cube = _predict_cube(models, n, [obs])
    df_out = _domain_columns(df_prop.copy(), models[0], obs)
    df_out, cube = _summarise(df_out, cube, models[0]["meta"]["param_cols"], q, prefix)
    return (df_out, cube) if return_cube else df_out


def _draw_lognormal_from_val_err(val, err, rng):
    """Positive draws with roughly Gaussian (val, err), sampled lognormally.

    sigma_ln = err / val and mu_ln = ln(val) - sigma_ln^2 / 2 (mean kept).
    Entries with err <= 0 or non-finite values are returned unchanged.
    """
    val = np.asarray(val, float)
    err = np.asarray(err, float)
    out = val.copy()
    good = np.isfinite(val) & (val > 0) & np.isfinite(err) & (err > 0)
    sigma_ln = np.zeros_like(val, dtype=float)
    sigma_ln[good] = err[good] / val[good]
    mu_ln = np.zeros_like(val, dtype=float)
    mu_ln[good] = np.log(val[good]) - 0.5 * sigma_ln[good] ** 2
    out[good] = rng.lognormal(mean=mu_ln[good], sigma=sigma_ln[good])
    return out


def _draw_normal(val, err, rng, require_positive=False):
    val = np.asarray(val, float)
    err = np.asarray(err, float)
    out = val.copy()
    good = np.isfinite(val) & np.isfinite(err) & (err > 0)
    out[good] = rng.normal(loc=val[good], scale=err[good])
    if require_positive:
        out[~(np.isfinite(out) & (out > 0))] = np.nan
    return out


def predict_with_ensemble_and_obs_unc(
    models,
    df_prop,
    *,
    Lmm_col: str = "Lmm_Lsun",
    LC18O_col: str = "LC18O_Lsun",
    R90CO_col: str = "Rgas_90_au",
    R90dust_col: str = "Rdust_90_au",
    mstar_col: str = "mstar_msun",
    Lmm_err_col: str | None = "err_Lmm_Lsun",
    LC18O_err_col: str | None = "err_LC18O_Lsun",
    R90CO_err_col: str | None = "err_Rgas_90_au",
    R90dust_err_col: str | None = "err_Rdust_90_au",
    mstar_err_col: str | None = None,
    Nmc: int = 200,
    seed: int = 42,
    positive_draw: str = "lognormal",
    q=(16, 50, 84),
    prefix: str = "",
    return_cube: bool = False,
):
    """Percentiles from ensemble spread plus observational-error Monte Carlo.

    For each of ``Nmc`` draws the observables are drawn from their errors
    (lognormal by default, so they stay positive; ``positive_draw="normal"``
    draws Gaussian and drops non-positive values), and every ensemble member
    predicts the draw. The percentiles are taken over all ``Nmc * B``
    predictions. Missing error columns count as zero error; the stellar mass
    is drawn only if ``mstar_err_col`` is given.

    The draws follow the RnD order (Lmm, LC18O, R90CO, R90dust, mstar per
    draw), so the same ``seed`` gives the same samples as the RnD function.

    Args:
        models: one GARDEN model (e.g. the bundled one) or a list.
        df_prop: observable table with values and ``err_`` columns
            (``infer.observables_from_fluxes`` makes both).
        Nmc, seed: number of draws and random seed.
        positive_draw: ``lognormal`` or ``normal``.
        q, prefix, return_cube: as :func:`predict_with_ensemble`.

    Returns:
        Copy of ``df_prop`` with ``<p>_p16/_p50/_p84/_err_lo/_err_hi``, and
        the domain flags of the central values (first member).
    """
    models = _as_list(models)
    if positive_draw not in ("lognormal", "normal"):
        raise ValueError("positive_draw must be 'lognormal' or 'normal'.")
    rng = np.random.default_rng(seed)
    n = len(df_prop)
    cols = {"lmm": Lmm_col, "lc18o": LC18O_col, "rgas": R90CO_col, "rdust": R90dust_col}
    errs = {"lmm": Lmm_err_col, "lc18o": LC18O_err_col, "rgas": R90CO_err_col, "rdust": R90dust_err_col}
    central = {k: _column(df_prop, c, n) for k, c in cols.items()}
    mstar0 = _column(df_prop, mstar_col, n)
    central["mstar"] = mstar0

    def _err(col):
        e = _column(df_prop, col, n)
        return np.zeros(n) if e is None else e

    def _draw_pos(val, err):
        if positive_draw == "normal":
            return _draw_normal(val, err, rng, require_positive=True)
        return _draw_lognormal_from_val_err(val, err, rng)

    mstar_err = _err(mstar_err_col) if mstar_err_col is not None else None
    draws = []
    for _ in range(Nmc):
        d = {}
        for key in ("lmm", "lc18o", "rgas", "rdust"):
            d[key] = None if central[key] is None else _draw_pos(central[key], _err(errs[key]))
        if mstar0 is not None and mstar_err is not None and np.any(mstar_err > 0):
            d["mstar"] = _draw_pos(mstar0, mstar_err)
        else:
            d["mstar"] = mstar0
        draws.append(d)

    cube = _predict_cube(models, n, draws)
    df_out = _domain_columns(df_prop.copy(), models[0], central)
    df_out, cube = _summarise(df_out, cube, models[0]["meta"]["param_cols"], q, prefix)
    return (df_out, cube) if return_cube else df_out


# ----------------------------------------------------------------------------
# Conditional clipping to the grid envelope
# ----------------------------------------------------------------------------

def _make_dense_xgrid(xvals, n=350, pad_dex=0.0):
    xvals = np.asarray(xvals, float)
    xvals = xvals[np.isfinite(xvals) & (xvals > 0)]
    if xvals.size < 2:
        return None
    lo = np.log10(xvals.min()) - pad_dex
    hi = np.log10(xvals.max()) + pad_dex
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        return None
    return np.logspace(lo, hi, int(n))


def _interp_curve_loglog(x, y, xgrid):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    good = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    x, y = x[good], y[good]
    if x.size < 2:
        return np.full_like(xgrid, np.nan, dtype=float)
    idx = np.argsort(x)
    lx, ly = np.log10(x[idx]), np.log10(y[idx])
    lg = np.log10(xgrid)
    out = np.interp(lg, lx, ly)
    out[(lg < lx[0]) | (lg > lx[-1])] = np.nan
    return 10.0 ** out


def grid_envelopes(
    df_grid,
    *,
    param_grid_col: str = "mdisk",
    lc18o_grid_col: str = "LC18O_model",
    mstar_grid_col: str = "mstar",
    mstar_grid_values=None,
    fill_group: str = "gtd",
    color_group: str = "rc",
    quantile_lo: float = 0.01,
    quantile_hi: float = 0.99,
    xgrid_n: int = 10,
    xgrid_pad_dex: float = 0.0,
):
    """The (Mgas, L_C18O) envelope of the grid per stellar-mass track.

    For each track, every (rc, gtd) curve of L_C18O versus Mgas is
    interpolated in log-log on ``xgrid_n`` Mgas points, and the
    ``quantile_lo`` / ``quantile_hi`` quantiles over all curves give the
    envelope (as in the RnD grid figures).

    Returns:
        dict ``{mstar: (xgrid, ylo, yhi)}`` (None for empty tracks).
    """
    g = df_grid
    mask = np.isfinite(g[lc18o_grid_col]) & np.isfinite(g[param_grid_col]) & np.isfinite(g[mstar_grid_col])
    g = g[mask].reset_index(drop=True)
    if mstar_grid_values is None:
        mstar_grid_values = np.unique(g[mstar_grid_col].to_numpy(float))
    env = {}
    for mval in np.asarray(mstar_grid_values, dtype=float):
        dfm = g[np.isclose(g[mstar_grid_col].to_numpy(float), mval, rtol=0.05)]
        xgrid = None if dfm.empty else _make_dense_xgrid(dfm[param_grid_col], n=xgrid_n, pad_dex=xgrid_pad_dex)
        if xgrid is None:
            env[float(mval)] = None
            continue
        curves = []
        for cval in np.unique(dfm[color_group].to_numpy(float)):
            sub_c = dfm[np.isclose(dfm[color_group].to_numpy(float), cval, rtol=0.1)]
            for fval in np.unique(dfm[fill_group].to_numpy(float)):
                sub = sub_c[np.isclose(sub_c[fill_group].to_numpy(float), fval, rtol=0.1)]
                if not sub.empty:
                    curves.append(_interp_curve_loglog(sub[param_grid_col], sub[lc18o_grid_col], xgrid))
        if not curves:
            env[float(mval)] = None
            continue
        Y = np.vstack(curves)
        env[float(mval)] = (xgrid, np.nanquantile(Y, quantile_lo, axis=0), np.nanquantile(Y, quantile_hi, axis=0))
    return env


def clip_predictions_to_conditional_grid(
    df_pred,
    df_grid=None,
    *,
    band: str = "band6",
    param_col: str = "mdisk_pred",
    param_grid_col: str = "mdisk",
    lc18o_pred_col: str = "LC18O_Lsun",
    lc18o_grid_col: str = "LC18O_model",
    mstar_pred_col: str = "mstar_msun",
    mstar_grid_col: str = "mstar",
    mstar_grid_values=None,
    fill_group: str = "gtd",
    color_group: str = "rc",
    quantile_lo: float = 0.01,
    quantile_hi: float = 0.99,
    xgrid_n: int = 10,
    xgrid_pad_dex: float = 0.0,
    fallback_to_global: bool = True,
    verbose: bool = False,
):
    """Clip predicted gas masses to the grid's (Mgas, L_C18O) envelope.

    Each source is snapped to the nearest stellar-mass track. If its
    predicted Mgas is outside the track's Mgas range it is clipped to the
    range; if its observed L_C18O is outside the envelope at that Mgas, the
    Mgas is moved to where the envelope edge equals the observed L_C18O.

    Args:
        df_pred: predictions with ``param_col``, ``lc18o_pred_col`` and
            ``mstar_pred_col``.
        df_grid: grid table; default ``grid.select_band(grid.load_grid(), band)``.
        mstar_grid_values: tracks to use; default all stellar masses in the
            grid (the RnD default was (0.1, 0.5, 1.0, 2.0)).
        fallback_to_global: for sources on an empty track, clip to the Mgas
            range of all tracks.
        Other arguments: see :func:`grid_envelopes`.

    Returns:
        Copy of ``df_pred`` with ``<param_col>_clipped`` and
        ``<param_col>_clip_flag`` (0 inside, 1 clipped to the track envelope,
        2 global fallback, -1 non-finite input).
    """
    if df_grid is None:
        from . import grid

        df_grid = grid.select_band(grid.load_grid(), band)
    env = grid_envelopes(
        df_grid, param_grid_col=param_grid_col, lc18o_grid_col=lc18o_grid_col,
        mstar_grid_col=mstar_grid_col, mstar_grid_values=mstar_grid_values,
        fill_group=fill_group, color_group=color_group, quantile_lo=quantile_lo,
        quantile_hi=quantile_hi, xgrid_n=xgrid_n, xgrid_pad_dex=xgrid_pad_dex,
    )
    tracks = np.array(sorted(env))
    filled = [env[m] for m in tracks if env[m] is not None]
    global_lo = min(e[0].min() for e in filled) if filled else None
    global_hi = max(e[0].max() for e in filled) if filled else None
    if verbose:
        for m in tracks:
            if env[m] is not None:
                x, ylo, yhi = env[m]
                print(f"[conditional clip] Mstar={m}: Mgas=[{x.min():.2e},{x.max():.2e}], "
                      f"LC18O_lo=[{ylo.min():.2e},{ylo.max():.2e}], LC18O_hi=[{yhi.min():.2e},{yhi.max():.2e}]")

    df = df_pred.copy()
    mgas = df[param_col].to_numpy(float)
    lc18o = df[lc18o_pred_col].to_numpy(float)
    ms = df[mstar_pred_col].to_numpy(float)
    clipped = mgas.copy()
    flags = np.zeros(len(df), dtype=int)

    for i in range(len(df)):
        if not (np.isfinite(mgas[i]) and np.isfinite(lc18o[i]) and np.isfinite(ms[i])):
            flags[i] = -1
            continue
        entry = env[tracks[int(np.argmin(np.abs(tracks - ms[i])))]]
        if entry is None:
            if fallback_to_global and global_lo is not None:
                val = float(np.clip(mgas[i], global_lo, global_hi))
                if val != mgas[i]:
                    clipped[i], flags[i] = val, 2
            continue
        xgrid, ylo, yhi = entry
        if mgas[i] < xgrid.min() or mgas[i] > xgrid.max():
            clipped[i] = xgrid.min() if mgas[i] < xgrid.min() else xgrid.max()
            flags[i] = 1
            continue
        lx = np.log10(xgrid)
        ylo_log = np.log10(np.clip(ylo, 1e-40, None))
        yhi_log = np.log10(np.clip(yhi, 1e-40, None))
        lm = np.log10(mgas[i])
        if 10 ** np.interp(lm, lx, ylo_log) <= lc18o[i] <= 10 ** np.interp(lm, lx, yhi_log):
            continue
        ll = np.log10(lc18o[i])
        edge = ylo_log if lc18o[i] < 10 ** np.interp(lm, lx, ylo_log) else yhi_log
        if ll <= edge.min():
            clipped[i] = xgrid.min()
        elif ll >= edge.max():
            clipped[i] = xgrid.max()
        else:
            # the edge is assumed monotonic in Mgas (as in RnD)
            clipped[i] = 10 ** np.interp(ll, edge, lx)
        flags[i] = 1

    df[f"{param_col}_clipped"] = clipped
    df[f"{param_col}_clip_flag"] = flags
    if verbose:
        print(f"[conditional clip] {np.sum(flags == 1)} clipped to track envelope, "
              f"{np.sum(flags == 2)} global fallback, out of {len(df)} total.")
    return df


def clip_and_update_uncertainty(df, df_grid=None, *, band: str = "band6", **kwargs):
    """Clip ``mdisk_pred`` and carry its uncertainty along (RnD helper).

    With ``mdisk_pred_std_log`` the log error is kept; with ``mdisk_pred_std``
    the relative error is kept. ``kwargs`` go to
    :func:`clip_predictions_to_conditional_grid`.
    """
    df = clip_predictions_to_conditional_grid(df, df_grid, band=band, **kwargs)
    if "mdisk_pred_std_log" in df.columns:
        df["mdisk_pred"] = df["mdisk_pred_clipped"]
        df["mdisk_pred_std"] = np.log(10) * df["mdisk_pred_std_log"] * df["mdisk_pred"]
    elif "mdisk_pred_std" in df.columns:
        nsr = df["mdisk_pred_std"] / df["mdisk_pred"]
        df["mdisk_pred"] = df["mdisk_pred_clipped"]
        df["mdisk_pred_std"] = df["mdisk_pred"] * nsr
    else:
        df["mdisk_pred"] = df["mdisk_pred_clipped"]
    return df
