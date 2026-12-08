"""Bayesian grid inference for DiskMINT-GARDEN (``BayesGridInfer``; ported
from the RnD ``utils_bayesian.py``, plan item P10).

Strategy: classical grid-based Bayesian inference with dense interpolation

1. Fit an RBF surrogate in log-parameter space (optionally with mstar as an
   extra axis): (log mdisk, log gtd, log rc [, mstar]) -> (log Lmm, log LC18O, ...)
2. Evaluate the surrogate on a dense regular grid in parameter space.
3. Gaussian log-likelihood in log10 observable space on the dense grid (flat
   prior in log parameters).
4. Marginalise -> 1-D and 2-D posteriors (16/50/84 % quantiles).

The inference is always done in (mdisk, gtd, rc) space; ``gtd_display``
("gtd", "dtg" = 1/gtd, "mdust" = mdisk/gtd) only chooses which derived
quantity is also summarised and shown in the corner plot.

Needs numpy, scipy and pandas; the plots need matplotlib. Example::

    from diskmint.garden import bayes
    infer = bayes.BayesGridInfer.from_packaged_grid(band="band6")
    res = infer.infer_one({"Lmm_model": 2e-5, "LC18O_model": 3e-9, "R90dust_model": 60},
                          {"Lmm_model": 2e-6, "LC18O_model": 5e-10, "R90dust_model": 6},
                          mstar=0.8, gtd_display="mdust")
    res["summary"]["mdisk"]["median"]

Differences from the RnD version:

- default observables are the packaged grid's columns (``Lmm_model``,
  ``LC18O_model``, ``R90dust_model``); ``df_grid=None`` loads the packaged
  grid (all rows, like the bundled ML models; ``clean=True`` drops flagged
  models);
- printing only with ``verbose=True``; matplotlib imported only in the plots;
- ``infer_df`` writes by row label, so tables without a 0..N-1 index work;
- a clear error when ``mstar`` is missing but the surrogate uses mstar.
"""

from __future__ import annotations

import warnings
import numpy as np
import pandas as pd
from scipy.interpolate import RBFInterpolator
from scipy.special import logsumexp
from typing import Sequence

_GTD_DISPLAY_OPTIONS = ("gtd", "dtg", "mdust")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _safe_log10(x, eps: float = 1e-40):
    return np.log10(np.clip(np.asarray(x, dtype=float), eps, None))


def _lognormal_err_sigma(val, err, eps=1e-40):
    """sigma in log10 space ~ err / (val * ln10)"""
    val = np.clip(float(val), eps, None)
    err = np.clip(float(err), eps, None)
    return err / (val * np.log(10.0))


def _gaussian_log_likelihood_vec(obs_log, err_log, model_log):
    """
    obs_log  : (n_obs,)
    err_log  : (n_obs,)
    model_log: (N_grid, n_obs)
    returns  : (N_grid,)
    """
    diff = model_log - obs_log[None, :]
    return -0.5 * np.sum((diff / err_log[None, :]) ** 2, axis=1)


def _weighted_quantiles(vals: np.ndarray, weights: np.ndarray,
                        q=(0.16, 0.50, 0.84)) -> np.ndarray:
    idx = np.argsort(vals)
    vs  = vals[idx]
    ws  = weights[idx]
    cdf = np.cumsum(ws); cdf /= cdf[-1]
    return np.array([float(np.interp(qi, cdf, vs)) for qi in q])


def _summarise_log_posterior(vals_log: np.ndarray, weights: np.ndarray) -> dict:
    """Shared summary dict for any log10-valued posterior column."""
    lo, med, hi = _weighted_quantiles(vals_log, weights)
    mean_log = float(np.sum(weights * vals_log))
    std_log  = float(np.sqrt(np.sum(weights * (vals_log - mean_log)**2)))
    return dict(
        median     = 10**med,
        lo         = 10**lo,
        hi         = 10**hi,
        median_log = med,
        mean_log   = mean_log,
        std_log    = std_log,
        err_lo     = 10**med - 10**lo,
        err_hi     = 10**hi  - 10**med,
    )


def _parse_seq(obs, obs_cols):
    if isinstance(obs, dict):
        return [float(obs[c]) for c in obs_cols]
    return [float(v) for v in obs]


def _axis_label(p, display=None, units=None):
    lbl  = (display or {}).get(p, p)
    unit = (units  or {}).get(p, "")
    return f"log₁₀ {lbl}" + (f" [{unit}]" if unit else "")


# ---------------------------------------------------------------------------
# Surrogate
# ---------------------------------------------------------------------------

class _Surrogate:
    """
    RBF surrogate: (log-param space [+ mstar]) → (log-obs space).
    One RBFInterpolator per observable output.
    """

    def __init__(self, input_mat, obs_log_mat,
                 smoothing: float = 1.0,
                 kernel: str = "thin_plate_spline"):
        self._rbfs = [
            RBFInterpolator(input_mat, obs_log_mat[:, k],
                            smoothing=smoothing, kernel=kernel, degree=1)
            for k in range(obs_log_mat.shape[1])
        ]

    def predict(self, input_mat_new: np.ndarray) -> np.ndarray:
        """Returns (N_new, n_obs) in log10 space."""
        return np.column_stack([rbf(input_mat_new) for rbf in self._rbfs])


# ---------------------------------------------------------------------------
# Core class
# ---------------------------------------------------------------------------

class BayesGridInfer:
    """
    Grid-based Bayesian inference with RBF surrogate densification.

    Use :meth:`from_packaged_grid` for the grid shipped with DiskMINT.

    Workflow
    --------
    1. ``build_surrogate()``  -- fit RBF on the model grid
    2. ``build_dense_grid()`` -- evaluate surrogate on a regular dense grid
    3. ``infer_one()``        -- compute likelihood → posterior on dense grid
    4. ``plot_posteriors()``  -- corner plot of marginals

    Parameters
    ----------
    df_grid : pd.DataFrame
    obs_cols : tuple[str]
        Observable column names in df_grid (model-predicted values).
    param_cols : tuple[str]
        Parameter column names to infer. Must include 'mdisk' and 'gtd'
        to use dtg/mdust display options.
    mstar_col : str | None
    mstar_as_surrogate_axis : bool
        True  → use ALL grid rows; mstar appended as extra surrogate input.
                 Exact interpolation at any mstar value (recommended).
        False → filter to nearby mstar tracks via mstar_tol_dex.
    mstar_tol_dex : float
        log10 tolerance for mstar filtering (only used if
        mstar_as_surrogate_axis=False).
    surrogate_smoothing : float
        RBF smoothing (0 = exact; 0.5–5 recommended for noisy grids).
    dense_n : int
        Points per axis in dense grid. Total = dense_n**n_params.
    dense_pad_dex : float
        Padding beyond grid min/max in log10 space.
    verbose : bool
        Print progress.
    """

    def __init__(
        self,
        df_grid: pd.DataFrame | None = None,
        obs_cols: tuple = ("Lmm_model", "LC18O_model", "R90dust_model"),
        param_cols: tuple = ("mdisk", "gtd", "rc"),
        log_obs: bool = True,
        mstar_col: str | None = "mstar",
        mstar_as_surrogate_axis: bool = True,
        mstar_tol_dex: float = 0.15,
        surrogate_smoothing: float = 1.0,
        surrogate_kernel: str = "thin_plate_spline",
        dense_n: int = 80,
        dense_pad_dex: float = 0.05,
        verbose: bool = False,
        band: str = "band6",
        clean: bool = False,
    ):
        if df_grid is None:
            from . import grid

            df_grid = grid.select_band(grid.load_grid(clean=clean), band)
        self.verbose                 = verbose
        self.obs_cols                = tuple(obs_cols)
        self.param_cols              = tuple(param_cols)
        self.log_obs                 = log_obs
        self.mstar_col               = mstar_col
        self.mstar_as_surrogate_axis = mstar_as_surrogate_axis
        self.mstar_tol_dex           = mstar_tol_dex
        self.surrogate_smoothing     = surrogate_smoothing
        self.surrogate_kernel        = surrogate_kernel
        self.dense_n                 = dense_n
        self.dense_pad_dex           = dense_pad_dex

        self._df_grid_clean    = self._clean_grid(df_grid)
        self._surrogate_cache: dict = {}
        self._dense_cache: dict     = {}

    @classmethod
    def from_packaged_grid(cls, band: str = "band6", clean: bool = False, **kwargs) -> "BayesGridInfer":
        """Build on the packaged grid table (``garden.grid``) for one band.

        ``clean=True`` drops the flagged models (``grid.CLEAN_FLAGS``).
        """
        return cls(None, band=band, clean=clean, **kwargs)

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _clean_grid(self, df: pd.DataFrame) -> pd.DataFrame:
        required = list(self.obs_cols) + list(self.param_cols)
        if self.mstar_col and self.mstar_col in df.columns:
            required.append(self.mstar_col)
        df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=required)
        return df.reset_index(drop=True)

    def _mstar_mask(self, mstar_val: float | None) -> np.ndarray:
        df = self._df_grid_clean
        if mstar_val is None or self.mstar_col is None or self.mstar_col not in df.columns:
            return np.ones(len(df), dtype=bool)
        log_ms_grid = _safe_log10(df[self.mstar_col].to_numpy(float))
        log_ms_val  = np.log10(max(float(mstar_val), 1e-10))
        return np.abs(log_ms_grid - log_ms_val) <= self.mstar_tol_dex

    def _get_sub_grid(self, mstar_val: float | None) -> pd.DataFrame:
        mask = self._mstar_mask(mstar_val)
        df   = self._df_grid_clean[mask].reset_index(drop=True)
        if len(df) == 0:
            warnings.warn(f"No grid points for mstar={mstar_val}, using full grid.")
            df = self._df_grid_clean.copy()
        return df

    def _param_log_mat(self, df: pd.DataFrame) -> np.ndarray:
        return np.column_stack([_safe_log10(df[p].to_numpy(float))
                                for p in self.param_cols])

    def _obs_log_mat(self, df: pd.DataFrame) -> np.ndarray:
        return np.column_stack([_safe_log10(df[c].to_numpy(float))
                                for c in self.obs_cols])

    # ------------------------------------------------------------------
    # Step 1: build surrogate
    # ------------------------------------------------------------------

    def build_surrogate(self, mstar_val: float | None = None) -> _Surrogate:
        """
        Fit RBF surrogate, cached by mode/mstar.

        mstar_as_surrogate_axis=True:
            One global surrogate on all rows.
            Input shape: (N, n_params + 1)  -- mstar appended as linear column
        mstar_as_surrogate_axis=False:
            One surrogate per mstar track.
            Input shape: (N_track, n_params)
        """
        if self.mstar_as_surrogate_axis:
            cache_key = "global"
            df        = self._df_grid_clean
        else:
            cache_key = round(float(mstar_val), 3) if mstar_val is not None else None
            df        = self._get_sub_grid(mstar_val)

        if cache_key in self._surrogate_cache:
            return self._surrogate_cache[cache_key]

        P_log = self._param_log_mat(df)
        O_log = self._obs_log_mat(df)

        if self.mstar_as_surrogate_axis and self.mstar_col in df.columns:
            mstar_arr = df[self.mstar_col].to_numpy(float)[:, None]  # linear
            P_input   = np.hstack([P_log, mstar_arr])
        else:
            P_input   = P_log

        if self.verbose:
            print(f"  Building RBF surrogate on {len(df)} pts "
                  f"[mstar_as_axis={self.mstar_as_surrogate_axis}] ...", flush=True)

        surr = _Surrogate(P_input, O_log,
                          smoothing=self.surrogate_smoothing,
                          kernel=self.surrogate_kernel)
        self._surrogate_cache[cache_key] = surr
        return surr

    # ------------------------------------------------------------------
    # Step 2: build dense grid
    # ------------------------------------------------------------------

    def build_dense_grid(
        self,
        mstar_val: float | None = None,
        surrogate: _Surrogate | None = None,
        dense_n: int | None = None,
        dense_pad_dex: float | None = None,
    ) -> dict:
        """
        Evaluate the surrogate on a regular log-spaced dense grid.

        The dense grid spans only the inferred param axes (log_mdisk, log_gtd,
        log_rc). mstar_val is appended as a fixed constant column before
        calling the surrogate when mstar_as_surrogate_axis=True.

        Returns dict:
            P_dense_log  (N_dense, n_params)
            O_dense_log  (N_dense, n_obs)
            axes         list of 1-D arrays per param axis
        """
        n   = dense_n   or self.dense_n
        pad = dense_pad_dex if dense_pad_dex is not None else self.dense_pad_dex

        cache_key = (
            round(float(mstar_val), 3) if mstar_val is not None else None,
            n, pad,
        )
        if cache_key in self._dense_cache:
            return self._dense_cache[cache_key]

        uses_mstar = (self.mstar_as_surrogate_axis and self.mstar_col is not None
                      and self.mstar_col in self._df_grid_clean.columns)
        if uses_mstar and mstar_val is None:
            raise ValueError("The surrogate uses the stellar mass as an axis: give mstar=..."
                             " (or set mstar_as_surrogate_axis=False).")
        if surrogate is None:
            surrogate = self.build_surrogate(mstar_val)

        # axis bounds from the mstar-filtered sub-grid
        df = self._get_sub_grid(mstar_val)
        P  = self._param_log_mat(df)

        axes = []
        for j in range(P.shape[1]):
            lo = P[:, j].min() - pad
            hi = P[:, j].max() + pad
            axes.append(np.linspace(lo, hi, n))

        grids       = np.meshgrid(*axes, indexing="ij")
        P_dense_log = np.column_stack([g.ravel() for g in grids])

        # FIX: append fixed mstar column when surrogate was trained with it
        if self.mstar_as_surrogate_axis and mstar_val is not None:
            mstar_fixed  = np.full((len(P_dense_log), 1), float(mstar_val))
            P_surr_input = np.hstack([P_dense_log, mstar_fixed])
        else:
            P_surr_input = P_dense_log

        if self.verbose:
            print(f"  Evaluating surrogate on dense grid "
                  f"({n}^{len(axes)} = {len(P_dense_log)} pts) ...", flush=True)

        O_dense_log = surrogate.predict(P_surr_input)   # FIX: was P_dense_log

        result = dict(P_dense_log=P_dense_log, O_dense_log=O_dense_log, axes=axes)
        self._dense_cache[cache_key] = result
        return result

    # ------------------------------------------------------------------
    # Step 3: infer_one
    # ------------------------------------------------------------------

    def infer_one(
        self,
        obs: dict | Sequence,
        obs_err: dict | Sequence,
        mstar: float | None = None,
        obs_err_floor_dex: float = 0.05,
        dense_n: int | None = None,
        return_samples: bool = False,
        gtd_display: str = "gtd",
    ) -> dict:
        """
        Bayesian inference for one source.

        Parameters
        ----------
        obs, obs_err : dict or sequence matching self.obs_cols (linear units)
        mstar        : stellar mass (Msun); passed to surrogate if
                       mstar_as_surrogate_axis=True
        obs_err_floor_dex : minimum sigma in log10 per observable
        dense_n      : override dense grid resolution
        return_samples : attach P_dense_log, weights, log_display to result
        gtd_display  : "gtd" | "dtg" | "mdust"
            Which quantity replaces the gtd axis in the corner plot.
            The inference is always done in (mdisk, gtd, rc) space.
            "gtd"   → show gtd as-is (no transform)
            "dtg"   → dust-to-gas = 1/gtd
                       log10_dtg = -log10_gtd
            "mdust" → dust mass = mdisk / gtd
                       log10_mdust = log10_mdisk - log10_gtd
            The original gtd posterior is always kept in summary["gtd"].
            The display posterior is stored in summary[gtd_display].
        """
        if gtd_display not in _GTD_DISPLAY_OPTIONS:
            raise ValueError(f"gtd_display must be one of {_GTD_DISPLAY_OPTIONS}")

        obs_vals = _parse_seq(obs, self.obs_cols)
        err_vals = _parse_seq(obs_err, self.obs_cols)

        obs_log = np.array([_safe_log10(v) for v in obs_vals])
        err_log = np.array([
            max(_lognormal_err_sigma(v, e), obs_err_floor_dex)
            for v, e in zip(obs_vals, err_vals)
        ])

        dense = self.build_dense_grid(mstar_val=mstar, dense_n=dense_n)
        P_log = dense["P_dense_log"]   # (N_dense, n_params)
        O_log = dense["O_dense_log"]   # (N_dense, n_obs)

        log_L     = _gaussian_log_likelihood_vec(obs_log, err_log, O_log)
        log_prior = np.zeros(len(log_L))

        log_post = log_L + log_prior
        log_post -= log_post.max()
        weights   = np.exp(log_post)
        weights  /= weights.sum()

        log_evidence = float(logsumexp(log_L + log_prior))

        # ---- base parameter summaries (always computed) ----
        summary = {}
        for j, p in enumerate(self.param_cols):
            summary[p] = _summarise_log_posterior(P_log[:, j], weights)

        # ---- derived display quantity ----
        # Three transforms, all in log10 space:
        #   gtd   → no transform needed       display_key = None
        #   dtg   → log10_dtg   = -log10_gtd
        #   mdust → log10_mdust = log10_mdisk - log10_gtd
        log_display = None
        display_key = None   # key under which the derived summary is stored

        if gtd_display != "gtd" and "gtd" in self.param_cols:
            idx_gtd = self.param_cols.index("gtd")
            log_gtd = P_log[:, idx_gtd]

            if gtd_display == "dtg":
                log_display = -log_gtd
                display_key = "dtg"

            elif gtd_display == "mdust":
                if "mdisk" not in self.param_cols:
                    warnings.warn("'mdisk' not in param_cols; cannot compute Mdust.")
                else:
                    idx_mdisk   = self.param_cols.index("mdisk")
                    log_display = P_log[:, idx_mdisk] - log_gtd
                    display_key = "mdust"

        if log_display is not None and display_key is not None:
            summary[display_key] = _summarise_log_posterior(log_display, weights)

        result = dict(
            param_cols   = self.param_cols,
            obs_cols     = self.obs_cols,
            obs          = dict(zip(self.obs_cols, obs_vals)),
            obs_err      = dict(zip(self.obs_cols, err_vals)),
            mstar        = mstar,
            log_evidence = log_evidence,
            summary      = summary,
            N_dense      = len(P_log),
            axes         = dense["axes"],
            gtd_display  = gtd_display,
            display_key  = display_key,   # None for "gtd", else "dtg"/"mdust"
        )
        if return_samples:
            result["weights"]     = weights
            result["P_dense_log"] = P_log
            result["O_dense_log"] = O_log
            if log_display is not None:
                result["log_display"] = log_display   # (N_dense,) log10

        return result

    # ------------------------------------------------------------------
    # Batch inference
    # ------------------------------------------------------------------

    def infer_df(
        self,
        df_prop: pd.DataFrame,
        Lmm_col="Lmm_Lsun",
        LC18O_col="LC18O_Lsun",
        R90CO_col="Rgas_90_au",
        R90dust_col="Rdust_90_au",
        err_Lmm_col="err_Lmm_Lsun",
        err_LC18O_col="err_LC18O_Lsun",
        err_R90CO_col="err_Rgas_90_au",
        err_R90dust_col="err_Rdust_90_au",
        mstar_col="mstar_msun",
        obs_err_floor_dex: float = 0.05,
        gtd_display: str = "gtd",
        verbose: bool | None = None,
    ) -> pd.DataFrame:
        """
        Batch inference. Appends posterior columns:
          {param}_bayes_median/lo/hi/err_lo/err_hi  for all param_cols
          {gtd_display}_bayes_*  if gtd_display is "dtg" or "mdust"
        """
        if gtd_display not in _GTD_DISPLAY_OPTIONS:
            raise ValueError(f"gtd_display must be one of {_GTD_DISPLAY_OPTIONS}")
        if verbose is None:
            verbose = self.verbose

        col_map = {
            "Lmm_Lsun":     (Lmm_col,     err_Lmm_col),
            "LC18O_Lsun":   (LC18O_col,   err_LC18O_col),
            "Rgas_90_au":   (R90CO_col,   err_R90CO_col),
            "Rdust_90_au":  (R90dust_col, err_R90dust_col),
            "Lmm_model":    (Lmm_col,     err_Lmm_col),
            "LC18O_model":  (LC18O_col,   err_LC18O_col),
            "R90CO_model":  (R90CO_col,   err_R90CO_col),
            "R90dust_model":(R90dust_col, err_R90dust_col),
        }

        df_out = df_prop.copy()
        out_params = list(self.param_cols) + (
            [gtd_display] if gtd_display in ("dtg", "mdust") else []
        )
        for p in out_params:
            for suf in ("median", "lo", "hi", "err_lo", "err_hi"):
                df_out[f"{p}_bayes_{suf}"] = np.nan
        df_out["bayes_log_evidence"] = np.nan
        df_out["bayes_N_dense"]      = np.nan

        for ii in range(len(df_prop)):
            row = df_prop.iloc[ii]
            label = df_out.index[ii]
            obs, obs_err = {}, {}
            for gc in self.obs_cols:
                vc, ec = col_map.get(gc, (gc, None))
                obs[gc]     = float(row[vc]) if vc in df_prop.columns else np.nan
                obs_err[gc] = (float(row[ec]) if (ec and ec in df_prop.columns)
                               else obs[gc] * 0.1)

            mstar = float(row[mstar_col]) if mstar_col in df_prop.columns else None

            try:
                res = self.infer_one(obs, obs_err, mstar=mstar,
                                     obs_err_floor_dex=obs_err_floor_dex,
                                     gtd_display=gtd_display)
            except Exception as e:
                warnings.warn(f"Bayesian inference failed for row {label}: {e}")
                continue

            for p in out_params:
                if p not in res["summary"]:
                    continue
                s = res["summary"][p]
                df_out.at[label, f"{p}_bayes_median"] = s["median"]
                df_out.at[label, f"{p}_bayes_lo"]     = s["lo"]
                df_out.at[label, f"{p}_bayes_hi"]     = s["hi"]
                df_out.at[label, f"{p}_bayes_err_lo"] = s["err_lo"]
                df_out.at[label, f"{p}_bayes_err_hi"] = s["err_hi"]

            df_out.at[label, "bayes_log_evidence"] = res["log_evidence"]
            df_out.at[label, "bayes_N_dense"]      = res["N_dense"]

            if verbose and (ii % 5 == 0 or ii == len(df_prop) - 1):
                print(f"  [{ii+1}/{len(df_prop)}] done.")

        for p in out_params:
            if f"{p}_bayes_median" in df_out.columns:
                df_out[f"{p}_bayes"] = df_out[f"{p}_bayes_median"]

        return df_out

    # ------------------------------------------------------------------
    # Plotting
    # ------------------------------------------------------------------

    def plot_posteriors(
        self,
        result: dict,
        source_name: str = "",
        bins: int = 60,
        param_display: dict | None = None,
        param_units: dict | None = None,
        figsize: tuple | None = None,
        cmap_2d: str = "Blues",
        savefile: str | None = None,
        show: bool = True,
    ):
        r"""
        Corner plot of marginal posteriors.

        The gtd axis is replaced by the display quantity (dtg or Mdust) if
        gtd_display was set in infer_one(). Requires return_samples=True.

        For panels involving only base params (mdisk, rc): exact reshape
        marginalisation (fast, smooth contours).
        For panels involving the derived quantity: 2-D weighted histograms
        (necessary because the derived axis is irregular in parameter space).

        Parameters
        ----------
        param_display : dict, e.g.
            {"mdisk": r"$M_{\rm gas}$", "dtg": r"$\delta_{\rm dg}$",
             "mdust": r"$M_{\rm dust}$", "rc": r"$R_c$"}
        param_units : dict, e.g.
            {"mdisk": r"$M_\odot$", "mdust": r"$M_\odot$", "rc": "au"}
        """
        import matplotlib.pyplot as plt

        if "weights" not in result:
            raise ValueError("Call infer_one(..., return_samples=True) first.")

        weights     = result["weights"]
        P_log       = result["P_dense_log"]
        base_params = list(result["param_cols"])
        summary     = result["summary"]
        axes_1d     = result["axes"]
        display_key = result.get("display_key")   # None → gtd, else "dtg"/"mdust"

        # Replace "gtd" with the display key in the corner-plot param list
        if display_key is not None and "gtd" in base_params:
            plot_params = [display_key if p == "gtd" else p for p in base_params]
        else:
            plot_params = list(base_params)

        n       = len(plot_params)
        idx_map = {p: i for i, p in enumerate(base_params)}

        def _vals(pname):
            """log10 values for a plot parameter (N_dense,)."""
            if pname == display_key:
                return result["log_display"]
            return P_log[:, idx_map[pname]]

        def _regular_axis(pname):
            """1-D axis for base params, None for derived quantity."""
            if pname == display_key:
                return None
            return axes_1d[idx_map[pname]]

        # ---- figure ----
        if figsize is None:
            figsize = (2.8 * n, 2.8 * n)
        fig, axes = plt.subplots(n, n, figsize=figsize,
                                 gridspec_kw={"wspace": 0.05, "hspace": 0.05})
        if n == 1:
            axes = np.array([[axes]])

        for i in range(n):
            for j in range(n):
                ax   = axes[i, j]
                pi   = plot_params[i]
                pj   = plot_params[j]
                ax_i = _regular_axis(pi)
                ax_j = _regular_axis(pj)

                if i == j:
                    # ---- 1-D marginal ----
                    s = summary[pi]

                    if ax_i is not None:
                        # base param: exact reshape marginalisation
                        shape    = [len(a) for a in axes_1d]
                        w_nd     = weights.reshape(shape)
                        base_idx = idx_map[pi]
                        sumaxes  = tuple(k for k in range(len(base_params))
                                         if k != base_idx)
                        w_1d     = w_nd.sum(axis=sumaxes)
                        w_1d    /= w_1d.sum()
                        ax.step(ax_i, w_1d, where="mid", color="steelblue", lw=1.5)
                        ax.fill_between(ax_i, w_1d, step="mid", alpha=0.3,
                                        color="steelblue")
                    else:
                        # derived quantity: weighted histogram
                        v = _vals(pi)
                        counts, edges = np.histogram(v, bins=bins, weights=weights,
                                                     density=False)
                        counts = counts / counts.sum()
                        ctrs   = 0.5 * (edges[:-1] + edges[1:])
                        ax.step(ctrs, counts, where="mid", color="steelblue", lw=1.5)
                        ax.fill_between(ctrs, counts, step="mid", alpha=0.3,
                                        color="steelblue")

                    med = s["median_log"]
                    lo  = np.log10(max(s["lo"], 1e-40))
                    hi  = np.log10(max(s["hi"], 1e-40))
                    ax.axvline(med, color="darkorange", lw=1.5, ls="--")
                    ax.axvspan(lo, hi, alpha=0.18, color="darkorange")

                    lbl  = (param_display or {}).get(pi, pi)
                    unit = (param_units  or {}).get(pi, "")
                    ax.set_title(
                        f"{lbl}$={s['median']:.2e}"
                        f"^{{+{s['err_hi']:.1e}}}_{{-{s['err_lo']:.1e}}}$"
                        + (f"\n[{unit}]" if unit else ""),
                        fontsize=7, pad=2,
                    )
                    ax.set_yticks([])
                    if i == n - 1:
                        ax.set_xlabel(_axis_label(pi, param_display, param_units),
                                      fontsize=7)
                    else:
                        ax.set_xticklabels([])
                    ax.tick_params(labelsize=6)

                elif i > j:
                    # ---- 2-D joint ----
                    si = summary[pi]
                    sj = summary[pj]

                    if ax_i is not None and ax_j is not None:
                        # both regular: exact reshape → contourf (smooth)
                        shape   = [len(a) for a in axes_1d]
                        w_nd    = weights.reshape(shape)
                        base_i  = idx_map[pi]
                        base_j  = idx_map[pj]
                        sumaxes = tuple(k for k in range(len(base_params))
                                        if k not in (base_i, base_j))
                        w_2d    = w_nd.sum(axis=sumaxes)
                        if base_j < base_i:
                            w_2d = w_2d.T    # → (n_i, n_j) == (y, x)
                        ax.contourf(ax_j, ax_i, w_2d / w_2d.max(),
                                    levels=10, cmap=cmap_2d)
                        ax.contour(ax_j, ax_i, w_2d / w_2d.max(),
                                   levels=[0.135, 0.607],
                                   colors=["steelblue", "navy"], linewidths=0.8)
                    else:
                        # at least one derived axis: 2-D weighted histogram
                        vx = _vals(pj)
                        vy = _vals(pi)
                        h, xe, ye = np.histogram2d(vx, vy, bins=bins,
                                                   weights=weights, density=False)
                        h  = h / h.max()
                        xc = 0.5 * (xe[:-1] + xe[1:])
                        yc = 0.5 * (ye[:-1] + ye[1:])
                        ax.contourf(xc, yc, h.T, levels=10, cmap=cmap_2d)
                        ax.contour(xc, yc, h.T,
                                   levels=[0.135, 0.607],
                                   colors=["steelblue", "navy"], linewidths=0.8)

                    ax.axvline(sj["median_log"], color="darkorange",
                               lw=0.8, ls="--", alpha=0.8)
                    ax.axhline(si["median_log"], color="darkorange",
                               lw=0.8, ls="--", alpha=0.8)

                    if i == n - 1:
                        ax.set_xlabel(_axis_label(pj, param_display, param_units),
                                      fontsize=7)
                    else:
                        ax.set_xticklabels([])
                    if j == 0:
                        ax.set_ylabel(_axis_label(pi, param_display, param_units),
                                      fontsize=7)
                    else:
                        ax.set_yticklabels([])
                    ax.tick_params(labelsize=6)

                else:
                    ax.set_visible(False)

        title = f"Bayesian posterior  {source_name}"
        if result.get("mstar"):
            title += rf"  ($M_\star={result['mstar']:.2f}\,M_\odot$)"
        fig.suptitle(title, fontsize=9)
        plt.tight_layout()

        if savefile:
            fig.savefig(savefile, dpi=200, bbox_inches="tight")
            if self.verbose:
                print(f"Saved to {savefile}")
        if show:
            plt.show()
        return fig, axes

    def plot_obs_fit(
        self,
        result: dict,
        source_name: str = "",
        n_draw: int = 300,
        figsize: tuple | None = None,
        savefile: str | None = None,
        show: bool = True,
    ):
        """
        Overlay posterior draws on observable space; mark observed point.
        Requires return_samples=True in infer_one().
        """
        import matplotlib.pyplot as plt

        if "weights" not in result:
            raise ValueError("Call infer_one(..., return_samples=True) first.")

        weights = result["weights"]
        O_log   = result["O_dense_log"]
        obs_c   = self.obs_cols
        n_obs   = len(obs_c)

        rng    = np.random.default_rng(42)
        idx    = rng.choice(len(weights), size=n_draw, replace=True, p=weights)
        npairs = n_obs * (n_obs - 1) // 2

        if figsize is None:
            figsize = (3.5 * max(npairs, 1), 3.5)
        fig, axs = plt.subplots(1, max(npairs, 1), figsize=figsize, squeeze=False)
        panel = 0

        for xi in range(n_obs):
            for yi in range(xi + 1, n_obs):
                ax = axs[0, panel]
                ax.scatter(O_log[:, xi], O_log[:, yi],
                           s=1, alpha=0.04, c="gray", rasterized=True)
                ax.scatter(O_log[idx, xi], O_log[idx, yi],
                           s=8, alpha=0.4, c="steelblue", rasterized=True,
                           label="Posterior draws")
                ox  = _safe_log10(result["obs"][obs_c[xi]])
                oy  = _safe_log10(result["obs"][obs_c[yi]])
                oex = _lognormal_err_sigma(result["obs"][obs_c[xi]],
                                           result["obs_err"][obs_c[xi]])
                oey = _lognormal_err_sigma(result["obs"][obs_c[yi]],
                                           result["obs_err"][obs_c[yi]])
                ax.errorbar(ox, oy, xerr=oex, yerr=oey,
                            fmt="*", ms=12, color="darkorange", zorder=5,
                            capsize=3, label="Observed")
                ax.set_xlabel(f"log {obs_c[xi]}", fontsize=8)
                ax.set_ylabel(f"log {obs_c[yi]}", fontsize=8)
                ax.legend(fontsize=7)
                panel += 1

        fig.suptitle(f"Observable fit  {source_name}", fontsize=9)
        plt.tight_layout()
        if savefile:
            fig.savefig(savefile, dpi=200, bbox_inches="tight")
        if show:
            plt.show()
        return fig, axs


# ---------------------------------------------------------------------------
# High-level wrapper
# ---------------------------------------------------------------------------

def run_bayes_inference(
    df_grid_all: pd.DataFrame | None,
    df_prop: pd.DataFrame,
    obs_cols=("Lmm_model", "LC18O_model", "R90dust_model"),
    param_cols=("mdisk", "gtd", "rc"),
    mstar_col_grid: str = "mstar",
    mstar_as_surrogate_axis: bool = True,
    mstar_tol_dex: float = 0.15,
    dense_n: int = 80,
    surrogate_smoothing: float = 1.0,
    Lmm_col="Lmm_Lsun",
    LC18O_col="LC18O_Lsun",
    R90CO_col="Rgas_90_au",
    R90dust_col="Rdust_90_au",
    err_Lmm_col="err_Lmm_Lsun",
    err_LC18O_col="err_LC18O_Lsun",
    err_R90CO_col="err_Rgas_90_au",
    err_R90dust_col="err_Rdust_90_au",
    mstar_col_prop: str = "mstar_msun",
    obs_err_floor_dex: float = 0.05,
    gtd_display: str = "gtd",
    verbose: bool = False,
    band: str = "band6",
    clean: bool = False,
) -> tuple[pd.DataFrame, "BayesGridInfer"]:
    """
    Convenience wrapper. Returns (df_with_posteriors, infer_object).

    ``df_grid_all=None`` uses the packaged grid for ``band`` (``clean`` drops
    the flagged models). ``df_prop`` uses the column names of
    ``infer.observables_from_fluxes`` (``Lmm_Lsun``, ``err_Lmm_Lsun``, ...).

    gtd_display : "gtd" | "dtg" | "mdust"
        Which quantity to report for the dust-content axis.
        All three always fit in (mdisk, gtd, rc) space; this only controls
        the reported derived column and corner-plot axis.
    """
    if gtd_display not in _GTD_DISPLAY_OPTIONS:
        raise ValueError(f"gtd_display must be one of {_GTD_DISPLAY_OPTIONS}")

    infer = BayesGridInfer(
        df_grid_all,
        obs_cols=obs_cols,
        param_cols=param_cols,
        mstar_col=mstar_col_grid,
        mstar_as_surrogate_axis=mstar_as_surrogate_axis,
        mstar_tol_dex=mstar_tol_dex,
        dense_n=dense_n,
        surrogate_smoothing=surrogate_smoothing,
        verbose=verbose,
        band=band,
        clean=clean,
    )

    if verbose:
        print(f"Grid size (clean)       : {len(infer._df_grid_clean)}")
        print(f"Observables             : {obs_cols}")
        print(f"Parameters              : {param_cols}")
        print(f"Dense grid              : {dense_n}^{len(param_cols)} "
              f"= {dense_n**len(param_cols)} pts")
        print(f"mstar_as_surrogate_axis : {mstar_as_surrogate_axis}")
        print(f"gtd_display             : {gtd_display}")

    df_out = infer.infer_df(
        df_prop,
        Lmm_col=Lmm_col,             LC18O_col=LC18O_col,
        R90CO_col=R90CO_col,         R90dust_col=R90dust_col,
        err_Lmm_col=err_Lmm_col,     err_LC18O_col=err_LC18O_col,
        err_R90CO_col=err_R90CO_col, err_R90dust_col=err_R90dust_col,
        mstar_col=mstar_col_prop,
        obs_err_floor_dex=obs_err_floor_dex,
        gtd_display=gtd_display,
        verbose=verbose,
    )

    # convenience renames
    all_out = list(param_cols) + ([gtd_display] if gtd_display in ("dtg", "mdust") else [])
    for p in all_out:
        if f"{p}_bayes_median" in df_out.columns:
            df_out[f"{p}_bayes"] = df_out[f"{p}_bayes_median"]

    if "mdisk_bayes" in df_out:
        df_out["Mgas_bayes_Msun"]   = df_out["mdisk_bayes"]
    if "rc_bayes" in df_out:
        df_out["Rc_bayes_au"]       = df_out["rc_bayes"]
    if "gtd_bayes" in df_out:
        df_out["gtd_bayes_dimless"] = df_out["gtd_bayes"]
    if "dtg_bayes" in df_out:
        df_out["dtg_bayes_dimless"] = df_out["dtg_bayes"]
    if "mdust_bayes" in df_out:
        df_out["Mdust_bayes_Msun"]  = df_out["mdust_bayes"]

    return df_out, infer
