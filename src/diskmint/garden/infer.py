"""DiskMINT-GARDEN inference API (bundled XGBoost surrogate models).

``from_observations`` / ``from_dataframe`` turn observed fluxes into gas mass,
dust mass, gas-to-dust ratio and Rc with the bundled models. The lower-level
pieces are public so the uncertainty tools can reuse them:

- :func:`observables_from_fluxes`: fluxes (and their errors) -> luminosities;
- :func:`build_features`: luminosities -> the model's feature matrix;
- :func:`predict_params`: one model, one observable table -> predictions.

Since v1.8 the bundled models are stored in XGBoost's own format
(``model_io``; plan item B12). The v1.7 joblib pickles are still shipped for
one release: ``load_model(band, fmt="joblib")``.

Related modules: ``garden.grid`` (the grid table), ``garden.train`` and
``garden.uncertainty`` (bootstrap ensembles, observational-error Monte Carlo,
conditional clipping), ``garden.bayes`` (Bayesian grid inference).
"""

from __future__ import annotations

from importlib import resources
from typing import Any

import numpy as np

_BAND_FILES = {
    "band6": "diskmint_xgb_band6",
    "b6": "diskmint_xgb_band6",
    "c18o21": "diskmint_xgb_band6",
    "2-1": "diskmint_xgb_band6",
    "band7": "diskmint_xgb_band7",
    "b7": "diskmint_xgb_band7",
    "c18o32": "diskmint_xgb_band7",
    "3-2": "diskmint_xgb_band7",
}
_MODEL_FORMATS = {"native": "_meta.json", "joblib": ".joblib"}

_C18O_REST_FREQUENCIES_GHZ = {
    "band6": 219.5603541,
    "b6": 219.5603541,
    "c18o21": 219.5603541,
    "2-1": 219.5603541,
    "band7": 329.3305525,
    "b7": 329.3305525,
    "c18o32": 329.3305525,
    "3-2": 329.3305525,
}


class GardenDependencyError(ImportError):
    """Raised when optional DiskMINT-GARDEN dependencies are unavailable."""


def _require_optional_dependencies() -> dict[str, Any]:
    missing = []
    modules: dict[str, Any] = {}
    for name in ("pandas", "astropy.units", "astropy.constants", "joblib"):
        try:
            if name == "pandas":
                import pandas as pd

                modules["pd"] = pd
            elif name == "astropy.units":
                import astropy.units as u

                modules["u"] = u
            elif name == "astropy.constants":
                import astropy.constants as const

                modules["const"] = const
            elif name == "joblib":
                import joblib

                modules["joblib"] = joblib
        except ImportError:
            missing.append(name.split(".", maxsplit=1)[0])
    if missing:
        deps = ", ".join(sorted(set(missing)))
        raise GardenDependencyError(
            "DiskMINT-GARDEN inference requires optional dependencies "
            f"({deps}). Install them with `pip install 'diskmint[garden]'`."
        )
    return modules


def _normalise_band(band: str) -> str:
    key = str(band).lower().replace("_", "").replace(" ", "")
    if key not in _BAND_FILES:
        valid = "band6, band7"
        raise ValueError(f"Unknown GARDEN band '{band}'. Use one of: {valid}.")
    return key


def get_model_path(band: str = "band6", fmt: str = "native"):
    """Return the packaged path-like object for a bundled GARDEN model.

    ``fmt="native"`` (default) gives the ``<name>_meta.json`` file of the
    XGBoost-format model; ``fmt="joblib"`` gives the v1.7 pickle.
    """

    key = _normalise_band(band)
    if fmt not in _MODEL_FORMATS:
        raise ValueError(f"Unknown model format '{fmt}'. Use one of: {', '.join(_MODEL_FORMATS)}.")
    return resources.files("diskmint.garden.data").joinpath(_BAND_FILES[key] + _MODEL_FORMATS[fmt])


def load_model(band: str = "band6", fmt: str = "native") -> dict[str, Any]:
    """Load one bundled DiskMINT-GARDEN surrogate model.

    Parameters
    ----------
    band
        `band6` for the C18O J=2-1 model, or `band7` for the C18O J=3-2 model.
        Both use the Band 6 continuum luminosity and dust radius.
    fmt
        `native` (default; XGBoost UBJSON files, see ``garden.model_io``) or
        `joblib` (the v1.7 pickle, kept for one release; xgboost 3 warns
        when loading it). Both give identical predictions.
    """

    modules = _require_optional_dependencies()
    try:
        import xgboost  # noqa: F401
    except ImportError as exc:
        raise GardenDependencyError(
            "DiskMINT-GARDEN bundled models require xgboost. "
            "Install it with `pip install 'diskmint[garden]'`."
        ) from exc
    path = get_model_path(band, fmt)
    if fmt == "native":
        from .model_io import load_model_files

        folder = resources.files("diskmint.garden.data")
        with resources.as_file(folder) as data_dir:
            return load_model_files(data_dir / path.name)
    with resources.as_file(path) as model_path:
        try:
            return modules["joblib"].load(model_path)
        except ImportError as exc:
            raise GardenDependencyError(
                "DiskMINT-GARDEN could not load the bundled model because an "
                "optional dependency is missing. Install with "
                "`pip install 'diskmint[garden]'`."
            ) from exc


def _safe_log10(x, eps: float = 1e-40):
    x = np.asarray(x, dtype=float)
    return np.log10(np.clip(x, eps, None))


def _flux2luminosity(flux_intg, dpc, restfreq_ghz):
    """Convert integrated line flux in mJy km/s to line luminosity in Lsun."""

    modules = _require_optional_dependencies()
    u = modules["u"]
    const = modules["const"]
    conv_factor = restfreq_ghz * u.GHz / const.c
    return (
        4 * np.pi * flux_intg * conv_factor * u.mJy * u.km / u.s * (dpc * u.pc) ** 2
    ).to(u.Lsun).value


def _luminosity_from_flux_density(
    flux_mjy,
    d_pc,
    *,
    wavelength=None,
    frequency=None,
):
    """Convert continuum flux density in mJy to monochromatic nu Lnu in Lsun."""

    modules = _require_optional_dependencies()
    u = modules["u"]
    const = modules["const"]
    if (wavelength is None) == (frequency is None):
        raise ValueError("Provide exactly one of `wavelength` or `frequency`.")

    flux_mjy = np.asanyarray(flux_mjy)
    s_nu = (flux_mjy * 1e-3) * u.Jy
    distance = (d_pc * u.pc).to(u.m)
    if wavelength is not None:
        wave = wavelength if isinstance(wavelength, u.Quantity) else wavelength * u.mm
        nu = (const.c / wave.to(u.m)).to(u.Hz)
    else:
        freq = frequency if isinstance(frequency, u.Quantity) else frequency * u.GHz
        nu = freq.to(u.Hz)
    lnu_si = (4 * np.pi * distance**2 * s_nu.to(u.W / u.m**2 / u.Hz)).to(u.W / u.Hz)
    return (nu * lnu_si).to(u.Lsun).value


def _domain_check(meta: dict[str, Any], x_new, feature_names: list[str]) -> list[dict[str, Any]]:
    modules = _require_optional_dependencies()
    try:
        from sklearn.neighbors import NearestNeighbors
    except ImportError as exc:
        raise GardenDependencyError(
            "DiskMINT-GARDEN inference requires scikit-learn. "
            "Install it with `pip install 'diskmint[garden]'`."
        ) from exc

    x_new = np.asarray(x_new, dtype=float)
    below = x_new < meta["X_min"]
    above = x_new > meta["X_max"]
    nn_dist = np.full(x_new.shape[0], np.nan)
    if "X_train_domain" in meta:
        nn = NearestNeighbors(n_neighbors=1).fit(meta["X_train_domain"])
        nn_dist, _ = nn.kneighbors(x_new)
        nn_dist = nn_dist[:, 0]

    rows = []
    for i in range(x_new.shape[0]):
        outside = below[i] | above[i]
        bad_idx = np.where(outside)[0]
        rows.append(
            {
                "is_outside_grid": bool(outside.any()),
                "outside_features": ", ".join(feature_names[j] for j in bad_idx),
                "nn_dist": float(nn_dist[i]) if np.isfinite(nn_dist[i]) else np.nan,
            }
        )
    return rows


_FEATURE_ARGS = {
    "Lmm_model": "lmm",
    "LC18O_model": "lc18o",
    "R90dust_model": "rdust",
    "R90CO_model": "rgas",
}


def build_features(meta: dict[str, Any], *, lmm=None, lc18o=None, rdust=None, rgas=None, mstar=None):
    """Build a model's feature matrix from observable arrays.

    Args:
        meta: the model's ``meta`` dict (``obs_cols``, ``log_obs``,
            ``include_mstar``).
        lmm, lc18o, rdust, rgas: continuum luminosity [Lsun], C18O line
            luminosity [Lsun], 90 % dust radius [au], 90 % CO radius [au];
            only those the model uses are needed.
        mstar: stellar mass [Msun], if the model uses it.

    Returns:
        (features, feature_names): features in the training space
        (log10 of the observables if ``log_obs``; mstar linear).
    """
    given = {"lmm": lmm, "lc18o": lc18o, "rdust": rdust, "rgas": rgas}
    x_list, names = [], []
    for col in meta["obs_cols"]:
        if col not in _FEATURE_ARGS:
            raise ValueError(f"Unsupported GARDEN feature in model metadata: {col}")
        arr = given[_FEATURE_ARGS[col]]
        if arr is None:
            raise ValueError(f"This model needs {col} ({_FEATURE_ARGS[col]}=...).")
        arr = np.asarray(arr, dtype=float)
        x_list.append(_safe_log10(arr) if meta["log_obs"] else arr)
        names.append(col)
    if meta["include_mstar"]:
        if mstar is None:
            raise ValueError("This model needs the stellar mass (mstar=...).")
        x_list.append(np.asarray(mstar, dtype=float))
        names.append("mstar")
    return np.column_stack(x_list), names


def _param_log_flags(meta: dict[str, Any]) -> dict[str, bool]:
    return meta.get(
        "param_log_flags",
        {param: meta.get("log_params", True) for param in meta["param_cols"]},
    )


def predict_features(model: dict[str, Any], x_new) -> np.ndarray:
    """Predict parameters (linear units) from a feature matrix.

    Applies the model's clipping: features to the grid range
    (``meta["clip_X_to_grid"]``, default True) and predictions to the
    1-99 % grid quantiles (``meta["clip_Y_to_grid"]``, default True).

    Returns:
        Array (n_rows, n_params), in the order of ``meta["param_cols"]``.
    """
    meta = model["meta"]
    x_new = np.asarray(x_new, dtype=float)
    if meta.get("clip_X_to_grid", True):
        x_new = np.clip(x_new, meta["X_min"], meta["X_max"])
    y_pred = np.asarray(model["reg"].predict(x_new), dtype=float).reshape(len(x_new), -1)
    if meta.get("clip_Y_to_grid", True):
        lo = meta.get("Y_q01", meta["Y_min"])
        hi = meta.get("Y_q99", meta["Y_max"])
        y_pred = np.clip(y_pred, lo, hi)
    log_flags = _param_log_flags(meta)
    for j, pname in enumerate(meta["param_cols"]):
        if log_flags.get(pname, False):
            y_pred[:, j] = 10.0 ** y_pred[:, j]
    return y_pred


def predict_params(
    model: dict[str, Any],
    df,
    *,
    lmm_col: str = "Lmm_Lsun",
    lc18o_col: str = "LC18O_Lsun",
    rdust_col: str = "Rdust_90_au",
    mstar_col: str = "mstar_msun",
    rgas_col: str = "Rgas_90_au",
    domain_check: bool = True,
):
    """Predict grid parameters for a table of observables (luminosities).

    Args:
        model: GARDEN model dict (``load_model`` or ``train.train_model``).
        df: pandas DataFrame with the luminosity / radius / mstar columns.
        lmm_col, lc18o_col, rdust_col, mstar_col, rgas_col: column names.
        domain_check: add ``is_outside_grid``, ``outside_features`` and
            ``nn_dist`` (distance to the nearest training model in feature
            space).

    Returns:
        Copy of ``df`` with ``<param>_pred`` columns (linear units) and the
        derived ``Mgas_pred_Msun``, ``Mdust_pred_Msun``, ``gtd_pred_dimless``,
        ``Rc_pred_au``.
    """
    meta = model["meta"]
    need = {"Lmm_model": lmm_col, "LC18O_model": lc18o_col, "R90dust_model": rdust_col, "R90CO_model": rgas_col}
    cols = [need[c] for c in meta["obs_cols"] if c in need]
    if meta["include_mstar"]:
        cols.append(mstar_col)
    missing = [col for col in cols if col not in df.columns]
    if missing:
        raise ValueError(f"Missing required column(s): {missing}")

    def _col(name):
        return df[name].to_numpy(dtype=float) if name in df.columns else None

    x_new, feature_names = build_features(
        meta, lmm=_col(lmm_col), lc18o=_col(lc18o_col), rdust=_col(rdust_col),
        rgas=_col(rgas_col), mstar=_col(mstar_col),
    )
    flags = _domain_check(meta, x_new, feature_names) if domain_check else None
    y_pred = predict_features(model, x_new)

    out = df.copy()
    for j, pname in enumerate(meta["param_cols"]):
        out[f"{pname}_pred"] = y_pred[:, j]
    if flags is None:
        return _add_derived_columns(out)

    out["is_outside_grid"] = [row["is_outside_grid"] for row in flags]
    out["outside_features"] = [row["outside_features"] for row in flags]
    out["nn_dist"] = [row["nn_dist"] for row in flags]
    return _add_derived_columns(out)


# kept for code written against v1.7/v1.8b internals
def _predict_from_luminosities(model, df, *, lmm_col, lc18o_col, rdust_col, mstar_col):
    return predict_params(model, df, lmm_col=lmm_col, lc18o_col=lc18o_col, rdust_col=rdust_col, mstar_col=mstar_col)


def _add_derived_columns(out):
    if "mdust_pred" in out.columns:
        out["Mdust_pred_Msun"] = out["mdust_pred"]
    if "mdisk_pred" in out.columns:
        out["Mgas_pred_Msun"] = out["mdisk_pred"]
    if {"mdisk_pred", "mdust_pred"}.issubset(out.columns):
        out["gtd_pred_dimless"] = out["mdisk_pred"] / out["mdust_pred"]
    if "rc_pred" in out.columns:
        out["Rc_pred_au"] = out["rc_pred"]
    return out


def observables_from_fluxes(
    observations,
    *,
    band: str = "band6",
    continuum_flux_col: str = "flux_mm_mjy",
    c18o_flux_col: str = "flux_c18o_mjy_kms",
    distance_col: str = "distance_pc",
    mstar_col: str = "mstar_msun",
    rdust_col: str = "Rdust_90_au",
    err_prefix: str = "err_",
    wavelength=None,
    frequency=None,
    rest_frequency_ghz: float | None = None,
):
    """Convert observed fluxes (and their errors) to model observables.

    Adds ``Lmm_Lsun`` (nu L_nu of the continuum), ``LC18O_Lsun`` (C18O line
    luminosity) and the standard ``Rdust_90_au`` / ``mstar_msun`` columns. If
    error columns ``<err_prefix><col>`` exist (e.g. ``err_flux_mm_mjy``), the
    matching ``err_Lmm_Lsun``, ``err_LC18O_Lsun``, ``err_Rdust_90_au`` and
    ``err_mstar_msun`` are added too (the luminosities are linear in the
    flux, so the relative error is kept; the distance error is not included).

    Args:
        observations: pandas DataFrame (or dict of columns).
        band: ``band6`` (C18O J=2-1) or ``band7`` (C18O J=3-2); sets the C18O
            rest frequency.
        wavelength, frequency: continuum wavelength (mm, or a Quantity) or
            frequency (GHz). Default 1.3 mm. Both bundled models use the
            Band 6 continuum.
        rest_frequency_ghz: override the C18O rest frequency.

    Returns:
        A new DataFrame.
    """
    modules = _require_optional_dependencies()
    pd = modules["pd"]
    u = modules["u"]
    key = _normalise_band(band)
    df = observations.copy() if hasattr(observations, "copy") else dict(observations)
    if not isinstance(df, pd.DataFrame):
        df = pd.DataFrame(df)
    required = [continuum_flux_col, c18o_flux_col, distance_col, mstar_col, rdust_col]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing required column(s): {missing}")

    if wavelength is None and frequency is None:
        wavelength = 1.3 * u.mm
    elif wavelength is not None and frequency is not None:
        raise ValueError("Provide only one of `wavelength` or `frequency`.")
    rest = rest_frequency_ghz or _C18O_REST_FREQUENCIES_GHZ[key]
    dist = df[distance_col].to_numpy(dtype=float)

    def _lmm(flux):
        return _luminosity_from_flux_density(flux, dist, wavelength=wavelength, frequency=frequency)

    def _lc18o(flux):
        return _flux2luminosity(flux, dist, rest)

    df["Lmm_Lsun"] = _lmm(df[continuum_flux_col].to_numpy(dtype=float))
    df["LC18O_Lsun"] = _lc18o(df[c18o_flux_col].to_numpy(dtype=float))
    if rdust_col != "Rdust_90_au":
        df["Rdust_90_au"] = df[rdust_col]
    if mstar_col != "mstar_msun":
        df["mstar_msun"] = df[mstar_col]

    errors = (
        (continuum_flux_col, "err_Lmm_Lsun", _lmm),
        (c18o_flux_col, "err_LC18O_Lsun", _lc18o),
        (rdust_col, "err_Rdust_90_au", None),
        (mstar_col, "err_mstar_msun", None),
    )
    for col, out_col, convert in errors:
        err_col = f"{err_prefix}{col}"
        if err_col in df.columns:
            err = df[err_col].to_numpy(dtype=float)
            df[out_col] = convert(err) if convert is not None else err
    return df


def from_dataframe(
    observations,
    *,
    band: str = "band6",
    model: dict[str, Any] | None = None,
    continuum_flux_col: str = "flux_mm_mjy",
    c18o_flux_col: str = "flux_c18o_mjy_kms",
    distance_col: str = "distance_pc",
    mstar_col: str = "mstar_msun",
    rdust_col: str = "Rdust_90_au",
    wavelength=None,
    frequency=None,
    rest_frequency_ghz: float | None = None,
):
    """Run DiskMINT-GARDEN inference for an observation table.

    Parameters
    ----------
    observations
        A pandas DataFrame containing continuum flux, C18O integrated flux,
        distance, stellar mass, and 90 percent dust radius columns.
    band
        `band6` for C18O J=2-1, or `band7` for C18O J=3-2.
    wavelength, frequency
        Continuum observing wavelength or frequency. If neither is given, the
        default is 1.3 mm.
    rest_frequency_ghz
        Optional C18O line rest frequency override in GHz.
    """

    key = _normalise_band(band)
    df = observables_from_fluxes(
        observations,
        band=key,
        continuum_flux_col=continuum_flux_col,
        c18o_flux_col=c18o_flux_col,
        distance_col=distance_col,
        mstar_col=mstar_col,
        rdust_col=rdust_col,
        wavelength=wavelength,
        frequency=frequency,
        rest_frequency_ghz=rest_frequency_ghz,
    )

    loaded_model = model if model is not None else load_model(key)
    return predict_params(
        loaded_model,
        df,
        lmm_col="Lmm_Lsun",
        lc18o_col="LC18O_Lsun",
        rdust_col=rdust_col,
        mstar_col=mstar_col,
    )


def from_observations(
    *,
    flux_mm,
    flux_c18o,
    distance,
    mstar,
    rdust_90,
    band: str = "band6",
    wavelength=None,
    frequency=None,
    rest_frequency_ghz: float | None = None,
) -> dict[str, Any]:
    """Run DiskMINT-GARDEN inference for one target.

    Flux density is in mJy, C18O integrated flux is in mJy km/s, distance is in
    pc, stellar mass is in Msun, and `rdust_90` is the 90 percent dust radius in
    au.
    """

    modules = _require_optional_dependencies()
    pd = modules["pd"]
    df = pd.DataFrame(
        {
            "flux_mm_mjy": [flux_mm],
            "flux_c18o_mjy_kms": [flux_c18o],
            "distance_pc": [distance],
            "mstar_msun": [mstar],
            "Rdust_90_au": [rdust_90],
        }
    )
    result = from_dataframe(
        df,
        band=band,
        wavelength=wavelength,
        frequency=frequency,
        rest_frequency_ghz=rest_frequency_ghz,
    )
    row = result.iloc[0].to_dict()
    for key, value in list(row.items()):
        if isinstance(value, np.generic):
            row[key] = value.item()
    return row
