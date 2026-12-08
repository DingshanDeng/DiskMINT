"""DiskMINT-GARDEN public grid summary table.

The package ships one compact table of the DiskMINT-GARDEN model grid
(grid version 1.6.2.2, 480 models): 6 stellar masses (0.1-2 Msun), and for
each 5 gas disk masses (1e-5 to 0.1 Mstar), 4 gas-to-dust ratios (10-300)
and 4 characteristic radii (10-300 au). Each row has the Band 6 and Band 7
model luminosities, the 90 % dust radius, and diagnostic flags (optical
depth, gravitational instability, photodissociation). It is the table the bundled XGBoost models were trained
on, and the input for the uncertainty and Bayesian tools in this package.

This is a summary table, not the full RADMC-3D / chemistry model outputs,
which are not part of the Python package.

Example::

    from diskmint.garden import grid
    df = grid.load_grid()              # all 480 models, with flags
    clean = grid.load_grid(clean=True) # drop GI, optically thick gas, PD candidates
    b7 = grid.select_band(clean, "band7")
"""

from __future__ import annotations

from importlib import resources

GRID_VERSION = "1.6.2.2"
GRID_FILE = "diskmint_garden_grid_v1p6p2p2.csv"

#: Flags removed by ``load_grid(clean=True)``. The thresholds behind them are
#: scientific choices, so the full flagged table is the default. As set in
#: the grid-cleaning notebook (v1.6.2.2):
#:
#: - ``is_GI``: Toomre Q < 0.75 at R90dust (Q from Mgas / (pi R90dust^2) and
#:   T = 40 K (R/au)^-0.2), column ``Q_Rdust``. 18 models.
#: - ``gas_is_thick``: C18O J=2-1 optically thick by the analytical estimate
#:   (columns ``f_thick_C18O2-1*``, ``r_tau1_C18O2-1*``). 84 models.
#: - ``is_PD_candidate``: Sigma_gas(Rc) = Mgas / (2 pi Rc^2) < 5e-3 g cm^-2
#:   (N_H ~ 1e21 cm^-2), column ``Sigma_Rc_gcm2``. 96 models.
#:
#: ``dust_is_thick`` is in the table but not in the default list.
CLEAN_FLAGS = ("is_GI", "gas_is_thick", "is_PD_candidate")

#: Grid parameters (what the inference tools estimate) and stellar mass.
#: ``mdisk`` is the gas disk mass and ``gtd`` the gas-to-dust ratio;
#: ``mdust`` is rounded to 2 significant digits (up to 2 % off), while
#: ``Mdust_grid`` = mdisk / gtd is exact. The bundled models predict
#: ``mdust``, so their ``gtd_pred = mdisk_pred / mdust_pred`` carries that
#: rounding too.
PARAM_COLS = ("mdisk", "mdust", "gtd", "rc")
MSTAR_COL = "mstar"

#: Model observables per band, as used by the bundled models:
#: standard name -> column in the grid table.
#: Note: the bundled ``band7`` model was trained with the **Band 6** continuum
#: luminosity and dust radius, combined with the C18O J=3-2 luminosity.
BAND_COLUMNS = {
    "band6": {
        "Lmm_model": "Lmm_model",
        "LC18O_model": "LC18O_model",
        "R90dust_model": "R90dust_model",
    },
    "band7": {
        "Lmm_model": "Lmm_model",
        "LC18O_model": "LC18O_model_band7",
        "R90dust_model": "R90dust_model",
    },
}

_BAND_ALIASES = {
    "band6": "band6", "b6": "band6", "c18o21": "band6", "2-1": "band6",
    "band7": "band7", "b7": "band7", "c18o32": "band7", "3-2": "band7",
}


def _band_key(band: str) -> str:
    key = str(band).lower().replace("_", "").replace(" ", "")
    if key not in _BAND_ALIASES:
        raise ValueError(f"Unknown GARDEN band '{band}'. Use one of: band6, band7.")
    return _BAND_ALIASES[key]


def get_grid_path():
    """Return the packaged path-like object of the grid summary CSV."""
    return resources.files("diskmint.garden.data").joinpath(GRID_FILE)


def load_grid(clean: bool = False, flags=CLEAN_FLAGS):
    """Load the DiskMINT-GARDEN grid summary table.

    Args:
        clean: if True, drop the rows where any of ``flags`` is True.
        flags: flag columns used by ``clean`` (default :data:`CLEAN_FLAGS`:
            gravitationally unstable, optically thick C18O, photodissociation
            candidate).

    Returns:
        pandas DataFrame, one row per model; the index is reset.
    """
    try:
        import pandas as pd
    except ImportError as exc:  # pragma: no cover - pandas is in diskmint[garden]
        raise ImportError("load_grid needs pandas: pip install 'diskmint[garden]'") from exc
    with resources.as_file(get_grid_path()) as path:
        df = pd.read_csv(path)
    if clean:
        missing = [f for f in flags if f not in df.columns]
        if missing:
            raise ValueError(f"Unknown flag column(s): {missing}")
        bad = df[list(flags)].astype(bool).any(axis=1)
        df = df[~bad].reset_index(drop=True)
    return df


def select_band(df, band: str = "band6"):
    """Return the grid with the standard observable names for one band.

    The columns ``Lmm_model``, ``LC18O_model`` and ``R90dust_model`` are set
    from :data:`BAND_COLUMNS` (for ``band7`` the C18O J=3-2 luminosity), so
    the result can be passed to the training, uncertainty and Bayesian tools,
    which all use the standard names.

    Args:
        df: grid table from :func:`load_grid`.
        band: ``band6`` (C18O J=2-1) or ``band7`` (C18O J=3-2).

    Returns:
        A copy of ``df`` with the standard columns overwritten.
    """
    out = df.copy()
    for std, col in BAND_COLUMNS[_band_key(band)].items():
        if col not in out.columns:
            raise ValueError(f"Grid table has no column '{col}' for {band}.")
        out[std] = out[col]
    return out
