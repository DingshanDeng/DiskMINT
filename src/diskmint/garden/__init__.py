"""DiskMINT-GARDEN: inference of disk properties from the DiskMINT model grid.

- ``infer``: the bundled XGBoost models (``from_observations``, ``from_dataframe``);
- ``grid``: the packaged grid summary table (``load_grid``);
- ``train``: train models / bootstrap ensembles on the grid;
- ``uncertainty``: ensemble spread, observational-error Monte Carlo,
  conditional clipping;
- ``bayes``: Bayesian grid inference (``BayesGridInfer``);
- ``model_io``: save/load models in XGBoost's own format.

Only ``infer`` and ``grid`` are imported here; the others load on first use
(``from diskmint.garden import bayes``).
"""

from . import grid
from .infer import from_dataframe, from_observations, get_model_path, load_model, observables_from_fluxes

__all__ = [
    "from_observations", "from_dataframe", "load_model", "get_model_path",
    "observables_from_fluxes", "grid", "infer", "train", "uncertainty", "bayes", "model_io",
]


def __getattr__(name):
    if name in ("train", "uncertainty", "bayes", "model_io", "infer"):
        import importlib

        return importlib.import_module(f".{name}", __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
