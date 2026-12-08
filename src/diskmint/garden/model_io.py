"""Save and load DiskMINT-GARDEN models in XGBoost's own format.

A GARDEN model is a dict ``{"reg", "meta", "method", "train_r2", "test_r2"}``:
``reg`` is a scikit-learn ``MultiOutputRegressor`` with one ``XGBRegressor``
per parameter, and ``meta`` holds the feature/parameter definitions and the
grid bounds used for the domain check and clipping.

Up to v1.7 the bundled models were pickled with joblib. A pickle depends on
the xgboost version that wrote it (xgboost 3.x warns when loading them), so
since v1.8 each regressor is written with ``save_model`` (UBJSON, ``.ubj``),
which xgboost keeps readable across versions, and ``meta`` goes to a plain
JSON file. Files written by :func:`save_model` for a model called ``name``::

    <name>_meta.json          meta, method, train/test R2, file list
    <name>_<param>.ubj        one XGBoost regressor per parameter
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

FORMAT_VERSION = 1


def _to_json(value):
    if isinstance(value, np.ndarray):
        return {"__ndarray__": value.tolist(), "dtype": str(value.dtype)}
    if isinstance(value, tuple):
        return {"__tuple__": [_to_json(v) for v in value]}
    if isinstance(value, dict):
        return {str(k): _to_json(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_to_json(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def _from_json(value):
    if isinstance(value, dict):
        if "__ndarray__" in value:
            return np.asarray(value["__ndarray__"], dtype=value.get("dtype", float))
        if "__tuple__" in value:
            return tuple(_from_json(v) for v in value["__tuple__"])
        return {k: _from_json(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_from_json(v) for v in value]
    return value


def save_model(model: dict[str, Any], directory, name: str) -> list[Path]:
    """Write a GARDEN model (XGBoost regressors only) to ``directory``.

    Args:
        model: GARDEN model dict, as returned by ``train.train_model`` or
            ``infer.load_model``.
        directory: output folder (created if missing).
        name: file stem, e.g. ``"diskmint_xgb_band6"``.

    Returns:
        The list of written files.
    """
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    meta = model["meta"]
    estimators = list(model["reg"].estimators_)
    params = list(meta["param_cols"])
    if len(estimators) != len(params):
        raise ValueError(f"{len(estimators)} regressors but {len(params)} parameters.")
    written = []
    files = {}
    for param, est in zip(params, estimators):
        if not hasattr(est, "save_model"):
            raise TypeError(
                f"Only XGBoost regressors can be saved in the native format, got {type(est).__name__}. "
                "Use joblib for other regressors."
            )
        path = directory / f"{name}_{param}.ubj"
        est.save_model(path)
        files[param] = path.name
        written.append(path)
    record = {
        "format_version": FORMAT_VERSION,
        "method": model.get("method", meta.get("method")),
        "train_r2": model.get("train_r2"),
        "test_r2": model.get("test_r2"),
        "files": files,
        "meta": _to_json(meta),
    }
    for key in ("bootstrap_id",):
        if key in model:
            record[key] = model[key]
    meta_path = directory / f"{name}_meta.json"
    meta_path.write_text(json.dumps(record, indent=1))
    written.insert(0, meta_path)
    return written


def load_model_files(meta_path) -> dict[str, Any]:
    """Load a GARDEN model written by :func:`save_model`.

    Args:
        meta_path: path to ``<name>_meta.json``; the ``.ubj`` files are read
            from the same folder.

    Returns:
        GARDEN model dict with ``reg``, ``meta``, ``method``, ``train_r2``,
        ``test_r2``.
    """
    from sklearn.multioutput import MultiOutputRegressor
    from xgboost import XGBRegressor

    meta_path = Path(meta_path)
    record = json.loads(meta_path.read_text())
    if record.get("format_version", 0) > FORMAT_VERSION:
        raise ValueError(f"{meta_path.name} was written by a newer DiskMINT (format {record['format_version']}).")
    meta = _from_json(record["meta"])
    estimators = []
    for param in meta["param_cols"]:
        est = XGBRegressor()
        est.load_model(meta_path.parent / record["files"][param])
        estimators.append(est)
    reg = MultiOutputRegressor(XGBRegressor())
    reg.estimators_ = estimators
    reg.n_features_in_ = int(np.asarray(meta["X_min"]).size)
    model = {
        "reg": reg,
        "meta": meta,
        "method": record.get("method"),
        "train_r2": record.get("train_r2"),
        "test_r2": record.get("test_r2"),
    }
    if "bootstrap_id" in record:
        model["bootstrap_id"] = record["bootstrap_id"]
    return model
