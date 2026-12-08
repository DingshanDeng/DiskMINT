"""v1.7 name ``diskmint.execute`` (``exe``), kept so old scripts run unchanged (removed in v2.0).

``exe.runmodel(mint)`` is :func:`diskmint.pipeline.run_model`; new code: ``from diskmint import run_model``.
"""

from ._legacy import forward_assignments
from .pipeline import run_model as runmodel  # noqa: F401
from .pipeline import _remove, _copy, _move  # noqa: F401

# Assigning exe.runmodel = f also replaces diskmint.pipeline.run_model.
forward_assignments(__name__, {
    'runmodel': ('diskmint.pipeline', 'run_model'),
})
