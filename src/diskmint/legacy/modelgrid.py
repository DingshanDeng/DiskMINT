"""v1.7 name ``diskmint.modelgrid``, kept for old scripts (removed in v2.0).

The vendored radmc3dPy grid/data classes now live in :mod:`diskmint.radmc3d_wrapper._radmc3dpy`. No name
changed, so ``diskmint.modelgrid`` *is* that module: every attribute, and any replacement assigned to one, is
shared.
"""

import sys

from .radmc3d_wrapper import _radmc3dpy

sys.modules[__name__] = _radmc3dpy
