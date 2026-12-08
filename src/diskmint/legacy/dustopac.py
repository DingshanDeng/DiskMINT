"""v1.7 name ``diskmint.dustopac``, kept for old scripts (removed in v2.0).

``radmc3dDustOpac`` now lives in :mod:`diskmint.dust_properties.opacity`. No name changed, so
``diskmint.dustopac`` *is* that module: every attribute, and any replacement assigned to one, is shared.
"""

import sys

from .dust_properties import opacity

sys.modules[__name__] = opacity
