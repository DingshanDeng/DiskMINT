"""DiskMINT: Disk Model for INdividual Targets.

Self-consistent thermochemical disk models built on RADMC-3D (dust radiative
transfer), vertical hydrostatic equilibrium and a reduced chemical network.

Author: Dingshan Deng (dingshandeng@arizona.edu)
"""

from importlib.metadata import version, PackageNotFoundError

from ._logging import log_to_file, remove_default_handler, set_log_level
from ._logging import _setup_default_handler
from . import constants
from .errors import ChemistryError, DiskMINTError, OptoolError, RADMC3DError

_setup_default_handler()

# -----------------------------------------------------------
# Version Handling: Reads from installed package metadata
# -----------------------------------------------------------
try:
    __version__ = version("diskmint")
except PackageNotFoundError:
    # This happens if you run the code from source without installing it
    # (e.g. just running python inside the folder)
    __version__ = "unknown (source)"

__author__ = "Dingshan Deng"
__copyright__ = "Copyright (C) 2023-2026 Dingshan Deng"
__all__ = ["constants", "model", "disk_density", "execute", "dustopac", "modelgrid", "garden",
           "set_log_level", "log_to_file", "remove_default_handler",
           "DiskMINTError", "RADMC3DError", "ChemistryError", "OptoolError", "params", "dust", "io"]
