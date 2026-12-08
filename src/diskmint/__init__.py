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
from ._legacy import LEGACY_DIR as _LEGACY_DIR

# v1.7 module names (diskmint.disk_density, diskmint.execute, ...) are kept as re-export files in legacy/;
# putting that folder on the package path lets `import diskmint.disk_density` find them (see _legacy.py).
# Appended last, so a module that still exists at the top level is found first.
__path__.append(_LEGACY_DIR)

_setup_default_handler()

# what a model script needs: from diskmint import Parameters, Mint, run_model
from .parameters import Parameters  # noqa: E402
from .model import Mint  # noqa: E402
from .pipeline import run_model  # noqa: E402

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
__all__ = ["Parameters", "Mint", "run_model",
           "constants", "parameters", "model", "pipeline", "grid", "density", "thermal", "chemistry",
           "dust_properties", "radmc3d_wrapper", "io", "experimental", "garden",
           "set_log_level", "log_to_file", "remove_default_handler",
           "DiskMINTError", "RADMC3DError", "ChemistryError", "OptoolError",
           # v1.7 module names (legacy/)
           "disk_density", "execute", "dustopac", "modelgrid"]
