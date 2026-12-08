"""Running RADMC-3D as a subprocess (exit status checked).

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import os
import shlex
import subprocess

from ..errors import RADMC3DError


def run_radmc3d(command, cwd=None):
    """
    Run a RADMC-3D command (e.g. ``'radmc3d mctherm'``) and raise if it fails.

    Args:
        command (str): the command line.
        cwd (str or None): directory to run in (default: the current one).

    Raises:
        RADMC3DError: if the command cannot be started or exits non-zero.
    """
    if not isinstance(command, str):
        raise TypeError("The 'command' parameter must be a string.")
    args = shlex.split(command)
    try:
        result = subprocess.run(args, cwd=cwd)
    except OSError as e:
        raise RADMC3DError(f"Could not run '{command}': {e}. Is radmc3d installed and on the PATH?") from e
    if result.returncode != 0:
        raise RADMC3DError(f"Command '{command}' failed with exit status {result.returncode} "
                           f"(in {cwd or os.getcwd()}). See the RADMC-3D output above.")
    return result.returncode
