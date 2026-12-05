"""Every diskmint module imports on its own, in a fresh interpreter.

Guards against circular imports (plan step 1.2 removed the model <-> disk_density
and modelgrid <-> dustopac cycles) and against missing names after import cleanups.
"""

import subprocess
import sys

import pytest

MODULES = [
    "diskmint",
    "diskmint.constants",
    "diskmint.model",
    "diskmint.disk_density",
    "diskmint.execute",
    "diskmint.dustopac",
    "diskmint.modelgrid",
    "diskmint.garden",
]


@pytest.mark.parametrize("module", MODULES)
def test_module_imports_alone(module):
    result = subprocess.run([sys.executable, "-c", "import %s" % module],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_public_constants_kept():
    """Old constant names stay available (aliases included)."""
    import diskmint.constants as const
    for name in ("au", "pc", "ms", "ls", "rs", "ts", "gg", "GG", "mp", "kk", "mu",
                 "mu_atom", "hh", "eV", "ev", "clum", "cc", "sigma_SB", "ss",
                 "year", "day", "hour"):
        assert hasattr(const, name), name
    assert const.GG == const.gg
