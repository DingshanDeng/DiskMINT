"""Exceptions raised by DiskMINT when an external step fails."""


class DiskMINTError(RuntimeError):
    """Base class for DiskMINT run failures."""


class RADMC3DError(DiskMINTError):
    """RADMC-3D exited with an error or did not write its output."""


class ChemistryError(DiskMINTError):
    """The chemistry binaries (disk_main / disk_extract) failed."""


class OptoolError(DiskMINTError):
    """optool is missing, exited with an error, or did not write its output."""
