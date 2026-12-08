"""What the grains are (not where they are).

- :mod:`diskmint.dust_properties.optool`: build ``dustkappa_*.inp`` files with optool;
- :mod:`diskmint.dust_properties.size_distribution`: fracs / aave / ndsd / fracs_numb (compute, read);
- :mod:`diskmint.dust_properties.opacity`: ``radmc3dDustOpac``, reading and writing RADMC-3D opacity files
  (was ``diskmint.dustopac``).
"""

from . import optool

__all__ = ["optool"]
