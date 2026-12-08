"""Readers for the RADMC-3D files in a DiskMINT model folder.

All readers use numpy only (no radmc3dPy) and read the ASCII formats DiskMINT writes:

- ``amr_grid.inp``: the regular spherical grid (:func:`read_amr_grid`);
- RADMC-3D scalar fields (``dust_density.inp``, ``dust_temperature.dat``, ``gas_temperature.inp`` and their
  ``*_mdust_VHSE_<i>`` snapshots): :func:`read_scalar_field`;
- DiskMINT 3-D grids with a shape header (``ratio_g2d_grid*.dat``): :func:`read_grid3d`;
- the VHSE snapshots of one model: :func:`read_vhse_iterations`;
- ``spectrum.out`` and ``stars.inp``: :func:`read_sed`, :func:`read_stars`.

Array layout follows RADMC-3D / radmc3dPy: ``(nr, ntheta, nphi[, nspec])``, with r varying fastest in the files.
"""

import glob
import os
import re

import numpy as np

from .. import constants as const

__all__ = [
    'AmrGrid', 'read_amr_grid', 'read_scalar_field', 'read_grid3d', 'read_vhse_iterations',
    'VHSE_QUANTITIES', 'read_sed', 'read_stars', 'flux_to', 'find_file',
]


def find_file(model_dir, name, subdirs=('', 'vhse', 'data')):
    """Return the path of ``name`` in ``model_dir`` or one of ``subdirs``; raise FileNotFoundError if absent.

    ``model_dir`` may also be the file itself.
    """
    if os.path.isfile(model_dir):
        return model_dir
    for sub in subdirs:
        path = os.path.join(model_dir, sub, name)
        if os.path.isfile(path):
            return path
    raise FileNotFoundError('%s not found in %s' % (name, model_dir))


class AmrGrid:
    """A regular RADMC-3D grid read from ``amr_grid.inp``.

    Attributes:
        coordsystem (int): RADMC-3D code (100-199 spherical).
        ri, thetai, phii (np.ndarray): cell walls (cm, rad, rad).
        nr, ntheta, nphi (int): number of cells.
        rc, thetac, phic (np.ndarray): cell centres. ``rc`` is the geometric mean of the walls, sqrt(r_i r_i+1):
            the radmc3dPy centre and, since v1.8, the default ``Mint.rc`` (parameter ``radial_centre``).
            :attr:`rc_arithmetic` is the v1.7 centre; theta and phi centres are arithmetic.
    """

    def __init__(self, coordsystem, ri, thetai, phii):
        self.coordsystem = int(coordsystem)
        self.ri = np.asarray(ri, dtype=float)
        self.thetai = np.asarray(thetai, dtype=float)
        self.phii = np.asarray(phii, dtype=float)
        self.nr, self.ntheta, self.nphi = len(self.ri) - 1, len(self.thetai) - 1, len(self.phii) - 1
        self.rc = np.sqrt(self.ri[1:] * self.ri[:-1])
        self.thetac = 0.5 * (self.thetai[1:] + self.thetai[:-1])
        self.phic = 0.5 * (self.phii[1:] + self.phii[:-1])

    @property
    def rc_geometric(self):
        """Same as :attr:`rc` (sqrt(r_i * r_i+1)); kept for code written before v1.8.0b1."""
        return self.rc

    @property
    def rc_arithmetic(self):
        """Arithmetic radial centres (r_i + r_i+1) / 2: ``Mint.rc`` of v1.7 / ``radial_centre = 'arithmetic'``."""
        return 0.5 * (self.ri[1:] + self.ri[:-1])

    @property
    def shape(self):
        return (self.nr, self.ntheta, self.nphi)

    @property
    def ncells(self):
        return self.nr * self.ntheta * self.nphi

    def cylindrical(self):
        """Return ``(R, z)`` in cm at the cell centres, each of shape ``(nr, ntheta)``."""
        return (self.rc[:, None] * np.sin(self.thetac)[None, :],
                self.rc[:, None] * np.cos(self.thetac)[None, :])

    def __repr__(self):
        return 'AmrGrid(nr=%d, ntheta=%d, nphi=%d, coordsystem=%d)' % (self.nr, self.ntheta, self.nphi,
                                                                      self.coordsystem)


def read_amr_grid(path='amr_grid.inp'):
    """Read a regular ``amr_grid.inp`` (``path`` may be the file or a model folder)."""
    path = find_file(path, 'amr_grid.inp')
    data = np.fromfile(path, sep=' ', dtype=np.float64)
    hdr = data[:10].astype(int)
    if hdr[0] != 1:
        raise ValueError('%s: unknown amr_grid format %d' % (path, hdr[0]))
    if hdr[1] != 0:
        raise ValueError('%s: only regular grids (grid style 0) are supported, got %d' % (path, hdr[1]))
    nr, nt, nph = hdr[7:10]
    walls = data[10:]
    if walls.size != nr + nt + nph + 3:
        raise ValueError('%s: expected %d cell walls, found %d' % (path, nr + nt + nph + 3, walls.size))
    return AmrGrid(hdr[2], walls[:nr + 1], walls[nr + 1:nr + nt + 2], walls[nr + nt + 2:])


def read_scalar_field(path, grid=None):
    """Read a RADMC-3D ASCII scalar field.

    Works for files with a species count (``dust_density.inp``, ``dust_temperature.dat``, iformat / ncells /
    nspec) and without one (``gas_temperature.inp``, iformat / ncells).

    Args:
        path (str): The file.
        grid (AmrGrid | tuple | None): The grid or its shape ``(nr, ntheta, nphi)``. If None, ``amr_grid.inp``
            is read from the same folder.

    Returns:
        np.ndarray: shape ``(nr, ntheta, nphi, nspec)`` for files with a species count, else
        ``(nr, ntheta, nphi)``.
    """
    if path.endswith(('.binp', '.bdat')):
        raise ValueError('%s: binary RADMC-3D files are not supported' % path)
    if grid is None:
        grid = read_amr_grid(os.path.dirname(os.path.abspath(path)))
    shape = grid.shape if isinstance(grid, AmrGrid) else tuple(grid)
    ncells_grid = int(np.prod(shape))
    data = np.fromfile(path, sep=' ', dtype=np.float64)
    if data.size < 2:
        raise ValueError('%s: not a RADMC-3D scalar field' % path)
    ncells = int(data[1])
    if ncells != ncells_grid:
        raise ValueError('%s: header has %d cells, the grid %s has %d' % (path, ncells, shape, ncells_grid))
    if data.size == ncells + 2:
        return data[2:].reshape(shape[::-1]).T.copy()
    nspec = int(data[2])
    if data.size != ncells * nspec + 3:
        raise ValueError('%s: expected %d values for %d species, found %d' % (path, ncells * nspec, nspec,
                                                                           data.size - 3))
    return np.moveaxis(data[3:].reshape((nspec,) + shape[::-1]), 0, -1).transpose(2, 1, 0, 3).copy()


def read_grid3d(path):
    """Read a DiskMINT grid file whose first line is its shape (e.g. ``ratio_g2d_grid.dat``)."""
    with open(path) as f:
        shape = tuple(int(v) for v in f.readline().split())
    data = np.loadtxt(path, skiprows=1, ndmin=1)
    return data.reshape(shape)


# quantity -> (file prefix, reader)
VHSE_QUANTITIES = {
    'dust_density': 'dust_density_mdust_VHSE_',
    'dust_temperature': 'dust_temperature_mdust_VHSE_',
    'dust_temperature_originalmidplane': 'dust_temperature_originalmidplane_mdust_VHSE_',
    'gas_temperature': 'gas_temperature_mdust_VHSE_',
    'ratio_g2d': 'ratio_g2d_grid_VHSE_',
}


def read_vhse_iterations(model_dir, quantity='dust_density', grid=None):
    """Read the per-iteration VHSE snapshots of one model.

    The snapshots are looked for in ``model_dir`` and ``model_dir/vhse`` (the RnD stable runner's layout).

    Args:
        model_dir (str): Model folder.
        quantity (str): One of :data:`VHSE_QUANTITIES`.
        grid (AmrGrid | None): Defaults to ``amr_grid.inp`` of ``model_dir``.

    Returns:
        dict[int, np.ndarray]: iteration -> field, sorted by iteration, with the shapes of
        :func:`read_scalar_field` (``ratio_g2d``: :func:`read_grid3d`).
    """
    if quantity not in VHSE_QUANTITIES:
        raise ValueError('quantity must be one of %s' % list(VHSE_QUANTITIES))
    prefix = VHSE_QUANTITIES[quantity]
    pattern = re.compile(re.escape(prefix) + r'(\d+)\.(dat|inp)$')
    files = {}
    for sub in ('', 'vhse'):
        for path in glob.glob(os.path.join(model_dir, sub, prefix + '*')):
            m = pattern.match(os.path.basename(path))
            if m and int(m.group(1)) not in files:
                files[int(m.group(1))] = path
    if not files:
        return {}
    if quantity != 'ratio_g2d' and grid is None:
        grid = read_amr_grid(model_dir)
    out = {}
    for i in sorted(files):
        out[i] = read_grid3d(files[i]) if quantity == 'ratio_g2d' else read_scalar_field(files[i], grid)
    return out


def flux_to(lam_um, fnu, kind='fnu', dpc=None):
    """Convert F_nu at 1 pc (erg s^-1 cm^-2 Hz^-1) to ``kind`` = 'fnu', 'jy' or 'nufnu', at ``dpc`` parsec."""
    fnu = np.asarray(fnu, dtype=float)
    if dpc is not None:
        fnu = fnu / float(dpc) ** 2
    if kind == 'fnu':
        return fnu
    if kind == 'jy':
        return fnu / 1e-23
    if kind == 'nufnu':
        return const.cc / (np.asarray(lam_um, dtype=float) * 1e-4) * fnu
    raise ValueError("kind must be 'fnu', 'jy' or 'nufnu'")


def read_sed(path='spectrum.out', kind='fnu', dpc=None):
    """Read a RADMC-3D ``spectrum.out`` (``path`` may be the file or a model folder).

    Args:
        kind (str): 'fnu' (erg s^-1 cm^-2 Hz^-1, the file's unit), 'jy' or 'nufnu' (erg s^-1 cm^-2).
        dpc (float | None): distance in pc; None keeps RADMC-3D's 1 pc.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(lam_um, flux)`` in file order (increasing wavelength for DiskMINT).
    """
    path = find_file(path, 'spectrum.out')
    data = np.fromfile(path, sep=' ', dtype=np.float64)
    iformat, nlam = int(data[0]), int(data[1])
    if iformat != 1:
        raise ValueError('%s: unknown spectrum format %d' % (path, iformat))
    body = data[2:]
    if body.size != 2 * nlam:
        raise ValueError('%s: expected %d wavelengths, found %d values' % (path, nlam, body.size))
    body = body.reshape(nlam, 2)
    return body[:, 0].copy(), flux_to(body[:, 0], body[:, 1], kind, dpc)


def read_stars(path='stars.inp', kind='fnu', dpc=None):
    """Read ``stars.inp`` (``path`` may be the file or a model folder).

    RADMC-3D stores the stellar spectrum as F_nu at 1 pc. A blackbody star (first flux value ``-Teff``) is
    expanded to its blackbody spectrum seen from 1 pc.

    Returns:
        dict: ``lam_um``, ``flux`` (per star: shape ``(nstar, nlam)``, in ``kind`` at ``dpc``), ``rstar``,
        ``mstar``, ``pos`` (cm, g, cm; one row per star).
    """
    path = find_file(path, 'stars.inp')
    data = np.fromfile(path, sep=' ', dtype=np.float64)
    iformat, nstar, nlam = int(data[0]), int(data[1]), int(data[2])
    if iformat != 2:
        raise ValueError('%s: unknown stars.inp format %d' % (path, iformat))
    k = 3
    props = data[k:k + 5 * nstar].reshape(nstar, 5)
    k += 5 * nstar
    lam = data[k:k + nlam].copy()
    k += nlam
    fnu = np.empty((nstar, nlam))
    nu = const.cc / (lam * 1e-4)
    for s in range(nstar):
        if data[k] < 0:
            teff = -data[k]
            k += 1
            bnu = 2 * const.hh * nu ** 3 / const.cc ** 2 / np.expm1(const.hh * nu / (const.kk * teff))
            fnu[s] = np.pi * bnu * (props[s, 0] / const.pc) ** 2
        else:
            fnu[s] = data[k:k + nlam]
            k += nlam
    return {'lam_um': lam, 'flux': flux_to(lam, fnu, kind, dpc), 'rstar': props[:, 0], 'mstar': props[:, 1],
            'pos': props[:, 2:5]}


def write_grid3d(array, filename):
    """
    Saves a 3D NumPy array to a .dat file, including the shape as the first line.
    
    Args:
        array (numpy.ndarray): The 3D NumPy array to save.
        filename (str): The name of the .dat file to save the array in.
    """
    # Save the shape of the array
    original_shape = array.shape

    # Reshape the 3D array to 2D
    array_2d = array.reshape(-1, array.shape[-1])

    # Open the file for writing
    with open(filename, 'w') as f:
        # Write the shape as the first line
        f.write(' '.join(map(str, original_shape)) + '\n')
        
        # Save the 2D array to the file
        np.savetxt(f, array_2d)
        
    return 1
