"""Readers for the chemistry grids of a DiskMINT model.

- ``COinitgrid-<name>-cyl.dat``: the cylindrical (r, z/r) grid passed to the chemical network (density,
  temperatures, optical depths, dust), written by :func:`diskmint.disk_density.chemistry_setup`. The Gaussian-stage file is ``COinitgrid-GSinit_<name>-cyl.dat``.
- ``COendgrid-<network>-<name>-cyl.chem``: the network result on the same grid, one row per cell:
  ``r[cm] z[cm] lgX(H2) lgX(C18O)`` (DiskMINT); RnD ice networks write more columns.

Both are returned as a :class:`ChemGrid`; :func:`read_chemistry` joins them.
"""

import glob
import os
import re
import warnings

import numpy as np

__all__ = ['ChemGrid', 'read_chem_initgrid', 'read_chem_endgrid', 'read_chemistry', 'find_chem_files',
           'ENDGRID_COLUMNS']

# short names accepted by ChemGrid[...] in addition to the column names in the files
ALIASES = {
    'r': 'r[cm]', 'zr': 'z/r', 'z': 'z[cm]', 'nH': 'n_H[cm**-3]', 'Tgas': 'Tgas[K]', 'Tdust': 'Tdust[K]',
    'ndust': 'ndust[cm**-3]', 'g2d': 'g2d_mass_ratio',
}

# COendgrid column layouts, by number of columns
ENDGRID_COLUMNS = {
    4: ['r[cm]', 'z[cm]', 'lgX(H2)', 'lgX(C18O)'],
    # RnD ice networks (diskmint_utils_ices.read_model_local)
    9: ['r[cm]', 'z[cm]', 'lgX(H2)', 'lgX(C18O)', 'lgX(CO)', 'lgX(H2O)', 'lgX(JCO)', 'lgX(JCO2)', 'lgX(JH2O)'],
}


class ChemGrid:
    """Columns of a chemistry grid, each reshaped to ``(nr, nz)``.

    ``grid['Tgas[K]']`` or ``grid['Tgas']`` returns a 2-D array; ``grid.columns`` keeps the flat columns in
    file order. ``abundance('C18O')`` = 10**lgX(C18O) and ``number_density('C18O')`` = n_H * X(C18O) need the
    network columns (:func:`read_chemistry`).
    """

    def __init__(self, nr, nz, columns, paths=()):
        self.nr, self.nz = int(nr), int(nz)
        self.columns = dict(columns)
        self.paths = list(paths)
        for name, col in self.columns.items():
            if col.size != self.nr * self.nz:
                raise ValueError('column %s has %d values, expected nr*nz = %d' % (name, col.size,
                                                                                  self.nr * self.nz))

    @property
    def names(self):
        return list(self.columns)

    def _key(self, key):
        if key in self.columns:
            return key
        if key in ALIASES and ALIASES[key] in self.columns:
            return ALIASES[key]
        raise KeyError('%s (columns: %s)' % (key, ', '.join(self.columns)))

    def __getitem__(self, key):
        return self.columns[self._key(key)].reshape(self.nr, self.nz)

    def __contains__(self, key):
        try:
            self._key(key)
            return True
        except KeyError:
            return False

    @property
    def r(self):
        """Radial grid points in cm, shape ``(nr,)``."""
        return self['r[cm]'][:, 0]

    @property
    def zr(self):
        """z/r grid points, shape ``(nz,)`` (the same for every radius)."""
        return self['z/r'][0, :]

    def abundance(self, species):
        """Abundance relative to H nuclei, 10**lgX(species), shape ``(nr, nz)``."""
        return 10.0 ** self['lgX(%s)' % species]

    def number_density(self, species):
        """n_H * X(species) in cm^-3, shape ``(nr, nz)``."""
        return self['n_H[cm**-3]'] * self.abundance(species)

    def to_dataframe(self):
        """The flat columns as a pandas DataFrame (needs pandas)."""
        import pandas as pd
        return pd.DataFrame(self.columns)

    def __repr__(self):
        return 'ChemGrid(nr=%d, nz=%d, columns=%s)' % (self.nr, self.nz, self.names)


def read_chem_initgrid(path):
    """Read a ``COinitgrid-*-cyl.dat`` file into a :class:`ChemGrid`."""
    with open(path) as f:
        head = [f.readline() for _ in range(4)]
    try:
        nr = int(head[1].split('=')[1])
        nz = int(head[2].split('=')[1])
    except (IndexError, ValueError):
        raise ValueError('%s: expected "Nr=" and "Nz=" on lines 2 and 3' % path)
    names = [c.strip() for c in head[3].split(',')]
    data = np.loadtxt(path, skiprows=4, delimiter=',', ndmin=2)
    if data.shape[1] != len(names):
        raise ValueError('%s: %d column names but %d columns' % (path, len(names), data.shape[1]))
    return ChemGrid(nr, nz, {n: data[:, i].copy() for i, n in enumerate(names)}, [path])


def read_chem_endgrid(path, nr=None, nz=None, names=None):
    """Read a ``COendgrid-*.chem`` file into a :class:`ChemGrid`.

    Args:
        nr, nz: grid shape; by default nz is the number of leading rows with the first radius.
        names: column names; by default from :data:`ENDGRID_COLUMNS` by the number of columns.
    """
    data = np.loadtxt(path, ndmin=2)
    if names is None:
        names = ENDGRID_COLUMNS.get(data.shape[1])
        if names is None:
            raise ValueError('%s: %d columns, pass names=' % (path, data.shape[1]))
    if len(names) != data.shape[1]:
        raise ValueError('%s: %d names for %d columns' % (path, len(names), data.shape[1]))
    if nz is None:
        nz = int(np.argmax(data[:, 0] != data[0, 0])) or data.shape[0]
    if nr is None:
        nr = data.shape[0] // nz
    return ChemGrid(nr, nz, {n: data[:, i].copy() for i, n in enumerate(names)}, [path])


def _unique(candidates, what, folder):
    if len(candidates) == 1:
        return candidates[0]
    if not candidates:
        raise FileNotFoundError('no %s in %s' % (what, folder))
    raise ValueError('several %s in %s: %s; pass name= / network=' % (what, folder,
                                                                     ', '.join(sorted(candidates))))


def find_chem_files(model_dir, name=None, network=None, stage='final', chem_dir=None):
    """Return ``(initgrid_path, endgrid_path or None)`` of a model.

    Args:
        model_dir (str): folder with the ``COinitgrid`` file.
        name (str | None): ``chemical_save_name``; found from the files if there is only one model.
        network (str | None): network name in the ``COendgrid`` file name; found if there is only one.
        stage (str): 'final', or 'GSinit' for the Gaussian-stage grid.
        chem_dir (str | None): folder with the ``COendgrid`` file (default ``model_dir``).
    """
    if stage not in ('final', 'GSinit'):
        raise ValueError("stage must be 'final' or 'GSinit'")
    chem_dir = model_dir if chem_dir is None else chem_dir
    if name is None:
        stems = [os.path.basename(p)[len('COinitgrid-'):-len('-cyl.dat')]
                 for p in glob.glob(os.path.join(model_dir, 'COinitgrid-*-cyl.dat'))]
        name = _unique([s for s in stems if not s.startswith('GSinit_')], 'COinitgrid-<name>-cyl.dat files',
                       model_dir)
    file_name = name if stage == 'final' else 'GSinit_' + name
    init_path = os.path.join(model_dir, 'COinitgrid-%s-cyl.dat' % file_name)
    if not os.path.isfile(init_path):
        raise FileNotFoundError(init_path)
    if network is not None:
        end_path = os.path.join(chem_dir, 'COendgrid-%s-%s-cyl.chem' % (network, file_name))
        return init_path, end_path if os.path.isfile(end_path) else None
    pattern = re.compile(r'COendgrid-(.+)-' + re.escape(file_name) + r'-cyl\.chem$')
    # 'COendgrid-<net>-GSinit_<name>-cyl.chem' does not match the final stage: there the name follows '_'
    ends = [p for p in glob.glob(os.path.join(chem_dir, 'COendgrid-*-cyl.chem'))
            if pattern.match(os.path.basename(p))]
    if not ends:
        return init_path, None
    return init_path, _unique(ends, 'COendgrid-*-%s-cyl.chem files' % file_name, chem_dir)


def read_chemistry(model_dir, name=None, network=None, stage='final', chem_dir=None, endgrid_names=None):
    """Read the chemistry input grid and, if present, the network result of a model, joined.

    Replaces the RnD ``read_model`` / ``read_model_local`` helpers: the returned :class:`ChemGrid` has the
    ``COinitgrid`` columns plus the ``lgX(...)`` columns of the ``COendgrid`` file (whose ``r``/``z`` are
    checked against the input grid and stored as ``r-chem[cm]``/``z-chem[cm]``).

    Returns:
        ChemGrid
    """
    init_path, end_path = find_chem_files(model_dir, name, network, stage, chem_dir)
    grid = read_chem_initgrid(init_path)
    if end_path is None:
        return grid
    end = read_chem_endgrid(end_path, grid.nr, grid.nz, endgrid_names)
    for a, b in (('r[cm]', 'r[cm]'), ('z[cm]', 'z[cm]')):
        if a in grid.columns and not np.allclose(grid.columns[a], end.columns[b], rtol=1e-3, atol=0):
            warnings.warn('%s: %s differs from %s' % (end_path, b, init_path))
    columns = dict(grid.columns)
    columns['r-chem[cm]'] = end.columns['r[cm]']
    columns['z-chem[cm]'] = end.columns['z[cm]']
    columns.update({k: v for k, v in end.columns.items() if k not in ('r[cm]', 'z[cm]')})
    return ChemGrid(grid.nr, grid.nz, columns, [init_path, end_path])
