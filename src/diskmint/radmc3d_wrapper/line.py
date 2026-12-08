"""LTE line images of a model's chemistry result with RADMC-3D.

Ported in v1.8 from the RnD HPC runner ``radmc3d_lineRT/9-run_line_rt_grid_v2.py``, which made the C18O
images of the grid paper. The RADMC-3D model is rebuilt from the chemistry grid (``COinitgrid`` +
``COendgrid``): one spherical cell per (r, z/r) point, with theta = pi/2 - arctan(z/r), the cell walls half-way
between the points, and the upper hemisphere only (RADMC-3D mirrors it).

Changes from the RnD runner:

- **The molecule's own abundance column is used.** The RnD runner put column 4 of ``COendgrid`` (which is
  C18O for the standard networks) under the name of the requested molecule, so ``--molecule co`` or ``13co``
  gave C18O abundances with 12CO / 13CO line data. Here the column is found by name; a molecule the
  network does not give needs ``abundance_from`` and ``abundance_factor`` (an explicit scaling). The grid
  paper only used C18O, so its images are not affected.
- **Microturbulence in cm/s.** RADMC-3D reads ``microturbulence.inp`` in cm/s. The RnD runner wrote
  km/s values (0.13 * sqrt(T/30) + sqrt(alpha) * 0.13 * sqrt(T/2.02), ~0.1-1), i.e. ~1e-5 of what was
  meant, so the grid images have thermal broadening only. Here the turbulent width is
  ``sqrt(alpha) * c_s`` with c_s = sqrt(k T / (2.3 m_p)), in cm/s; RADMC-3D adds the thermal width itself.
  The default ``alpha = 0`` reproduces the grid images.
- The dust opacity file is found in the model folder (the RnD runner had ``optool_20250122_combined`` fixed),
  ``nr``/``nz`` come from the chemistry file, and the stellar mass from the model's ``_parameters.csv``.
"""

import glob
import os
import shlex
import shutil

import numpy as np

from .. import constants as const
from .image import convolve_to_beam, run_image, write_image_fits

__all__ = ['MOLECULES', 'molecule_number_density', 'write_line_inputs', 'line_image', 'line_fits_name',
           'read_saved_mstar']

MOLECULES = {
    # key: (LAMDA file stem, chemistry column, rest frequencies of J -> J-1 in Hz, J = 1, 2, 3)
    'co': ('co', 'lgX(CO)', (115.271e9, 230.538e9, 345.796e9)),
    '13co': ('13co', 'lgX(13CO)', (110.201e9, 220.399e9, 330.588e9)),
    'c18o': ('c18o', 'lgX(C18O)', (109.782e9, 219.560e9, 329.330e9)),
    'c17o': ('c17o', 'lgX(C17O)', (112.359e9, 224.714e9, 337.061e9)),
}

# the files copied from the model folder into the line work folder (as in the RnD runner)
_COPY = ('stars.inp', 'wavelength_micron.inp', 'fracs.inp', 'aave.inp', 'fracs_numb.inp')


def _molecule(molecule):
    key = molecule.lower()
    if key not in MOLECULES:
        raise ValueError('unknown molecule %r; known: %s (add an entry to MOLECULES for others)'
                         % (molecule, ', '.join(MOLECULES)))
    return key, MOLECULES[key]


def molecule_number_density(chem, molecule, abundance_from=None, abundance_factor=None):
    """Number density (cm^-3) of ``molecule`` on the chemistry grid, shape ``(nr, nz)``.

    Args:
        chem (ChemGrid): from :func:`diskmint.io.read_chemistry`.
        molecule (str): key of :data:`MOLECULES`.
        abundance_from (str | None): use this species' abundance (e.g. 'C18O') times ``abundance_factor``
            instead of the molecule's own column. Needed when the network does not give the molecule (the
            standard networks give only C18O). Isotope-selective photodissociation is then not followed.
        abundance_factor (float | None): the scaling for ``abundance_from``.
    """
    key, (_, column, _) = _molecule(molecule)
    if abundance_from is not None:
        if abundance_factor is None:
            raise ValueError('abundance_from needs abundance_factor')
        column = 'lgX(%s)' % abundance_from if not abundance_from.startswith('lgX(') else abundance_from
        factor = float(abundance_factor)
    else:
        factor = 1.0
    if column not in chem.columns:
        have = [c for c in chem.columns if c.startswith('lgX(')]
        raise KeyError('the chemistry result has no %s (it has %s); pass abundance_from=... and '
                       'abundance_factor=... to scale another species' % (column, ', '.join(have)))
    return chem['n_H[cm**-3]'] * 10.0 ** chem[column] * factor


def _write_field(path, values, header_lines):
    with open(path, 'w') as f:
        f.write(''.join('%s\n' % h for h in header_lines))
        values.ravel(order='F').tofile(f, sep='\n', format='%13.6e')
        f.write('\n')


def _find_opacity(model_dir, dust_opacity):
    if dust_opacity is not None:
        name = dust_opacity if dust_opacity.startswith('dustkappa_') else 'dustkappa_%s.inp' % dust_opacity
        path = os.path.join(model_dir, name)
        if not os.path.isfile(path):
            raise FileNotFoundError(path)
        return path
    found = sorted(glob.glob(os.path.join(model_dir, 'dustkappa_*_combined.inp')))
    if len(found) != 1:
        raise FileNotFoundError('%s: expected one dustkappa_*_combined.inp, found %d; pass dust_opacity='
                                % (model_dir, len(found)))
    return found[0]


def write_line_inputs(chem, workdir, molecule, mstar_g, *, molecule_file, model_dir=None, dust_opacity=None,
                      alpha=0.0, nphot=10000000, nthreads=1, abundance_from=None, abundance_factor=None):
    """Write the RADMC-3D inputs of an LTE line image into ``workdir``.

    Args:
        chem (ChemGrid): the chemistry result (:func:`diskmint.io.read_chemistry`).
        workdir (str): folder to write into (created).
        molecule (str): key of :data:`MOLECULES`.
        mstar_g (float): stellar mass in g (Keplerian rotation v_phi = sqrt(G M / r)).
        molecule_file (str): the LAMDA file (``molecule_<name>.inp``) to copy in.
        model_dir (str | None): model folder to copy ``stars.inp``, ``wavelength_micron.inp`` and the dust opacity
            from (default: the chemistry file's folder).
        dust_opacity (str | None): opacity name (``<ext>`` of ``dustkappa_<ext>.inp``); default: the only
            ``dustkappa_*_combined.inp`` in ``model_dir``.
        alpha (float): turbulence parameter of the microturbulent width sqrt(alpha) * c_s (0 = none).
        nphot, nthreads: ``radmc3d.inp`` settings.
        abundance_from, abundance_factor: see :func:`molecule_number_density`.

    Returns:
        str: ``workdir``.
    """
    key, (leiden, _, _) = _molecule(molecule)
    nr, nz = chem.nr, chem.nz
    model_dir = model_dir or os.path.dirname(chem.paths[0])
    os.makedirs(workdir, exist_ok=True)
    for name in _COPY:
        if os.path.isfile(os.path.join(model_dir, name)):
            shutil.copy2(os.path.join(model_dir, name), os.path.join(workdir, name))
    for old in glob.glob(os.path.join(workdir, 'dustkappa_*')):
        os.remove(old)
    opac = _find_opacity(model_dir, dust_opacity)
    shutil.copy2(opac, os.path.join(workdir, os.path.basename(opac)))
    ext = os.path.basename(opac)[len('dustkappa_'):-len('.inp')]
    shutil.copy2(molecule_file, os.path.join(workdir, 'molecule_%s.inp' % leiden))

    # grid: radii and z/r of the chemistry points are the cell centres
    rc = chem['r[cm]'][:, 0]
    thetac = np.pi / 2 - np.arctan(chem['z/r'][0, :])
    ri = (rc[:-1] + rc[1:]) / 2
    ri = np.hstack([ri[0] - (ri[1] - ri[0]) / 2, ri, ri[-1] + (ri[-1] - ri[-2]) / 2])
    thetai = (thetac[:-1] + thetac[1:]) / 2
    thetai = np.hstack([np.pi / 2, thetai, thetai[-1] - (thetai[-2] - thetai[-1]) / 2])[::-1]
    phii = np.linspace(0.0, 2.0 * np.pi, 2)
    with open(os.path.join(workdir, 'amr_grid.inp'), 'w') as f:
        f.write('1\n0\n100\n0\n1 1 0\n%d %d %d\n' % (nr, nz, 1))
        for walls in (ri, thetai, phii):
            f.write(''.join('%13.13e\n' % v for v in walls))
    ncell = nr * nz

    def rev(a):            # z/r increasing -> theta increasing (from the pole to the midplane)
        return a[:, ::-1]

    tgas = rev(chem['Tgas[K]'])
    rhodust = chem['n_H[cm**-3]'] / 2 * const.mu / chem['g2d_mass_ratio']
    _write_field(os.path.join(workdir, 'dust_density.inp'), rev(rhodust), ['1', ncell, '1'])
    _write_field(os.path.join(workdir, 'dust_temperature.dat'), rev(chem['Tdust[K]']), ['1', ncell, '1'])
    _write_field(os.path.join(workdir, 'gas_temperature.inp'), tgas, ['1', ncell])
    with open(os.path.join(workdir, 'dustopac.inp'), 'w') as f:
        f.write('2               Format number\n1               Nr of dust species\n' + '=' * 76 + '\n'
                '1               Way to read\n0               Thermal grain\n%s    Extension\n' % ext
                + '-' * 76 + '\n' + '-' * 76 + '\n')
    # velocity: Keplerian at the cell radius (as the RnD runner; thin-disk form at all heights)
    vphi = np.sqrt(const.GG * mstar_g / np.broadcast_to(rc[:, None], (nr, nz)))
    with open(os.path.join(workdir, 'gas_velocity.inp'), 'w') as f:
        f.write('1\n%d\n' % ncell)
        f.write(''.join('%13.6e %13.6e %13.6e\n' % (0.0, 0.0, vphi[ir, it]) for it in range(nz) for ir in range(nr)))
    cs = np.sqrt(const.kk * tgas / const.mu)
    vturb = np.nan_to_num(np.sqrt(alpha) * cs)
    _write_field(os.path.join(workdir, 'microturbulence.inp'), vturb, ['1', ncell])
    nmol = molecule_number_density(chem, key, abundance_from, abundance_factor)
    _write_field(os.path.join(workdir, 'numberdens_%s.inp' % leiden), rev(nmol), ['1', ncell])
    with open(os.path.join(workdir, 'lines.inp'), 'w') as f:
        f.write('1\n1\n%s  leiden    0    0    0\n' % leiden)
    with open(os.path.join(workdir, 'radmc3d.inp'), 'w') as f:
        f.write('nphot = %d\nscattering_mode_max = 0\nmodified_random_walk = 1\niranfreqmode = 1\n'
                'setthreads = %d\nistar_sphere = 1\nitempdecoup = 1\nlines_mode = 1\n' % (int(nphot), int(nthreads)))
    return workdir


def read_saved_mstar(model_dir):
    """Stellar mass (Msun): the ``mstar`` row of the model's only ``*_parameters.csv``.

    Only this row is read, so the stand-alone files the full parameter reader needs are not required.
    """
    import csv
    found = sorted(glob.glob(os.path.join(model_dir, '*_parameters.csv')))
    if len(found) != 1:
        raise FileNotFoundError('%s: expected one *_parameters.csv, found %d; pass mstar_msun'
                                % (model_dir, len(found)))
    with open(found[0], newline='') as f:
        for row in csv.reader(f):
            if row and not row[0].lstrip().startswith('#') and row[0].strip() == 'mstar':
                return float(row[1])
    raise KeyError('no mstar row in %s; pass mstar_msun' % found[0])


def line_fits_name(molecule, iline, model_name, fwhm_arcsec=None):
    """``RADMC3D_<mol>_J<i>-<i-1>_<model>[_fwhm<a>x<b>_conv].fits``, the RnD runner's names."""
    base = 'RADMC3D_%s_J%d-%d_%s' % (molecule.lower(), iline, iline - 1, model_name)
    if fwhm_arcsec is None:
        return base + '.fits'
    fx, fy = (fwhm_arcsec, fwhm_arcsec) if np.isscalar(fwhm_arcsec) else tuple(fwhm_arcsec)
    return base + ('_fwhm%.2fx%.2f' % (fx, fy)).replace('.', 'p') + '_conv.fits'


def line_image(model_dir, molecule, *, molecule_dir, outdir, iline=2, network=None, model_name=None,
               mstar_msun=None, workdir=None, dust_opacity=None, alpha=0.0, abundance_from=None,
               abundance_factor=None, widthkms=5.0, linenlam=121, incl=0.0, posang=0.0, sizeau=1000.0,
               npix=166, nphot=10000000, nthreads=1, dpc=150.0, fwhm_arcsec=(0.15, 0.15),
               coord='00h00m00s 00d00m00s', keep_unconvolved=False, keep_workdir=True, extra_args='',
               radmc3d_bin='radmc3d', skip_existing=False):
    """Line cube of one transition of a model with chemistry, as FITS (the grid runs' defaults).

    Args:
        model_dir (str): model folder with ``COinitgrid-<name>-cyl.dat``, ``COendgrid-<net>-<name>-cyl.chem``,
            ``stars.inp``, ``wavelength_micron.inp`` and ``dustkappa_*_combined.inp``.
        molecule (str): key of :data:`MOLECULES`.
        molecule_dir (str): folder with the LAMDA files ``molecule_<name>.inp``.
        outdir (str): folder for the FITS files.
        iline (int): upper level J of the J -> J-1 transition (the line number in the LAMDA file).
        network (str | None): network name in the ``COendgrid`` file (found if there is only one).
        model_name (str | None): ``chemical_save_name``; found if there is only one ``COinitgrid``.
        mstar_msun (float | None): stellar mass; default: ``mstar`` in the model's ``*_parameters.csv``.
        workdir (str | None): RADMC-3D work folder; default ``<model_dir>/output_lineRT_<mol>_J<i>-<i-1>``.
        alpha, abundance_from, abundance_factor, dust_opacity: see :func:`write_line_inputs`.
        widthkms, linenlam, incl, posang, sizeau, npix: the ``radmc3d image`` arguments.
        dpc (float): distance in pc; fwhm_arcsec: beam (None = no convolution).
        keep_unconvolved (bool): keep the Jy/pixel cube next to the convolved one.
        keep_workdir (bool): keep the work folder (``image.out`` is removed either way).

    Returns:
        str: the FITS file (convolved if ``fwhm_arcsec`` is set).
    """
    from ..io.chem import read_chemistry
    key, (leiden, _, freqs) = _molecule(molecule)
    chem = read_chemistry(model_dir, name=model_name, network=network)
    if len(chem.paths) < 2:
        raise FileNotFoundError('no COendgrid chemistry result in %s' % model_dir)
    if model_name is None:
        model_name = os.path.basename(chem.paths[0])[len('COinitgrid-'):-len('-cyl.dat')]
    raw = os.path.join(outdir, line_fits_name(key, iline, model_name))
    final = os.path.join(outdir, line_fits_name(key, iline, model_name, fwhm_arcsec))
    if skip_existing and os.path.isfile(final):
        return final
    if mstar_msun is None:
        mstar_msun = read_saved_mstar(model_dir)
    workdir = workdir or os.path.join(model_dir, 'output_lineRT_%s_J%d-%d' % (key, iline, iline - 1))
    write_line_inputs(chem, workdir, key, mstar_msun * const.ms,
                      molecule_file=os.path.join(molecule_dir, 'molecule_%s.inp' % leiden), model_dir=model_dir,
                      dust_opacity=dust_opacity, alpha=alpha, nphot=nphot, nthreads=nthreads,
                      abundance_from=abundance_from, abundance_factor=abundance_factor)
    args = ['imolspec', 1, 'iline', iline, 'widthkms', widthkms, 'linenlam', linenlam, 'incl', incl,
            'posang', posang, 'setthreads', nthreads, 'sizeau', sizeau, 'npix', npix] + shlex.split(extra_args)
    out = run_image(workdir, args, radmc3d_bin=radmc3d_bin)
    nu0 = freqs[iline - 1] if iline <= len(freqs) else None
    write_image_fits(out, raw, dpc, coord=coord, rest_frequency=nu0,
                     header={'MOLECULE': key, 'ILINE': iline, 'ALPHA': float(alpha), 'MSTAR': float(mstar_msun)})
    if fwhm_arcsec is not None:
        convolve_to_beam(raw, final, fwhm_arcsec)
        if not keep_unconvolved:
            os.remove(raw)
    os.remove(out)
    if not keep_workdir:
        shutil.rmtree(workdir, ignore_errors=True)
    return final
