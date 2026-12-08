"""Images with ``radmc3d image``: reading ``image.out``, writing FITS, convolving with a Gaussian beam.

Ported in v1.8 from the RnD HPC runners ``radmc3d_sed_n_cont/1-run_radmc3d_cont.py`` (continuum) and
``radmc3d_lineRT/9-run_line_rt_grid_v2.py`` (the beam convolution of the line cubes). Changes:

- ``image.out`` with Stokes parameters (``iformat`` 3) is reshaped as RADMC-3D writes it (I Q U V per
  pixel); the FITS file has Stokes I;
- for cubes the FITS frequency axis has the real channel spacing (``CDELT3``; the continuum runner wrote 1)
  and ``RESTFRQ`` when a rest frequency is given;
- the beam may be elliptical with both pixel axes scaled separately.

Units: RADMC-3D writes erg s^-1 cm^-2 Hz^-1 ster^-1 at 1 pc; the FITS files are Jy/pixel at ``dpc``, and
Jy/beam after :func:`convolve_to_beam`. The FITS data have shape ``(nfreq, ny, nx)``.
"""

import os
import shlex
import time
from dataclasses import dataclass

import numpy as np

from .runner import run_radmc3d
from .sed import check_fresh

__all__ = ['RadmcImage', 'read_image_out', 'write_image_fits', 'convolve_to_beam', 'run_image',
           'continuum_image', 'image_tag']

PC_CM = 3.08572e18           # as in RADMC-3D's readers (radmc3dPy, simpleread)
C_CM_S = 2.99792458e10


@dataclass
class RadmcImage:
    """An ``image.out``: ``image`` in erg s^-1 cm^-2 Hz^-1 ster^-1 with shape ``(nfreq, ny, nx)``
    (``(nfreq, 4, ny, nx)`` for Stokes), pixel sizes in cm, ``wav`` in micron, ``freq`` in Hz."""
    image: np.ndarray
    nx: int
    ny: int
    sizepix_x: float
    sizepix_y: float
    wav: np.ndarray
    freq: np.ndarray
    stokes: bool = False

    @property
    def nfreq(self):
        return self.wav.size

    def jy_per_pixel(self, dpc=1.0):
        """Image in Jy/pixel at ``dpc`` parsec (Stokes I only for a Stokes image)."""
        img = self.image[:, 0] if self.stokes else self.image
        return img * (self.sizepix_x * self.sizepix_y / PC_CM ** 2 * 1e23) / dpc ** 2


def read_image_out(path='image.out'):
    """Read a RADMC-3D ASCII ``image.out`` (``path`` may be the file or its folder)."""
    if os.path.isdir(path):
        path = os.path.join(path, 'image.out')
    with open(path) as f:
        iformat = int(f.readline())
        nx, ny = (int(v) for v in f.readline().split())
        nfreq = int(f.readline())
        sx, sy = (float(v) for v in f.readline().split())
        wav = np.array([float(f.readline()) for _ in range(nfreq)])
        data = np.fromfile(f, sep=' ', dtype=np.float64)
    if iformat == 1:
        image, stokes = data.reshape(nfreq, ny, nx), False
    elif iformat == 3:
        image, stokes = np.moveaxis(data.reshape(nfreq, ny, nx, 4), 3, 1), True
    else:
        raise ValueError('%s: unknown image format %d' % (path, iformat))
    return RadmcImage(image, nx, ny, sx, sy, wav, C_CM_S / wav * 1e4, stokes)


def write_image_fits(image, fits_path, dpc, coord='', rest_frequency=None, dtype=np.float32, header=None):
    """Write ``image`` (a :class:`RadmcImage` or a path to ``image.out``) as FITS in Jy/pixel at ``dpc`` pc.

    Args:
        coord (str): stored in the ``COORD`` keyword (``CRVAL1/2`` are 0).
        rest_frequency (float | None): line rest frequency in Hz, written as ``RESTFRQ``.
        header (dict | None): extra keywords.
    """
    from astropy.io import fits
    if not isinstance(image, RadmcImage):
        image = read_image_out(image)
    cube = image.jy_per_pixel(dpc)
    nfreq, ny, nx = cube.shape
    dist = dpc * PC_CM
    hdr = fits.Header()
    hdr['BUNIT'] = 'JY/PIXEL'
    hdr['CTYPE1'], hdr['CDELT1'], hdr['CRPIX1'], hdr['CRVAL1'], hdr['CUNIT1'] = \
        'RA---TAN', -np.degrees(image.sizepix_x / dist), (nx + 1) / 2.0, 0.0, 'deg'
    hdr['CTYPE2'], hdr['CDELT2'], hdr['CRPIX2'], hdr['CRVAL2'], hdr['CUNIT2'] = \
        'DEC--TAN', np.degrees(image.sizepix_y / dist), (ny + 1) / 2.0, 0.0, 'deg'
    dnu = float(image.freq[1] - image.freq[0]) if nfreq > 1 else 1.0
    hdr['CTYPE3'], hdr['CDELT3'], hdr['CRPIX3'], hdr['CRVAL3'], hdr['CUNIT3'] = \
        'FREQ', dnu, 1.0, float(image.freq[0]), 'Hz'
    if rest_frequency is not None:
        hdr['RESTFRQ'] = float(rest_frequency)
    hdr['WAVELEN'] = (float(image.wav[0]), 'micron, first channel')
    hdr['DPC'] = float(dpc)
    hdr['COORD'] = coord
    for k, v in (header or {}).items():
        hdr[k] = v
    os.makedirs(os.path.dirname(os.path.abspath(fits_path)), exist_ok=True)
    fits.PrimaryHDU(cube.astype(dtype), header=hdr).writeto(fits_path, overwrite=True)
    return fits_path


def convolve_to_beam(fits_in, fits_out, fwhm_arcsec, dtype=np.float32):
    """Convolve a Jy/pixel FITS image or cube with a Gaussian beam and write it in Jy/beam.

    Args:
        fwhm_arcsec (float | tuple): beam FWHM (major, minor) in arcsec, along x and y; position angle 0.

    The kernel is normalised, so the flux per pixel is kept; multiplying by beam area / pixel area gives Jy/beam
    (beam area = pi * bmaj * bmin / (4 ln 2)).
    """
    from astropy.convolution import Gaussian2DKernel, convolve_fft
    from astropy.io import fits
    fx, fy = (fwhm_arcsec, fwhm_arcsec) if np.isscalar(fwhm_arcsec) else tuple(fwhm_arcsec)
    with fits.open(fits_in) as hdul:
        hdr = hdul[0].header.copy()
        data = np.asarray(hdul[0].data, dtype=np.float64)
    squeeze = data.ndim == 2
    if squeeze:
        data = data[np.newaxis]
    pix_x, pix_y = abs(hdr['CDELT1']) * 3600.0, abs(hdr['CDELT2']) * 3600.0
    to_sigma = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    kernel = Gaussian2DKernel(x_stddev=fx * to_sigma / pix_x, y_stddev=fy * to_sigma / pix_y)
    out = np.empty_like(data)
    for k in range(data.shape[0]):
        out[k] = convolve_fft(data[k], kernel, allow_huge=True)
    out *= (np.pi * fx * fy / (4.0 * np.log(2.0))) / (pix_x * pix_y)
    hdr['BMAJ'], hdr['BMIN'], hdr['BPA'], hdr['BUNIT'] = fx / 3600.0, fy / 3600.0, 0.0, 'JY/BEAM'
    fits.PrimaryHDU((out[0] if squeeze else out).astype(dtype), header=hdr).writeto(fits_out, overwrite=True)
    return fits_out


def run_image(model_dir, args, radmc3d_bin='radmc3d'):
    """Run ``radmc3d image <args>`` in ``model_dir``; return the path of the new ``image.out``.

    Args:
        args (list[str] | str): the RADMC-3D arguments after ``image``.
    """
    if isinstance(args, str):
        args = shlex.split(args)
    t_start = time.time()
    run_radmc3d(shlex.join([radmc3d_bin, 'image'] + [str(a) for a in args]), cwd=model_dir)
    out = os.path.join(model_dir, 'image.out')
    check_fresh(out, t_start)
    return out


def image_tag(prefix, lam_um):
    """File tag of a continuum image, as the RnD runner named them: ``cont_image_1254p00``."""
    return ('%s_image_%.2f' % (prefix, lam_um)).replace('.', 'p', 1)


def continuum_image(model_dir, lam_um, *, outdir, model_name=None, incl=0.0, phi=0.0, posang=0.0, npix=900,
                    sizeau=1900.0, dpc=150.0, fwhm_arcsec=None, coord='', prefix='cont', nphot_scat=None,
                    setthreads=None, scattering_mode_max=None, extra_args='', radmc3d_bin='radmc3d',
                    keep_imageout=False, skip_existing=False):
    """Continuum image(s) of a model at the wavelength(s) ``lam_um`` (micron), as FITS.

    For each wavelength writes ``<outdir>/<tag>_<model_name>.fits`` (Jy/pixel) and, with ``fwhm_arcsec``,
    ``<tag>_<model_name>_conv.fits`` (Jy/beam), with ``tag`` from :func:`image_tag`.
    Defaults are those of the grid runs (Band 6 / 7 at 150 pc, 0.15" beam passed by the job scripts).

    Returns:
        list[str]: the FITS files written (or found, with ``skip_existing``).
    """
    from .batch import atomic_copy
    from .control import update_radmc3d_inp
    model_name = model_name or os.path.basename(os.path.normpath(model_dir))
    update_radmc3d_inp(model_dir, nphot_scat=nphot_scat, setthreads=setthreads,
                       scattering_mode_max=scattering_mode_max)
    written = []
    for lam in np.atleast_1d(lam_um):
        tag = image_tag(prefix, float(lam))
        raw = os.path.join(outdir, '%s_%s.fits' % (tag, model_name))
        conv = os.path.join(outdir, '%s_%s_conv.fits' % (tag, model_name))
        wanted = [raw] + ([conv] if fwhm_arcsec is not None else [])
        if skip_existing and all(os.path.isfile(p) for p in wanted):
            written += wanted
            continue
        args = ['lambda', '%.6g' % lam, 'incl', '%.6g' % incl, 'phi', '%.6g' % phi, 'posang', '%.6g' % posang,
                'npix', str(int(npix)), 'sizeau', '%.6g' % sizeau] + shlex.split(extra_args)
        out = run_image(model_dir, args, radmc3d_bin=radmc3d_bin)
        if keep_imageout:
            atomic_copy(out, os.path.join(outdir, '%s_%s.out' % (tag, model_name)))
        write_image_fits(out, raw, dpc, coord=coord)
        if fwhm_arcsec is not None:
            convolve_to_beam(raw, conv, fwhm_arcsec)
        written += wanted
    return written
