"""Build RADMC-3D dust opacity files (``dustkappa_<name>_<i>.inp``) with optool.

optool (Dominik, Min & Tazaki 2021, https://github.com/cdominik/optool) is an external program that
users install themselves (MIT license); DiskMINT does not include any optool code, it only builds the
command line and runs the ``optool`` executable. It is found via the ``exe`` argument, then the
``DISKMINT_OPTOOL`` environment variable, then ``PATH``. Papers using these opacities should cite optool
(Dominik, Min & Tazaki 2021, ascl:2104.010) and the optical-constant references it lists.

One file is made per grain-size bin, with the same bin edges DiskMINT uses for the dust populations
(``np.logspace(log10(amin), log10(amax), nr + 1)``), so the opacities match the ``fracs.inp`` /
``aave.inp`` / ``ndsd.inp`` that :meth:`diskmint.model.Mint.setup_dust_info` computes. Optionally one more
file, ``dustkappa_<name>_combined.inp``, covers the whole size range.

All sizes and wavelengths passed to these functions are in **cm** (the DiskMINT convention); they are
converted to micron for optool.

Ported from the RnD ``wrapper_optool_opac`` with these changes:

- runs optool with :mod:`subprocess` in a temporary folder, checks its exit status and output, and
  raises :class:`diskmint.errors.OptoolError` instead of continuing silently;
- bin edges are passed with 8 significant digits. The RnD wrapper used ``%.2f`` micron, which rounds
  small bin edges (0.0158 -> 0.02 um, anything below 0.005 um -> 0.00). ``legacy_rounding=True``
  reproduces the old commands exactly (e.g. to regenerate files made with it);
- optional ice mantles: ``mantles=[('h2o-w', 0.1), ('co2-w', 0.05)]`` gives one ``-m KEY FRAC`` per
  material. (A single ``-m`` followed by several materials puts all but the first into the core.)
"""

import logging
import os
import shutil
import subprocess
import tempfile

import numpy as np

from ..errors import OptoolError

logger = logging.getLogger(__name__)

#: DIANA standard dust (Woitke et al. 2016): core materials and mass fractions, porosity.
DIANA_MATERIALS = (('pyr-mg70', 0.87), ('c', 0.13))
DIANA_POROSITY = 0.25

_UM_PER_CM = 1e4


def find_optool(exe=None):
    """Path of the optool executable (``exe``, else ``$DISKMINT_OPTOOL``, else ``optool`` on PATH)."""
    candidate = exe or os.environ.get('DISKMINT_OPTOOL') or 'optool'
    path = shutil.which(candidate)
    if path is None:
        raise OptoolError(
            f"optool not found ({candidate!r}). Install it (https://github.com/cdominik/optool) and put it "
            "on PATH, or set DISKMINT_OPTOOL to the executable.")
    return path


def optool_version(exe=None):
    """The version line printed by ``optool --version`` (e.g. 'OpTool version 2.0.2, December 2026, ...')."""
    exe = find_optool(exe)
    with tempfile.TemporaryDirectory(prefix='diskmint_optool_') as tmp:
        try:
            proc = subprocess.run([exe, '--version'], cwd=tmp, capture_output=True, text=True, timeout=60)
        except (OSError, subprocess.TimeoutExpired) as e:
            raise OptoolError(f"could not run {exe} --version: {e}") from e
    for line in (proc.stdout + proc.stderr).splitlines():
        if 'version' in line.lower():
            return line.strip()
    return 'unknown'


def size_bin_edges(amin, amax, nr):
    """Edges (cm) of ``nr`` logarithmic size bins, as used by ``Mint.setup_dust_info``."""
    return np.logspace(np.log10(amin), np.log10(amax), int(nr) + 1)


def _fmt(x, legacy):
    return '%.2f' % x if legacy else '%.8g' % x


def optool_args(amin, amax, pla, lmin, lmax, nlam, materials=DIANA_MATERIALS, porosity=DIANA_POROSITY,
                mantles=(), method='mie', legacy_rounding=False):
    """optool arguments (without the executable) for one size range.

    Args:
        amin, amax (float): grain size range in cm.
        pla (float): power-law slope of the size distribution, n(a) ~ a**-pla.
        lmin, lmax (float): wavelength range in cm; nlam (int) wavelengths, log-spaced.
            ``lmin`` may instead be the path of an optool wavelength file (then lmax/nlam are ignored).
        materials: core materials, ``[(key_or_file, mass_fraction), ...]``.
        porosity (float): porosity (0-1).
        mantles: mantle materials, ``[(key_or_file, mass_fraction), ...]``; may be empty.
        method (str): ``'mie'`` (-mie), ``'dhs'`` (optool default DHS) or ``'mmf'`` (-mmf).
        legacy_rounding (bool): format sizes/wavelengths as ``%.2f`` micron like the RnD wrapper.

    Returns:
        list of str. Mass fractions are passed on as given; optool rescales all of them to sum to 1.
    """
    args = []
    for key, frac in materials:
        args += [str(key), '%.2f' % frac if legacy_rounding else '%.8g' % frac]
    for key, frac in mantles:
        args += ['-m', str(key), '%.8g' % frac]
    args += ['-p', '%.2f' % porosity if legacy_rounding else '%.8g' % porosity]
    args += ['-a', _fmt(amin * _UM_PER_CM, legacy_rounding), _fmt(amax * _UM_PER_CM, legacy_rounding),
             '%.2f' % pla if legacy_rounding else '%.8g' % pla]
    if isinstance(lmin, str):
        args += ['-l', lmin]
    else:
        args += ['-l', _fmt(lmin * _UM_PER_CM, legacy_rounding), _fmt(lmax * _UM_PER_CM, legacy_rounding),
                 '%d' % int(nlam)]
    method = method.lower()
    if method == 'mie':
        args.append('-mie')
    elif method == 'mmf':
        args.append('-mmf')
    elif method != 'dhs':
        raise ValueError(f"method must be 'mie', 'dhs' or 'mmf', not {method!r}")
    args.append('-radmc')
    return args


def run_optool(args, out_file, exe=None):
    """Run optool with ``args`` in a temporary folder and move its ``dustkappa.inp`` to ``out_file``.

    Raises:
        OptoolError: optool missing, non-zero exit, or no ``dustkappa.inp`` written.
    """
    exe = find_optool(exe)
    with tempfile.TemporaryDirectory(prefix='diskmint_optool_') as tmp:
        cmd = [exe] + list(args)
        try:
            proc = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True)
        except OSError as e:
            raise OptoolError(f"could not start optool: {e}") from e
        produced = os.path.join(tmp, 'dustkappa.inp')
        if proc.returncode != 0 or not os.path.isfile(produced):
            tail = '\n'.join((proc.stdout + proc.stderr).strip().splitlines()[-15:])
            raise OptoolError(f"optool failed (exit {proc.returncode}) for: {' '.join(cmd)}\n{tail}")
        os.makedirs(os.path.dirname(os.path.abspath(out_file)), exist_ok=True)
        shutil.move(produced, out_file)
    logger.info('optool: wrote %s', out_file)
    return out_file


def make_dust_opacities(out_dir, name, amin, amax, nr, pla=3.5, lmin=1e-6, lmax=10.0, nlam=500,
                        materials=DIANA_MATERIALS, porosity=DIANA_POROSITY, mantles=(), method='mie',
                        combined=True, legacy_rounding=False, exe=None):
    """Write ``dustkappa_<name>_<i>.inp`` for ``nr`` size bins (and ``_combined``) into ``out_dir``.

    Sizes/wavelengths in cm (see :func:`optool_args` for the other arguments). The defaults are the
    DIANA standard opacities on 0.01-1e5 micron, as in the RnD wrapper.

    Also writes ``optool_<name>.log`` with the optool version and every command. The version matters:
    optool 2.0.2 (2026) changed the Mie terms for very small spheres, so for grains below ~0.3 micron
    its opacities differ from optool 1.9.x (scattering by up to ~50 %, absorption by up to ~8 %).

    Returns:
        list of the files written (bins in order, then the combined file).
    """
    edges = size_bin_edges(amin, amax, nr)
    common = dict(pla=pla, lmin=lmin, lmax=lmax, nlam=nlam, materials=materials, porosity=porosity,
                  mantles=mantles, method=method, legacy_rounding=legacy_rounding)
    ranges = [(edges[i], edges[i + 1], f'dustkappa_{name}_{i}.inp') for i in range(len(edges) - 1)]
    if combined:
        ranges.append((edges[0], edges[-1], f'dustkappa_{name}_combined.inp'))
    exe = find_optool(exe)
    version = optool_version(exe)
    logger.info('building %d opacity files for %r with %s', len(ranges), name, version)
    written, commands = [], []
    for a0, a1, fname in ranges:
        args = optool_args(a0, a1, **common)
        written.append(run_optool(args, os.path.join(out_dir, fname), exe=exe))
        commands.append(f"{fname}: optool {' '.join(args)}")
    with open(os.path.join(out_dir, f'optool_{name}.log'), 'w') as fh:
        fh.write(f"# dust opacities built by diskmint.dust_properties.optool\n# {version}\n")
        fh.write('\n'.join(commands) + '\n')
    return written


def make_opacities_for_parameters(para, out_dir, **options):
    """Build the opacity files of every dust population in use (``para.dust_populations()``).

    Uses ``amin_*``, ``amax_*``, ``nr_dust_*``, ``dustopacname_*`` and ``pla_dustsize`` from ``para``;
    ``options`` go to :func:`make_dust_opacities` (wavelength grid, materials, mantles, ...).
    """
    written = []
    for pop in para.dust_populations():
        written += make_dust_opacities(out_dir, pop['name'], pop['amin'], pop['amax'], pop['nr'],
                                       pla=para.pla_dustsize, **options)
    return written
