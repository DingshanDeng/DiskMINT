"""SED of a finished model with ``radmc3d sed`` (or ``radmc3d spectrum loadlambda``).

Ported in v1.8 from the RnD HPC runner ``radmc3d_sed_n_cont/0-run_radmc3d_sed.py`` (with the inclination,
wavelength-list, ``nphot_spec`` and ``scattering_mode_max`` options of its later brown-dwarf copy). The
result is RADMC-3D's ``spectrum.out`` (F_nu at 1 pc); read it with :func:`diskmint.io.read_sed`.
"""

import os
import shlex
import shutil
import time

from ..errors import RADMC3DError
from .control import update_radmc3d_inp
from .runner import run_radmc3d

__all__ = ['run_sed', 'check_fresh']


def check_fresh(path, t_start):
    """Raise if ``path`` is missing or older than ``t_start``.

    RADMC-3D can stop with an ``ERROR`` message but exit status 0; an output file from an earlier run is then
    still there. A file not touched by this run is treated as a failure.
    """
    if not os.path.isfile(path):
        raise RADMC3DError('%s was not written; see the RADMC-3D output above' % path)
    if os.path.getmtime(path) < t_start - 1.0:
        raise RADMC3DError('%s was not updated by this run (stale file); see the RADMC-3D output above' % path)


def run_sed(model_dir, *, incl=None, phi=None, lambda_file=None, nphot_spec=None, setthreads=None,
            scattering_mode_max=None, extra_args='', radmc3d_bin='radmc3d', outfile=None, backup_inp=False):
    """Compute the SED of the model in ``model_dir``.

    Args:
        model_dir (str): a model folder with the RADMC-3D inputs and ``dust_temperature.dat``.
        incl, phi (float | None): viewing angles in degrees (RADMC-3D default 0 = face-on).
        lambda_file (str | None): wavelength list in ``camera_wavelength_micron.inp`` format; it is copied to
            ``camera_wavelength_micron.inp`` and ``radmc3d spectrum loadlambda`` is run. Default: ``radmc3d sed``
            on the model's own wavelength grid.
        nphot_spec, setthreads, scattering_mode_max: written to ``radmc3d.inp`` first (None = keep).
        extra_args (str): appended to the RADMC-3D command.
        radmc3d_bin (str): the RADMC-3D executable.
        outfile (str | None): copy ``spectrum.out`` here as well.
        backup_inp (bool): keep the old control file as ``radmc3d.inp.bak``.

    Returns:
        str: path of ``spectrum.out`` (or of ``outfile``).

    Raises:
        RADMC3DError: RADMC-3D fails or does not write a new ``spectrum.out``.
    """
    update_radmc3d_inp(model_dir, backup=backup_inp, nphot_spec=nphot_spec, setthreads=setthreads,
                       scattering_mode_max=scattering_mode_max)
    if lambda_file is not None:
        shutil.copy2(lambda_file, os.path.join(model_dir, 'camera_wavelength_micron.inp'))
        cmd = [radmc3d_bin, 'spectrum', 'loadlambda']
    else:
        cmd = [radmc3d_bin, 'sed']
    if incl is not None:
        cmd += ['incl', '%.6g' % incl]
    if phi is not None:
        cmd += ['phi', '%.6g' % phi]
    cmd += shlex.split(extra_args)
    t_start = time.time()
    run_radmc3d(shlex.join(cmd), cwd=model_dir)
    out = os.path.join(model_dir, 'spectrum.out')
    check_fresh(out, t_start)
    if outfile is not None:
        from .batch import atomic_copy
        atomic_copy(out, outfile)
        return outfile
    return out
