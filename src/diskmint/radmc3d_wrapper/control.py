"""Reading and editing the RADMC-3D control file ``radmc3d.inp`` of a finished model.

Ported in v1.8 from the RnD HPC runners (``radmc3d_sed_n_cont/``, with the ``nphot_spec`` / ``nphot_scat`` /
``scattering_mode_max`` options of the later copy used for the brown-dwarf disks).

Which photon number is used where (RADMC-3D):

- ``nphot``: thermal Monte Carlo (``radmc3d mctherm``) only;
- ``nphot_spec``: scattering Monte Carlo of ``radmc3d sed`` / ``spectrum``, photons per wavelength
  (RADMC-3D default 1e4; that gives a noisy SED where scattering matters);
- ``nphot_scat``: scattering Monte Carlo of ``radmc3d image``.

Scattering only enters the SED and images if ``scattering_mode_max`` > 0. DiskMINT writes
``scattering_mode_max = 0`` when it builds a model, so the grid SEDs and images were computed without scattering.
"""

import os
import shutil

__all__ = ['PREFERRED_ORDER', 'read_radmc3d_inp', 'write_radmc3d_inp', 'update_radmc3d_inp']

# keys written first, in this order (the order DiskMINT writes); the others follow sorted
PREFERRED_ORDER = ('nphot', 'nphot_spec', 'nphot_scat', 'scattering_mode_max', 'iranfreqmode', 'setthreads',
                   'modified_random_walk', 'istar_sphere', 'itempdecoup', 'iseed')


def _inp_path(path):
    return os.path.join(path, 'radmc3d.inp') if os.path.isdir(path) else path


def read_radmc3d_inp(path):
    """Read ``key = value`` lines of ``radmc3d.inp`` (blank lines and ``#`` comments ignored).

    Args:
        path (str): the file, or the model folder that holds it.

    Returns:
        dict[str, str]: the settings, as text, in file order.
    """
    path = _inp_path(path)
    if not os.path.isfile(path):
        raise FileNotFoundError('missing radmc3d.inp: %s' % path)
    params = {}
    with open(path) as f:
        for raw in f:
            line = raw.split('#', 1)[0].strip()
            if '=' not in line:
                continue
            key, value = line.split('=', 1)
            params[key.strip()] = value.strip()
    return params


def write_radmc3d_inp(path, params, order=PREFERRED_ORDER):
    """Write ``params`` as ``key = value`` lines: keys in ``order`` first, then the rest sorted."""
    path = _inp_path(path)
    keys = [k for k in order if k in params] + sorted(k for k in params if k not in order)
    with open(path, 'w') as f:
        f.write(''.join('%s = %s\n' % (k, params[k]) for k in keys))


def _dustopac_input_styles(model_dir):
    """Input style of every species in ``dustopac.inp`` (1 = dustkappa, 10 = dustkapscatmat)."""
    path = os.path.join(model_dir, 'dustopac.inp')
    if not os.path.isfile(path):
        return []
    words = [line.split()[0] for line in open(path) if line.strip() and not line.startswith(('-', '='))]
    nspec = int(words[1])
    return [int(words[2 + 3 * i]) for i in range(nspec)]


def update_radmc3d_inp(model_dir, backup=False, **settings):
    """Override settings in ``model_dir/radmc3d.inp`` (the other lines are kept).

    Args:
        model_dir (str): the model folder.
        backup (bool): copy the old file to ``radmc3d.inp.bak`` first.
        **settings: e.g. ``nphot_spec=1e7, setthreads=4, scattering_mode_max=1``; ``None`` values are skipped.
            Numbers that are whole are written as integers (``1e7`` -> ``10000000``).

    Returns:
        dict[str, str]: the settings now in the file.

    Raises:
        ValueError: ``scattering_mode_max`` >= 5 (full scattering matrix) when ``dustopac.inp`` does not use
            input style 10 for every species. Mode 5 needs ``dustkapscatmat_*.inp`` files (optool ``-s``) and
            a grid with both hemispheres; DiskMINT does not prepare those.
    """
    params = read_radmc3d_inp(model_dir)
    for key, value in settings.items():
        if value is None:
            continue
        if isinstance(value, float) and value.is_integer():
            value = int(value)
        params[key] = str(value)
    smax = settings.get('scattering_mode_max')
    if smax is not None and int(smax) >= 5:
        styles = _dustopac_input_styles(model_dir)
        if not styles or any(s != 10 for s in styles):
            raise ValueError('scattering_mode_max = %d needs dustopac.inp with input style 10 '
                             '(dustkapscatmat_*.inp) for every species; found %s in %s'
                             % (int(smax), styles, model_dir))
    if backup:
        shutil.copy2(_inp_path(model_dir), _inp_path(model_dir) + '.bak')
    write_radmc3d_inp(model_dir, params)
    return params
