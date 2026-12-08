"""Choosing model folders for batch post-processing (SED, continuum and line images) on a cluster.

One SLURM array task handles one model: the task id picks a line of a list file (or of the folders found
under a base folder). See ``examples/example_diskmint_hpc/`` and the ``diskmint sed | cont | line`` commands.
"""

import contextlib
import fnmatch
import os
import shutil

__all__ = ['RADMC3D_INPUT_PATTERNS', 'find_model_dirs', 'read_listfile', 'select_task', 'is_model_dir',
           'atomic_copy', 'staged_copy']

# the files ``radmc3d sed`` / ``image`` read (copied when a model is staged to node-local scratch)
RADMC3D_INPUT_PATTERNS = (
    'radmc3d.inp', 'stars.inp', 'amr_grid.inp', 'amr_grid.binp', 'wavelength_micron.inp',
    'camera_wavelength_micron.inp', 'dust_density.inp', 'dust_density.binp', 'dust_temperature.dat',
    'dust_temperature.bdat', 'dustopac.inp', 'dustkappa_*.inp', 'dustkapscatmat_*.inp', 'gas_temperature.inp',
    'external_source.inp',
)

_REQUIRED = {
    'sed': ('radmc3d.inp', 'stars.inp', ('amr_grid.inp', 'amr_grid.binp'),
            ('dust_temperature.dat', 'dust_temperature.bdat')),
    'image': ('radmc3d.inp', ('amr_grid.inp', 'amr_grid.binp'), ('dust_temperature.dat', 'dust_temperature.bdat')),
    'line': ('COinitgrid-*-cyl.dat', 'COendgrid-*-cyl.chem', 'dustkappa_*.inp', 'stars.inp'),
}


def _exists(folder, pattern):
    if any(c in pattern for c in '*?['):
        return any(fnmatch.fnmatch(n, pattern) for n in os.listdir(folder))
    return os.path.exists(os.path.join(folder, pattern))


def is_model_dir(path, kind='sed'):
    """True if ``path`` holds what ``kind`` ('sed', 'image' or 'line') needs.

    A tuple in the requirement list means "one of these".
    """
    if not os.path.isdir(path):
        return False
    for req in _REQUIRED[kind]:
        options = req if isinstance(req, tuple) else (req,)
        if not any(_exists(path, p) for p in options):
            return False
    return True


def find_model_dirs(base, pattern=None, kind='sed'):
    """Model folders under ``base``, sorted, that pass :func:`is_model_dir`.

    Args:
        base (str): folder to search.
        pattern (str | None): glob relative to ``base``; default: both ``diskmintmodel*`` and
            ``**/output/diskmintmodel*``.
        kind (str): what the folders must support ('sed', 'image', 'line').
    """
    import glob
    patterns = [pattern] if pattern else ['diskmintmodel*', os.path.join('**', 'output', 'diskmintmodel*')]
    seen, out = set(), []
    for pat in patterns:
        for p in sorted(glob.glob(os.path.join(base, pat), recursive=True)):
            real = os.path.realpath(p)
            if real not in seen and is_model_dir(p, kind):
                seen.add(real)
                out.append(p)
    return out


def read_listfile(path):
    """Model folders listed in ``path``, one per line (blank lines and ``#`` comments skipped)."""
    with open(path) as f:
        return [line.strip() for line in f if line.strip() and not line.lstrip().startswith('#')]


def select_task(paths, task_id=None):
    """All ``paths``, or only ``paths[task_id]`` (0-based, e.g. ``$SLURM_ARRAY_TASK_ID``)."""
    if task_id is None:
        return list(paths)
    if not 0 <= task_id < len(paths):
        raise IndexError('task id %d out of range [0, %d)' % (task_id, len(paths)))
    return [paths[task_id]]


def atomic_copy(src, dst):
    """Copy ``src`` to ``dst`` through a temporary file, so a killed job leaves no half-written ``dst``."""
    os.makedirs(os.path.dirname(os.path.abspath(dst)), exist_ok=True)
    tmp = '%s.tmp.%d' % (dst, os.getpid())
    shutil.copy2(src, tmp)
    os.replace(tmp, dst)


@contextlib.contextmanager
def staged_copy(model_dir, scratch_root=None, patterns=RADMC3D_INPUT_PATTERNS, tag='diskmint'):
    """Copy the RADMC-3D input files of ``model_dir`` to node-local scratch; yield the copy; remove it after.

    Only files matching ``patterns`` are copied (not the VHSE iterations or chemistry folders).
    ``scratch_root`` defaults to ``$SLURM_TMPDIR``, then ``$TMPDIR``, then ``/tmp``. The folder name has the
    SLURM job and task ids, so array tasks on one node do not collide.
    """
    if scratch_root is None:
        scratch_root = os.environ.get('SLURM_TMPDIR') or os.environ.get('TMPDIR') or '/tmp'
    job = os.environ.get('SLURM_JOB_ID', 'pid%d' % os.getpid())
    task = os.environ.get('SLURM_ARRAY_TASK_ID', 'na')
    base = os.path.join(scratch_root, '%s_%s_%s' % (tag, job, task))
    stage = os.path.join(base, os.path.basename(os.path.normpath(model_dir)))
    shutil.rmtree(base, ignore_errors=True)
    os.makedirs(stage)
    try:
        for name in os.listdir(model_dir):
            src = os.path.join(model_dir, name)
            if os.path.isfile(src) and any(fnmatch.fnmatch(name, p) for p in patterns):
                shutil.copy2(src, os.path.join(stage, name))
        yield stage
    finally:
        shutil.rmtree(base, ignore_errors=True)
