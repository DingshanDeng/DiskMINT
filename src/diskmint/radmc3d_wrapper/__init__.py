"""Talking to RADMC-3D.

- :mod:`diskmint.radmc3d_wrapper.inputs`: write the RADMC-3D input files;
- :mod:`diskmint.radmc3d_wrapper.runner`: ``run_radmc3d`` (subprocess, exit status checked);
- :mod:`diskmint.radmc3d_wrapper._radmc3dpy`: the vendored radmc3dPy grid/data classes (was ``diskmint.modelgrid``);
- post-processing of finished models (v1.8): :mod:`~diskmint.radmc3d_wrapper.sed` (``radmc3d sed``),
  :mod:`~diskmint.radmc3d_wrapper.image` (``image.out`` -> FITS, beam convolution, continuum images),
  :mod:`~diskmint.radmc3d_wrapper.line` (LTE line cubes from the chemistry result),
  :mod:`~diskmint.radmc3d_wrapper.control` (edit ``radmc3d.inp``) and
  :mod:`~diskmint.radmc3d_wrapper.batch` (choose model folders for SLURM arrays).
  The ``diskmint sed | cont | line`` commands run them.
"""
