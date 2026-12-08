"""Run the chemical network again on a finished model, without RADMC-3D or VHSE.

The chemistry reads one file the physical model wrote, ``COinitgrid-<name>-cyl.dat`` (the cylindrical grid
of densities, temperatures, optical depths and the UV field), plus the model parameters. A model folder
(``data/`` while it runs, or the saved ``output/<name>/``) holds both, so the chemistry can be redone there,
e.g. with another network or another G0, or only its input files written (``inputs_only``) to run the
Fortran code elsewhere (an HPC job).

New in v1.8 (ported from the stable runner's chemistry-only and inputs-only modes).
"""

import glob
import logging
import os
import shutil

from ..io.radmc import read_stars
from ..parameters import Parameters
from . import grid as chem_grid
from . import network

logger = logging.getLogger(__name__)


class ChemistryModel:
    """The part of a ``Mint`` the chemical network reads: ``file_dir``, ``parameters`` and, only when G0 is
    computed from the stellar spectrum (``G0Hab_set = 0``), ``lam`` / ``Fnu`` (read from ``stars.inp``).
    """

    def __init__(self, file_dir, parameters):
        self.file_dir = file_dir
        self.parameters = parameters
        self.chem_bin_dir = None

    def load_spectrum(self):
        """Set ``lam`` (micron) and ``Fnu`` (at 1 pc) from ``stars.inp`` in ``file_dir``.

        ``stars.inp`` stores the spectrum with 7 significant digits, so G0 computed from it can differ from
        the original run in the last digits; pass ``G0Hab_set`` to avoid that.
        """
        stars = read_stars(os.path.join(self.file_dir, 'stars.inp'), kind='fnu')
        self.lam = stars['lam_um']
        self.Fnu = stars['flux'][0]


def read_model_parameters(model_dir, save_name=None):
    """Read the parameters saved with a model (``<name>_parameters.csv``).

    Args:
        model_dir (str): the model folder.
        save_name (str or None): the model name; None = the only ``*_parameters.csv`` in the folder.

    Returns:
        Parameters
    """
    if save_name is None:
        found = sorted(glob.glob(os.path.join(model_dir, '*_parameters.csv')))
        if len(found) != 1:
            raise FileNotFoundError('%s: expected one *_parameters.csv, found %d; pass save_name or parameters'
                                    % (model_dir, len(found)))
        filename = os.path.basename(found[0])[:-len('.csv')]
    else:
        filename = save_name + '_parameters'
        if not os.path.isfile(os.path.join(model_dir, filename + '.csv')):
            raise FileNotFoundError('%s not found in %s; pass parameters' % (filename + '.csv', model_dir))
    para = Parameters()
    para.read_parameters_from_csv(filename, directory=model_dir, extension='.csv')
    return para


def saved_g0(model_dir):
    """G0 (Habing, at the stellar surface) as the model's chemistry used it: line 2 of
    ``chemistry/data/struc/diskparameters`` (written at full precision), or None if there is no such file."""
    path = os.path.join(model_dir, 'chemistry', 'data', 'struc', 'diskparameters')
    if not os.path.isfile(path):
        return None
    with open(path) as fh:
        fh.readline()
        return float(fh.readline())


def _initgrid_path(model_dir, save_name):
    return os.path.join(model_dir, 'COinitgrid-%s-cyl.dat' % save_name)


def rerun_chemistry(model_dir, chem_code_dir='reducedRGH22', G0Hab_set=None, inputs_only=False,
                    save_name=None, parameters=None, chem_bin_dir=None, work_dir=None, overwrite=False,
                    verbose=True):
    """Run the chemical network (or only write its inputs) for an existing model.

    Args:
        model_dir (str): folder with ``COinitgrid-<name>-cyl.dat`` and ``<name>_parameters.csv``
            (``output/<name>/`` or the run folder ``data/``).
        chem_code_dir (str): network name (e.g. ``'reducedRGH22'``) or path to a network folder.
        G0Hab_set (float or None): G0 at the stellar surface (Habing); None = ``parameters.G0Hab_set``.
            When that is 0 (G0 computed from the stellar spectrum) the value the model's chemistry used is
            taken from ``chemistry/data/struc/diskparameters`` if present (exact), else computed from
            ``stars.inp`` (7 significant digits, so G0 can differ in the last digits).
        inputs_only (bool): write ``chemistry/data/{struc,chem}`` and stop (no Fortran binaries needed).
        save_name (str or None): which model in the folder (e.g. ``'GSinit_<name>'`` for the Gaussian-stage
            grid); None = ``parameters.chemical_save_name``.
        parameters (Parameters or None): None = read ``<name>_parameters.csv`` from ``model_dir``.
        chem_bin_dir (str or None): folder with ``disk_main`` / ``disk_extract``; None = search.
        work_dir (str or None): run in this folder instead (the init grid, parameters and ``stars.inp`` are
            copied there), leaving ``model_dir`` untouched.
        overwrite (bool): allow replacing an existing ``chemistry/`` and ``COendgrid-<network>-<name>-cyl.chem`` in the
            folder the chemistry runs in.
        verbose (bool): passed to :func:`diskmint.chemistry.network.run_chemistry`.

    Returns:
        str: the folder the chemistry ran in (its ``chemistry/`` subfolder holds the network files).

    Raises:
        FileNotFoundError: no init grid / parameters / network / binaries.
        FileExistsError: a chemistry result is already there and ``overwrite`` is False.
    """
    model_dir = os.path.abspath(model_dir)
    if parameters is None:
        parameters = read_model_parameters(model_dir, None if save_name is None or save_name.startswith('GSinit_')
                                           else save_name)
    para = parameters
    if save_name is not None and save_name != para.chemical_save_name:
        para.chemical_save_name = save_name     # the network files are named after chemical_save_name
    name = para.chemical_save_name
    initgrid = _initgrid_path(model_dir, name)
    if not os.path.isfile(initgrid):
        raise FileNotFoundError('%s not found: the chemistry needs the init grid written by the model run '
                                '(chemistry stage). Check save_name.' % initgrid)

    run_dir = model_dir if work_dir is None else os.path.abspath(work_dir)
    existing = [p for p in [os.path.join(run_dir, 'chemistry')]
                + glob.glob(os.path.join(run_dir, 'COendgrid-*-%s-cyl.chem' % glob.escape(name)))
                if os.path.exists(p)]
    if existing and not overwrite:
        raise FileExistsError('chemistry results already in %s (%s); pass overwrite=True or work_dir'
                              % (run_dir, ', '.join(os.path.basename(p) for p in existing)))
    if run_dir != model_dir:
        os.makedirs(run_dir, exist_ok=True)
        for fname in (os.path.basename(initgrid), 'stars.inp'):
            if os.path.isfile(os.path.join(model_dir, fname)):
                shutil.copy2(os.path.join(model_dir, fname), os.path.join(run_dir, fname))
        para.write_parameters_to_csv(name + '_parameters', directory=run_dir, extension='.csv')

    if G0Hab_set is None:
        G0Hab_set = para.G0Hab_set
        if G0Hab_set == 0.0 and saved_g0(model_dir) is not None:
            G0Hab_set = saved_g0(model_dir)
            logger.info('using G0Hab = %r from the model\'s chemistry/data/struc/diskparameters', G0Hab_set)
    chem_model = ChemistryModel(run_dir, para)
    chem_model.chem_bin_dir = chem_bin_dir
    if G0Hab_set == 0.0:
        chem_model.load_spectrum()

    start_dir = os.getcwd()
    try:
        os.chdir(run_dir)                # the network inputs are read and written relative to the model folder
        if inputs_only:
            chem_dir, _, _ = network.get_chemistry_paths(chem_code_dir, bin_dir=chem_bin_dir,
                                                         require_binaries=False)
            network.write_network_inputs(chem_model, chem_dir, G0Hab_set=G0Hab_set)
            logger.info('wrote the chemistry inputs of %s to %s', name, os.path.join(run_dir, 'chemistry'))
        else:
            network.run_chemistry(chem_model, chem_code_dir=chem_code_dir, G0Hab_set=G0Hab_set,
                                  verbose=verbose, chem_bin_dir=chem_bin_dir)
    finally:
        os.chdir(start_dir)
    return run_dir


def write_chemistry_inputs(mint, chem_code_dir=None, G0Hab_set=None):
    """For a model that just ran (``mint`` in memory, cwd-independent): write the chemistry grid and the
    network inputs into ``mint.file_dir`` without running the network.

    This is the stable runner's ``run_chemistry_input_only``: run the model with ``mint.bool_chemistry =
    False``, then call this.

    Returns:
        str: the ``chemistry/`` folder written.
    """
    para = mint.parameters
    chem_code_dir = chem_code_dir or getattr(mint, 'chem_code_dir', 'reducedRGH22')
    if G0Hab_set is None:
        G0Hab_set = para.G0Hab_set
    start_dir = os.getcwd()
    try:
        os.chdir(mint.file_dir)
        chem_grid.write_chemistry_grid(mint, save_name=para.chemical_save_name,
                                       bool_same_rc_as_radmc3d=mint.bool_same_rc_as_radmc3d)
        chem_dir, _, _ = network.get_chemistry_paths(chem_code_dir, bin_dir=getattr(mint, 'chem_bin_dir', None),
                                                     require_binaries=False)
        network.write_network_inputs(mint, chem_dir, G0Hab_set=G0Hab_set)
    finally:
        os.chdir(start_dir)
    return os.path.join(mint.file_dir, 'chemistry')
