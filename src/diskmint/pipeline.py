#!/usr/bin/env python
# -*- coding: utf-8 -*-
# author: Dingshan Deng @ University of Arizona
# contact: dingshandeng@arizona.edu
# created: 05/18/2023
# Part of DiskMINT; the package version is set in pyproject.toml
# (available as diskmint.__version__).
"""Run a DiskMINT model as a sequence of named stages.

``run_model(mint)`` does what ``execute.runmodel`` did in v1.7 (same order of operations, files and log
messages); each stage is now its own function, so a run can stop after any stage (``stop_after``) and the
stages can be tested on their own:

=====================  ==============================================================================
stage                  what it does
=====================  ==============================================================================
``dust_inputs``        optool opacities (opt-in), fracs / aave / ndsd (computed or read)
``initial_model``      remove old outputs; write the RADMC-3D inputs and run the first mctherm, or copy
                       the files of a previous run (``mint.bool_startover = False``)
``sed_gaussian``       SED of the initial Gaussian disk (only without VHSE)
``chemistry_gaussian`` chemistry grid of the initial Gaussian disk (``GSinit_`` files)
``vhse``               the VHSE loop: settle -> mctherm -> solve_vhse -> :class:`VHSEConvergence`
``settling``           dust settling without VHSE
``experimental``       fragmentation / radial drift, inner rim (only when their flags are on)
``sed``                final SED
``chemistry``          chemistry grid + chemical network
``save``               copy the model to ``<chemical_save_dir>/<chemical_save_name>/``
=====================  ==============================================================================

The v1.7 name ``diskmint.execute.runmodel`` still works (it is :func:`run_model`).
"""

import datetime
import glob
import logging
import os
import shutil

import numpy as np

from .chemistry import grid as chem_grid
from .chemistry import network
from .density import vertical_structure
from .experimental import inner_rim
from .io import model_dir as io_model_dir
from .radmc3d_wrapper import _radmc3dpy
from .radmc3d_wrapper import inputs
from .radmc3d_wrapper import runner
from .thermal import dust_temperature
from .thermal import gas_temperature

logger = logging.getLogger(__name__)

STAGES = ('dust_inputs', 'initial_model', 'sed_gaussian', 'chemistry_gaussian', 'vhse', 'settling',
          'experimental', 'sed', 'chemistry', 'save')


# --------------------------------------------------------------------------
# file helpers (replace the old os.system rm/cp/mv calls, which ignored errors)
# --------------------------------------------------------------------------

def _remove(patterns):
    """Delete files matching any of the glob patterns (missing files are fine)."""
    for pattern in patterns:
        for path in glob.glob(pattern):
            if os.path.isfile(path) or os.path.islink(path):
                os.remove(path)


def _copy(src, dst, required=False):
    """Copy a file. A missing source raises if *required*, else is logged and skipped."""
    if not os.path.isfile(src):
        if required:
            raise FileNotFoundError(f"{src} not found in {os.getcwd()}")
        logger.info(f"{src} does not exist; not copied to {dst}")
        return False
    shutil.copyfile(src, dst)
    return True


def _move(src, dst, required=True):
    """Rename a file. A missing source raises if *required*, else warns and skips."""
    if not os.path.isfile(src):
        if required:
            raise FileNotFoundError(f"{src} not found in {os.getcwd()}; the previous step did not write it")
        logger.warning(f"{src} not found; {dst} is not updated")
        return False
    os.replace(src, dst)
    return True


class VHSEConvergence:
    """When to stop the VHSE iterations (the tests ``runmodel`` did inline in v1.7, same numbers).

    After each iteration the pipeline passes the relative change of the gas density, delta_rho/rho;
    :meth:`update` decides:

    - iterations 0 and 1 start from the arbitrary Gaussian disk and never count;
    - mean(delta_rho/rho) < 1e-20 (density did not change: something went wrong): repeat the iteration, at
      most ``n_loops`` times, then give up (``status = 'gave_up'``);
    - max(delta_rho/rho) < ``criterion``: converged (``'converged'``);
    - mean and max both >= the previous iteration's * (1 + ``stagnation_tol``): stop, the run will not
      converge further (``'stagnated'``);
    - otherwise remember this iteration's values and continue.

    :meth:`check_max_loops` stops after ``n_loops`` iterations (``'max_loops'``), and :meth:`final_proceed`
    says whether the run goes on to the SED and chemistry. With ``run_all_iterations`` only the loop count
    stops the iterations.

    Attributes:
        done (bool): stop iterating.
        status (str): 'running', 'converged', 'stagnated', 'gave_up' or 'max_loops'.
        proceed (bool): continue with the rest of the run.
    """

    def __init__(self, n_loops, criterion=0.05, stagnation_tol=0.0, run_all_iterations=False, proceed=True):
        self.n_loops = n_loops
        self.nr_redundant_itr = int(n_loops / 1.0)  # the maximum number of redundant iterations
        self.criterion = criterion                  # 0.1 and 0.05 tried in the past
        self.stagnation_tol = stagnation_tol
        self.run_all_iterations = run_all_iterations
        self.proceed = proceed
        self.i_redundant_iter = 0
        self.prev_max = np.inf
        self.prev_mean = np.inf
        self.done = False
        self.status = 'running'

    def update(self, i_iter, difference_test, difference_test_mean_t, difference_test_max_t):
        """Judge iteration ``i_iter`` from its delta_rho/rho array and that array's mean and max.

        Returns:
            int: the iteration number to continue from (``i_iter - 1`` when this iteration is repeated).
        """
        if not self.run_all_iterations:
            if i_iter <= 1:
                logger.info('finished the %i iteration for VHSE from an arbitrary gaussian distribution; now move on.'%(i_iter))

                # here we make sure the max differences are still inf since the first iteration should not count.
                self.prev_max = np.inf
                self.prev_mean = np.inf

            elif np.nanmean(difference_test) < 1e-20:
                logger.info('the new density seem to be identical to the previous iteration')

                if self.i_redundant_iter < self.nr_redundant_itr:
                    logger.warning('something wrong in this iteration, repeat this iteration #%i'%(i_iter))

                    i_iter = int(i_iter - 1)
                    self.i_redundant_iter = int(self.i_redundant_iter + 1)

                    logger.info('this will be the the #%i redundant iteration'%(self.i_redundant_iter))

                else:
                    logger.error('a lot iterations have issues, meet the stop criteria, please check the code before proceeding')
                    self.done, self.status = True, 'gave_up'
                    # proceed_code = False

            else:

                different_criteria = self.criterion # 0.1 and 0.05 tried in the past
                if np.nanmax(difference_test) < different_criteria:
                    logger.info('the delta_rho/rho is less than criteria of %.2f'%(different_criteria))
                    logger.info('meet the criteria at itr %i' % (i_iter))
                    self.proceed = True
                    self.done, self.status = True, 'converged'

                elif ((difference_test_mean_t >= self.prev_mean * (1.0 + self.stagnation_tol))
                      & (difference_test_max_t >= self.prev_max * (1.0 + self.stagnation_tol))):
                    logger.info('the differences starts to increase from this iteration')
                    logger.info('the delta_rho/rho in previous iterations are with\nmean %.3e and max %.3e' % (self.prev_mean, self.prev_max))
                    logger.info('the current set up might not be able to decrease this difference and converge into the set up criteria')
                    logger.info('please consider increase nr and nphot, or allow some rise with mint.vhse_stagnation_tol')
                    logger.warning('code still proceed; be careful with the results.')
                    self.proceed = True
                    self.done, self.status = True, 'stagnated'

                else:
                    self.prev_max = difference_test_max_t
                    self.prev_mean = difference_test_mean_t

        return i_iter

    def check_max_loops(self, i_iter):
        """Stop once ``n_loops`` iterations are done."""
        if i_iter >= self.n_loops:
            logger.info('Went through (%i) iterations, larger than the requested number (%i); loop out'%(i_iter, self.n_loops))
            self.done = True
            if self.status == 'running':
                self.status = 'max_loops'

    def final_proceed(self, i_iter):
        """Whether the run continues after the last iteration (also when a test failed, if at least half of
        the requested iterations ran)."""
        # # record the last ratio_g2d_grid as dat instead of new
        # filename = "ratio_g2d_grid.dat"
        # os.system("cp ratio_g2d_grid.new " + filename)
        if not self.proceed:
            if i_iter > int(self.n_loops / 2.0):
                self.proceed = True
                logger.warning('Went though (%i) iterations. At least half of the required iterations (requested nloop = %i) have finished, code proceed, but careful on the final results'%(i_iter, self.n_loops))
                
            else:
                self.proceed = False
                logger.error('The code has some issues, meet the stop criteria, please check the code before proceeding')
        return self.proceed


def run_model(mint, test_alliteration=None, stop_after=None):
    """
    Run the DiskMINT model.

    The model runs inside ``mint.file_dir``; the working directory is restored
    afterwards, also when a step fails.

    Args:
        mint (object): The DiskMINT model object containing the data and parameters to be saved.
        test_alliteration (bool or None): deprecated alias of ``mint.vhse_run_all_iterations``;
            if given, it overrides that attribute for this run.
        stop_after (str or None): name of a stage in :data:`STAGES`; the run ends after it
            (e.g. ``'vhse'`` to stop before the final SED and the chemistry).

    Returns:
        bool: True if the run finished.

    Raises:
        RADMC3DError: if a RADMC-3D call fails.
        ChemistryError: if the chemistry binaries fail.
        FileNotFoundError: if a step did not write a file the next step needs.
        ValueError: if ``stop_after`` is not a stage name.
    """
    if stop_after is not None and stop_after not in STAGES:
        raise ValueError('stop_after must be one of %s, not %r' % (', '.join(STAGES), stop_after))
    start_dir = os.getcwd()
    try:
        return _run_stages(mint, test_alliteration=test_alliteration, stop_after=stop_after)
    finally:
        os.chdir(start_dir)


class RunState:
    """What the stages of one run share (formerly local variables of ``runmodel``)."""

    def __init__(self, mint, test_alliteration=None):
        para = mint.parameters
        # VHSE convergence settings (B4); getattr keeps Mint objects made by older code working
        self.vhse_criterion = getattr(mint, 'vhse_criterion', 0.05)
        self.vhse_stagnation_tol = getattr(mint, 'vhse_stagnation_tol', 0.0)
        if test_alliteration is None:
            test_alliteration = getattr(mint, 'vhse_run_all_iterations', False)
        self.test_alliteration = test_alliteration
        self.proceed_code = True
        self.command_mctherm = 'radmc3d mctherm'
        self.command_sed = "radmc3d sed incl %.1f phi %.1f" % (para.incl, para.phi)  # setthreads 10"
        self.i_iter = None          # last VHSE iteration (set by the vhse stage)
        self.vhse_ran = False       # the vhse stage ran its loop (else the settling stage may run)


def _run_stages(mint, test_alliteration=None, stop_after=None):
    """The body of :func:`run_model`: the stages in order (cwd = ``mint.file_dir`` after the first)."""
    run = RunState(mint, test_alliteration)
    enter_model_dir(mint)
    for name in STAGES:
        # looked up at call time, so a stage replaced on the module (pipeline.stage_vhse = f) is used
        globals()['stage_' + name](mint, run)
        if name == stop_after:
            logger.info('stopping after stage %s (stop_after)', name)
            return run.proceed_code
    finish_log(mint)
    return run.proceed_code


def enter_model_dir(mint):
    """Create ``mint.file_dir`` if needed and make it the working directory."""
    if not os.path.isdir(mint.file_dir):
        os.mkdir(mint.file_dir)

    # Get the absolute path to the directory
    current_dir = os.path.dirname(os.path.abspath(__file__))
    logger.info('current working directory:\n' + current_dir)
    code_start_dir = current_dir

    # Change the current working directory to the path containing the radmc3d model files
    target_dir = mint.file_dir
    os.chdir(target_dir)

    current_dir = os.path.dirname(os.path.abspath(__file__))
    logger.info('current working directory (after changed):\n' + current_dir)


def stage_dust_inputs(mint, run):
    """Opacities with optool (opt-in) and the dust size distribution (fracs, aave, ndsd)."""
    para = mint.parameters
    if getattr(mint, 'make_dustkappa_with_optool', False):
        if not mint.bool_MakeDustKappa:
            raise ValueError('make_dustkappa_with_optool needs bool_MakeDustKappa = True, so that fracs.inp, '
                             'aave.inp and ndsd.inp are computed for the same size bins')
        from .dust_properties import optool
        written = optool.make_opacities_for_parameters(para, mint.file_dir, **(mint.optool_options or {}))
        logger.info('built %d dust opacity files with optool in %s', len(written), mint.file_dir)

    if mint.bool_MakeDustKappa:
        if not getattr(mint, 'make_dustkappa_with_optool', False):
            logger.info('using the dustkappa_*.inp files already in %s (set make_dustkappa_with_optool '
                        'to build them with optool)', mint.file_dir)
        logger.info('computing fracs, a_ave and ndsd from amin, amax and the size bins')
        #  os.system("rm dustkappa_*.inp")
        #  os.system("python makedustkappa.py")
        mint.setup_dust_info(para)
        #  elif len(para.ndsd)
    else:
        logger.info('reading pre set a_ave.inp, fracs.inp, fracs_nb.inp, and ndsd.inp')
        #  then the dust info needs to in read from .inp files
        mint.readin_dust_info(file_dir=mint.file_dir)
        logger.info('pre set a_ave.inp, fracs.inp, fracs_nb.inp, and ndsd.inp are read')


def stage_initial_model(mint, run):
    """Remove old outputs; write the RADMC-3D inputs + first mctherm, or copy a previous run's files."""
    #
    # Clean old files
    #
    # os.system("rm dust_density_*.dat")
    # os.system("rm dust_temperature_*.dat")
    # os.system("rm gas_temperature_*.new")
    file_list = ['dust_density.inp', 'dust_temperature.dat', 'gas_temperature.inp', 'gas_temperature.new', 'dust_density_*.dat', 'dust_temperature_*.dat', 'gas_temperature_*.new', 'gas_temperature_*.inp', 'dust_density_*.inp', 'dust_density_*.new', 'dust_density_settled.new', 'ratio_g2d_grid_*.dat', 'ratio_g2d_grid_*.new','ratio_g2d_grid.*', 'rhodust_all_probset.inp', 'rhogas_probset.inp', 'rhodust_probset.inp', 'dust_add_rim.new', 'taux.dat', 'tauz_dn.dat', 'tauz_up.dat', 'spectrum_*.out', 'spectrum.out']
    _remove(file_list)

    #
    # Call problem_setup
    #
    
    # start over or read in the previous files
    if mint.bool_startover:
        #
        # The Module Below relies on reading in the new dust opacity, 
        # so import it after the dust opacity setup and old files removed.
        #
        #  import wrapper_scripts.wrapper_disk_density as dd

        inputs.write_radmc3d_inputs(mint)
        logger.info("Done with problem_setup setup")

        # comp dust temperature of the initial Gaussian disk (raises RADMC3DError if RADMC-3D fails).
        # The optically thick midplane is cleaned here too, as in every later thermal run, so that
        # a Gaussian-only model (no VHSE) and the Gaussian-stage chemistry use the same treatment;
        # the uncleaned file is kept as dust_temperature_originalmidplane.dat.
        dust_temperature.compute_dust_temperature(mint, command=run.command_mctherm,
                                    bool_clean_dusttemp_midplane=mint.bool_clean_dusttemp_midplane)
        logger.info('successfully obtained the dust_temperature.dat')
    
    # read in the previous files        
    else:
        logger.info('Using previous setups as the initial Gaussian distribution')

        inputs.write_radmc3d_inputs(mint)
        logger.info("Done with problem_setup setup")
        logger.info('Copy the files needed from previous runs')

        # file_dir_readin = '../result_radmcfiles/' + prev_setup_name + '/'
        file_dir_readin = mint.data_dir_readin + mint.prev_setup_name + '/'

        logger.info(file_dir_readin)

        if mint.read_in_type == 'Gaussian':
            filein_list = ['stars.inp', 'dustopac.inp', 'fracs.inp', 'aave.inp', 'fracs_numb.inp', 'amr_grid.inp',
                           'wavelength_micron.inp', 'dust_density.inp', 'dust_temperature.dat', 'spectrum_init_GS.out']

        elif mint.read_in_type == 'VHSE':
            filein_list = ['stars.inp', 'dustopac.inp', 'fracs.inp', 'aave.inp', 'fracs_numb.inp', 'amr_grid.inp',
                           'wavelength_micron.inp', 'dust_density_mdust_VHSE_1.dat',
                           'dust_temperature_mdust_VHSE_1.dat', 'spectrum_init_GS.out']

        elif mint.read_in_type == 'VHSEend':
            filein_list = ['stars.inp', 'dustopac.inp', 'fracs.inp', 'aave.inp', 'fracs_numb.inp', 'amr_grid.inp',
                           'wavelength_micron.inp', 'dust_density.inp', 'dust_temperature.dat', 'spectrum_init_GS.out']

        file_list = ['stars.inp', 'dustopac.inp', 'fracs.inp', 'aave.inp', 'fracs_numb.inp', 'amr_grid.inp',
                     'wavelength_micron.inp', 'dust_density.inp', 'dust_temperature.dat', 'spectrum.out']

        # reset the rhogas_probset.inp
        #         rhogas0_prev        = np.loadtxt(file_dir_readin+'rhogas_probset.inp')
        #         ratio_g2d_prev_grid = place_ratio_g2d(mint.ratio_g2d_prev)
        #         rhogas0             = rhogas0_prev/mint.ratio_g2d_prev*mint.ratio_g2d

        #         np.savetxt('rhogas_probset.inp', rhogas0)
        #         mint.rhogas0 = rhogas0

        for ic, file_name_i in enumerate(file_list):
            filename = file_dir_readin + filein_list[ic]
            _copy(filename, file_name_i, required=not file_name_i.startswith('spectrum'))

        #
        # The Module Below relies on reading in the new dust opacity, 
        # so import it after the dust opacity setup and old files removed.
        #
        #  import wrapper_scripts.wrapper_disk_density as dd

        _remove(['dustkappa_*.inp'])
        for filename in glob.glob(file_dir_readin + 'dustkappa_*.inp'):
            _copy(filename, os.path.basename(filename), required=True)


def stage_sed_gaussian(mint, run):
    """SED of the initial Gaussian disk (only without VHSE)."""
    # Compute the sed for the Gaussian Model
    if mint.bool_SED and mint.bool_startover and run.proceed_code:
        if not mint.bool_VHSE:
            runner.run_radmc3d(run.command_sed)
            filename = "spectrum_init_GS.out"
            _copy("spectrum.out", filename, required=True)


def stage_chemistry_gaussian(mint, run):
    """Chemistry grid of the initial Gaussian disk (``GSinit_`` files)."""
    para = mint.parameters
    # Save the initial Gaussian disk before VHSE calculation    
    if mint.bool_chemistry and run.proceed_code:
        chem_grid.write_chemistry_grid(mint, save_name='GSinit_' + para.chemical_save_name, bool_same_rc_as_radmc3d=mint.bool_same_rc_as_radmc3d)


def stage_vhse(mint, run):
    """The VHSE loop (settling -> mctherm -> solve_vhse -> convergence test)."""
    run.vhse_ran = bool(mint.bool_VHSE and run.proceed_code)
    # start the main loop for solving VHSE
    if mint.bool_VHSE and run.proceed_code:
        # results above needs to be read in
        # when import the following package
        # so import here

        # when to stop the VHSE iterations (see VHSEConvergence)
        convergence = VHSEConvergence(mint.n_vhse_loop, criterion=run.vhse_criterion,
                                      stagnation_tol=run.vhse_stagnation_tol,
                                      run_all_iterations=run.test_alliteration, proceed=run.proceed_code)

        # now we start from i_iter 0 for the initial Gaussian distribution
        i_iter = -1 
        while not convergence.done:
            
            i_iter = int(i_iter + 1)
            logger.info('start iteration #%i'%(i_iter))
            
            """
            previous version,
            solve VHSE and dust settling both based on 
            the previous density and thermal structure
            """
            
            # #
            # # solve vhse
            # #
            # if i_iter >= 1:
            #     bool_dust_settling_in_iteration_t = mint.bool_dust_settling
            # else:
            #     # we do not apply dust settling in the first iteration
            #     bool_dust_settling_in_iteration_t = False

            # #
            # # compute the dust density structure
            # #
            # """NOTE (developing) now we integrate the dust settling code inside the vhse loop"""
            # get_new_dust_density(mint, bool_dust_settling_in_iteration=bool_dust_settling_in_iteration_t)
            
            """
            01/08/2025
            now in each iteration after i_iter 1,
                first, we include dust settling,
                then, we run radmc3d mctherm to get new Tdust (and Tgas),
                fiannly, we solve vhse on the settled dust and new Tgas
            then go back to first step above
            """
            if i_iter >= 1:
                
                if mint.bool_dust_settling:
                    #
                    # solve the dust settling
                    #
                    vertical_structure.apply_dust_settling(mint, verbose=True)
                    logger.info('dust and gas are de-coupled, rhodust is updated according to the settling solver at itr #%i'%(i_iter))
                    
                    # move the new files as the input
                    _move("dust_density_settled.new", "dust_density.inp")
                    _move("ratio_g2d_grid.new", "ratio_g2d_grid.dat", required=False)
                
                # then we need to do the thermal calculation again to get the new dust Temperature
                # os.system("radmc3d mctherm")
                dust_temperature.compute_dust_temperature(mint, command=run.command_mctherm, bool_clean_dusttemp_midplane=mint.bool_clean_dusttemp_midplane)
            
            # else: continue
            # we do not apply dust settling in the first iteration
            
            """
            # read in the dust density 1 (previous density from last iteration)
            # this is for comparison and see whether the density converges
            """
            # dustdens1 = radmc3dPy.analyze.readData(dtemp=False, ddens=True, gtemp=True)
            dustdens1 = _radmc3dpy.readData(dtemp=False, ddens=True, gtemp=True)
            rhodust1  = dustdens1.rhodust.copy()
            rhogas1   = np.nansum(rhodust1, axis=3) * mint.ratio_g2d
            
            if i_iter >= 1:
                # in the first iteration before solving VHSE
                # Tgas is not available.
                Tgas1_0   = dustdens1.gastemp.copy()
                Tgas1_0   = Tgas1_0[:, :, :, 0]
            
            #
            # solve VHSE
            # in the case when dust settling is turned on (dust-gas de-coupled)
            # this function is getting the new gas density by solving VHSE
            # rather than really get the dust density
            vertical_structure.solve_vhse(mint, 
                                 bool_dust_settling_in_iteration=mint.bool_dust_settling) # ,
                                #  bool_dust_fragmentation_set=mint.bool_dust_fragmentation,
                                #  bool_dust_radial_drifting_set=mint.bool_dust_radial_drifting)
            
            #
            # Save old files and update dust density file
            #
            # the dust density for the previous iteration
            filename0 = "dust_density_mdust_VHSE_" + str(i_iter) + ".dat"
            _copy("dust_density.inp", filename0)
            # the dust temperature for the previous iteration
            filename1 = "dust_temperature_mdust_VHSE_" + str(i_iter) + ".dat"
            _copy("dust_temperature.dat", filename1)
            # the gas temperature for the previous iteration
            filename2 = "gas_temperature_mdust_VHSE_" + str(i_iter) + ".inp"
            _copy("gas_temperature.inp", filename2)
            
            logger.info('the input files for this iteration (= the files for previous iteration) are saved as\n%s\n%s\n%s'%(filename0, filename1, filename2))
            
            # the ratio g2d grid
            if os.path.exists('ratio_g2d_grid.dat'):
                filename3 = "ratio_g2d_grid_VHSE_" + str(i_iter) + ".dat"
                _copy("ratio_g2d_grid.dat", filename3)
                
                logger.info('%s is also saved'%(filename3))
                
            if mint.bool_clean_dusttemp_midplane:
                # the original dust temperature for the previous iteration
                filename4 = "dust_temperature_originalmidplane_mdust_VHSE_" + str(i_iter) + ".dat"
                _copy("dust_temperature_originalmidplane.dat", filename4)

                logger.info('%s is also saved'%(filename4))

            # 
            # # the NEW ratio g2d
            # filename4 = "ratio_g2d_grid_VHSE_" + str(i_iter) + ".new"
            # os.system("cp ratio_g2d_grid.new " + filename4)
            
            # put the newly calculated dust density and g2d grid to the inp files.
            _move("dust_density.new", "dust_density.inp")
            _move("ratio_g2d_grid.new", "ratio_g2d_grid.dat", required=False)
            
            """
            # read in the dust density 2 (new density this iteration)
            """
            # dustdens2 = radmc3dPy.analyze.readData(dtemp=False, ddens=True, gtemp=True)
            dustdens2 = _radmc3dpy.readData(dtemp=False, ddens=True, gtemp=True)
            rhodust2  = dustdens2.rhodust.copy()
            rhogas2   = np.nansum(rhodust2, axis=3) * mint.ratio_g2d
            
            if i_iter >= 1:
                # in the first iteration before solving VHSE
                # Tgas is not available.
                Tgas2_0   = dustdens2.gastemp.copy()
                Tgas2_0   = Tgas2_0[:, :, :, 0]
            
            if i_iter >= 1:
                # in the first iteration before solving VHSE
                # Tgas is not available.
                difference_test = np.abs((Tgas2_0 - Tgas1_0)/Tgas1_0)
                difference_test[rhogas2 <= 1e-20] = 0
                difference_test[np.isnan(difference_test)] = 0
                difference_test_max_t = np.nanmax(difference_test)
                difference_test_mean_t = np.nanmean(difference_test)
                logger.info('-------------')
                logger.info('test the Tgas differences of rho between the two iterations')
                logger.info('delta_T/T with mean %.3e and max %.3e' % (difference_test_mean_t, difference_test_max_t))

            difference_test = np.abs((rhogas2 - rhogas1)/rhogas1)
            difference_test[rhogas2 <= 1e-20] = 0
            difference_test[np.isnan(difference_test)] = 0
            difference_test_max_t = np.nanmax(difference_test)
            difference_test_mean_t = np.nanmean(difference_test)
            logger.info('-------------')
            logger.info('test the rhogas differences of rho between the two iterations')
            logger.info('delta_rho/rho with mean %.3e and max %.3e' % (difference_test_mean_t, difference_test_max_t))
            logger.info('-------------')
            
            i_iter = convergence.update(i_iter, difference_test, difference_test_mean_t, difference_test_max_t)
            
            logger.info('-------------')
            logger.info("i_iter %i done" % (i_iter))
            logger.info('-------------')
            
            convergence.check_max_loops(i_iter)
            
            if convergence.done:
                logger.info('this is the last iteration in VHSE')
                logger.info('-------------')
                
                run.proceed_code = convergence.final_proceed(i_iter)
                    
                if run.proceed_code:
                    #
                    # calculate dust temperature
                    # solve the dust temperature in the last iteration
                    # to make sure it is the correct Tdust for this density
                    # os.system("radmc3d mctherm")
                    dust_temperature.compute_dust_temperature(mint, command=run.command_mctherm, bool_clean_dusttemp_midplane=mint.bool_clean_dusttemp_midplane)
        run.i_iter = i_iter


def stage_settling(mint, run):
    """Dust settling without VHSE (runs only when the vhse stage did not)."""
    if not run.vhse_ran:
        """For the case without using VHSE but want dust settling"""
        if mint.bool_dust_settling & run.proceed_code:
            # without VHSE no gas_temperature.inp exists yet; settling needs one
            # that matches the parametric gas scale height (B14)
            if not os.path.exists(os.path.join(mint.file_dir, 'gas_temperature.inp')):
                gas_temperature.write_parametric_gas_temperature(mint)
            #
            # solve the dust settling
            #
            vertical_structure.apply_dust_settling(mint, verbose=True)
            
            # the dust density for the previous iteration
            filename0 = "dust_density_mdust_GS_" + "final_before_dustset.dat"
            _copy("dust_density.inp", filename0)
            # the dust temperature for the previous iteration
            filename1 = "dust_temperature_mdust_GS_" + "final_before_dustset.dat"
            _copy("dust_temperature.dat", filename1)
            # the gas temperature for the previous iteration
            filename2 = "gas_temperature_mdust_GS_" + "final_before_dustset.inp"
            _copy("gas_temperature.inp", filename2)
            # the ratio g2d grid
            if os.path.exists('ratio_g2d_grid.dat'):
                filename3 = "ratio_g2d_grid_GS_" + "final_before_dustset.dat"
                _copy("ratio_g2d_grid.dat", filename3)

            logger.info('the files for this iteration are saved as\n%s\n%s\n%s'%(filename0, filename1, filename2))
            if os.path.exists('ratio_g2d_grid.dat'):
                logger.info('%s is also saved'%(filename3))
            
            # move the new files as the input
            _move("dust_density_settled.new", "dust_density.inp")
            _move("ratio_g2d_grid.new", "ratio_g2d_grid.dat", required=False)
            
            # then we need to do the thermal calculation again to get the new dust Temperature
            # os.system("radmc3d mctherm")
            dust_temperature.compute_dust_temperature(mint, command=run.command_mctherm, bool_clean_dusttemp_midplane=mint.bool_clean_dusttemp_midplane)
            
            # then if we need to get the new gas temperature based on this new dust thermal structure
            # dustdens = radmc3dPy.analyze.readData(dtemp=True, ddens=True, binary=False)
            # Tdust = dustdens.dusttemp.copy()
            # Tdust[Tdust < 2.7] = 2.7
            # solve_gastemp(mint, dustdens, Tdust, bool_output_gastemp=True)
            # os.system('mv gas_temperature_direct_output.inp gas_temperature.inp')


def stage_experimental(mint, run):
    """Experimental features (off by default): fragmentation / radial drift, then the inner rim."""
    # label for the saved snapshot files (i_iter only exists when VHSE ran)
    iter_label = str(run.i_iter) if mint.bool_VHSE else 'GS'

    bool_frag_andor_drift = mint.bool_dust_fragmentation or mint.bool_dust_radial_drifting
    if bool_frag_andor_drift & run.proceed_code:
        
        #
        # Save old files and update dust density file
        #
        # the dust density for the previous iteration
        filename0 = "dust_density_mdust_VHSE_" + iter_label + "_before_fragordrift.dat"
        _copy("dust_density.inp", filename0)
        # the dust temperature for the previous iteration
        filename1 = "dust_temperature_mdust_VHSE_" + iter_label + "_before_fragordrift.dat"
        _copy("dust_temperature.dat", filename1)
        # the gas temperature for the previous iteration
        filename2 = "gas_temperature_mdust_VHSE_" + iter_label + "_before_fragordrift.inp"
        _copy("gas_temperature.inp", filename2)
        # the ratio g2d grid
        if os.path.exists('ratio_g2d_grid.dat'):
            filename3 = "ratio_g2d_grid_VHSE_" + iter_label + "_before_fragordrift.dat"
            _copy("ratio_g2d_grid.dat", filename3)

        logger.info('the files for this iteration are saved as\n%s\n%s\n%s'%(filename0, filename1, filename2))
        if os.path.exists('ratio_g2d_grid.dat'):
                logger.info('%s is also saved'%(filename3))
                
        #
        # Put the fragmentation/radial drift
        #
        vertical_structure.solve_vhse(mint, 
                            bool_dust_vhse=False,
                            bool_dust_settling_in_iteration=False, # both vhse and settling is solved previously
                            bool_dust_fragmentation_set=mint.bool_dust_fragmentation,
                            bool_dust_radial_drifting_set=mint.bool_dust_radial_drifting)
        
        # move the new files as the input
        _move("dust_density.new", "dust_density.inp")
        _move("ratio_g2d_grid.new", "ratio_g2d_grid.dat", required=False)
        
        # then we need to do the thermal calculation again to get the new dust Temperature
        # os.system("radmc3d mctherm")
        dust_temperature.compute_dust_temperature(mint, command=run.command_mctherm, bool_clean_dusttemp_midplane=mint.bool_clean_dusttemp_midplane)
        
    """add the dust inner rim"""
    if mint.bool_dust_inner_rim & run.proceed_code:
        """(devloping)"""
        if not os.path.exists(os.path.join(mint.file_dir, 'gas_temperature.inp')):
            gas_temperature.write_parametric_gas_temperature(mint)  # B14, no VHSE
        inner_rim.add_inner_rim(mint, verbose=True)
        
        # the dust density for the previous iteration
        filename0 = "dust_density_mdust_VHSE_" + "final_before_addrim.dat"
        _copy("dust_density.inp", filename0)
        # the dust temperature for the previous iteration
        filename1 = "dust_temperature_mdust_VHSE_" + "final_before_addrim.dat"
        _copy("dust_temperature.dat", filename1)
        # the gas temperature for the previous iteration
        filename2 = "gas_temperature_mdust_VHSE_" + "final_before_addrim.inp"
        _copy("gas_temperature.inp", filename2)
        # the ratio g2d grid
        if os.path.exists('ratio_g2d_grid.dat'):
            filename3 = "ratio_g2d_grid_VHSE_" + "final_before_addrim.dat"
            _copy("ratio_g2d_grid.dat", filename3)
        
        # move the new files as the input
        _copy("dust_add_rim.new", "dust_density.inp", required=True)
        _move("ratio_g2d_grid.new", "ratio_g2d_grid.dat", required=False)
        
        # get the new thermal structure
        # os.system("radmc3d mctherm")
        dust_temperature.compute_dust_temperature(mint, command=run.command_mctherm, bool_clean_dusttemp_midplane=mint.bool_clean_dusttemp_midplane)


def stage_sed(mint, run):
    """Final SED (after VHSE or settling)."""
    if mint.bool_SED & mint.bool_VHSE & run.proceed_code:
        #
        # Compute the sed
        #
        runner.run_radmc3d(run.command_sed)
        #
        filename = "spectrum_VHSE_final.out"
        _copy("spectrum.out", filename, required=True)
    
    elif mint.bool_SED & mint.bool_dust_settling & run.proceed_code:
        # Compute the sed
        runner.run_radmc3d(run.command_sed)
        #
        filename = "spectrum_GS_settled.out"
        _copy("spectrum.out", filename, required=True)


def stage_chemistry(mint, run):
    """Chemistry grid of the final model + the chemical network."""
    para = mint.parameters
    #
    # After the above computation, save for chemical network
    #
    if mint.bool_chemistry & run.proceed_code:
        # os.system("python chemical_initial_setup.py")
        chem_grid.write_chemistry_grid(mint, save_name=para.chemical_save_name, bool_same_rc_as_radmc3d=mint.bool_same_rc_as_radmc3d)
        # os.system("./run_chem.sh")

        # for IM Lup
        # G0Hab_set = 3.439e+10 # this was what was used
        # G0Hab_set = 1.0e11 # this is the one that could give G0Hab_1AU = 1e7 (actually G0Hab_set at 2.5Rsolar is 7.4e10)
        
        network.run_chemistry(mint, chem_code_dir=mint.chem_code_dir, G0Hab_set=para.G0Hab_set,
                       chem_bin_dir=getattr(mint, 'chem_bin_dir', None))
        # , bool_save_allab=True) # NOTE:now the bool_save_allab is abandonded. All the chemistry is saving all ab files inside the mint.file_dir

        """
        After the chemical network, the .chem file will be created
        and then use the write_LIME_grid.py file to create the LIME grids
        for running LIME and get the synthetic line flux from LIME
        """


def stage_save(mint, run):
    """Copy the model to ``<chemical_save_dir>/<chemical_save_name>/`` (``mint.bool_savemodel``)."""
    para = mint.parameters
    if mint.bool_savemodel & run.proceed_code: 
        #
        # by default, the bool_savemodel is on
        # if not true, the models will only stay in the ./data file where the code is executed
        # if true, and the para.chemical_save_dir and para.chemical_save_name are specified, 
        # then all of the results will be saved inside the directory of
        # {chemical_save_dir}/{chemical_save_name}/
        #
        save_dir_t = os.path.join(para.chemical_save_dir, para.chemical_save_name)
        if not os.path.exists(save_dir_t):
        # If it does not exist, create the directory
            os.makedirs(save_dir_t)
            logger.info(f"Directory '{save_dir_t}' created.")
        else:
            logger.info(f"Directory '{save_dir_t}' already exists.")
        
        #
        # save the radmc3d model to the data directory
        #
        io_model_dir.save_model(mint, save_dir=os.path.join(para.chemical_save_dir, para.chemical_save_name), model_dir=mint.file_dir)
        
        logger.info('also saving the parameter files to')
        logger.info('%s'%(os.path.join(para.chemical_save_dir, para.chemical_save_name)))
        
        #
        # save the chemistry files
        #
        if mint.bool_savemodel & mint.bool_chemistry:
            # """save the CO data files and the main output"""
            # data_save_dir = os.path.join(para.chemical_save_dir, para.chemical_save_name) # save_dir # os.path.join(save_dir, 'model_outputs', 'data_files')
            # # Check if the directythory exists
            # if not os.path.exists(data_save_dir):
            #     # If it does not exist, create the directory
            #     os.makedirs(data_save_dir)
            #     print(f"Directory '{data_save_dir}' created.")
            # else:
            #     print(f"Directory '{data_save_dir}' already exists.")

            # file_move_list = ['COinitgrid-*.dat', 'COendgrid-*.chem']
            # for file_t in file_move_list:
            #     command_t = 'mv ' + os.path.join(mint.file_dir, file_t) + ' ' + data_save_dir
            #     print('executing command: %s'%(command_t))
            #     os.system(command_t)
            
            # Save the CO data files and the main output
            data_save_dir = os.path.join(para.chemical_save_dir, para.chemical_save_name)

            # Create the directory if it doesn't exist
            os.makedirs(data_save_dir, exist_ok=True)
            logger.info(f"Directory '{data_save_dir}' is ready.")

            # Patterns of files to move
            file_patterns = ['COinitgrid-*.dat', 'COendgrid-*.chem']
            for pattern in file_patterns:
                matching_files = glob.glob(os.path.join(mint.file_dir, pattern))
                if not matching_files:
                    logger.info(f"No files found for pattern: {pattern}")
                for file_path in matching_files:
                    dst_path = os.path.join(data_save_dir, os.path.basename(file_path))
                    logger.info(f"Moving: {file_path} → {dst_path}")
                    shutil.move(file_path, dst_path)
                
            """save all ab files for all the molecules that are included in the current chemical network -- this is most to help specify the name of the file"""
            # but now we are also going to record the name of the chemical_network we just ran so that we do not mess up with the anything
            src = os.path.join(mint.file_dir, 'chemistry')
            # dst = os.path.join(mint.file_dir, f'chemistry-{os.path.basename(mint.chem_code_dir)}')
            dst_base = os.path.join(mint.file_dir, f'chemistry-{os.path.basename(os.path.normpath(mint.chem_code_dir))}')
            dst = dst_base

            # If destination exists, append timestamp until unique
            if os.path.exists(dst):
                timestamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
                dst = f"{dst_base}_copy_{timestamp}"

            logger.info(f"Moving: {src} → {dst}")
            shutil.move(src, dst)
        
        # NOTE (Developing)
        # save the parameter files this is now saved in the savemodel function above
        # mint.parameters.write_parameters_to_csv(para.chemical_save_name+'_parameters', directory=save_dir_t, extension='.csv')
        
        # save all of the chemistry outputs


def finish_log(mint):
    para = mint.parameters
    logger.info('----------------------')
    logger.info('finished the model for')
    logger.info('%s'%(para.chemical_save_name))
    logger.info('----------------------')
