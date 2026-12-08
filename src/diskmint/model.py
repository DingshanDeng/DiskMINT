#!/usr/bin/env python
# -*- coding: utf-8 -*-
# author: Dingshan Deng @ University of Arizona
# contact: dingshandeng@arizona.edu
# created: 05/18/2023
# Part of DiskMINT; the package version is set in pyproject.toml
# (available as diskmint.__version__).
"""The model state, ``Mint``: grid, initial densities, dust size distribution, run flags.

The physics lives in the topic modules (``diskmint.grid``, ``diskmint.density``, ...); the ``Mint.setup_*``
methods are thin wrappers that call them. ``Parameters`` moved to :mod:`diskmint.parameters` in v1.8 and is
re-exported here (``diskmint.model.Parameters`` still works).
"""

import logging
import os

import numpy as np

from .density import density_2d
from .density import surface_density
from .grid import spherical
from .radmc3d_wrapper import inputs
from .dust_properties import size_distribution
from .parameters import Parameters  # noqa: F401  (v1.7 name: diskmint.model.Parameters)
from .constants import au, ms, rs

logger = logging.getLogger(__name__)


class Mint:
    def __init__(self, parameters, file_dir=None):
        """
        # DiskMINT Model Settings
        """
        # radmc3d running directory
        # currently can only work in this root direcotry
        #  self.file_dir = './'
        # None = the current directory when the Mint is created. Stored as an
        # absolute path because runmodel changes into this folder.
        self.file_dir = os.path.abspath(file_dir if file_dir is not None else os.getcwd())
        #
        # whether to start over from beginning
        # if we only want to change the gas-to-dust ratio
        # it will be fine to start from previous GS init setup to save time
        self.bool_startover  = True
        # if the startover set to True, all the following parameters would
        # be valid and need to be set up properly
        self.data_dir_readin = ''
        # the read_in_type can be 'gaussian' # or 'vhse'
        self.read_in_type    = ''
        # the name (the name for chemical_save_name) of previous model
        self.prev_setup_name = ''
        # the previous setup gas-to-dust mass ratio
        # self.ratio_g2d_prev  = None
        #
        # whether created new Dust Kappa File
        # so that want to calculate dust parameters
        # such as fracs and aave instead of reading in
        self.bool_MakeDustKappa = False
        #
        # build the dustkappa_<name>_<i>.inp files with optool at the start of runmodel
        # (needs bool_MakeDustKappa = True; see diskmint.dust_properties.optool). optool_options are passed to
        # diskmint.dust_properties.optool.make_dust_opacities, e.g. {'nlam': 300, 'mantles': [('h2o-w', 0.1)]}.
        self.make_dustkappa_with_optool = False
        self.optool_options = {}
        #
        # whether to compute the SED
        self.bool_SED           = True
        #
        # whether to use the VHSE distribution
        self.bool_VHSE          = True
        # the number of loops it tries to go through to solve the VHSE
        self.n_vhse_loop        = int(20) 
        # VHSE convergence: stop when max |delta rho_gas / rho_gas| between two
        # iterations falls below vhse_criterion
        self.vhse_criterion     = 0.05
        # stop early ("stagnation") when both the mean and the max of
        # delta rho/rho rise above (1 + vhse_stagnation_tol) x the previous
        # iteration's values. 0 = stop on the first rise (behaviour up to v1.7)
        self.vhse_stagnation_tol = 0.0
        # True = ignore both stop rules and run all n_vhse_loop iterations
        # (was runmodel(test_alliteration=True))
        self.vhse_run_all_iterations = False
        #
        # whether to run the chemical network
        self.bool_chemistry     = True
        #
        # chemistry network: the name of a network shipped with DiskMINT
        # (src/diskmint/data/chem/<name>, e.g. 'reducedRGH22', 'with_CO2_ice',
        # 'without_CO2_ice') or the full path to your own copy of a network
        # folder (one that contains data/chem/).
        self.chem_code_dir      = 'reducedRGH22'
        #
        # where the compiled chemistry binaries (disk_main, disk_extract) are.
        # None = search the PATH, then the source tree's chemistry/bin.
        # The environment variable DISKMINT_BIN_DIR sets it too.
        self.chem_bin_dir       = os.environ.get("DISKMINT_BIN_DIR") or None
        #
        # whether to save the radmc3d model results in another folder
        self.bool_savemodel     = True
        
        """
        **NOTE**
        below are the bools that are still under development   
        """
        """START (DEV)"""
        # decouple the gas and dust in the inner disk
        self.bool_temp_decouple = False
        
        # 
        # whether to enalble dust settling
        # (Developing)
        self.bool_dust_settling = False
        
        #
        # whether to clean up the noise of dust temperature at midplane
        #
        self.bool_clean_dusttemp_midplane = True
        #
        # whether to have the same rc grid for LIME and chemistry
        # This feature is now functional
        # it is important when we want to match with the radial profile
        # so set default to False but it needs to be turned on if matching the 
        # radial profiles
        #
        self.bool_same_rc_as_radmc3d = False
        #
        # whether to relocate the dust (apply dust dynamics)
        # we have two options: fragmentation and drifting
        #
        self.bool_dust_fragmentation = False
        self.bool_dust_radial_drifting = False
        
        #
        # (Developing)
        #
        # whether to add a disk inner rim
        self.bool_dust_inner_rim = False
        
        """END (DEV)"""
        
        #
        # copy the parameters we setup to the model
        #
        para = self.parameters = parameters
        #  para = self.parameters

        # Set up distributions for density, temperature, and grid
        self.setup_radmc3d_grid(para)
        self.setup_dust_density_initial_gaussian(para, bool_initial_setup=True)
        
        # If a Secondary disk is added
        # if para.mdiskd_2 > 0:
        self.setup_secondary_dust_density_initial_gaussian(para, bool_initial_setup=True)
            
        self.setup_gas_density(para, bool_initial_setup=True)

        logger.info('input primary mdiskd: %.3e [ms]'%(para.mdiskd/ms))
        logger.info('setup primary mdiskd: %.3e [ms]'%(self.mdiskd_setup_1/ms))
        
        # if para.mdiskd_2 > 0:
        logger.info('input secondary mdiskd_2: %.3e [ms]'%(para.mdiskd_2/ms))
        logger.info('setup secondary mdiskd_2: %.3e [ms]'%(self.mdiskd_setup_2/ms))

        logger.info('setup total mdiskd: %.3e [ms]'%(self.mdiskd_setup/ms))

        logger.info('setup mdiskg: %.3e [ms]'%(self.mdiskg_setup/ms))
        logger.info('setup gtd: %.3e'%(self.mdiskg_setup/self.mdiskd_setup))
        
        # set up wavelength
        self.setup_wavelengths(para)

    def setup_radmc3d_grid(self, para):
        """See :func:`diskmint.grid.spherical.build_grid` (body moved there in v1.8)."""
        return spherical.build_grid(self, para)
    

    def calculate_volume(self):
        """See :func:`diskmint.grid.spherical.cell_volumes` (body moved there in v1.8)."""
        return spherical.cell_volumes(self)
    

    def setup_dust_density_initial_gaussian(self, para, bool_initial_setup=False):
        """See :func:`diskmint.density.surface_density.gaussian_disk` (body moved there in v1.8)."""
        return surface_density.gaussian_disk(self, para, bool_initial_setup)
        
        
    def setup_secondary_dust_density_initial_gaussian(self, para, bool_initial_setup=False):
        """See :func:`diskmint.density.surface_density.gaussian_disk_secondary` (body moved there in v1.8)."""
        return surface_density.gaussian_disk_secondary(self, para, bool_initial_setup)
    

    def setup_g2d_grid(self, para, bool_initial_setup=False):
        """See :func:`diskmint.density.density_2d.g2d_grid` (body moved there in v1.8)."""
        return density_2d.g2d_grid(self, para, bool_initial_setup)
    

    def setup_gas_density(self, para, bool_initial_setup=False):
        """See :func:`diskmint.density.density_2d.gas_from_dust` (body moved there in v1.8)."""
        return density_2d.gas_from_dust(self, para, bool_initial_setup)
    

    def setup_wavelengths(self, para):
        """See :func:`diskmint.radmc3d_wrapper.inputs.wavelength_grid` (body moved there in v1.8)."""
        return inputs.wavelength_grid(self, para)
    

    def setup_dust_info(self, para, bool_savefile=False):
        """See :func:`diskmint.dust_properties.size_distribution.compute_size_distribution` (body moved there in v1.8)."""
        return size_distribution.compute_size_distribution(self, para, bool_savefile)
    

    def readin_dust_info(self, file_dir, file_aave='aave.inp', file_fracs='fracs.inp', file_fracs_numb='fracs_numb.inp', file_ndsd='ndsd.inp'):
        """See :func:`diskmint.dust_properties.size_distribution.read_size_distribution` (body moved there in v1.8)."""
        return size_distribution.read_size_distribution(self, file_dir, file_aave, file_fracs, file_fracs_numb, file_ndsd)
