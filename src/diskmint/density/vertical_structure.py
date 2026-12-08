"""Vertical structure: one VHSE step (gas temperature -> new density) and dust settling.

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import logging
import os

import numpy as np

from .. import constants as const
from ..density import density_2d
from ..grid import transforms
from ..io import radmc as io_radmc
from ..radmc3d_wrapper import _radmc3dpy
from ..thermal import gas_temperature

_trapz = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz  # np.trapz is gone in NumPy 2
logger = logging.getLogger(__name__)


def solve_vhse(mint, bool_smoothing_Tgas=True,
                         bool_dust_vhse=True,
                         bool_dust_fragmentation_set=False,
                         bool_dust_radial_drifting_set=False, 
                         bool_dust_settling_in_iteration=False,
                         verbose=True):
    """
    Calculates the new density distribution by solving the VHSE (Vertical Hydrostatic Equilibrium).
    This is just a single interation of solving VHSE, the stable/final VHSE solution requires multiple iterations.
    This function requires the radmc3dPy module.

    Args:
        model (object): The DiskMINT model object containing the parameters and data.
        bool_smoothing_Tgas (bool): whether to smooth the gas temperature so that we can get a more noise-free Tgas structure especially in the inner disk close to the mid-plane. Default True.
        bool_dust_vhse (bool): whether to solve the vertical hydrastatic equilibrium (VHSE). Default True.
        bool_dust_fragmentation_set (bool): whether to turn on the dust fragmentation feature. Default False.
        bool_dust_radial_drifting_set (bool): whether to turn on the dust radial drift feature. Default False.
        
        **NOTE: Developing**
        bool_dust_settling_in_iteration (bool): whether to solve the dust settling in each iteration when solving the VHSE.
        verbose (bool): whether to output the prints.
        
    Returns:
        None.
        
        The new density distribution in RADMC3D format will be saved to the file_dir.

    Description:
    This function calculates the new density distribution by solving the VHSE equation, following the steps:
    
    0. setting up: It reads the density and temperature data from the dust_density.inp and dust_temperature.inp files, respectively. It then computes the gas temperature (Tgas). (optional) It smooths Tgas using the `smooth_gas_temp` function. It also computes the viscous heating term and adds it to the gas temperature.
    1. converting from spherical coordinate to cylindrical: The density distribution is then transformed to cylindrical coordinates using the `sph2cyl` function.
    2. solving VHSE: The new density distribution is solved in VHSE, and the density structure is updated based on the gas temperature. Then the new density structure is re-normalized in each vertical column to ensure the surface density distribution is not changed.
    3. converting from cylindrical coordinate to spherical: The new density distribution is converted back to spherical coordinates.
    4. saving files: The new density distribution saved to the dust_density.new and gas_temperature.new files.

    Note:
    - The function assumes that the `interpolate.griddata` function from the scipy module is available.
    - The function assumes that the `scipy.optimize.bisect` function is available.
    - The function assumes that the constants `const.gg`, `const.mu`, `const.kk`, `const.sigma_SB`, and `const.au` are defined and imported.
    - The function assumes that the `smooth_gas_temp`, `sph2cyl`, `cyl2sph`, and `func_Tgas` functions are defined and imported.
    - The function assumes that the `np` module is imported.
    - The function assumes that the `os` module is imported.
    - The function assumes that the `scipy.optimize` module is imported.
    - The function assumes that the `radmc3dPy.analyze.readData` function is available.
    """

    para = mint.parameters

    # print the current working dir
    logger.info(os.getcwd())

    # 
    # Read dust_density.inp
    #
    # dustdens = read_dustdens()
    # dustdens = radmc3dPy.analyze.readData(dtemp=True, ddens=True, binary=False)
    dustdens = _radmc3dpy.readData(dtemp=True, ddens=True) # , binary=False)
    # nrspec = int(dustdens.nrspec)
    nrspec = int(dustdens.rhodust.shape[-1])
    # Use this new defination
    rhogas = mint.ratio_g2d * np.nansum(dustdens.rhodust, axis=3)
    rhogas[np.isnan(rhogas)] = 1e-199
    rhogas[rhogas <= const.mu] = const.mu
    # rhogas = dustdens.rhodust[:,:,:,0]/fracs[0] * ratio_g2d
    ngas = rhogas / const.mu
    nr = dustdens.grid.nx
    ntheta = dustdens.grid.ny
    nphi = dustdens.grid.nz
    rc = dustdens.grid.x
    thetac = dustdens.grid.y
    phic = dustdens.grid.z
    qq = np.meshgrid(rc, thetac, phic, indexing='ij')
    rr = qq[0]  # Spherical R 
    tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr = np.pi / 2.e0 - qq[1]
    zz = np.sin(zr) * rr
    # 
    # Read dust_density.inp
    #
    # dusttemp = read_dusttemp()
    Tdust = dustdens.dusttemp.copy()
    #
    # Read ndsd [call to fortran]
    #
    #     ndsd = np.loadtxt('ndsd.inp') # n_d(a) pi a^2
    #     if(len(ndsd)!=nrspec):
    #         print('Problem..')
    #         quit()

    # mstar = mstar
    Tdust[Tdust < 2.7] = 2.7
    logger.info('DONE! READ in dust thermal structure from previous iteration')
    
    mass_dust = (np.sum(dustdens.rhodust, axis=3) * mint.vol).sum(0).sum(0).sum(0)
    logger.info('dust mass read in = %.3e'%(mass_dust * 2 / const.ms))
    
    mass_gas = (rhogas * mint.vol).sum(0).sum(0).sum(0)
    logger.info('gas mass read in = %.3e'%(mass_gas * 2 / const.ms))
    
    #
    # Compute the gas temperature
    #
    Tgas = gas_temperature.solve_gas_temperature(mint, dustdens, Tdust, 
                         bool_smoothing_Tgas=bool_smoothing_Tgas,
                         bool_temp_decouple=mint.bool_temp_decouple)
    
    logger.info('DONE! READ in all the previous iterations and setup Tgas')

    #
    # set the edge values to 1 moleculr / cm^3
    # because they are just the inner most grids that don't contribute in the end
    #
    rhogas_orig = rhogas.copy()
    rhogas[rhogas <= const.mu] = const.mu
    
    """Solve the VHSE if needed"""
    if bool_dust_vhse:
        #######################################
        # 1.1). Extended Spherical Coordinate #
        # 1.2). Convert to Cylindrical Cord   #
        #######################################

        rc_cyl, zrc_cyl, qq_cyl, rhogas_cyl_old, Tgas_cyl_old = \
            transforms.sph2cyl(rc, thetac, phic, rhogas, Tgas, nr_cyl=mint.nr_cyl_insitu, nz_cyl=mint.ntheta_cyl_insitu)

        rhogas0 = np.zeros(rhogas.shape)
        rhogas0[:, :, 0] = np.loadtxt('rhogas_probset.inp')

        rhogas_sph_setup = rhogas0.copy()

        rhogas_sph_setup[rhogas_sph_setup <= const.mu] = const.mu
        logger.info('%s %s', 'Grid in Sphrical Coordinate: ', rhogas_sph_setup.shape)

        rc_cyl, zrc_cyl, qq_cyl, rhogas_cyl_setup, Tgas_cyl_old = \
            transforms.sph2cyl(rc, thetac, phic, rhogas_sph_setup, Tgas, nr_cyl=mint.nr_cyl_insitu, nz_cyl=mint.ntheta_cyl_insitu)
            
        ##############################################
        # 2). Calculate the New Density Distribution #
        ##############################################
        # 
        # Compute new density profile
        #
        rr_cyl = qq_cyl[0]
        zrr_cyl = qq_cyl[1]
        zz_cyl = zrr_cyl * rr_cyl
        rhogas_cyl_new = np.zeros([mint.nr_cyl_insitu, mint.ntheta_cyl_insitu, nphi])

        for i in range(0, mint.nr_cyl_insitu):
            # rhogas_cyl_new[i,ntheta_cyl_insitu-1,0] = rhogas_cyl_old[i,ntheta_cyl_insitu-1,0]
            rhogas_cyl_new[i, mint.ntheta_cyl_insitu - 1, 0] = rhogas_cyl_setup[i, mint.ntheta_cyl_insitu - 1, 0]
            for j in range(mint.ntheta_cyl_insitu - 2, -1, -1):
                #
                # Recompute the density structure based on the updated gas temp
                #
                """NOTE: changed rr_cyl**2 - zz_cyl**2 to rr_cyl**2 + zz_cyl**2"""
                rad3 = (rr_cyl[i,j+1,0]**2 + zz_cyl[i,j+1,0]**2.0)**1.5 # cyl r^3
                facjp1 = const.gg*para.mstar*const.mu*zz_cyl[i,j+1,0]/(rad3*const.kk*Tgas_cyl_old[i,j+1,0]) # j+1
                rad3 = (rr_cyl[i,j,0]**2 + zz_cyl[i,j,0]**2.0)**1.5 # cyl r^3
                facj = const.gg*para.mstar*const.mu*zz_cyl[i,j,0]/(rad3*const.kk*Tgas_cyl_old[i,j,0]) # j
                fac = 0.5*(facj + facjp1) # average of [ z/h^2 over cells]
                dz = abs(zz_cyl[i,j+1,0] - zz_cyl[i,j,0])
                rhogas_cyl_new[i,j,0] = rhogas_cyl_new[i,j+1,0]*\
                                        (Tgas_cyl_old[i,j+1,0]/Tgas_cyl_old[i,j,0])*\
                                        np.exp(-fac*dz)

        # print('the rhogas in cyl coordinate')
        # print(rhogas_cyl_new)
        
        rhogas_cyl_new[np.isnan(rhogas_cyl_new)] = 0
        rhogas_cyl_new[rhogas_cyl_new <= const.mu] = const.mu
        
        # do renormalization in cylindrical coordinate to capture the real surface density
        tmpnew = _trapz(-rhogas_cyl_setup, zz_cyl, axis=1) / _trapz(-rhogas_cyl_new, zz_cyl, axis=1)

        rhogas_cyl_new_norm = np.zeros([mint.nr_cyl_insitu, mint.ntheta_cyl_insitu, nphi])
        for j in range(mint.nr_cyl_insitu):
            # rho_scal = rho_prime * sigma_0 / sigma_prime
            rhogas_cyl_new_norm[j,:,0] = rhogas_cyl_new[j,:,0]*tmpnew[j,0]

        # rhodust_cyl_new_norm = rhogas_cyl_new_norm.copy() / ratio_g2d # From gas to dust

        ########################################
        # 3.1). Convert back to Spherical Cord #
        ########################################
        # rhogas_sphr_new, Tg_sphr_new = cyl2sph(rc, thetac, phic, rr_cyl, zrr_cyl, rhogas_cyl_new, Tgas_cyl_old)
        # ngas_sphr_new = rhogas_sphr_new/mu

        #
        # the gas density
        #
        rhogas_sphr_new_norm, Tg_sphr_new = transforms.cyl2sph(rc, thetac, phic, rr_cyl, zrr_cyl, rhogas_cyl_new_norm, Tgas_cyl_old)
        
        # clean out the nan and inf
        # rhogas_sphr_new_norm[np.isnan(rhogas_sphr_new_norm)] = 0.0
        # rhogas_sphr_new_norm[np.isinf(rhogas_sphr_new_norm)] = 0.0
        # rhogas_sphr_new_norm[rhogas_sphr_new_norm <= const.mu] = const.mu
        
        mass_gas = (rhogas_sphr_new_norm * mint.vol).sum(0).sum(0).sum(0)
        logger.info('gas mass after solving VHSE = %.3e'%(mass_gas * 2 / const.ms))
        
        """
        do not apply dust settling inside function
        because now we solve dust settling before the vhse
        so even if we want to include the dust settling solver
        inside each iteration, we include those part in the 
        runmodel function instead of here
        
        but there are two cases:
        (a) we want the gas and dust are well-mixed: 
            then the rhodust is updated together with rhogas here
        (b) we decouple the gas and dust:
            then the rhodust is only set by the viscous
            this is called in the set_dust_settling function
        """
        if bool_dust_settling_in_iteration:
            """
            if we want to include dust settling
            here dust and gas are de-coupled
            the rhodust will not be updated in this function
            NOTE: the settling is not included here! 
                  settling needs to be called in set_dust_settling function
                  and the gas and dust are decoupled in this case
                  the code below is just to make sure this function 
                  does not update rhodust
            """
            logger.info('dust and gas are de-coupled, here rhodust is not updated in VHSE solver')
            
            # this is the rhodust for all sizes summed up
            # we keep the same ratio_g2d if we do not apply dust settling here
            rhodust_a_t = dustdens.rhodust.copy()
            rhodust_all_sphr_new_norm = np.nansum(rhodust_a_t, axis=3) # rhogas_sphr_new_norm.copy() / mint.ratio_g2d 
        
            #
            # clean data on the edge
            #
            # rhodust_all_sphr_new_norm[np.isnan(rhodust_all_sphr_new_norm)] = 0
            # rhodust_all_sphr_new_norm[np.isinf(rhodust_all_sphr_new_norm)] = 0
            
            #
            # scale again to get the correct mdiskd (if it is off)
            #
            mass = (rhodust_all_sphr_new_norm * mint.vol).sum(0).sum(0).sum(0)
            logger.info('dust mass after solving VHSE = %.3e' % (mass * 2 / const.ms))

            rhodust_all_sphr_new_norm = rhodust_all_sphr_new_norm * (para.mdiskd / 2 / mass)

            mass_corr = (rhodust_all_sphr_new_norm * mint.vol).sum(0).sum(0).sum(0)
            logger.info('dust mass after re-normalization = %.3e' % (mass_corr * 2 / const.ms))
            
            #
            # update the gas-to-dust mass ratio
            #
            rhodust_all_sphr_new_norm[np.isnan(rhodust_all_sphr_new_norm)] = 0.0
            rhodust_all_sphr_new_norm[rhodust_all_sphr_new_norm <= const.mu * 0.01] = const.mu * 0.01
            ratio_g2d_grid = rhogas_sphr_new_norm / rhodust_all_sphr_new_norm
            ratio_g2d_grid[ratio_g2d_grid == np.inf] = np.nan
            # ratio_g2d_grid[np.isnan(ratio_g2d_grid)] = 0.0
            
            mint.ratio_g2d = ratio_g2d_grid
            
            if verbose:
                logger.info('placing the new ratio_g2d_grid in vhse loop')
                logger.info('the new ratio_g2d_grid at top inner disk is')
                logger.info(ratio_g2d_grid[:10, 0, 0])
                
                logger.info('the new ratio_g2d_grid at midplane inner disk is')
                logger.info(ratio_g2d_grid[:10, -1, 0])
                # print(ratio_g2d_grid)
                
                logger.info('the new ratio_g2d_grid at the first radius is')
                logger.info(ratio_g2d_grid[0, -10:, 0])
                
        else:
            """
            if we do not include dust settling
            then gas and dust are well-mixed vertically
            """
            logger.info('dust and gas are well-mixed vertically')
            
            # this is the rhodust for all sizes summed up
            rhodust_all_sphr_new_norm = rhogas_sphr_new_norm.copy() / mint.ratio_g2d
            # all dust sizes are well-mixed, so we do not assign specific rhodust for each size
            rhodust_a_t = None
            
            #
            # clean data on the edge
            #
            rhodust_all_sphr_new_norm[np.isnan(rhodust_all_sphr_new_norm)] = 0
            rhodust_all_sphr_new_norm[np.isinf(rhodust_all_sphr_new_norm)] = 0
            #
            # scale again to get the correct mdiskd (if it is off)
            #
            mass = (rhodust_all_sphr_new_norm * mint.vol).sum(0).sum(0).sum(0)
            logger.info('dust mass after solving VHSE = %.3e' % (mass * 2 / const.ms))

            rhodust_all_sphr_new_norm = rhodust_all_sphr_new_norm * (para.mdiskd / 2 / mass)

            mass_corr = (rhodust_all_sphr_new_norm * mint.vol).sum(0).sum(0).sum(0)
            logger.info('dust mass after re-normalization = %.3e' % (mass_corr * 2 / const.ms))

        #
        # then get the correct gas density with the scaled dust disk
        #
        rhogas_sphr_new_norm = rhodust_all_sphr_new_norm.copy() * mint.ratio_g2d
        rhogas_sphr_new_norm[np.isnan(rhogas_sphr_new_norm)] = 0.0
        rhogas_sphr_new_norm[rhogas_sphr_new_norm <= const.mu] = const.mu
        
        mass_gas = (rhogas_sphr_new_norm * mint.vol).sum(0).sum(0).sum(0)
        logger.info('gas mass after solving VHSE and casted from the corrected dust mass = %.3e'%(mass_gas * 2 / const.ms))
        
        rhogas_sphr_new_norm = rhogas_sphr_new_norm  * (mint.mdiskg_setup / 2 / mass_gas)
        
        mass_gas_corr = (rhogas_sphr_new_norm * mint.vol).sum(0).sum(0).sum(0)
        logger.info('gas mass after re-normalization = %3e'%(mass_gas_corr * 2 / const.ms))
        
        ############################################
        # 3.2). Renormalize by the surface density #
        ############################################
        """
        NOTE: the renormalization was done above in the cylindrical coordinates now
        """

        #########################################################
        # 4) Save the Data and Put the dust radial distribution #
        #########################################################

        # save the rhonew for dust mass density
        rhodust_all = rhodust_all_sphr_new_norm.copy()
        # rhonew = rhodust_input.copy()
        # rhonew[np.isnan(rhonew)] = 0
        # rhonew[np.isinf(rhonew)] = 0
        # rhodust_input = rhonew.copy()
        
    else:
        """
        in case we do not need to solve the VHSE here
        we just put everything as read in
        """
        rhodust = dustdens.rhodust.copy()
        rhodust_all = np.nansum(rhodust, axis=3)
        rhogas_sphr_new_norm = rhogas.copy()
        rhodust_a_t = rhodust
    
    """
    continuue to place the dust radial distribution
    this is mainly used to apply the dust fragmentation and radial drift
    """
    rhodust_a = density_2d.place_dust_sizes(mint, rhodust_all, 
                                  rhodust_a_input=rhodust_a_t,
                                  bool_dust_fragmentation=bool_dust_fragmentation_set, 
                                  bool_dust_radial_drifting=bool_dust_radial_drifting_set,
                                  tgas_input=Tgas)
    
    # **NOTE** because the dust radial drift will change the sigmad, but we want to keep the same sigmag (which should not be affected by the dust radial drifting). Therefore the gas to dust mass ratio (mint.ratio_g2d) should be updated as well.
        
    # **NOTE** (developing)
    # update the gas-to-dust mass ratio
    ratio_g2d_grid = rhogas_sphr_new_norm / np.nansum(rhodust_a, axis=3)
    ratio_g2d_grid[ratio_g2d_grid == np.inf] = np.nan
    ratio_g2d_grid[np.isnan(ratio_g2d_grid)] = 0.0
    
    mint.ratio_g2d = ratio_g2d_grid
    
    if verbose:
        logger.info('the ratio g2d grid after this vhse iteration')
        logger.info('the new ratio_g2d_grid at top is')
        logger.info(ratio_g2d_grid[:10, 0, 0])
        
        logger.info('the new ratio_g2d_grid at midplane is')
        logger.info(ratio_g2d_grid[:10, -1, 0])
        
        logger.info('the new ratio_g2d_grid at the first radius is')
        logger.info(ratio_g2d_grid[0, -10:, 0])
        
    # if verbose:
    logger.info('the gas-to-dust mass ratio is also updated, and the numbers are saved to mint.ratio_g2d and a local file xxx_ratio_g2d_grid.dat')
    io_radmc.write_grid3d(ratio_g2d_grid, 'ratio_g2d_grid.new')
    
    # clean up the rhodust_a
    # rhodust_a[np.isnan(rhodust_a)] = 0.0
    # rhodust_a[np.isinf(rhodust_a)] = 0.0
    # for ia in range(nrspec):
    #     rhodust_a_ia = rhodust_a[:, :, :, ia]
    #     rhodust_min_ia = const.mu * 0.01 * mint.fracs[ia]
    #     rhodust_a_ia[rhodust_a_ia <= rhodust_min_ia] = rhodust_min_ia
    #     rhodust_a[:, :, :, ia] = rhodust_a_ia
    
    # Clean up rhodust_a by setting a bottom for minimum values
    rhodust_a = density_2d.clean_dust_density(mint, rhodust_a)
    with open('dust_density.new', 'w+') as f:
        f.write('1\n')  # Format number
        f.write('%d\n' % (nr * ntheta * nphi))  # Nr of cells
        f.write('%i\n' % (nrspec))  # Nr of dust species
        for i in range(nrspec):
            # data = mint.fracs[i] * rhonew.ravel(order='F')  # Create a 1-D view, fortran-style indexing
            data = rhodust_a[:,:,:,i].ravel(order='F')         # Create a 1-D view, fortran-style indexing
            data.tofile(f, sep='\n', format="%13.6e")
            f.write('\n')

    # with open('gas_temperature.new', 'w+') as f:
    #     f.write('1\n')  # Format number
    #     f.write('%d\n' % (nr * ntheta * nphi))  # Nr of cells
    #     data = Tgas.ravel(order='F')  # Create a 1-D view, fortran-style indexing
    #     data.tofile(f, sep='\n', format="%13.6e")
    #     f.write('\n')

    with open('gas_temperature.inp', 'w+') as f:
        f.write('1\n')  # Format number
        f.write('%d\n' % (nr * ntheta * nphi))  # Nr of cells
        data = Tgas.ravel(order='F')  # Create a 1-D view, fortran-style indexing
        data.tofile(f, sep='\n', format="%13.6e")
        f.write('\n')

    logger.info('Done with Current Iteration, the new gas_temperature.inp for the dust_density.inp and dust_density.new are written')

    return 1


def _settle_cyl(mint, qq_cyl, visc_alpha, rr_cyl, zrr_cyl, rhogas_cyl_old, Tgas_cyl_old, rhodust_cyl_old=[], rhodust_cyl_probset=None, verbose=False):
    """ 
    **NOTE** (Developing)
    Solve the dust settling in the cylindrical coordinate
    This will be a subroutine in the get new dust density since it
    needs to be done in the cylindrical coordinate
    
    Args:
        mint (object): The DiskMINT model object containing the parameters and data.
        qq_cyl: 2d meshgrid consisting with information of radius (r) and height/radius (z/r) in cylindrical coordinates
        visc_alpha: the parameter describing the efficiency of the dust settling
        verbose (bool): whether to print out for debugging
        
    Returns:
        rhodust_cyl_new_settled_norm: the array with the shape of (nr, nz, ndust), describes the rhodust in cylindrical coordinate of how much dust is settled
    """
    
    para = mint.parameters
    
    rr_cyl  = qq_cyl[0]
    zrr_cyl = qq_cyl[1]
    zz_cyl  = zrr_cyl * rr_cyl
    
    # 
    # Apply Settling
    #
    
    # Defining variables I think you already have in your code:
    #....................................................
    # rad : Radial distance defined from r, z cylindrical coordinates
    # omg : Keplerian angular velocity
    # cs  : Isothermal sound speed at this (r,z) from gas temperature tg
    # hp  : Gas pressure scale height at this (r,z)

    # ALSO Need rhogas(r,z), Sigmad(a,r), particle density rhogr(a)
    #....................................................
    rad = np.sqrt(rr_cyl**2 + zz_cyl**2)
    omg = np.sqrt(const.GG * para.mstar / (rad**3))
    cs  = np.sqrt(const.kk * Tgas_cyl_old / const.mu)
    hp  = cs/omg
    
    alpha = visc_alpha
    
    #....................................................
    # This below needs to be in loop to do this for each particle size
    #....................................................
    # define the output rhodust
    rhodust_cyl_settled_norm = np.ones(rhodust_cyl_old.shape) * np.nan
    # define delta_zz
    delta_zz_cyl = np.ones(zz_cyl.shape) * np.nan
    delta_zz_cyl[:, 1:, :] = zz_cyl[:, :-1, :] - zz_cyl[:, 1:, :]
    delta_zz_cyl[:, 0, :]  = delta_zz_cyl[:, 1, :]
    # loop through all sizes
    for i_dust in range(mint.dust_spec_nr):
        adust = mint.a_ave[i_dust] # Dust size in cm 

        if verbose:
            logger.info('solving the dust settling for dust #%i with size %.2e[cm]'%(i_dust, adust))
        
        rhogr = para.rhobulk # the bulk density of the grain
        # Define Stokes for this particle size
        st_z = rhogr * adust/( rhogas_cyl_old * hp ) # function of (r,z)

        # Integrating Eq 18 of Fromang & Nelson 2009
        # d_z[ ln (rho_d(a)/rhogas) ] = - omg^2 tau_s z/D = - Stokes/alpha * (z/hp^2)

        # Define delta_z = z[j+1] - z[j] in au and so on for the grid if you don't have it
        # delta_z = delta_zz_cyl
        
        # fractional mass in bin, check for factor of two for both sides of disk if not in grid
        # this needs to be done at each radii
        # fracd = sigmad / np.sum(rhogas_cyl_old * delta_zz_cyl)
        sigmad_idust = np.nansum(rhodust_cyl_old[:, :, :, i_dust] * delta_zz_cyl, axis=1)
        fracd    = sigmad_idust / np.nansum(rhogas_cyl_old * delta_zz_cyl, axis=1)
        # Define the quantity ln rho_d(a)/rhogas which is ln of d2g ratio for this particle size
        # ln_d2ga = np.log(fracd) * np.ones(np.size(z)) # Default value set to well mixed ratio
    
        # ln_d2ga = np.ones(zz_cyl.shape)
        # for i_r in range(zz_cyl.shape[0]):
        #     ln_d2ga[i_r, :, 0] = np.log(fracd[i_r, 0]) * np.ones(zz_cyl.shape[1])
        # the above can be simplified as below
        ln_d2ga = np.log(fracd[:, 0])[:, np.newaxis, np.newaxis] * np.ones_like(zz_cyl)
        
        # # Solve the PDE at different height j (solve from mid-plane)
        # for j_z in np.arange(zz_cyl.shape[1]-2, -1, -1):
        #     dum_x = zz_cyl[:, j_z+1, 0]/hp[:, -1, 0]
        #     for i_r in range(zz_cyl.shape[0]):
        #         if dum_x[i_r] <= 0.33:
        #             ln_d2ga[i_r, j_z, 0]=ln_d2ga[i_r, j_z+1, 0]
        #         else:
        #             ln_d2ga[i_r, j_z, 0]=ln_d2ga[i_r, j_z+1, 0] - delta_zz_cyl[i_r, j_z+1, 0] * (st_z[i_r, j_z+1, 0]/alpha) * zz_cyl[i_r, j_z+1, 0]/hp[i_r, j_z+1, 0]**2

        # Solve the PDE at different heights j (solve from mid-plane)
        for j_z in range(zz_cyl.shape[1] - 2, -1, -1):
            dum_x = zz_cyl[:, j_z + 1, 0] / hp[:, -1, 0]
            mask = dum_x <= 0.33  # Boolean mask for the condition
                                  # we only solve the settling to a certain scale height
                                  # because the vertical turbulent will still bring up 
                                  # the dust that is very close to the midplane. 
                                  # this prevents the dust to collapse into a infinitely small layer
            ln_d2ga[:, j_z, 0] = ln_d2ga[:, j_z + 1, 0]  # Default assignment
            ln_d2ga[~mask, j_z, 0] -= (
                delta_zz_cyl[~mask, j_z + 1, 0]
                * (st_z[~mask, j_z + 1, 0] / alpha)
                * zz_cyl[~mask, j_z + 1, 0]
                / hp[~mask, j_z + 1, 0] ** 2
            )
        
        rhodust_cyl_settled_idust =  np.exp(ln_d2ga) * rhogas_cyl_old # convert ratio to density
        
        # clean up the nan and inf small values
        # rhodust_cyl_settled_idust[np.isnan(rhodust_cyl_settled_idust)] = 0.0
        # rhodust_cyl_settled_idust[np.isinf(rhodust_cyl_settled_idust)] = 0.0
        rhodust_cyl_settled_idust[~np.isfinite(rhodust_cyl_settled_idust)] = 0.0
        rhodust_min_idust = const.mu * 0.01 * mint.fracs[i_dust]
        rhodust_cyl_settled_idust[rhodust_cyl_settled_idust <= rhodust_min_idust] = rhodust_min_idust
        
        # Renormalize to conserve mass in this bin
        # for i_r in range(zz_cyl.shape[0]):
        #     rhodust_cyl_settled_norm[i_r, :, 0, i_dust] = rhodust_cyl_settled[i_r, :, 0] * (sigmad_idust/np.nansum(rhodust_cyl_settled * delta_zz_cyl, axis=1)) # check for factor of two here again!
        if rhodust_cyl_probset is None:
            sigmad_idust_norm = sigmad_idust
        else:
            sigmad_idust_norm = np.nansum(rhodust_cyl_probset[:, :, :, i_dust] * delta_zz_cyl, axis=1)
            
        norm_factor = sigmad_idust_norm / np.nansum(rhodust_cyl_settled_idust * delta_zz_cyl, axis=1)
        rhodust_cyl_settled_norm[:, :, 0, i_dust] = rhodust_cyl_settled_idust[:, :, 0] * norm_factor[:, np.newaxis, 0]
    
    return rhodust_cyl_settled_norm


def _read_rhodust_probset(file_name = 'rhodust_probset.inp'):
    # Open the file and read the header
    logger.info('read in %s'%(file_name))
    with open(file_name, 'r') as f:
        # Read header lines
        format_number = int(f.readline().strip())  # Format number (e.g., 1)
        nr = int(f.readline().strip())             # Number of r cells
        ntheta = int(f.readline().strip())         # Number of theta cells
        nphi = int(f.readline().strip())           # Number of phi cells
        nrspec = int(f.readline().strip())         # Number of dust species

        # Read the flattened data from the file
        flattened_data = np.loadtxt(f, dtype=np.float64)

    # Reshape the flattened data back into a 4D array.
    # We use order='F' to match the Fortran-order flattening
    rhodust = flattened_data.reshape((nr, ntheta, nphi, nrspec), order='F')

    # Optional: print the header info and shape of the resulting array
    logger.info('%s %s', "Format number:", format_number)
    logger.info('%s %s %s %s %s %s %s %s', "Dimensions: nr =", nr, ", ntheta =", ntheta, ", nphi =", nphi, ", nrspec =", nrspec)
    logger.info('%s %s', "Reshaped array shape:", rhodust.shape)
    
    return rhodust


def apply_dust_settling(mint, verbose=False):
    """
    **NOTE** (Developing)
    Aims to have a function that could settle the dust
    from reading the radmc3dPy datafile and then output
    as a stand-alone package
    
    setting the dust settling. Introducing the setlling to the dust species.

    Args:
        mint (object): The DiskMINT model object containing the parameters and data.
        verbose (bool): set true to print out texts for debugging
        
    Returns:
        None.
    """
    
    para = mint.parameters

    # print the current working dir
    if verbose:
        logger.info('the current working dir for set dust settling')
        logger.info(os.getcwd())

    #
    # Read in the rhodust_probset
    # this is used to do the re-normalization to make sure the sigma dust is conserved
    #
    rhodust_probset = _read_rhodust_probset()
    
    #
    # Read dust_density.inp
    #
    # dustdens = read_dustdens()
    # dustdens = radmc3dPy.analyze.readData(dtemp=True, ddens=True, gtemp=True, binary=False)
    dustdens = _radmc3dpy.readData(dtemp=True, ddens=True, gtemp=True) # , binary=False)
    # nrspec = int(dustdens.nrspec)
    nrspec = int(dustdens.rhodust.shape[-1])
    # get the rhodust
    rhodust = dustdens.rhodust.copy()
    # Use this new defination for the rhogas
    rhogas = mint.ratio_g2d * np.sum(dustdens.rhodust, axis=3)
    rhogas[np.isnan(rhogas)] = 1e-199
    rhogas[rhogas <= const.mu] = const.mu
    
    # rhogas = dustdens.rhodust[:,:,:,0]/fracs[0] * ratio_g2d
    # ngas = rhogas / const.mu

    # grid info
    nr = dustdens.grid.nx
    ntheta = dustdens.grid.ny
    nphi = dustdens.grid.nz
    rc = dustdens.grid.x
    thetac = dustdens.grid.y
    phic = dustdens.grid.z
    qq = np.meshgrid(rc, thetac, phic, indexing='ij')
    rr = qq[0]  # Spherical R
    tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr = np.pi / 2.e0 - qq[1]
    zz = np.sin(zr) * rr

    # Tgas and Tdust
    Tgas = dustdens.gastemp.copy()
    Tgas = Tgas[:, :, :, 0]
    Tdust = dustdens.dusttemp.copy()
    if verbose:
        logger.info('%s %s', 'shape for Tgas: ', Tgas.shape)
        logger.info('%s %s', 'shape for Tdust: ', Tdust.shape)

    # record the masses for each grain sizes
    mdust_orig_foreachsize = np.zeros(nrspec)
    for i_dust in range(nrspec):
        mdust_orig_foreachsize[i_dust] = (rhodust[:, :, :, i_dust] * mint.vol).sum(0).sum(0).sum(0)
    
    if verbose:
        mass_orig = (rhodust.sum(3) * mint.vol).sum(0).sum(0).sum(0)
        logger.info('input dust mass before dust settling = %.3e' % (2 * mass_orig / const.ms))
        
        rhogas_t = rhodust.sum(3) * mint.ratio_g2d
        rhogas_t[np.isnan(rhogas_t)] = 1e-199
        rhogas_t[rhogas_t <= const.mu] = const.mu
        mgas_orig = (rhogas_t * mint.vol).sum(0).sum(0).sum(0) * 2
        logger.info('input gas mass before dust settling = %.3e'%(mgas_orig/const.ms))
    
    #
    # 0. convert from sph to cyl coord
    #
    rhogas[rhogas <= const.mu] = const.mu
    _, _, _, rhogas_cyl_old, Tgas_cyl_old = \
        transforms.sph2cyl(rc, thetac, phic, rhogas, Tgas, nr_cyl=mint.nr_cyl_insitu, nz_cyl=mint.ntheta_cyl_insitu)
    
    _, _, qq_cyl, rhodust_cyl_old = \
        transforms.sph2cyl_dust(rc, thetac, phic, rhodust, nr_cyl=mint.nr_cyl_insitu, nz_cyl=mint.ntheta_cyl_insitu)
    
    _, _, _, rhodust_cyl_probset = \
        transforms.sph2cyl_dust(rc, thetac, phic, rhodust_probset, nr_cyl=mint.nr_cyl_insitu, nz_cyl=mint.ntheta_cyl_insitu)
    
    # rhodust_cyl_old[np.isnan(rhodust_cyl_old)] = 1e-199
    # rhodust_cyl_old[rhodust_cyl_old == 0] = 1e-199

    rhodust_cyl_old = density_2d.clean_dust_density(mint, rhodust_cyl_old)
    rhodust_cyl_probset = density_2d.clean_dust_density(mint, rhodust_cyl_probset)
    
    rr_cyl  = qq_cyl[0]
    zrr_cyl = qq_cyl[1]
    # zz_cyl  = zrr_cyl * rr_cyl
     
    """new function (with comments from Uma)"""
    visc_alpha = para.visc_alpha 
    # rhogas_cyl_new_norm = rhogas_cyl_old.copy() 
    rhodust_cyl_settled_norm = _settle_cyl(mint, qq_cyl, visc_alpha, rr_cyl, zrr_cyl, rhogas_cyl_old, Tgas_cyl_old, rhodust_cyl_old=rhodust_cyl_old, rhodust_cyl_probset=rhodust_cyl_probset, verbose=verbose)
    
    """the method assuming vertically isothermal"""
    # visc_alpha = para.visc_alpha 
    # (removed in v1.8: set_dust_settling_cyl_vert_isothermal, never worked)
    # rhodust_cyl_settled_norm = set_dust_settling_cyl_vert_isothermal(mint, qq_cyl, visc_alpha, nrspec, rr_cyl, zrr_cyl, rhogas_cyl_old, Tgas_cyl_old, rhodust_cyl_input=rhodust_cyl_old, verbose=verbose)

    rhodust_sphr_settled_norm = transforms.cyl2sph_dust(rc, thetac, phic, rr_cyl, zrr_cyl, rhodust_cyl_settled_norm)
    
    # rhodust_sphr_settled_norm[np.isinf(rhodust_sphr_settled_norm)] = 0.0
    # rhodust_sphr_settled_norm[np.isnan(rhodust_sphr_settled_norm)] = 0.0
    rhodust_sphr_settled_norm = density_2d.clean_dust_density(mint, rhodust_sphr_settled_norm)
    
    # renormalization in sph again
    # the mass in rhodust_sph simply from the cyl is not conserved from the problem setup
    for i_dust in range(nrspec):
        rhodust_probset_idust_t = rhodust_probset[:, :, :, i_dust]
        fac1 = np.array([_trapz(rhodust_probset_idust_t[i_r, :, 0], -zz[i_r, :, 0]) for i_r in range(nr)])
        rhodust_settled_idust_t = rhodust_sphr_settled_norm[:, :, :, i_dust]
        fac2 = np.array([_trapz(rhodust_settled_idust_t[i_r, :, 0], -zz[i_r, :, 0]) for i_r in range(nr)])
        norm_factor = fac1/fac2
        rhodust_sphr_settled_norm[:, :, 0, i_dust] = rhodust_sphr_settled_norm[:, :, 0, i_dust] * norm_factor[:, np.newaxis]
        
    # check mass conservation
    mass_t = (rhodust_sphr_settled_norm.sum(3) * mint.vol).sum(0).sum(0).sum(0)
    if verbose:
        logger.info('dust mass after dust settling = %.3e' % (2 * mass_t / const.ms))

    #
    # scale again to get the correct mdiskd (if it is off)
    #
    # rhodust_sphr_settled_norm_intphi = rhodust_sphr_settled_norm.sum(2)
    # rhodust_sphr_settled_norm_intphi = rhodust_sphr_settled_norm_intphi * (para.mdiskd / 2 / mass_t)
    for i_dust in range(nrspec):
        # mdust_orig_foreachsize
        mdust_t_thissize = (rhodust_sphr_settled_norm[:, :, :, i_dust] * mint.vol).sum(0).sum(0).sum(0)
        rhodust_sphr_settled_norm[:, :, :, i_dust] = rhodust_sphr_settled_norm[:, :, :, i_dust] * (mdust_orig_foreachsize[i_dust]/mdust_t_thissize)

    # **NOTE** (developing)
    # update the gas-to-dust mass ratio
    ratio_g2d_grid = rhogas / np.nansum(rhodust_sphr_settled_norm, axis=3) # rhodust_a.sum(3)
    ratio_g2d_grid[ratio_g2d_grid == np.inf] = np.nan
    # ratio_g2d_grid[np.isnan(ratio_g2d_grid)] = 0.0
    
    mint.ratio_g2d = ratio_g2d_grid
    
    logger.info('the new ratio_g2d_grid at top inner disk is')
    logger.info(ratio_g2d_grid[:10, 0, 0])
    
    logger.info('the new ratio_g2d_grid at midplane inner disk is')
    logger.info(ratio_g2d_grid[:10, -1, 0])
    # print(ratio_g2d_grid)
    
    #
    # output
    #
    # if verbose:
    logger.info('the gas-to-dust mass ratio is also updated, and the numbers are saved to mint.ratio_g2d and a local file xxx_ratio_g2d_grid.dat')
    io_radmc.write_grid3d(ratio_g2d_grid, 'ratio_g2d_grid.new')
    
    if verbose:
        mass_corr = (rhodust_sphr_settled_norm.sum(3) * mint.vol).sum(0).sum(0).sum(0)
        logger.info('dust mass after dust settling and re-normalization = %.3e' % (2 * mass_corr / const.ms))

        rhogas_t = np.nansum(rhodust_sphr_settled_norm, axis=3) * mint.ratio_g2d
        rhogas_t[np.isnan(rhogas_t)] = 1e-199
        rhogas_t[rhogas_t <= const.mu] = const.mu
        mgas_out = (rhogas_t * mint.vol).sum(0).sum(0).sum(0) * 2
        logger.info('output gas mass after dust settling and re-normalization = %.3e'%(mgas_out/const.ms))
        
        logger.info('the current working dir for adding dust rim')
        logger.info(os.getcwd())
    
    # save the rhonew for dust mass density
    # rhonew = rhodust_sphr_settled_norm_intphi.copy()
    # rhonew = rhodust_sphr_settled_norm
    # rhonew[np.isnan(rhonew)] = 0
    # rhonew[np.isinf(rhonew)] = 0

    # rhodust_input = rhonew.copy()
    # rhodust_a = place_rhodust_all(mint, rhodust_input)
    # rhodust_a = place_rhodust_all(mint, rhodust_input, bool_dust_fragmentation=mint.bool_dust_fragmentation, 
    # bool_dust_radial_drifting=mint.bool_dust_radial_drifting,
    # tgas_input=Tgas)
    rhodust_a = np.ones(rhodust.shape) * np.nan
    rhodust_a[:, :, :, :] = rhodust_sphr_settled_norm
    with open('dust_density_settled.new', 'w+') as f:
        f.write('1\n')  # Format number
        f.write('%d\n' % (nr * ntheta * nphi))  # Nr of cells
        f.write('%i\n' % (nrspec))  # Nr of dust species
        for i in range(nrspec):
            # data = mint.fracs[i] * rhonew.ravel(order='F')  # Create a 1-D view, fortran-style indexing
            data = rhodust_a[:,:,:,i].ravel(order='F')         # Create a 1-D view, fortran-style indexing
            data.tofile(f, sep='\n', format="%13.6e")
            f.write('\n')

    logger.info('Done with dust settling, the new dust_density_settled.new are written')
    
    return 1
