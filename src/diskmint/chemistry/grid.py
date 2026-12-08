"""Build the cylindrical grid the chemical network runs on (``COinitgrid-*.dat``).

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
from ..thermal import optical_depth

logger = logging.getLogger(__name__)


def write_chemistry_grid(mint, save_name, bool_same_rc_as_radmc3d=False):
    """
    setting up the initial grids and density for chemical network
    for now, we assume dust-gas are well coupled, so that
    the gas is simply get from dust no matter dust settled or not.
    
    Args:
        mint (object): The DiskMINT model object containing the parameters and data.
        save_name (str): The model name to be used for saving the output file.
        
        bool_same_rc_as_radmc3d (bool, optional): Whether to use the same rc grid as from the radmc3d files

    Returns:
        None.
        
        The files needed to run the chemical network is saved to current dir (where the code is running)
    """

    para = mint.parameters
    #  save_name = para.chemical_save_name
    
    nr_cyl = para.nr_cyl_LIME
    nz_cyl = para.nz_cyl_LIME

    """
    #############################
    # Setup the Coordinate Info #
    #############################
    """


    ##################################
    #                                #
    # Read Data as the Initial Input #
    #                                #
    ##################################

    # dustdens = radmc3dPy.analyze.readData(dtemp=True, ddens=True, gtemp=False, binary=False)
    dustdens = _radmc3dpy.readData(dtemp=True, ddens=True, gtemp=False) # , binary=False)
    nrspec = int(dustdens.rhodust.shape[-1])

    rhodust = dustdens.rhodust.copy()
    rhodust_all = np.nansum(rhodust, axis=3)
    
    ratio_g2d_grid_file = 'ratio_g2d_grid.dat'
    if os.path.exists(ratio_g2d_grid_file):
        logger.info('read in the reference ratio_g2d_grid from %s'%(ratio_g2d_grid_file))
        ratio_g2d_grid_readin = io_radmc.read_grid3d(ratio_g2d_grid_file)
        ratio_g2d_grid = ratio_g2d_grid_readin
        ratio_g2d_grid[ratio_g2d_grid == np.inf] = np.nan

        mint.ratio_g2d = ratio_g2d_grid
    
    rhogas = mint.ratio_g2d * rhodust_all
    rhogas[np.isnan(rhogas)] = 0.0
    rhogas[rhogas <= const.mu] = const.mu
    
    ngas = rhogas / const.mu  # number density of molecule; 2.3
    nH = 2.0 * ngas.copy()  # number density of H nuclei; assume all H2
    # nH = rhogas / mu_atom # number density of H nuclei;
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

    Tdust = dustdens.dusttemp.copy()
    Tdust[Tdust < 2.7] = 2.7
    
    Tgas = gas_temperature.solve_gas_temperature(mint, dustdens, Tdust, 
                         bool_temp_decouple=mint.bool_temp_decouple)
    
    Tgas_orig = Tgas.copy()

    """
    NOTE: Oct-18, 2022
    Whether add the Tgas_visc or not will not change the chemical network nor the final results
    """

    """
    # NOTE: feed Tgas_d as Tdust to chemical code
    # NOTE: don't add Tgasvisc for chemical network
    # add . to all int
    """

    #####################################
    # Convert to Cylindrical Coordinate #
    #####################################

    #
    # grid info has been defined in the begginning
    #
    # rhogas_orig = rhogas.copy()
    rhogas_sph = rhogas.copy()
    rhogas_sph[rhogas_sph == 0] = 1e-199
    rhogas_sph[rhogas_sph <= const.mu] = const.mu
    
    # put most grid in the inner disk
    # but with denser grid in the outer part
    # first sample in log grid
    if bool_same_rc_as_radmc3d:
        rc_cyl_set = rc.copy()
        nr_cyl = len(rc_cyl_set)
        mint.parameters.nr_cyl_LIME = nr_cyl
        
    else:
        rc_cyl_set = None
    
    #
    # Convert both dust and gas into cylindrical coordinate
    #
    rc_cyl, zrc_cyl, qq_cyl, rhogas_cyl_old, Tgas_cyl_old = \
        transforms.sph2cyl(rc, thetac, phic, rhogas_sph, Tgas, nr_cyl=nr_cyl, nz_cyl=nz_cyl, rc_cyl_set=rc_cyl_set)
    
    _, _, _, rhodust_cyl_old = \
        transforms.sph2cyl_dust(rc, thetac, phic, rhodust, nr_cyl=nr_cyl, nz_cyl=nz_cyl, rc_cyl_set=rc_cyl_set)

    rhogas_cyl_old[np.isnan(rhogas_cyl_old)] = 1e-199
    rhogas_cyl_old[rhogas_cyl_old <= const.mu] = const.mu

    ngas_cyl_old = rhogas_cyl_old / const.mu
    
    rhodust_cyl_old_all = np.nansum(rhodust_cyl_old, axis=3)
        
    #
    # setup the ratio g2d for LIME grid
    #
    ratio_g2d_LIMEgrid = rhogas_cyl_old / (rhodust_cyl_old_all + 1e-199)
    ratio_g2d_LIMEgrid[rhogas_cyl_old <= 1e-198] = np.nanmax(ratio_g2d_LIMEgrid)
    
    # set up a grid of g2d in the shape of the model grid
    # 
    """
    **TODO** now this g2d grid for LIME (cylindrical) 
    doesn't work very well when the inner grid is small
    since the differences among the cylindrical and spherical
    coordinates. Will have a better function in the future.
    Now it is properly working for constant g2d, but 
    be cautious when you want to set a g2d as a function of r (cylindrical-r) or R (spherical-R).
    """
    logger.info('%s %s %s %s %s', 'Grid in Cylindrical Coordinate: ', rhogas_cyl_old.shape, rc_cyl.shape, zrc_cyl.shape, rhodust_cyl_old.shape)

    #############################################
    # Compute tau in the cylindrical coordinate #
    #############################################
    #
    # Note here taux in spherical coordinate, tauz and dtauz in cylindrical coordinate
    #
    taux, tauz_up_cyl, tauz_dn_cyl, dtauz_cyl = optical_depth.optical_depth_cyl(dustdens, rc_cyl, zrc_cyl, rhodust_cyl_old, nrspec)

    #
    # If the taux in cylindrical coordinate is wanted, run the following block
    #
    taux_in = np.zeros([taux.shape[0], taux.shape[1], 1])
    taux_in[:, :, 0] = taux.copy()
    taux_in[taux_in == 0] = 1e-300

    ###########################################
    # also setup the Tdust as the Tdust(aave) #
    # where aave = np.sqrt(amax * amin)       #
    ###########################################

    a_ave_whole = np.sqrt(para.amin_all * para.amax_all)

    i_a_ave_whole = np.where(np.abs(mint.a_ave - a_ave_whole) == np.min(np.abs(mint.a_ave - a_ave_whole)))[0]
    n_iainrange = len(i_a_ave_whole)

    Tdust_aave_in_all = np.zeros(list(Tdust.shape[0:3]) + [n_iainrange])

    i_a_t = -1
    for i_a_ave_whole in np.where(np.abs(mint.a_ave - a_ave_whole) == np.min(np.abs(mint.a_ave - a_ave_whole)))[0]:
        i_a_t = i_a_t + 1
        Tdust_aave_in_all[:, :, :, i_a_t] = Tdust[:, :, :, i_a_ave_whole]

    """
    NOTE: now I am simply take an average of the Tdust
    that is close enough to the averaged a.
    """
    assert Tdust_aave_in_all.shape[3] == n_iainrange, 'not correct number of dust species are saved into the Tdust aave [%i] != [%i]' % \
        (Tdust_aave_in_all.shape[3], n_iainrange)
    Tdust_aave_in = Tdust_aave_in_all.sum(3) / n_iainrange

    rc_cyl, zrc_cyl, qq_cyl, taux_cyl_old, Tdust_aave_cyl_old = \
        transforms.sph2cyl(rc, thetac, phic, taux_in, Tdust_aave_in, nr_cyl=nr_cyl, nz_cyl=nz_cyl, rc_cyl_set=rc_cyl_set)

    ###############################################
    # Clean the output file for running chemistry #
    ###############################################

    # Replace both infinite and NaN values with 1e-299
    tauz_up_cyl  = np.where(np.isfinite(tauz_up_cyl), tauz_up_cyl, 1e-299)
    tauz_dn_cyl  = np.where(np.isfinite(tauz_dn_cyl), tauz_dn_cyl, 1e-299)
    dtauz_cyl    = np.where(np.isfinite(dtauz_cyl), dtauz_cyl, 1e-299)
    ngas_cyl_old = np.where(np.isfinite(ngas_cyl_old), ngas_cyl_old, 1e-299)
    
    #################################
    # Convert ngas (molecule) to nH #
    #################################

    # each H2 molecule has 2 H nuclei
    # and assume gas are all H2 molecule 
    # and H nuclei is mainly in H2 molecule
    # so that the total H nuclei number is simply H2 * 2.
    nH_cyl = ngas_cyl_old.copy() * 2.
    
    ##############################
    # calculate the dust moments #
    ##############################
    """ (new feature) 01/08/2025
    also save the dust moment here
    these will be used in the chemical network
    to get the correct grain surface chemistry
    """ 
    # convert the dust to cyl coordinate
    _, _, _, rhodust_cyl_old = \
        transforms.sph2cyl_dust(rc, thetac, phic, rhodust, nr_cyl=nr_cyl, nz_cyl=nz_cyl, rc_cyl_set=rc_cyl_set)
    
    # rhodust_cyl_old[np.isnan(rhodust_cyl_old)] = 1e-199
    # rhodust_cyl_old[rhodust_cyl_old == 0] = 1e-199
    
    rhodust_cyl_old = density_2d.clean_dust_density(mint, rhodust_cyl_old)
    
    # rr_cyl  = qq_cyl[0]
    # zrr_cyl = qq_cyl[1]
    # zz_cyl  = zrr_cyl * rr_cyl
    
    # set up the empty arrays
    ndust = np.zeros(rhodust_cyl_old.shape) # number density of dust grains
    ndusta = np.zeros(rhodust_cyl_old.shape) # ndust * a
    ndusta2 = np.zeros(rhodust_cyl_old.shape) # ndust * a^2
    
    rhogr = para.rhobulk # the bulk density of the grain
    
    for i_dust in range(nrspec):
        adust = mint.a_ave[i_dust] # Dust size in cm 
        rhodust_cyl_a = rhodust_cyl_old[:, :, :, i_dust] # the mass density of the grain at size a
        
        massgr = rhogr * (4/3) * np.pi * adust**3 # the mass of the grain (note, the size a is the radii of the grain)
        ndust_cyl_a = rhodust_cyl_a / (massgr) # the number density of the grain at size a
        
        ndust[:, :, :, i_dust] = ndust_cyl_a
        ndusta[:, :, :, i_dust] = ndust_cyl_a * adust
        ndusta2[:, :, :, i_dust] = ndust_cyl_a * adust * adust
        
    # then calculate the sum of these dust moments
    ndust_all = np.nansum(ndust, axis=3)
    ndusta_all = np.nansum(ndusta, axis=3)
    ndusta2_all = np.nansum(ndusta2, axis=3)  
    
    #########################################
    # Save and Create the CO init Grid file #
    #########################################

    #
    # In Cyl Coordinate
    #
    row_numb = len(rc_cyl) * len(zrc_cyl)
    # col_numb = 11

    # X_H2   = 0.5             # Fraction of H2 molecule
    # ratio_ng2CO = 1.4e-4     # ratio from gas density to CO
    # conv_factor_12co = 1     # ratio from CO to 12CO
    # conv_factor_13co = 1/50  # ratio from CO to 13CO
    # conv_factor_c18o = 1/500 # ratio from CO to C18O
    # X_12CO = ratio_ng2CO
    # X_13CO = ratio_ng2CO * conv_factor_13co
    # X_C18O = ratio_ng2CO * conv_factor_c18o

    logger.info('%s %s', 'Chemistry File To be Saved at: ', save_name)
    logger.info('%s %s %s', 'Grid for LIME and Chemistry: (nr, nz) = ', nr_cyl, nz_cyl)
    
    save_file = 'COinitgrid-' + save_name + '-cyl.dat'
    logger.info('%s %s', 'The Saving Name: ', save_file)

    with open(save_file, 'w+') as f:
        f.write('ROW NUMBER=' + str(int(row_numb)) + ' (cgs units)\n')
        f.write('Nr=' + str(int(len(rc_cyl))) + '\n')
        f.write('Nz=' + str(int(len(zrc_cyl))) + '\n')
        f.write('r[cm],z/r,z[cm],n_H[cm**-3],Tgas[K],tauv_star,tauv_zup,tauv_zdn,dtauv_z,Tdust[K],ndust[cm**-3],ndusta[cm**-2],ndusta2[cm**-1],g2d_mass_ratio\n')
        for i_r in range(len(rc_cyl)):
            # for i_zr in range(len(zrc_cyl)):
            for i_zr in np.arange(len(zrc_cyl) - 1, -1, -1):
                # all in cgs units
                rincm_t = rc_cyl[i_r]
                zrr_t   = zrc_cyl[i_zr]
                zincm_t = zrc_cyl[i_zr] * rc_cyl[i_r]
                n_H_t   = nH_cyl[i_r, i_zr, 0]
                T_gas_t = Tgas_cyl_old[i_r, i_zr, 0]
                """
                NOTE: Tdust is only input to LIME and not to chemical network
                if you are not using LIME, then this column is not needed.
                """
                T_dust_t  = Tdust_aave_cyl_old[i_r, i_zr, 0]  # only input to LIME
                taux_t    = taux_cyl_old[i_r, i_zr, 0]
                tauz_up_t = tauz_up_cyl[i_r, i_zr]
                tauz_dn_t = tauz_dn_cyl[i_r, i_zr]
                dtauz_t   = dtauz_cyl[i_r, i_zr]
                """also save the dust moments here"""
                ndust_t   = ndust_all[i_r, i_zr, 0]
                ndusta_t  = ndusta_all[i_r, i_zr, 0]
                ndusta2_t = ndusta2_all[i_r, i_zr, 0]
                """now also save the gas-to-dust mass ratio"""
                ratiogtd_t = ratio_g2d_LIMEgrid[i_r, i_zr, 0]

                this_line = \
                    ' {:.3E},'.format(rincm_t) + \
                    ' {:.3E},'.format(zrr_t) + \
                    ' {:.3E},'.format(zincm_t) + \
                    ' {:.3E},'.format(n_H_t) + \
                    ' {:.3E},'.format(T_gas_t) + \
                    ' {:.3E},'.format(taux_t) + \
                    ' {:.3E},'.format(tauz_up_t) + \
                    ' {:.3E},'.format(tauz_dn_t) + \
                    ' {:.3E},'.format(dtauz_t) + \
                    ' {:.3E},'.format(T_dust_t) + \
                    ' {:.3E},'.format(ndust_t) + \
                    ' {:.3E},'.format(ndusta_t) + \
                    ' {:.3E},'.format(ndusta2_t) + \
                    ' {:.3E}'.format(ratiogtd_t) + \
                    '\n'
                
                # NOTE: last col does not contain ','

                # ' {:.3E},'.format(T_dust_t)  +\
                # ' {:.3E},'.format(X_H2)    +\
                # ' {:.3E},'.format(X_12CO)  +\
                # ' {:.3E},'.format(X_13CO)  +\
                # ' {:.3E}'.format(X_C18O)  +\

                f.write(this_line)
    
    """
    #
    # Sphr Coordinate is not used now
    #
    #
    # In Sphr Coordinate
    #
    alphac = np.pi/2 - thetac
    row_numb = len(rc) * len(alphac)

    # X_H2   = 0.5             # Fraction of H2 molecule
    # ratio_ng2CO = 1.4e-4     # ratio from gas density to CO
    # conv_factor_12co = 1     # ratio from CO to 12CO
    # conv_factor_13co = 1/50  # ratio from CO to 13CO
    # conv_factor_c18o = 1/500 # ratio from CO to C18O
    # X_12CO = ratio_ng2CO
    # X_13CO = ratio_ng2CO * conv_factor_13co
    # X_C18O = ratio_ng2CO * conv_factor_c18o

    with open('COinitgrid-' + save_name + '-sph.csv', 'w+') as f:
    #     f.write('ROW NUMBER:   ' + str(int(row_numb)) + ' (cgs units)\n')
        # f.write('R[cm],pi/2-theta,n_H[cm**-3],Tgas[K],Av_star,T_dust[K],X_H2,X_12CO,X_13CO,X_C18O\n')
        f.write('R[cm],pi/2-theta,n_H[cm**-3],Tgas[K],tauv_star\n')
        for i_r in range(len(rc)):
            # for i_zr in range(len(zrc_cyl)):
            for i_zr in np.arange(len(alphac)-1, -1, -1):
                # all in cgs units
                rincm_t   = rc[i_r]
                alpha_t   = alphac[i_zr]
                n_H_t     = ngas[i_r, i_zr, 0]
                T_gas_t   = Tgas[i_r, i_zr, 0]
                # T_dust_t  = Tdust[i_r, i_zr, 0, -1]
                taux_t    = taux[i_r, i_zr]

                this_line = \
                ' {:.3E},'.format(rincm_t)   +\
                ' {:.3E},'.format(alpha_t) +\
                ' {:.3E},'.format(n_H_t)     +\
                ' {:.3E},'.format(T_gas_t)   +\
                ' {:.3E}'.format(taux_t)    +\
                '\n'

                # ' {:.3E},'.format(T_dust_t)  +\
                # ' {:.3E},'.format(X_H2)    +\
                # ' {:.3E},'.format(X_12CO)  +\
                # ' {:.3E},'.format(X_13CO)  +\
                # ' {:.3E}'.format(X_C18O)  +\

                f.write(this_line)
    """
    return 1
