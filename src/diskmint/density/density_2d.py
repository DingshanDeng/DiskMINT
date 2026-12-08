"""The full 2-D structure: dust density per size bin and the gas-to-dust ratio grid.

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import logging

import numpy as np
from scipy import interpolate

from .. import constants as const
from ..experimental import dust_evolution

logger = logging.getLogger(__name__)


def place_ratio_g2d(ratio_g2d, shape=None, 
                    rc_cyl=None, zrc_cyl=None, 
                    rc=None, thetac=None, phic=None, 
                    nr_dense=None, ntheta_dense=None, 
                    rc_cyl_set = None,
                    method_polate1='linear', method_polate2='linear', 
                    coord='cyl', ratio_g2d_outgrid=100.):
    """
    **NOTE** (Developing)
    Places the g2d ratio values based on the provided input.

    Args:
        ratio_g2d (float or ndarray): The g2d ratio values to be placed.
        it can be either constant (float or int)
        or an array contains ratio_g2d[:, 0] as the radial grid (in cm)
        and the ratio_g2d[:, 1] as the corresponding gtd value at each radii.
        
        shape (list): the shape of the target coordinate.
        
        **NOTE**(Developing)
        rc_cyl_set (ndarry, optional): the cylindrical coordinate we want, this is used for sph coordinate, where we also need to do the conversion.
        
        TBA

    Returns:
        ndarray: The placed g2d ratio values.

    Description:
    This function places the g2d ratio values based on the provided input. The placement can be a constant value
    (float or int) or a function of radius. The function checks the type and shape of the input to determine the
    appropriate placement approach.

    If the g2d ratio is a constant value, the function prints a message indicating that the ratio is set up as a
    constant. If the g2d ratio is a function of radius, the function checks if the shape of the input matches the
    desired shape. If it matches, the function prints a message indicating that the pre-set function will be used.
    Otherwise, if the shape does not match or is not 2D, the function treats the input as a reference value and
    performs interpolation to generate the estimated ratio_g2d.
    """
    #  print(type(ratio_g2d))
    #  print(ratio_g2d.shape)
    
    if type(ratio_g2d) in [int, float, np.int32, np.int64, np.float32, np.float64]:
        logger.info('the g2d ratio set up is a constant (float or float64 or integer), with ratio_g2d=%.2f' % (ratio_g2d))

        return ratio_g2d

    elif coord == 'cyl':
        logger.info('sample the g2d to cylindrical coordinate acoording to cyl and the shape')

        if shape == None:
            nr, nz, nphi = len(rc_cyl), len(zrc_cyl), len(phic)
            shape = tuple(np.array([nr, nz, nphi]))

        if ratio_g2d.shape == shape:
            logger.info('the shape of set up ratio_g2d matches with the sigmad,\nthus using the pre-set ratio g2d grid')

            return ratio_g2d

        else:
            assert len(ratio_g2d.shape) == 2,\
                'the shape of ratio_g2d does not match with the grid,'+\
                'nor a 2d reference function.\n'+\
                'It has to be a 3d grid that matches with the spatial grid in radmc3d (in spherical coordinate) or '+\
                'a reference 2d array (refer to the example).'
            logger.info('the set up ratio_g2d is a reference value, '+\
                'interpolate will be made to generate the estimated ratio_g2d at different spatial grid')

            # the reference ratio g2d is the one setup in the parameters.py
            # ratio_g2d_reference = np.loadtxt('Ratio_of_Luminosity.txt')
            ratio_g2d_reference = ratio_g2d.copy()

            # note that here the xdata and ydata is setup as the [:,0] and [:,1] in the dat
            x_data = ratio_g2d_reference[:, 0]  # df_read['radial[cm]'].values * au
            y_data = ratio_g2d_reference[:, 1]  # df_read['g2d'].values

            # extending the y value using the inner and outer edge of the y values
            x_fit = rc_cyl.copy()
            y_fit = np.interp(x_fit, x_data, y_data, left=None, right=None, period=None)
            y_fit[x_fit < 0.5 * (x_data[0] + x_data[1])] = y_data[0]
            y_fit[x_fit > np.max(x_data)] = y_data[-1]

            ratio_g2d_grid_cyl = np.ones(list(shape))
            # set up the whole vertical layer (same r in cyl coordinate) with the same gtd ratio
            for j_height in np.arange(shape[1]):
                ratio_g2d_grid_cyl[:, j_height, 0] = y_fit

            return ratio_g2d_grid_cyl

    else:
        # here coord == 'sph'
        logger.info('the g2d ratio is setup as a function of radius and it needs to be sampled to spherical coordinate')

        if shape == None:
            nr, ntheta, nphi = len(rc), len(thetac), len(phic)
            shape = tuple(np.array([nr, ntheta, nphi]))
        else:
            nr, ntheta, nphi = shape

        if ratio_g2d.shape == shape:
            logger.info('the shape of set up ratio_g2d matches with the sigmad,\nthus using the pre-set ratio g2d grid')

            return ratio_g2d

        else:
            assert len(ratio_g2d.shape) == 2, \
                'the shape of ratio_g2d does not match with the grid,'+\
                ' nor a 2d reference function.\nIt has to be a 3d grid that matches with the spatial grid in radmc3d'+\
                '(in spherical coordinate) or a reference 2d array (refer to the example).'
            logger.info('the set up ratio_g2d is a reference value,'+\
                  'interpolate will be made to generate the estimated ratio_g2d at different spatial grid')

            # DENSE grid
            if nr_dense is None:
                nr_dense = 5 * nr
            if ntheta_dense is None:
                ntheta_dense = 5 * ntheta
            
            # the reference ratio g2d is the one setup in the parameters.py
            # ratio_g2d_reference = np.loadtxt('Ratio_of_Luminosity.txt')
            ratio_g2d_reference = ratio_g2d.copy()

            # note that here the xdata and ydata is setup as the [:,0] and [:,1] in the dat
            x_data = ratio_g2d_reference[:, 0]  # df_read['radial[AU]'].values * au
            y_data = ratio_g2d_reference[:, 1]  # df_read['g2d'].values

            # the mesh grid for the desired spherical coordinate
            qq = np.meshgrid(rc, thetac, phic, indexing='ij')
            rr = qq[0]  # Spherical R 
            tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
            # the cyl grid made to better sample the g2d
            
            #
            # New Grid for Sampling in the scipy griddata regridding
            # The new grid will exactly in r and z/r grids
            # 
            if rc_cyl_set is None: 
                rc_new_cyl = np.logspace(np.log10(0.95 * np.min(rc)), np.log10(1.05 * np.max(rc)), int(nr_dense / 3))
            else:
                rc_new_cyl = rc_cyl_set
            
            zrc_new_cyl = np.linspace(np.min(1 / np.tan(tt)), np.max(1 / np.tan(tt)), int(ntheta_dense / 3))

            x_fit = rc_new_cyl.copy()
            y_fit = np.interp(x_fit, x_data, y_data, left=None, right=None, period=None)
            y_fit[x_fit < 0.5 * (x_data[0] + x_data[1])] = y_data[0]
            y_fit[x_fit > np.max(x_data)] = y_data[-1]

            # put the ratio in the new cylindrical coordinate
            ratio_g2d_grid_cyl = np.ones([len(rc_new_cyl), len(zrc_new_cyl)])
            # set up the whole vertical layer (same r in cyl coordinate) with the same gtd ratio
            for j_height in np.arange(len(zrc_new_cyl)):
                ratio_g2d_grid_cyl[:, j_height] = y_fit

            """
            # now we get the ratio_g2d_grid in the cylindrical grid,
            # we then need to sample it to the spherical grid that the radmc3d requires.
            """
            
            qq_cyl = np.meshgrid(rc_new_cyl, zrc_new_cyl, phic, indexing='ij')
            rr_cyl = qq_cyl[0]
            zrr_cyl = qq_cyl[1]

            # flatten the coordinate
            R_flat_cyl = np.sqrt(rr_cyl.flatten() ** 2 + (zrr_cyl.flatten() * rr_cyl.flatten()) ** 2)
            tt_flat_cyl = np.pi / 2 - np.arctan(zrr_cyl.flatten())

            ratio_g2d_grid_flat_cyl = ratio_g2d_grid_cyl.flatten()

            #
            # DENSE grid for first sampling back
            #
            # Make Meshgrid
            rc_dense = rc.copy() # np.logspace(np.log10(np.min(rc)), np.log10(np.max(rc)), nr_dense)
            while len(rc_dense) <= nr_dense:
                rc_dense = np.hstack([rc_dense, 0.5 * (rc_dense[:-1] + rc_dense[1:])])
            rc_dense = np.sort(rc_dense)
            
            thetac_dense = thetac.copy()
            while len(thetac_dense) <= ntheta_dense:
                thetac_dense = np.hstack([thetac_dense, 0.5 * (thetac_dense[:-1] + thetac_dense[1:])])
            thetac_dense = np.sort(thetac_dense)

            qq_dense = np.meshgrid(rc_dense, thetac_dense, phic, indexing='ij')
            rr_dense = qq_dense[0]  # Spherical R 
            tt_dense = qq_dense[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
            # zr_dense = np.pi/2.e0 - qq_dense[1]

            nr_dense = len(rc_dense)
            ntheta_dense = len(thetac_dense)

            # sampling to the DENSE spherical coordinate
            ratio_g2d_grid_sph_dense_new = np.zeros([nr_dense, ntheta_dense, nphi])
            ratio_g2d_grid_sph_dense_new = interpolate.griddata((np.log10(R_flat_cyl / const.au), tt_flat_cyl),
                                                                ratio_g2d_grid_flat_cyl,
                                                                (np.log10(rr_dense / const.au), tt_dense),
                                                                method=method_polate1)

            # Make Flat data for further sampling back to COARSE grid
            rr_flat_dense_new = rr_dense[:, :, 0].flatten()
            tt_flat_dense_new = tt_dense[:, :, 0].flatten()
            ratio_g2d_grid_sph_flat_dense_new = ratio_g2d_grid_sph_dense_new[:, :].flatten()

            #
            # New Grid for Sampling in the scipy griddata regridding
            # Now the grid is swiched back to the original grids
            # 
            qq = np.meshgrid(rc, thetac, phic, indexing='ij')
            rr = qq[0]  # Spherical R 
            tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
            zr = np.pi / 2.e0 - qq[1]
            zz = np.sin(zr) * rr

            #
            # Regridding to a New Grid
            # Adopt method of 'linear' because of undersampling
            #
            ratio_g2d_grid_sph = np.zeros([nr, ntheta, nphi])
            ratio_g2d_grid_sph = interpolate.griddata((np.log10(rr_flat_dense_new / const.au), tt_flat_dense_new),
                                                      ratio_g2d_grid_sph_flat_dense_new, (np.log10(rr / const.au), tt),
                                                      method=method_polate2)

            # get the output
            ratio_g2d = ratio_g2d_grid_sph.copy()
            # set the nan values (out of grid) points to the reference g2d
            # those regions don't matter because they should be very low density regions
            ratio_g2d[np.isnan(ratio_g2d)] = ratio_g2d_outgrid

            return ratio_g2d


def clean_dust_density(mint, rhodust):
    """
    Cleans a 4D dust density array by replacing non-finite values with 0.0 and 
    applying a minimum threshold for each dust species.

    Args:
        rhodust (ndarray): A 4D array of dust density values with shape (dim1, dim2, dim3, nrspec).
        mint (object): An object containing simulation parameters. Must have an attribute `fracs`
                       that provides the dust fractions for each species.

    Returns:
        ndarray: The cleaned 4D dust density array with the same shape as the input.
        
    Description:
        This function performs the following steps:
            1. Replaces any NaN or infinite values in the input array with 0.0.
            2. Computes the minimum dust density threshold for each dust species using the formula:
               rhodust_min = const.mu * 0.01 * mint.fracs
            3. Reshapes the computed thresholds for broadcasting across the first three dimensions.
            4. Applies the threshold across all dust species simultaneously using element-wise maximum.
    """
    # Copy the input array to avoid modifying it in place.
    rhodust_clean = rhodust.copy()

    # Clean up the array by replacing NaN and infinite values with 0.0
    rhodust_clean[~np.isfinite(rhodust_clean)] = 0.0

    # Calculate the minimum dust density for each dust species.
    # Ensure mint.fracs is converted to a NumPy array.
    rhodust_min = const.mu * 0.01 * np.array(mint.fracs)

    # Reshape the threshold array for broadcasting: shape becomes (1, 1, 1, nrspec)
    rhodust_min = rhodust_min.reshape(1, 1, 1, -1)

    # Apply the threshold by taking the element-wise maximum between the array and the threshold.
    rhodust_clean = np.maximum(rhodust_clean, rhodust_min)

    return rhodust_clean


def place_dust_sizes(mint, rhod_total_input,
                      rhodust_a_input = None, 
                      bool_dust_fragmentation=False,
                      bool_dust_radial_drifting=False,
                      tgas_input=[], 
                      verbose=True):
    """
    **NOTE** (Developing)
    
    Place the dust densities for each sub species.
    
    Args:
        mint (object): The DiskMINT model object containing the parameters and data.
        rhod_total_input (ndarray): the input rhodust for all.
                                    rhod_total = rhogas / ratio_g2d.
        rhodust_a_input (ndarray): the input rhodust for each size. 
                                   Default is none, and the rhodust_a will be set according to
                                   the rhod_total_input. 
        bool_dust_fragmentation (bool): if true, the rhodust will be distributed according to
                                 the size of each grains for each size bins.
                                 the fragmentation is based on the surface density of the gas,
                                 and depends on the fragmentation threshold (ufrag), 
                                 viscous alpha (alphat), and the grain material density (rhogr).
        bool_dust_radial_drifting (bool): if true, the rhodust will be drifted in. We move all the grains that need to drift (a > a_drift) inside the radius_drift (in the unit of au), and keep the total masses for each grains be exactly the same.
        tgas_input (ndarray): the gas temperature, used to relocate the dust grains per sizes
        verbose (bool): whether to print on screen for debugging
        
        TBA

    Returns:
        rhodust_a: The placed rhodust for each species.
        
    Descriptions:
        Currently we can set up two different dust surface density profiles, 
        and each has a sigma_i.
        
        Here we set up not only the sigma_i for each dust components, but also
        the subspecies (distribut to each dust size bins) rho_i_j.
    
    **NOTE**
    What is new:
        Adding the function of distributing the grains with different sizes to different sigmad,
        so now the sigmad would also be a function of size (a).
    """
    
    para = mint.parameters
    
    ############
    # this section below (defining sigmad_1 and sigmad_2) 
    # enables us to set up two different dust sigmad distributions
    # This is for TWO completely different dust species, so we can have two species with two 
    # different sigmad. This is useful when we want to add an inner disk for example.
    ############
    
    #
    # Set up the rhodust grid from the rhodust all
    #
    
    if rhodust_a_input is None:
        # set up the fraction grid for each dust species
        fracgrid_total_dust_1 = mint.sigmad_1/mint.sigmad
        fracgrid_total_dust_2 = mint.sigmad_2/mint.sigmad

        if verbose:
            logger.info('-------------------------')
            index_t = (fracgrid_total_dust_1 + fracgrid_total_dust_2 - 1 < 1e-90)
            logger.info('%s %s', 'check: where the total of sigma is not 1:', mint.sigmad[index_t])

        # set up the fraction of the dust for each size bin
        fracs_sizebin_dust_1 = np.array(mint.fracs[0:para.nr_dust_1])
        fracs_sizebin_dust_2 = np.array(mint.fracs[para.nr_dust_1:para.nr_dust_1+para.nr_dust_2])
        if verbose:
            logger.info('%s %s %s', 'frac for dust1, dust2:', np.average(fracgrid_total_dust_1), np.average(fracgrid_total_dust_2))
            logger.info('%s %s', 'frac_dust_1:', fracs_sizebin_dust_1)
            logger.info('%s %s', 'frac_dust_2:', fracs_sizebin_dust_2)
            logger.info('%s %s %s', 'sum of frac1, frac2:', np.sum(fracs_sizebin_dust_1), np.sum(fracs_sizebin_dust_2))

        if verbose:
            logger.info('-------------------------')
            index_t = (mint.rhod * fracgrid_total_dust_1 - mint.rhod_1 < 1e-90)
            logger.info('%s %s', 'check: where the rhod_1 is not correctly cast to fraction_1:', mint.sigmad[index_t])

        rhodust_a = np.zeros(list(mint.rhod.shape) + [para.dust_spec_nr])
        # mdust_orig_eachsize = np.zeros(list(mint.rhod.shape) + [para.dust_spec_nr])
        i_dust = -1
        for i_sizebin in np.arange(para.nr_dust_1):
            i_dust += 1
            rhodust_a[:, :, :, i_dust] = rhod_total_input * fracgrid_total_dust_1 * fracs_sizebin_dust_1[i_sizebin]
            # mdust_orig_eachsize[i_dust] = (rhodust_a[:, :, :, i_dust] * mint.vol).sum(0).sum(0).sum(0)

        for i_sizebin in np.arange(para.nr_dust_2):
            i_dust += 1
            rhodust_a[:, :, :, i_dust] = rhod_total_input * fracgrid_total_dust_2 * fracs_sizebin_dust_2[i_sizebin]
            # mdust_orig_eachsize[i_dust] = (rhodust_a[:, :, :, i_dust] * mint.vol).sum(0).sum(0).sum(0)
    else:
        # take the input rhodust_a
        rhodust_a = rhodust_a_input
        
    if bool_dust_fragmentation:
        rhodust_a, rhodust_a_orig = dust_evolution.apply_fragmentation_limit(
            mint, para, rhodust_a, rhod_total_input, tgas_input, verbose)

    if bool_dust_radial_drifting:
        rhodust_a, rhodust_a_orig = dust_evolution.apply_radial_drift(mint, para, rhodust_a, verbose)
    
    if verbose:
        logger.info('-------------------------')
        logger.info('place dust density for each subspecies and sub sizes')
        
        logger.info('%s %s', 'the size of rhodust_all: ', rhodust_a.shape)
        
        mass_t = 2 * (rhod_total_input * mint.vol).sum(0).sum(0).sum(0)
        logger.info('input dust disk mass = %.3e [ms]'%(mass_t/const.ms))

        if bool_dust_fragmentation:
            logger.info('output disk mass before dust grain fragmentation')
            rhodust_a_total = rhodust_a_orig.sum(3)
            mass_t = 2 * (rhodust_a_total * mint.vol).sum(0).sum(0).sum(0)
            logger.info('output dust disk mass = %.3e [ms]'%(mass_t/const.ms)) 
        
            logger.info('-------')
            logger.info('after dust grain relocating')
        
        rhodust_a_total = np.nansum(rhodust_a, axis=3)
        mass_t = 2 * (rhodust_a_total * mint.vol).sum(0).sum(0).sum(0)
        logger.info('output dust disk mass = %.3e [ms]'%(mass_t/const.ms))

        rhodust_a_total = np.nansum(rhodust_a[:, :, :, 0:para.nr_dust_1], axis=3)
        mass_t = 2 * (rhodust_a_total * mint.vol).sum(0).sum(0).sum(0)
        logger.info('output primary dust disk mass = %.3e [ms]'%(mass_t/const.ms))

        rhodust_a_total = np.nansum(rhodust_a[:, :, :, para.nr_dust_1:], axis=3)
        mass_t = 2 * (rhodust_a_total * mint.vol).sum(0).sum(0).sum(0)
        logger.info('output secondary dust disk mass = %.3e [ms]'%(mass_t/const.ms))
    
    """
    do not convert the mass back because there might be some grains should have smaller mass now;
    we should do this properly above by checking their masses
    """
    # # make sure the mass is conservative to the dust mass that was set up
    # rhodust_a_total = rhodust_a.sum(3)
    # mass_t = 2 * (rhodust_a_total * mint.vol).sum(0).sum(0).sum(0)
    # rhodust_a = rhodust_a * (para.)
    
    """
    Put some minimum values for the rhodust to avoid numerical issues
    """
    rhodust_a = clean_dust_density(mint, rhodust_a)
    
    return rhodust_a


def g2d_grid(mint, para, bool_initial_setup=False):
    """
    # set up a grid of g2d in the shape of the model grid

    Args:
        bool_initial_setup (bool): if true, put the ratio_g2d_setup to the class
    """

    if hasattr(para, 'ratio_g2d') and para.ratio_g2d is not None:
        #  print('case 1')
        ratio_g2d_set = para.ratio_g2d
    else:
        #  print('case 2')
        ratio_g2d_set = para.ratio_g2d_global

    """
    dev
    put up a grid of g2d in the DiskMINT model
    """
    # ratio_g2d_set = copy.deepcopy(ratio_g2d)
    #  print(ratio_g2d_set)
    # ratio_g2d     = place_ratio_g2d(ratio_g2d_set, self.sigmad.shape, self.rc)
    ratio_g2d_grid = place_ratio_g2d(ratio_g2d_set, rc=mint.rc, thetac=mint.thetac, phic=mint.phic, coord='sph', ratio_g2d_outgrid=para.ratio_g2d_global, rc_cyl_set=mint.rc)

    mint.ratio_g2d = ratio_g2d_grid

    if bool_initial_setup:
        mint.ratio_g2d_setup = mint.ratio_g2d
        mint.sigmagas_setup = mint.sigmad_setup * mint.ratio_g2d_setup

    return 1


def gas_from_dust(mint, para, bool_initial_setup=False):
    """
    # set up the gas density accordingly to the dust disk

    Args:
        bool_initial_setup (bool): if true, put the rhogas_setup (not used now) and the mdiskg_setup to the code 

    Returns:
        add rhogas
        and mdiskg_setup to the mint class

    Description:
        TBA
    """

    if hasattr(mint, 'ratio_g2d'):
        pass
    else:
        mint.setup_g2d_grid(para, bool_initial_setup=bool_initial_setup)

    mint.rhogas = mint.rhod * mint.ratio_g2d

    if hasattr(mint, 'vol'):
        pass
    else:
        mint.calculate_volume()

    if bool_initial_setup:
        # # record the initial rhogas setup
        # self.rhogas_setup = self.rhogas
        # calculate the total disk gas mass in the volume
        mint.mdiskg_setup = (mint.rhogas*mint.vol).sum(0).sum(0).sum(0) * 2

    return 1
