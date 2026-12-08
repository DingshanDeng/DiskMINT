"""Surface density Sigma(r) placed on the model grid.

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import logging

import numpy as np
from scipy import interpolate

from .. import constants as const
from ..constants import au

logger = logging.getLogger(__name__)


def place_surface_density(sigmad_input, shape=None, 
                          rc_cyl=None, zrc_cyl=None, 
                          rc=None, thetac=None, phic=None, 
                          nr_dense=500, ntheta_dense=500, 
                          method_polate1='linear', method_polate2='linear', 
                          coord='cyl'):
    """ 
    **NOTE** (Developing)
    Places the surface density values based on the provided input.

    **NOTE** call the sigma to sigmad to avoid confusion.
    
    Args:
        sigmad_input (ndarray): The sigmad_input. It needs to be in the format of 2d array where the first col is radius, and the 2nd col is sigmad.
        
        shape (list): the shape of the target coordinate.
        
        TBA

    Returns:
        ndarray: The placed surface density ratio values.

    Description:
    This function places the surface density distributions ratio values based on the provided input. 
    The placement needs to be a function of radius. It first checks the type and shape of the input to determine the appropriate placement approach. The function checks if the shape of the input matches the desired shape. If it matches, the function prints a message indicating that the pre-set function will be used. Otherwise, if the shape does not match or is not 2D, the function treats the input as a reference value and performs interpolation to generate the estimated surface density distribution (sigmad_output).
    """
    #  print(type(sigmad_input))
    #  print(sigmad_input.shape)

    if coord == 'cyl':
        logger.info('sample the sigma to cylindrical coordinate acoording to cyl and the shape')

        if shape == None:
            nr, nz, nphi = len(rc_cyl), len(zrc_cyl), len(phic)
            shape = np.array([nr, nz, nphi])

        if sigmad_input.shape == shape:
            logger.info('the shape of set up sigmad_input matches with the sigmad,\nthus using the pre-set ratio sigma grid')

            return sigmad_input

        else:
            # here coord == 'sph'
            assert len(sigmad_input.shape) == 2,\
                'the shape of sigmad_input does not match with the grid,'+\
                'nor a 2d reference function.\n'+\
                'It has to be a 3d grid that matches with the spatial grid in radmc3d (in spherical coordinate) or '+\
                'a reference 2d array (refer to the example).'
            
            logger.info('the set up sigmad_input is a reference value, '+\
                'interpolate will be made to generate the estimated sigmad_input at different spatial grid')

            # the reference ratio sigma is the one setup in the parameters.py
            # sigmad_input_reference = np.loadtxt('Ratio_of_Luminosity.txt')
            sigmad_input_reference = sigmad_input.copy()

            # note that here the xdata and ydata is setup as the [:,0] and [:,1] in the dat
            x_data = sigmad_input_reference[:, 0]  # df_read['radial[cm]'].values * au
            y_data = sigmad_input_reference[:, 1]  # df_read['sigma'].values

            x_fit = rc_cyl.copy()
            y_fit = np.interp(x_fit, x_data, y_data, left=None, right=None, period=None)
            y_fit[x_fit < 0.5 * (x_data[0] + x_data[1])] = y_data[0]
            y_fit[x_fit > np.max(x_data)] = y_data[-1]

            sigmad_input_grid_cyl = np.ones(list(shape))
            # set up the whole vertical layer (same r in cyl coordinate) with the same gtd ratio
            for j_height in np.arange(shape[1]):
                sigmad_input_grid_cyl[:, j_height, 0] = y_fit

            return sigmad_input_grid_cyl

    else:
        logger.info('the sigma ratio is setup as a function of radius and it needs to be sampled to spherical coordinate')

        if shape == None:
            nr, ntheta, nphi = len(rc), len(thetac), len(phic)
            shape = tuple(np.array([nr, ntheta, nphi]))
        else:
            nr, ntheta, nphi = shape
        
        # print(sigmad_input.shape, shape)
        # print(sigmad_input.shape == shape)
        
        if sigmad_input.shape == shape:
            logger.info('the shape of set up sigmad_input matches with the sigmad,\nthus using the pre-set ratio sigma grid')

            return sigmad_input

        else:
            assert len(sigmad_input.shape) == 2, \
                'the shape of sigmad_input does not match with the grid,'+\
                ' nor a 2d reference function.\nIt has to be a 3d grid that matches with the spatial grid in radmc3d'+\
                '(in spherical coordinate) or a reference 2d array (refer to the example).'
            
            logger.info('the set up sigmad_input is a reference value,'+\
                  'interpolate will be made to generate the estimated sigmad_input at different spatial grid')

            # the reference ratio sigma is the one setup in the parameters.py
            # sigmad_input_reference = np.loadtxt('Ratio_of_Luminosity.txt')
            sigmad_input_reference = sigmad_input.copy()

            # note that here the xdata and ydata is setup as the [:,0] and [:,1] in the dat
            x_data = sigmad_input_reference[:, 0]  # df_read['radial[AU]'].values * au
            y_data = sigmad_input_reference[:, 1]  # df_read['sigma'].values

            # the mesh grid for the desired spherical coordinate
            qq = np.meshgrid(rc, thetac, phic, indexing='ij')
            rr = qq[0]  # Spherical R 
            tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
            # the cyl grid made to better sample the sigma
            rc_new_cyl = np.logspace(np.log10(0.95 * np.min(rc)), np.log10(1.05 * np.max(rc)), int(nr_dense / 3))
            zrc_new_cyl = np.linspace(np.min(1 / np.tan(tt)), np.max(1 / np.tan(tt)), int(ntheta_dense / 3))

            x_fit = rc_new_cyl.copy()
            y_fit = np.interp(x_fit, x_data, y_data, left=None, right=None, period=None)
            y_fit[x_fit < 0.5 * (x_data[0] + x_data[1])] = y_data[0]
            y_fit[x_fit > np.max(x_data)] = y_data[-1]

            # put the ratio in the new cylindrical coordinate
            sigmad_input_grid_cyl = np.ones([len(rc_new_cyl), len(zrc_new_cyl)])
            # set up the whole vertical layer (same r in cyl coordinate) with the same gtd ratio
            for j_height in np.arange(len(zrc_new_cyl)):
                sigmad_input_grid_cyl[:, j_height] = y_fit

            # now we get the sigmad_input_grid in the cylindrical grid,
            # we then need to sample it to the spherical grid that the radmc3d requires.

            qq_cyl = np.meshgrid(rc_new_cyl, zrc_new_cyl, phic, indexing='ij')
            rr_cyl = qq_cyl[0]
            zrr_cyl = qq_cyl[1]

            # flatten the coordinate
            R_flat_cyl = np.sqrt(rr_cyl.flatten() ** 2 + (zrr_cyl.flatten() * rr_cyl.flatten()) ** 2)
            tt_flat_cyl = np.pi / 2 - np.arctan(zrr_cyl.flatten())

            sigmad_input_grid_flat_cyl = sigmad_input_grid_cyl.flatten()

            #
            # DENSE grid for first sampling back
            #
            # Make Meshgrid
            rc_dense = np.logspace(np.log10(np.min(rc)), np.log10(np.max(rc)), nr_dense)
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
            sigmad_input_grid_sph_dense_new = np.zeros([nr_dense, ntheta_dense, nphi])
            sigmad_input_grid_sph_dense_new = interpolate.griddata((np.log10(R_flat_cyl / const.au), tt_flat_cyl),
                                                                sigmad_input_grid_flat_cyl,
                                                                (np.log10(rr_dense / const.au), tt_dense),
                                                                method=method_polate1)

            # Make Flat data for further sampling back to COARSE grid
            rr_flat_dense_new = rr_dense[:, :, 0].flatten()
            tt_flat_dense_new = tt_dense[:, :, 0].flatten()
            sigmad_input_grid_sph_flat_dense_new = sigmad_input_grid_sph_dense_new[:, :].flatten()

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
            sigmad_input_grid_sph = np.zeros([nr, ntheta, nphi])
            sigmad_input_grid_sph = interpolate.griddata((np.log10(rr_flat_dense_new / const.au), tt_flat_dense_new),
                                                      sigmad_input_grid_sph_flat_dense_new, (np.log10(rr / const.au), tt),
                                                      method=method_polate2)

            # get the output
            sigmad_output = sigmad_input_grid_sph.copy()
            # set the nan values (out of grid) points to the 1e-199 to avoid numerical errors
            # those regions don't matter because they should be very low density regions
            sigmad_output[np.isnan(sigmad_output)] = 1e-199

            return sigmad_output


def gaussian_disk(mint, para, bool_initial_setup=False):
    """
    set up the initial gaussian vertical distribution

    Args:
        bool_initial_setup (bool): if true, put the sigmad_setup to the class
    """

    #
    # Disk Parameters
    #
    # the sigmag0 is muted because we set up sigmad0 first,
    # then scale the sigmad0 to match the total dust mass
    # then scale the sigmad(r) with gtd(r) to have the setup sigmag(r)
    # the sigmad0 here is a dummy parameter which will be then scaled
    # to the set up disk dust mass (mdiskd)
    sigmad0  = 1e1 # sigmag0 / ratio_g2d  # Sigma dust at 1 AU
    plsig    = para.pl_sufdens # Powerlaw of the surface density
    plsig2   = para.pl_tapoff # tapering off power index

    scaleheight_index = para.scaleheight_index # which method to setup scale height
    hp100 = para.hp100
    hprcr = para.hprcr
    plh   = para.plh
    Rtap  = para.Rtap

    sigmad_reference = para.sigmad_ref
    #
    # Make Dust Density model according to Woitke2016
    #
    if len(sigmad_reference) == 0:
        logger.info('Used the powerlow for surface density and tapering-off: %.3f; %.3f'%(plsig, plsig2))
        mint.sigmad = sigmad0 * (mint.rr*np.cos(mint.zr)/au)**plsig * np.exp(-(mint.rr*np.cos(mint.zr)/Rtap)**(plsig2))
    else:
        logger.info('Use the input reference surface density distribution to build the sigmad')
        mint.sigmad = place_surface_density(sigmad_reference, rc=mint.rc, thetac=mint.thetac, phic=mint.phic, coord='sph')

    if para.rdisk_in > 0.0:
        mint.sigmad[mint.rr < para.rdisk_in] = 0.0

    if scaleheight_index == 1:
        logger.info('Used the Method 1 to setup Hp, with Hp100 = %.3f'%(hp100/au))
        mint.hp   = hp100 * (mint.rr*np.cos(mint.zr)/(100*au))**plh
    elif scaleheight_index == 2:
        logger.info('Used the Method 2 to setup Hp, with hprcr = %.3f at Rc = %.3f'%(hprcr, Rtap/au))
        mint.hp   = hprcr * Rtap * (mint.rr*np.cos(mint.zr)/(Rtap))**plh
    else:
        logger.warning('WRONG INPUT for the ScaleHeight Index, \n now switching to default value of using hp100 = 10 AU at 100AU')
        mint.hp   = 10 * au * (mint.rr*np.cos(mint.zr)/(100*au))**plh

    if hasattr(mint, 'vol'):
        pass
    else:
        mint.calculate_volume()

    # keep the primary disk's scale height (self.hp is overwritten by a secondary disk)
    mint.hp_1 = mint.hp.copy()

    mint.rhod = mint.sigmad/(np.sqrt(2*np.pi) * mint.hp) * np.exp(-((mint.rr*np.sin(mint.zr))**2 / ( 2 * mint.hp**2)))

    mass = (mint.rhod*mint.vol).sum(0).sum(0).sum(0)
    mint.sigmad_1 = mint.sigmad = mint.sigmad * (para.mdiskd/2/mass)
    mint.rhod_1   = mint.rhod   = mint.rhod * (para.mdiskd/2/mass)

    if bool_initial_setup:
        mint.sigmad_setup = mint.sigmad_1_setup = mint.sigmad
        mint.mdiskd_setup_half_1 = mint.mdiskd_setup_half = (mint.rhod*mint.vol).sum(0).sum(0).sum(0)
        mint.mdiskd_setup_1      = mint.mdiskd_setup      = 2 * mint.mdiskd_setup_half   

    return 1


def gaussian_disk_secondary(mint, para, bool_initial_setup=False):
    """
    **Devloping**
    set up the initial gaussian vertical distribution
    for Secondary dust disk Zone
    this is ideal for modeling transition disks and build Two-Zone model

    the secondary dust disk is normally the disk with smaller disk mass, thus the inner disk of a transit disk.

    Args:
        bool_initial_setup (bool): if true, put the sigmad_setup to the class
    """

    #
    # Disk Parameters
    #
    # the sigmag0 is muted because we set up sigmad0 first,
    # then scale the sigmad0 to match the total dust mass
    # then scale the sigmad(r) with gtd(r) to have the setup sigmag(r)
    # the sigmad0 here is a dummy parameter which will be then scaled
    # to the set up disk dust mass (mdiskd)

    #
    # set up the secondary secondary dust disk when it is not 0
    # 
    if para.mdiskd_2 > 0.0:
        sigmad0  = 1e1 # sigmag0 / ratio_g2d  # Sigma dust at 1 AU
        plsig    = para.pl_sufdens_2 # Powerlaw of the surface density
        # plsig2   = para.pl_tapoff_2 # tapering off power index

        scaleheight_index = para.scaleheight_index_2 # which method to setup scale height
        hp100 = para.hp100_2
        plh   = para.plh_2
        Rout  = para.rdisk_out_2

        #
        # Make Dust Density model according to Woitke2016
        #
        logger.info('Used the powerlow for surface density: %.3f;'%(plsig))
        mint.sigmad_2 = sigmad0 * (mint.rr*np.cos(mint.zr)/au)**plsig
        mint.sigmad_2[mint.rr > Rout] = 0.0 # sharp-cut the outer rim of the secondary dust disk.

        if scaleheight_index == 1:
            logger.info('Used the Method 1 to setup Hp, with Hp100 = %.3f'%(hp100/au))
            mint.hp   = hp100 * (mint.rr*np.cos(mint.zr)/(100*au))**plh
        else:
            logger.warning('WRONG INPUT for the ScaleHeight Index, \n now switching to default value of using hp100 = 10 AU at 100AU')
            mint.hp   = 10 * au * (mint.rr*np.cos(mint.zr)/(100*au))**plh

        if hasattr(mint, 'vol'):
            pass
        else:
            mint.calculate_volume()

        mint.rhod_2 = mint.sigmad_2/(np.sqrt(2*np.pi) * mint.hp) * np.exp(-((mint.rr*np.sin(mint.zr))**2 / ( 2 * mint.hp**2)))
        mass = (mint.rhod_2*mint.vol).sum(0).sum(0).sum(0)
        mint.sigmad_2 = mint.sigmad_2 * (para.mdiskd_2/2/mass)
        #  sigmad_f = sigmad.copy()
        mint.rhod_2 = mint.rhod_2 * (para.mdiskd_2/2/mass)

        if bool_initial_setup:
            mint.mdiskd_setup_half_2 = (mint.rhod_2*mint.vol).sum(0).sum(0).sum(0)
            mint.mdiskd_setup_2      = 2 * mint.mdiskd_setup_half_2

    else:
        mint.rhod_2   = mint.rhod.copy() * 0.0
        mint.sigmad_2 = mint.sigmad.copy() * 0.0
        if bool_initial_setup:
            mint.mdiskd_setup_half_2 = 0.0
            mint.mdiskd_setup_2      = 0.0

    # save a copy of the primary disk
    mint.rhod_1 = mint.rhod.copy()
    mint.sigmad_1 = mint.sigmad.copy()

    if bool_initial_setup:
        mint.mdiskd_setup_1 = mint.mdiskd_setup.copy()
        mint.mdiskd_setup_half_1 = mint.mdiskd_setup_half.copy()

    # combine the primary with the secondary disk
    mint.rhod = mint.rhod + mint.rhod_2 
    mint.sigmad = mint.sigmad + mint.sigmad_2
    if bool_initial_setup:
        mint.sigmad_2_setup = mint.sigmad_2
        mint.sigmad_setup = mint.sigmad
        mint.mdiskd_setup = mint.mdiskd_setup + mint.mdiskd_setup_2
        mint.mdiskd_setup_half = mint.mdiskd_setup_half + mint.mdiskd_setup_half_2

    return 1
