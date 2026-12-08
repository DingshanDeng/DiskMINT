"""Writing the RADMC-3D input files (grid, wavelengths, stars, dust density, opacities, control file).

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import logging
import os

import numpy as np

from .. import constants as const
from ..density import density_2d

logger = logging.getLogger(__name__)


def write_radmc3d_inputs(mint):
    """
    Sets up the initial dust density distribution and the required files for running radmc3d.

    Args:
        mint: The DiskMINT model object containing the necessary parameters and data.

    Description:
    This function performs the initial setup for running radmc3d. It creates the necessary files and directories, including files for dust density, stars, grid, dust opacity, and the radmc3d control file. The function saves the gas density, writes the wavelength file, writes the stars.inp file with information about the central star, writes the grid file with the coordinates, writes the dust mass density file, and writes the dust opacity control file. Finally, it writes the radmc3d.inp control file with various simulation parameters.

    Note:
    - The function assumes the presence of the `os` module and the `np` module from numpy.
    - The function modifies the `model` object internally to set up the required files and directories.
    - The function utilizes the parameters and data stored in the `model` object.
    - The function saves all files to the mint.file_dir.
    """

    if not os.path.isdir(mint.file_dir):
        os.mkdir(mint.file_dir)

    ########################################
    # If Calculate Dust Settling is needed #
    ########################################
    #
    # Save rhogas
    #
    np.savetxt(os.path.join(mint.file_dir, 'rhogas_probset.inp'), mint.rhogas[:, :, 0])
    mint.rhogas_f = mint.rhogas.copy()

    ############################
    #### Write Input Files #####
    ############################

    write_wavelength_grid(mint)
    write_stars(mint)
    write_amr_grid(mint)
    write_dust_density(mint)
    write_dustopac(mint)
    write_radmc3d_control(mint)

    return 1


def write_wavelength_grid(mint):
    """Write ``wavelength_micron.inp`` (``mint.lam``)."""
    #
    # Write the wavelength file
    #
    with open(os.path.join(mint.file_dir, 'wavelength_micron.inp'), 'w+') as f:
        f.write('%d\n' % (mint.nlam))
        for value in mint.lam:
            f.write('%13.6e\n' % (value))


def write_stars(mint):
    """Write ``stars.inp``: the star (radius, mass) and its spectrum ``mint.Fnu`` (or a blackbody at ``para.tstar``)."""
    para = mint.parameters
    #
    # Write the stars.inp file
    #
    logger.info('writing stars.inp, ')
    logger.info('%s %s %s', 'rstar: ', para.rstar / const.rs, ' rsolar')
    logger.info('%s %s %s', 'mstar: ', para.mstar / const.ms, ' msolar')
    # the position of the star is always set at the center
    pstar = np.array([0., 0., 0.])
    if para.fmodel_filename != '':
        with open(os.path.join(mint.file_dir, 'stars.inp'), 'w+') as f:
            f.write('2\n')
            f.write('1 %d\n\n' % (mint.nlam))
            f.write(
                '%13.13e %13.13e %13.13e %13.13e %13.13e\n\n' % (para.rstar, para.mstar, pstar[0], pstar[1], pstar[2]))
            for value in mint.lam:
                f.write('%13.6e\n' % (value))
            for value in mint.Fnu:
                f.write('%13.6e\n' % (value))
        #     f.write('\n%13.6e\n'%(-tstar))
    else:
        with open(os.path.join(mint.file_dir, 'stars.inp'), 'w+') as f:
            f.write('2\n')
            f.write('1 %d\n\n' % (mint.nlam))
            f.write(
                '%13.13e %13.13e %13.13e %13.13e %13.13e\n\n' % (para.rstar, para.mstar, pstar[0], pstar[1], pstar[2]))
            for value in mint.lam:
                f.write('%13.6e\n' % (value))
            f.write('\n%13.6e\n' % (-para.tstar))


def write_amr_grid(mint):
    """Write ``amr_grid.inp``: the regular spherical grid (cell walls)."""
    #
    # Write the grid file
    #
    with open(os.path.join(mint.file_dir, 'amr_grid.inp'), 'w+') as f:
        f.write('1\n')  # iformat
        f.write('0\n')  # AMR grid style  (0=regular grid, no AMR)
        f.write('100\n')  # Coordinate system: spherical
        f.write('0\n')  # gridinfo
        f.write('1 1 0\n')  # Include r,theta coordinates
        f.write('%d %d %d\n' % (mint.nr, mint.ntheta, 1))  # Size of grid
        for value in mint.ri:
            f.write('%13.13e\n' % (value))  # X coordinates (cell walls)
        for value in mint.thetai:
            f.write('%13.13e\n' % (value))  # Y coordinates (cell walls)
        for value in mint.phii:
            f.write('%13.13e\n' % (value))  # Z coordinates (cell walls)


def write_dust_density(mint):
    """Write ``dust_density.inp`` (and the ``rhodust_all_probset.inp`` / ``rhodust_probset.inp`` copies):
    ``mint.rhod`` split into the size bins by :func:`diskmint.density.density_2d.place_dust_sizes`."""
    para = mint.parameters
    #
    # Write the dust mass density file
    #
    # fracs = np.loadtxt('fracs.inp')
    dust_nr = para.dust_spec_nr # len(mint.fracs)
    rhodust_input = mint.rhod.copy()
    # save rhodust input
    np.savetxt(os.path.join(mint.file_dir, 'rhodust_all_probset.inp'), mint.rhod[:, :, 0])
    # place the rhodust to different sizes
    rhodust_a = density_2d.place_dust_sizes(mint, rhodust_input)
    # make a copy of the problem setup in my style
    rhodust_probset_flat = rhodust_a.ravel(order='F')
    with open(os.path.join(mint.file_dir, 'rhodust_probset.inp'), 'w') as f:
        f.write('1\n')                      # Format number
        f.write(f'{mint.nr}\n')             # e.g., number of r
        f.write(f'{mint.ntheta}\n')         # e.g., number of theta
        f.write(f'{mint.nphi}\n')           # e.g., number of phi
        f.write(f'{dust_nr}\n')             # e.g., number of species or additional header info
        np.savetxt(f, rhodust_probset_flat, fmt='%13.6e')
    # save as the radmc3d format
    with open(os.path.join(mint.file_dir, 'dust_density.inp'), 'w+') as f:
        f.write('1\n')  # Format number
        f.write('%d\n' % (mint.nr * mint.ntheta * mint.nphi))  # Nr of cells
        f.write('%i\n' % (dust_nr))  # Nr of dust species
        for i in range(dust_nr):
            # data = mint.fracs[i] * mint.rhod.ravel(order='F')  # Create a 1-D view, fortran-style indexing
            data = rhodust_a[:,:,:,i].ravel(order='F')         # Create a 1-D view, fortran-style indexing
            data.tofile(f, sep='\n', format="%13.6e")
            f.write('\n')


def write_dustopac(mint):
    """Write ``dustopac.inp``: one entry per size bin of each dust population in use."""
    para = mint.parameters
    dust_nr = para.dust_spec_nr # len(mint.fracs)
    #
    # Dust opacity control file
    #
    """
    **NOTE**
    Jun-17, 2023
    add the option of setup multiple dust species instead of just two of them
    
    Apr-29, 2024
    but actually more than 2 dust species would quickly turn impractical in a sense
    Because each dust would need at least 10 dust size bins, then it adds up to the 
    total calculation time in RADMC3D and could quickly become impractical.
    
    So here, a combination of 2 sub-species make sense, and I would recommend try not 
    to use more than 2.
    """
    # one entry per size bin of each dust population in use; a population with
    # nr_dust_* = 0 is skipped (before v1.8, dustopacname_2 == dustopacname_1
    # listed population 1 twice)
    pops = para.dust_populations()
    names = [pop['name'] for pop in pops]
    if len(set(names)) != len(names):
        raise ValueError('Two dust populations in use have the same opacity name %r: their '
                         'dustkappa_<name>_<i>.inp files would collide. Use different '
                         'dustopacname_1/dustopacname_2, or set nr_dust_2 = 0 for a single '
                         'population.' % names[0])
    with open(os.path.join(mint.file_dir, 'dustopac.inp'), 'w+') as f:
        f.write('2               Format number of this file\n')
        f.write('%i              Nr of dust species\n' % (dust_nr))
        f.write('============================================================================\n')
        for pop in pops:
            for j in range(pop['nr']):
                f.write('1               Way in which this dust species is read\n')
                f.write('0               0=Thermal grain\n')
                f.write('%s_%s           Extension of name of dustkappa_***.inp file\n' % (pop['name'], j))
                f.write('----------------------------------------------------------------------------\n')


def write_radmc3d_control(mint):
    """Write the ``radmc3d.inp`` control file (nphot, threads, scattering, optional seed)."""
    para = mint.parameters
    #
    # Write the radmc3d.inp control file
    #
    with open(os.path.join(mint.file_dir, 'radmc3d.inp'), 'w+') as f:
        f.write('nphot = %d\n' % (para.nphot))
        #                         f.write('scattering_mode_max = 1\n') # treat scattering in an isotropic way
        f.write('scattering_mode_max = 0\n')  # don't include scattering effect
        f.write('iranfreqmode = %d\n' % (para.scattering_mode))  # in example as 1; but 1 gives prob in midplane
        f.write('setthreads = %d\n' % (para.nthreads))  # 10
        f.write('modified_random_walk = 1\n')  # accelerate by MRW method
        f.write('istar_sphere = 1\n')  # recommended by output warning  
        # Cause central star size is more than 10% of inner grid radius.
        f.write('itempdecoup  = 1\n')  # Enable for different dust components to have different temperatures
        # B13: optional Monte Carlo seed (RADMC-3D default -17933201). Runs are bit-reproducible only with
        # nthreads = 1: with more threads the photon packets are shared out dynamically among the threads.
        iseed = para.get_parameter_value('radmc3d_iseed')
        if iseed is not None and not (isinstance(iseed, float) and np.isnan(iseed)) and str(iseed).strip() not in ('', 'None'):
            f.write('iseed = %d\n' % (int(iseed)))


def wavelength_grid(mint, para):
    """
    set up the wavelengths range for computation in RADMC3D SED
    """

    ######################################
    #### Wavelengths for Calculation #####
    ######################################

    if para.fmodel_filename != '':
        fmodel = np.loadtxt(os.path.join(mint.file_dir,para.fmodel_filename))
        mint.lam = fmodel[:,0]
        mint.Fnu = fmodel[:,1]
        mint.nlam = len(fmodel[:,0])
    else:
        #
        # Write the wavelength_micron.inp file
        # Using the default wavelengths setup number
        #
        # There are three ranges of lambda and they are connected together
        lam1     = 0.1e0
        # lam2     = 7.0e0
        # lam3     = 25.e0
        lam4     = 1.0e4
        # n12      = 20
        # n23      = 100
        # n34      = 30
        n14      = 100
        # lam12    = np.logspace(np.log10(lam1),np.log10(lam2),n12,endpoint=False)
        # lam23    = np.logspace(np.log10(lam2),np.log10(lam3),n23,endpoint=False)
        # lam34    = np.logspace(np.log10(lam3),np.log10(lam4),n34,endpoint=True)
        lam14    = np.logspace(np.log10(lam1),np.log10(lam4),n14,endpoint=True)
        # lam      = np.concatenate([lam12,lam23,lam34])
        mint.lam      = lam14
        mint.nlam     = mint.lam.size

    return 1
