"""EXPERIMENTAL (off by default, ``mint.bool_dust_inner_rim``): a dust inner rim.

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import logging
import os

import numpy as np

from .. import constants as const
from ..density import density_2d
from ..io import radmc as io_radmc
from ..radmc3d_wrapper import _radmc3dpy

_trapz = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz  # np.trapz is gone in NumPy 2
logger = logging.getLogger(__name__)


def add_inner_rim(mint, verbose=False):
    """
    **NOTE** (Developing)
    Aims to have a function that could add the dust rim
    from reading the radmc3dPy datafile and then output
    as a stand-alone package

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

    """
    # record the masses for each grain sizes
    mdust_orig_foreachsize = np.zeros(nrspec)
    for i_dust in range(nrspec):
        mdust_orig_foreachsize[i_dust] = (rhodust[:, :, :, i_dust] * mint.vol).sum(0).sum(0).sum(0)
    """
    
    # find out the rwall midplane and rwall surface
    # also need to define this factor in the class
    # r_wall_mid  = rc[0] # no need to define mid because it is the rin.
    r_wall_surf = para.r_wall_surf # rc[5]

    # choose the select range based on r
    select_range = rc <= r_wall_surf
    
    """
    # we simply do this in the spherical coordinates, 
    # because in the inner disk the z are very close to theta
    """
    
    # get the mass before adding rim
    rhodust_all = rhodust.sum(3).copy()
    # mass_orig_inside = (rhodust_all[select_range, :, 0] * mint.vol[select_range, :, 0]).sum(0).sum(0) * 2.0

    #
    # read the set up rhodust
    #
    rhodust_all0 = np.zeros(rhodust_all.shape)
    rhodust_all0[:, :, 0] = np.loadtxt('rhodust_all_probset.inp')
    
    if verbose:
        mdust_probset = (rhodust_all0 * mint.vol).sum(0).sum(0).sum(0) * 2
        logger.info('input dust mass as the problem setup = %.3e'%(mdust_probset / const.ms))
        
        mdust_orig = (rhodust_all * mint.vol).sum(0).sum(0).sum(0) * 2
        logger.info('input dust mass before adding a rim = %.3e'%(mdust_orig / const.ms))
        
        rhogas_t = rhodust_all * mint.ratio_g2d
        rhogas_t[np.isnan(rhogas_t)] = 1e-199
        rhogas_t[rhogas_t <= const.mu] = const.mu
        mgas_orig = (rhogas_t * mint.vol).sum(0).sum(0).sum(0) * 2
        logger.info('input gas mass before adding a rim = %.3e'%(mgas_orig/const.ms))
    
    # calculate the hp
    hp = np.sqrt(const.kk / (const.mu*const.GG*para.mstar)) \
        * np.sqrt(Tgas[:,:,:] * (rr**3))

    # get the new zwall based on the wall factor xi
    # need to define this factor in the class
    factor_wall_height = para.factor_wall_height # 4.0
    zmax_wall = hp * factor_wall_height

    # redistributie the masses in the wall range
    rhodust_addwall = rhodust.copy()

    # according to the previous hp and the new zwall
    for i_dust in range(int(rhodust.shape[-1])):
        rhodust_addwall[select_range, :, 0, i_dust] = rhodust[select_range, :, 0, i_dust] \
            * np.exp(-0.5 * ((zz[select_range, :, 0])**2 / (hp[select_range, :, 0])**2) \
            * ((hp[select_range, :, 0]/zmax_wall[select_range, :, 0])**2.0 - 1.0))

    rhodust_addwall[np.isnan(rhodust_addwall)] = 0.0
    rhodust_addwall[np.isinf(rhodust_addwall)] = 0.0
    
    """
    # simply distributing using Gaussian distribution
    rhodust_addwall_all_nonorm = 1/(np.sqrt(2*np.pi) * zmax_wall) * np.exp(-((zz)**2 / ( 2 * zmax_wall**2)))

    for i_dust in range(int(rhodust.shape[-1])):
        rhodust_addwall[select_range, :, :, i_dust] = rhodust_addwall_all_nonorm[select_range, :, :] * mint.fracs[i_dust]
    """
    
    # do normalization based on the surface density distribution in side
    select_r_index = np.arange(len(select_range[select_range==True]))

    # renormalize the output
    for i_dust in range(int(rhodust.shape[-1])):
        # rho_t = rhodust[:, :, :, i_dust]
        rho_t = rhodust_all0 * mint.fracs[i_dust]
        integral_rho_origin = np.array([_trapz(rho_t[i_r, :, 0], -zz[i_r, :, 0]) for i_r in select_r_index])
        
        rhodust_addwall_t = rhodust_addwall[:, :, :, i_dust]
        integral_rho_output = np.array([_trapz(rhodust_addwall_t[i_r, :, 0], -zz[i_r, :, 0]) for i_r in select_r_index])
        
        for i_r in select_r_index:
            rhodust_addwall[i_r, :, :, i_dust] = rhodust_addwall[i_r, :, :, i_dust] * integral_rho_origin[i_r]/integral_rho_output[i_r]
    
    # **NOTE** (developing)
    # update the gas-to-dust mass ratio
    ratio_g2d_grid = rhogas / np.nansum(rhodust_addwall, axis=3) # rhodust_a.sum(3)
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
        # test the total mass to see whether the mass is conservative to what it should be set upackage_position
        # mdust_out = (rhodust_addwall_nonorm * mint.vol).sum(0).sum(0).sum(0) * 2
        mdust_out_normed = (np.nansum(rhodust_addwall, axis=3) * mint.vol).sum(0).sum(0).sum(0) * 2
        logger.info('dust mass before adding rim = %.2e [ms]'%(mdust_orig/const.ms))
        # print('dust mass after adding rim = %.2e [ms]'%(mdust_out/const.ms))
        logger.info('dust mass after adding rim = %.2e [ms]'%(mdust_out_normed/const.ms))
        
        rhogas_t = np.nansum(rhodust_addwall, axis=3) * mint.ratio_g2d
        rhogas_t[np.isnan(rhogas_t)] = 1e-199
        rhogas_t[rhogas_t <= const.mu] = const.mu
        mgas_out = (rhogas_t * mint.vol).sum(0).sum(0).sum(0) * 2
        logger.info('output gas mass after adding a rim = %.3e'%(mgas_out/const.ms))
        
        logger.info('the current working dir for adding dust rim')
        logger.info(os.getcwd())
    
    rhodust_a = rhodust_addwall.copy()
    rhodust_a = density_2d.clean_dust_density(mint, rhodust_a)
    with open('dust_add_rim.new', 'w+') as f:
        f.write('1\n')  # Format number
        f.write('%d\n' % (nr * ntheta * nphi))  # Nr of cells
        f.write('%i\n' % (nrspec))  # Nr of dust species
        for i in range(nrspec):
            # data = mint.fracs[i] * rhonew.ravel(order='F')  # Create a 1-D view, fortran-style indexing
            data = rhodust_a[:,:,:,i].ravel(order='F')         # Create a 1-D view, fortran-style indexing
            data.tofile(f, sep='\n', format="%13.6e")
            f.write('\n')

    # if verbose:
    logger.info('Done with adding dust rim, the new dust_add_rim.new are written')
    
    return 1
