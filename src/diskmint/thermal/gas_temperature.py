"""Gas temperature from the gas-dust heat balance (with viscous heating), smoothing, and the parametric
T_gas writer.

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import logging
import os

import numpy as np
import scipy.optimize
from scipy import interpolate

from .. import constants as const
from ..experimental import temperature_decoupling

logger = logging.getLogger(__name__)


def _heat_balance(Tgas, nbin, Tdust, ndsd):
    """
    The function that would be used to calculate gas temperature from collisional thermal equilibrium
    based on the given gas temperature, dust temperature, and dust surface area distribution.

    Args:
        Tgas (float): Gas temperature.
        nbin (int): Number of bins in the dust size distribution.
        Tdust (ndarray): Array of dust temperatures as a 1D numpy array.
        ndsd (ndarray): Array of dust surface area distribution (n_d(a) pi a^2) values as a 1D numpy array.

    Returns:
        float: Average gas temperature.

    Description:
    This function describes the gas-dust thermal equilibrium.
    """
    func = 0.0
    for i in range(nbin):
        func += ndsd[i] * (Tgas - Tdust[i])
    return func


def smooth_gas_temperature(rc, thetac, Tg_init, nr_regridr=0.2, verbose=False):
    """
    Smooths the gas temperature distribution to obtain a noise-free result.

    **IMPORTANT**
    Becarefull using the smooth_gas_temp function!
    This will only be usefull when we are using in-sufficient nphot number so that there are some noise in mid-plane.
    We always need to compare the temperature smoothed inner disk with the case setting up large enough nphot.
    In the final result, if sufficient nphot is setup, then we don't need to do smooth.

    Args:
        rc (ndarray): Radial grid points.
        thetac (ndarray): Polar grid points.
        Tg_init (ndarray): Initial gas temperature distribution (2D array).
        nr_regridr (float, optional): Number specifying the regridding factor for the radial grid. Defaults to 0.2.
        verbose (bool): whether to print on screen for debugging

    Returns:
        ndarray: Smoothed gas temperature distribution.

    Description:
    This function is used to smooth the gas temperature distribution to remove noise. It takes as input the initial gas temperature distribution (Tg_init) and the radial (rc) and polar (thetac) grid points. The gas temperature distribution is first regridded to a new grid with a higher resolution in the radial direction (specified by nr_regridr). The regridded temperature distribution is then smoothed using linear interpolation. Finally, the smoothed temperature distribution is regridded back to the original grid.

    Note:
    - The function requires the numpy module to be imported as `np`.
    - The function assumes that the `interpolate.griddata` function from the scipy module is available.
    """

    #
    # Old Grid
    #
    qq = np.meshgrid(rc, thetac, indexing='ij')
    r_q = qq[0]
    t_q = qq[1]
    zr_q = np.pi / 2.e0 - qq[1]

    #
    # New Grid for Sampling in the scipy griddata regridding
    #
    rc_new = np.logspace(np.log10(np.min(rc)), np.log10(np.max(rc)), int(len(rc) * nr_regridr))
    zrc = np.pi / 2.e0 - thetac
    #     zrc_new = np.sort(np.hstack([zrc, 0.5*(zrc[1:] + zrc[:-1])]))
    zrc_new = np.sort(zrc)
    zrc_new = zrc_new[::-1]
    qq_new = np.meshgrid(rc_new, zrc_new, indexing='ij')
    rq_new, zr_q_new = qq_new

    #
    # Regridding to a New Grid
    #
    Tg_f_all = Tg_init.copy()
    grid_zt = interpolate.griddata((r_q.flatten(), zr_q.flatten()), Tg_f_all.flatten(), (rq_new, zr_q_new),
                                   method='linear')

    # remove the nan values at the edge of the grid and put them to the nearest values
    grid_zt_nearest = interpolate.griddata((r_q.flatten(), zr_q.flatten()), Tg_f_all.flatten(), (rq_new, zr_q_new),
                                   method='nearest')
    nanplaces = np.isnan(grid_zt)
    grid_zt[nanplaces] = grid_zt_nearest[nanplaces]
    
    if verbose:
        logger.info('for Tgas smoothing.')
        logger.info('checking the lowest layer at z -> 0')
        logger.info(rq_new[:, -1])
        logger.info(r_q[:, -1])
        logger.info('original T')
        logger.info(Tg_f_all[:, -1])
        logger.info('resampled T')
        logger.info(grid_zt[:, -1])
    
    #
    # Regridding Back to the OLD Grid
    #  
    # Tg_f_all_nRG = Tg_f_all.copy()
    Tg_f_all = interpolate.griddata((rq_new.flatten(), zr_q_new.flatten()), grid_zt.flatten(), (r_q, zr_q),
                                    method='linear')

    # B3: logspace round-off can put rc_new[-1] ~1e-13 inside max(rc); the
    # whole outermost ring is then outside the interpolation hull and comes
    # back NaN. Those cells keep their unsmoothed value. (The grid end points
    # are deliberately not pinned: that would change other grids in the last
    # bits, and the Monte Carlo turns last-bit changes into noise-level
    # differences, breaking bit-for-bit reproduction of earlier runs.)
    bad = ~np.isfinite(Tg_f_all)
    if bad.any():
        logger.warning(f'smooth_gas_temp: {int(bad.sum())} cells could not be smoothed; '
                       'kept their unsmoothed temperature')
        Tg_f_all[bad] = np.asarray(Tg_init)[bad]

    if verbose:
        logger.info('smoothed T')
        logger.info(Tg_f_all[:, -1])
        
    return Tg_f_all


def solve_gas_temperature(mint, dustdens, Tdust, 
                  bool_smoothing_Tgas=True, 
                  bool_visc_heating=True, 
                  bool_output_gastemp=False,
                  bool_temp_decouple=False, 
                  verbose=False):
    """
    calculate the gas temperature based on the dust-gas thermal equilibrium together with the viscous heating
    
    Args:
        mint (object): The DiskMINT model object containing the parameters and data.
        Tdust: (3D array) dust thermal structure
        dustdens: the rdmc3dPy dust density object that read by `radmc3dPy.analyze.readData()`
        bool_smoothing_Tgas (bool): whether to smooth the gas temperature so that we can get a more noise-free Tgas 
                                    structure especially in the inner disk close to the mid-plane. Default True.
        bool_visc_heating (bool): whether to add viscous heating
        bool_output_gastemp (bool): whether to directly output gas temperature, the saved file would be named as `gas_temperature_direct_output.inp`
        bool_temp_decouple (bool): whether to increase the Tgas with certain amount from the ave(Tdust)
                                   the way we make it is to have a Transiaction radius R_temp_trans (in the unit of au), 
                                   and the factor to which the gas temperature is larger than the dust temperature fact_Tgas_2_Tdust
        verbose (bool): if true, output the prints to screen for debugging
        
    Return:
        Tgas: (3D array) the solved gas temperature structure
    """
    
    rhodust = dustdens.rhodust.copy()
    
    nrspec = int(dustdens.rhodust.shape[-1])
    # Use this new defination
    # rhogas = mint.ratio_g2d * np.sum(dustdens.rhodust, axis=3)
    # rhogas = dustdens.rhodust[:,:,:,0]/fracs[0] * ratio_g2d
    # ngas = rhogas / const.mu
    nr = dustdens.grid.nx
    ntheta = dustdens.grid.ny
    nphi = dustdens.grid.nz
    rc = dustdens.grid.x
    thetac = dustdens.grid.y
    phic = dustdens.grid.z
    
    para = mint.parameters
    
    if verbose:
        # print the current working dir
        logger.info(os.getcwd())
    
    #
    # Read ndsd [call to fortran]
    #
    #     ndsd = np.loadtxt('ndsd.inp') # n_d(a) pi a^2
    #     if(len(ndsd)!=nrspec):
    #         print('Problem..')
    #         quit()

    # mstar = mstar
    # Tdust[Tdust < 2.7] = 2.7
    Tgas = np.zeros([nr, ntheta, nphi])

    #
    # Compute the gas temperature
    #
    if verbose:
        logger.info('aave:')
        logger.info(mint.a_ave)
        # print('ndsd:')
        # print(mint.ndsd)
        logger.info('%s %s', 'size of Tdust: ', Tdust.shape)
        logger.info('%s %s', 'size of Tgas (prepared)', Tgas.shape) 
    
    #
    # Compute the ndsd
    #
    # ndsd = nd * ng * a_ave**2
    # ndsd = fracs_nb * a_ave**2 # number fractions for fracs
    # ndsd_t = mint.ndsd 
    # Compute ndust in a vectorized way
    ndust = rhodust / (para.rhobulk * (4/3) * np.pi * (np.array(mint.a_ave) / 2) ** 3)

    # Compute fracs_nb_eachsize only for the third dimension index 0
    fracs_nb_eachsize = np.zeros_like(ndust)
    ndsd_eachsize = np.zeros_like(ndust)

    # Compute fraction and ndsd only for the third dimension index 0
    sum_ndust = np.nansum(ndust[:, :, 0, :], axis=-1, keepdims=True)  # Sum over last axis
    fracs_nb_eachsize[:, :, 0, :] = ndust[:, :, 0, :] / sum_ndust  # Broadcasting applies
    ndsd_eachsize[:, :, 0, :] = fracs_nb_eachsize[:, :, 0, :] * np.array(mint.a_ave)**2  # Broadcasting applies
    
    #
    # solve the Tgas at different location
    #
    for i in range(0, nr):
        for j in range(0, ntheta):

            Tdmax_here = np.nanmax(Tdust[i, j, 0, :])
            ndsd_t = ndsd_eachsize[i, j, 0, :]
            
            if verbose:
                try: 
                    Tgas[i, j, 0] = scipy.optimize.bisect(_heat_balance, 2.7, Tdmax_here, args=(nrspec, Tdust[i, j, 0, :], ndsd_t))
                    
                except ValueError:
                    logger.info(Tdmax_here)
                    logger.info(Tdust[i,j,0,:])
                    logger.info(ndsd_t)
                    
            else:
                Tgas[i, j, 0] = scipy.optimize.bisect(_heat_balance, 2.7, Tdmax_here, args=(nrspec, Tdust[i, j, 0, :], ndsd_t))
            
    if verbose:
        logger.info('solved the Tgas')

    #
    # Smooth the Tg
    #
    if bool_smoothing_Tgas:
        Tgas_new = np.zeros([nr, ntheta, 1])
        Tgas_new[:, :, 0] = smooth_gas_temperature(rc / const.au, thetac, Tgas[:, :, 0], nr_regridr=0.2)

        Tgas = Tgas_new.copy()
        
        if verbose:
            logger.info('smoothed Tgas')

    """
    Modifications to the solved Tgas
    """
    
    qq = np.meshgrid(rc, thetac, phic, indexing='ij')
    rr = qq[0]  # Spherical R 
    tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr = np.pi / 2.e0 - qq[1]
    
    r_cyl_t = rr * np.cos(zr)

    #
    # (Devleoping)
    # set up a transaction temperature
    # we find that the Tgas and Tdust would decoupled within certain radius
    # therefore we need to increase the Tgas with certain amount from the ave(Tdust)
    # the way we make it is to have a Transiaction radius R_temp_trans (in the unit of au), 
    # and the factor to which the gas temperature is larger than the dust temperature fact_Tgas_2_Tdust
    #
    if bool_temp_decouple:
        Tgas = temperature_decoupling.apply_temperature_decoupling(para, rc, thetac, Tgas)

    r"""
    Add viscous heating to the Tgas computation
    
    Find Tgas the way you do now with the balance between heating and cooling by grains: let us call this Tgas_d for now.

    Then, estimate a viscous term as follows (this assumes all the heat is radiated away as a black body): 
    $Tgas_{visc} = ( fac1 * fac2 ) ** (1./4.)$ where $fac1 = 3 G Mstar Mdotacc /(8 \pi \sigma_{SB} r**3)$ and $fac2 = 1 - sqrt(rstar/r)$. Here $G=6.67e-8$, use the mstar, rstar and mdot for RU Lup. sigma_SB is the $stefan boltzmann constant = 5.67e-5$ and $r$ is the cylindrical radius. Everything is in cgs units.

    Then set $Tgas**4 = ( Tgas_{visc}**4 + Tgas_d **4)$
    """
    
    #
    # Compute the Viscous Heating Tgas
    #
    if bool_visc_heating:
        Tgas_d = Tgas.copy()

        fac1 = 3 * const.gg * para.mstar * para.mdotacc / (8 * np.pi * const.sigma_SB * r_cyl_t ** 3)
        fac2 = 1 - np.sqrt(para.rstar / r_cyl_t)
        Tgas_visc = (fac1 * fac2) ** (1 / 4)

        Tgas = (Tgas_d ** 4 + Tgas_visc ** 4) ** (1 / 4)

    logger.info('DONE! setup Tgas')
    
    if bool_output_gastemp:
        # write the gastemp file as the inp file
        with open('gas_temperature_direct_output.new', 'w+') as f:
            f.write('1\n')  # Format number
            f.write('%d\n' % (nr * ntheta * nphi))  # Nr of cells
            data = Tgas.ravel(order='F')  # Create a 1-D view, fortran-style indexing
            data.tofile(f, sep='\n', format="%13.6e")
            f.write('\n')
    
    return Tgas


def write_parametric_gas_temperature(mint, filename='gas_temperature.inp'):
    """Write the gas temperature that matches the parametric (Gaussian) gas structure.

    Without VHSE the gas follows the prescribed Gaussian with scale height
    ``H_p`` (``hp100``, ``plh``, ``scaleheight_index``), and no
    ``gas_temperature.inp`` is produced. The steps that read one (dust settling,
    dust inner rim) then use

        T_H = mu * (H_p * Omega_K)^2 / k,   Omega_K = sqrt(G M_star / R^3),

    the temperature whose sound speed gives c_s / Omega_K = H_p at the
    cylindrical radius R, so settling is consistent with the gas structure.
    The chemistry does not use this file (``chemistry_setup`` solves Tgas from
    Tdust).

    Args:
        mint: the ``model.Mint`` object (after construction).
        filename: output file, relative to ``mint.file_dir``.
    Returns:
        T_H as an array of shape (nr, ntheta, nphi).
    """
    para = mint.parameters
    hp = getattr(mint, 'hp_1', mint.hp)  # primary disk; mint.hp may be the secondary's
    rcyl = mint.rr * np.cos(mint.zr)
    omega = np.sqrt(const.gg * para.mstar / rcyl ** 3)
    tgas = const.mu * (hp * omega) ** 2 / const.kk
    path = os.path.join(mint.file_dir, filename)
    with open(path, 'w') as f:
        f.write('1\n')  # Format number
        f.write('%d\n' % tgas.size)  # Nr of cells
        tgas.ravel(order='F').tofile(f, sep='\n', format='%13.6e')
        f.write('\n')
    logger.info('wrote %s from the parametric scale height (no VHSE): T_H min/median/max = '
                '%.1f / %.1f / %.1f K' % (filename, tgas.min(), np.median(tgas), tgas.max()))
    return tgas
