"""Regridding between the spherical RADMC-3D grid and cylindrical (r, z/r) grids.

The VHSE solver, dust settling and the chemistry set-up work on cylindrical grids; these functions convert
fields both ways, extend the inner edge before interpolating, and fill the NaN cells interpolation leaves.

Moved verbatim from ``disk_density.py`` in v1.8 (the old names still work).
"""

import logging

import numpy as np
from scipy import interpolate
from scipy.optimize import curve_fit

from .. import constants as const

logger = logging.getLogger(__name__)


def _linear(r, a, b):
    """
    A simple linear function based on the given parameters.

    Args:
        r (float): Input value.
        a (float): Coefficient for the linear term.
        b (float): Coefficient for the constant term.

    Returns:
        float: Result of the linear function.
    """
    return a * r + b


def extend_inner_sph(rc, thetac, phic, rhogas, Tgas):
    """
    Extends the inner and outer grids to avoid potential issues in spherical and cylindrical coordinate conversion.

    Args:
        rc (ndarray): Original radial grid points as a 1D numpy array.
        thetac (ndarray): Original polar angle grid points as a 1D numpy array.
        phic (ndarray): Original azimuthal angle grid points as a 1D numpy array.
        rhogas (ndarray): Original gas density distribution as a 3D numpy array.
        Tgas (ndarray): Original gas temperature distribution as a 3D numpy array.

    Returns:
        tuple: Tuple containing the extended gas density distribution as a 2D numpy array, the extended gas temperature distribution as a 2D numpy array, and the extended meshgrid.

    Description:
    This function extends the inner and outer grids of the original radial grid points (`rc`) to avoid potential issues during spherical and cylindrical coordinate conversion. It creates a meshgrid using the input grid points and then extends the `rc` grid by adding 10 inner and 10 outer grid points. The gas density distribution (`rhogas`) and gas temperature distribution (`Tgas`) are extended by linearly extrapolating the values from the original grid to the extended grid. The extended grid and the extrapolated gas density and temperature distributions are returned as a tuple.

    Note:
    - The function requires the numpy module to be imported as `np`.
    - The function assumes that the `curve_fit` function from the scipy.optimize module is available.
    - The function depends on the `func_ext` function, func_ext(r, a, b) = a*r + b.
    """
    #
    # Make the meshgrid
    #
    qq = np.meshgrid(rc, thetac, phic, indexing='ij')
    rr = qq[0]  # Spherical R 
    tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr = np.pi / 2.e0 - qq[1]
    zz = np.sin(zr) * rr

    #
    # Extend the rc gird by adding 10 inner and 10 outer the origianl grids
    #
    rc_ext1 = np.logspace(np.log10(0.8 * np.min(np.min(rr) * np.sin(np.min(tt)))), np.log10(np.min(rc)), 10)
    rc_ext2 = np.logspace(np.log10(np.max(rc)), np.log10(1.2 * np.max(rr) / np.sin(np.min(tt))), 11)
    rc_ext2 = rc_ext2[1:]
    rc_ext_a = np.hstack([rc_ext1, rc, rc_ext2])
    #     print(len(rc_ext_a))

    qq_ext = np.meshgrid(rc_ext_a, thetac, phic, indexing='ij')

    #
    # extrapolate with a linear fit according to each radial column
    #
    # Set up the blanck array
    rhogas_sph_ext = np.zeros([len(rc_ext_a), len(thetac)])
    Tgas_sph_ext = np.zeros([len(rc_ext_a), len(thetac)])
    #  rhodust_sph_ext = np.zeros([len(rc_ext_a), len(thetac), 1, dust_spec_nr])

    # fill the middle part
    assert rhogas_sph_ext[10:-10, :].shape == rhogas[:, :, 0].shape, 'rhogas shape seems wrong [%s]' % (
        str(rhogas[:, :, 0].shape))
    assert Tgas_sph_ext[10:-10, :].shape == Tgas[:, :, 0].shape, 'Tgas shape seems wrong [%s]' % (
        str(Tgas[:, :, 0].shape))

    rhogas_sph_ext[10:-10, :] = rhogas[:, :, 0]
    Tgas_sph_ext[10:-10, :] = Tgas[:, :, 0]

    # Ext rhogas
    logger.info('extending grid for rhogas')
    for i_t in range(len(thetac)):
        xdata = rr[:, i_t, 0]
        ydata = rhogas[:, i_t, 0]

        xdata = xdata[np.isnan(ydata) == 0]
        ydata = ydata[np.isnan(ydata) == 0]

        # extended inner
        xdata_inn = xdata[:10]
        ydata_inn = ydata[:10]

        popt, pcov = curve_fit(_linear, np.log10(xdata_inn), np.log10(ydata_inn))

        xfit = rc_ext1
        lg10_yfit = _linear(np.log10(xfit), *popt)
        yfit = 10 ** lg10_yfit

        rhogas_sph_ext[:10, i_t] = yfit

        # extended outer
        xdata_out = xdata[-10:]
        ydata_out = ydata[-10:]

        popt, pcov = curve_fit(_linear, np.log10(xdata_out), np.log10(ydata_out))

        xfit = rc_ext2
        lg10_yfit = _linear(np.log10(xfit), *popt)
        yfit = 10 ** lg10_yfit

        rhogas_sph_ext[-10:, i_t] = yfit

    # Ext Tgas
    logger.info('extending grid for Tgas')
    for i_t in range(len(thetac)):
        xdata = rr[:, i_t, 0]
        ydata = Tgas[:, i_t, 0]

        xdata = xdata[np.isnan(ydata) == 0]
        ydata = ydata[np.isnan(ydata) == 0]

        # extended inner
        xdata_inn = xdata[:10]
        ydata_inn = ydata[:10]

        popt, pcov = curve_fit(_linear, np.log10(xdata_inn), np.log10(ydata_inn))

        xfit = rc_ext1
        lg10_yfit = _linear(np.log10(xfit), *popt)
        yfit = 10 ** lg10_yfit

        Tgas_sph_ext[:10, i_t] = yfit

        # extended outer
        xdata_out = xdata[-10:]
        ydata_out = ydata[-10:]

        popt, pcov = curve_fit(_linear, np.log10(xdata_out), np.log10(ydata_out))

        xfit = rc_ext2
        lg10_yfit = _linear(np.log10(xfit), *popt)
        yfit = 10 ** lg10_yfit

        Tgas_sph_ext[-10:, i_t] = yfit

    return rhogas_sph_ext, Tgas_sph_ext, qq_ext


def sph2cyl(rc, thetac, phic, rhogas, Tgas, 
            nr_cyl=500, nz_cyl=500, 
            nr_dense=None, ntheta_dense=None,
            rc_cyl_set = None, 
            method_polate1='linear', method_polate2='linear'):
    """
    Performs the conversion from spherical coordinates to cylindrical coordinates.

    Args:
        rc (ndarray): Original radial grid points as a 1D numpy array.
        thetac (ndarray): Original polar angle grid points as a 1D numpy array.
        phic (ndarray): Original azimuthal angle grid points as a 1D numpy array.
        rhogas (ndarray): Original gas density distribution as a 3D numpy array.
        Tgas (ndarray): Original gas temperature distribution as a 3D numpy array.
        nr_cyl (int, optional): Number of radial grid points in the cylindrical coordinate. Defaults to 500.
        nz_cyl (int, optional): Number of axial grid points in the cylindrical coordinate. Defaults to 500.
        nr_dense (int, optional): Number of radial grid points in the dense spherical coordinate. Defaults to 500.
        ntheta_dense (int, optional): Number of polar angle grid points in the dense spherical coordinate. Defaults to 500.
        method_polate1 (str, optional): Interpolation method for extending the grid in spherical coordinates. Defaults to 'linear'.
        method_polate2 (str, optional): Interpolation method for regridding in cylindrical coordinates. Defaults to 'nearest'. (changed to linear on 01/28)

        **NOTE**(Developing)
        rc_cyl_set (ndarry, optional): the cylindrical coordinate we want
        
    Returns:
        tuple: Tuple containing the new radial grid points in cylindrical coordinates as a 1D numpy array, the new axial grid points in cylindrical coordinates as a 1D numpy array, the new meshgrid in cylindrical coordinates, the extended and regridded gas density distribution as a 3D numpy array, and the extended and regridded gas temperature distribution as a 3D numpy array.

    Description:
    This function converts the input gas density distribution (`rhogas`) and gas temperature distribution (`Tgas`) from spherical coordinates to cylindrical coordinates. First, it extends and samples the grids in the spherical coordinates by performing interpolation based on the specified interpolation method (`method_polate1` default `linear`). This step samples the grid from a COARSE spherical to a DENSE spherical coordinate. Then, it converts the DENSE grids to cylindrical coordinates, and it regrids the gas density and temperature distributions from the DENSE spherical grids to the new cylindrical grids using the specified interpolation method (`method_polate2`).

    Note:
    - The function requires the numpy module to be imported as `np`.
    - The function assumes that the `extend_insphr` function and the `interpolate.griddata` function from the scipy.interpolate module are available.
    - The constants (for example `const.au`) need to be defined before calling this function.
    """

    rhogas_sph_ext, Tgas_sph_ext, qq_ext = extend_inner_sph(rc, thetac, phic, rhogas, Tgas)

    #
    # Make the meshgrid
    # 
    # For original grid
    qq = np.meshgrid(rc, thetac, phic, indexing='ij')
    rr = qq[0]  # Spherical R 
    tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr = np.pi / 2.e0 - qq[1]
    zz = np.sin(zr) * rr
    nphi = len(phic)
    # For extended grid
    rr_ext = qq_ext[0]  # Spherical R 
    tt_ext = qq_ext[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr_ext = np.pi / 2.e0 - qq_ext[1]
    zz_ext = np.sin(zr_ext) * rr_ext
    #
    # Name all the data in the extended grid
    #
    rr_flat_ext_old = rr_ext[:, :, 0].flatten()
    tt_flat_ext_old = tt_ext[:, :, 0].flatten()
    # zr_flat_ext_old = z_flat_ext_old/x_flat_ext_old
    Tgas_flat_ext_old = Tgas_sph_ext[:, :].flatten()
    rhogas_flat_ext_old = rhogas_sph_ext[:, :].flatten()

    #
    # DENSE grid
    #
    if nr_dense is None:
        nr_dense = nr_cyl
    if ntheta_dense is None:
        ntheta_dense = nz_cyl
        
    # Make Meshgrid
    # rc_dense = np.logspace(np.log10(np.min(rr_ext)), np.log10(np.max(rr_ext)), nr_dense)
    rc_dense = rr_ext[:, -1, 0].copy()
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

    logger.info('%s %s %s', 'the DENSE grid: ', nr_dense, ntheta_dense)

    #
    # linear interpolate to setup all the cells in spherical coordinate
    #
    grid_old = (np.log10(rr_flat_ext_old / const.au), tt_flat_ext_old)
    grid_new = (np.log10(rr_dense / const.au), tt_dense)

    # Tgas_sph_dense_old = np.zeros([nr_dense, ntheta_dense, nphi])
    logvalue = np.log10(Tgas_flat_ext_old)
    grid_dense_Tg = interpolate.griddata(grid_old, logvalue, grid_new, method=method_polate1)
    Tgas_sph_dense_old = 10 ** grid_dense_Tg.copy()

    # rhogas_sph_dense_old = np.zeros([nr_dense, ntheta_dense, nphi])
    logvalue = np.log10(rhogas_flat_ext_old)
    grid_sph_rg = interpolate.griddata(grid_old, logvalue, grid_new, method=method_polate1)
    rhogas_sph_dense_old = 10 ** grid_sph_rg.copy()

    #
    # Name all the data in extended DENSE grid
    #
    r_flat_cyl_old = rr_dense[:, :, 0].flatten() * np.sin(tt_dense[:, :, 0].flatten())
    z_flat_cyl_old = rr_dense[:, :, 0].flatten() * np.cos(tt_dense[:, :, 0].flatten())
    zr_flat_cyl_old = z_flat_cyl_old / r_flat_cyl_old
    Tgas_flat_sph_dense_old = Tgas_sph_dense_old[:, :].flatten()
    rhogas_flat_sph_dense_old = rhogas_sph_dense_old[:, :].flatten()

    #
    # New Grid for Sampling in the scipy griddata regridding
    # The new grid will exactly in r and z/r grids
    # 
    if rc_cyl_set is None: 
        rc_new = np.logspace(np.log10(0.95 * np.min(rc)), np.log10(1.05 * np.max(rc)), nr_cyl)
    else:
        rc_new = rc_cyl_set
        
    zrc_new = np.linspace(np.min(1 / np.tan(tt)), np.max(1 / np.tan(tt)), nz_cyl)
    zrc_new = zrc_new[::-1]
    # zrc_new = 1/np.tan(tt)
    qq_new = np.meshgrid(rc_new, zrc_new, phic, indexing='ij')
    rq_new = qq_new[0]
    zrq_new = qq_new[1]

    #
    # Regridding to a New Grid
    # The Method is 'cubic' because it is an Oversampling
    # But the 'cubic' method will bring nan value and further destroy the results
    # so now adopt 'linear'
    # method_polate = 'cubic' # now it is defined in the input
    grid_old = (np.log10(r_flat_cyl_old / const.au), zr_flat_cyl_old)
    grid_new = (np.log10(rq_new / const.au), zrq_new)

    # Tgas_cyl_old = np.zeros([nr_cyl, nz_cyl, nphi])
    logvalue = np.log10(Tgas_flat_sph_dense_old)
    grid_rz_Tg = interpolate.griddata(grid_old, logvalue, grid_new, method=method_polate2)
    Tgas_cyl_old = 10 ** grid_rz_Tg.copy()

    # rhogas_cyl_old = np.zeros([nr_cyl, nz_cyl, nphi])
    logvalue = np.log10(rhogas_flat_sph_dense_old)
    grid_rz_rg = interpolate.griddata(grid_old, logvalue, grid_new, method=method_polate2)
    rhogas_cyl_old = 10 ** grid_rz_rg.copy()
    
    # there are a few grid point at the edge might not be sampled (at the top/bottom in the outer disk)
    Tgas_cyl_old[:, :, 0] = fill_nan_log(Tgas_cyl_old[:, :, 0])
    rhogas_cyl_old[:, :, 0] = fill_nan_log(rhogas_cyl_old[:, :, 0])

    return rc_new, zrc_new, qq_new, rhogas_cyl_old, Tgas_cyl_old


def cyl2sph(rc, thetac, phic, rr_cyl, zrr_cyl, rhogas_cyl_new, Tgas_cyl_old, nr_dense=None, ntheta_dense=None,
            method_polate1='linear', method_polate2='linear'):
    """
    Performs the conversion from cylindrical coordinates back to spherical coordinates.

    Args:
        rc (ndarray): Original radial grid points as a 1D numpy array.
        thetac (ndarray): Original polar angle grid points as a 1D numpy array.
        phic (ndarray): Original azimuthal angle grid points as a 1D numpy array.
        rr_cyl (ndarray): Radial grid points in the cylindrical coordinate as a 3D numpy array.
        zrr_cyl (ndarray): Vertical grid points (z/r ratio) in the cylindrical coordinate as a 3D numpy array.
        rhogas_cyl_new (ndarray): Gas density distribution in the cylindrical coordinate as a 3D numpy array.
        Tgas_cyl_old (ndarray): Gas temperature distribution in the cylindrical coordinate as a 3D numpy array.
        nr_dense (int, optional): Number of radial grid points in the dense spherical coordinate. Defaults to 500.
        ntheta_dense (int, optional): Number of polar angle grid points in the dense spherical coordinate. Defaults to 500.
        method_polate1 (str, optional): Interpolation method for sampling back to the dense spherical coordinate. Defaults to 'nearest'. (changed to linear on 01/28)
        method_polate2 (str, optional): Interpolation method for regridding to the original spherical coordinate. Defaults to 'linear'.

    Returns:
        tuple: Tuple containing the regridded gas density distribution in the spherical coordinate as a 3D numpy array and the regridded gas temperature distribution in the spherical coordinate as a 3D numpy array.

    Description:
    This function converts the input gas density distribution (`rhogas_cyl_new`) and gas temperature distribution (`Tgas_cyl_old`) from cylindrical coordinates back to spherical coordinates. It first samples the input distributions to a DENSE spherical coordinate using the specified interpolation method (`method_polate1`). Then, it regrids the DENSE spherical grids to the original (COARSE) spherical grids using the specified interpolation method (`method_polate2`).

    Note:
    - The function requires the numpy module to be imported as `np`.
    - The function assumes that the `interpolate.griddata` function from the scipy.interpolate module is available.
    - The constants (for example `const.au`) need to be defined before calling this function.
    """

    nr, ntheta, nphi = len(rc), len(thetac), len(phic)

    R_flat_cyl = np.sqrt(rr_cyl.flatten() ** 2 + (zrr_cyl.flatten() * rr_cyl.flatten()) ** 2)
    tt_flat_cyl = np.pi / 2 - np.arctan(zrr_cyl.flatten())

    rhogas_flat_cyl_new = rhogas_cyl_new.flatten()
    Tgas_flat_cyl = Tgas_cyl_old.flatten()

    #
    # DENSE grid for first sampling back
    #
    if nr_dense is None:
        nr_dense = rr_cyl.shape[0]
    if ntheta_dense is None:
        ntheta_dense = rr_cyl.shape[1]
        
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
    grid_old = (np.log10(R_flat_cyl / const.au), tt_flat_cyl)
    grid_new = (np.log10(rr_dense / const.au), tt_dense)
    
    # Tgas_sph_dense_new = np.zeros([nr_dense, ntheta_dense, nphi])
    logvalue = np.log10(Tgas_flat_cyl)
    grid_dense_Tg = interpolate.griddata(grid_old, logvalue, grid_new, method=method_polate1)
    Tgas_sph_dense_new = 10 ** grid_dense_Tg.copy()

    # rhogas_sph_dense_new = np.zeros([nr_dense, ntheta_dense, nphi])
    # rhogas_flat_cyl_new[rhogas_flat_cyl_new <= const.mu] = const.mu # assume there is 1 molecule in 1 cm^-3 in the ISM # this is done for the input rhogas now.
    logvalue = np.log10(rhogas_flat_cyl_new)
    grid_sph_rg = interpolate.griddata(grid_old, logvalue, grid_new, method=method_polate1)
    rhogas_sph_dense_new = 10 ** grid_sph_rg.copy()

    # clean out the NaNs at the edge
    # and assign those edge grids with the density in ISM
    rhogas_sph_dense_new[np.isnan(rhogas_sph_dense_new)] = 0.0
    rhogas_sph_dense_new[rhogas_sph_dense_new <= const.mu] = const.mu
    
    # Make Flat data for further sampling back to COARSE grid
    rr_flat_dense_new = rr_dense[:, :, 0].flatten()
    tt_flat_dense_new = tt_dense[:, :, 0].flatten()
    # zr_flat_ext_old = z_flat_ext_old/x_flat_ext_old
    Tgas_flat_dense_new = Tgas_sph_dense_new[:, :].flatten()
    rhogas_flat_dense_new = rhogas_sph_dense_new[:, :].flatten()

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
    grid_old = (np.log10(rr_flat_dense_new / const.au), tt_flat_dense_new)
    grid_new = (np.log10(rr / const.au), tt)

    # Tg_sphr_new = np.zeros([nr, ntheta, nphi])
    logvalue = np.log10(Tgas_flat_dense_new)
    grid_rz_Tg = interpolate.griddata(grid_old, logvalue, grid_new, method=method_polate2)
    Tg_sphr_new = 10 ** grid_rz_Tg.copy()

    # rhogas_sphr_new = np.zeros([nr, ntheta, nphi])
    logvalue = np.log10(rhogas_flat_dense_new)
    grid_rz_rg = interpolate.griddata(grid_old, logvalue, grid_new, method=method_polate2)
    rhogas_sphr_new = 10 ** grid_rz_rg.copy()
    
    # there are a few grid point at the edge might not be sampled (at the top/bottom in the outer disk)
    Tg_sphr_new[:, :, 0] = fill_nan_log(Tg_sphr_new[:, :, 0])
    rhogas_sphr_new[:, :, 0] = fill_nan_log(rhogas_sphr_new[:, :, 0])

    return rhogas_sphr_new, Tg_sphr_new


def extend_inner_sph_dust(rc, thetac, phic, rhodust):
    """
    Extends the inner and outer grids to avoid potential issues in spherical and cylindrical coordinate conversion.

    Args:
        rc (ndarray): Original radial grid points as a 1D numpy array.
        thetac (ndarray): Original polar angle grid points as a 1D numpy array.
        phic (ndarray): Original azimuthal angle grid points as a 1D numpy array.
        rhodust (ndarray): Original gas density distribution as a 3D numpy array.
        Tgas (ndarray): Original gas temperature distribution as a 3D numpy array.

    Returns:
        tuple: Tuple containing the extended gas density distribution as a 2D numpy array, the extended gas temperature distribution as a 2D numpy array, and the extended meshgrid.

    Description:
    This function extends the inner and outer grids of the original radial grid points (`rc`) to avoid potential issues during spherical and cylindrical coordinate conversion. It creates a meshgrid using the input grid points and then extends the `rc` grid by adding 10 inner and 10 outer grid points. The dust density distribution (`rhodust`) are extended by linearly extrapolating the values from the original grid to the extended grid. The extended grid and the extrapolated gas density and temperature distributions are returned as a tuple.

    Note:
    - The function requires the numpy module to be imported as `np`.
    - The function assumes that the `curve_fit` function from the scipy.optimize module is available.
    - The function depends on the `func_ext` function, func_ext(r, a, b) = a*r + b.
    """
    #
    # Make the meshgrid
    #
    qq = np.meshgrid(rc, thetac, phic, indexing='ij')
    rr = qq[0]  # Spherical R 
    tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr = np.pi / 2.e0 - qq[1]
    zz = np.sin(zr) * rr

    #
    # Extend the rc gird by adding 10 inner and 10 outer the origianl grids
    #
    rc_ext1 = np.logspace(np.log10(0.8 * np.min(np.min(rr) * np.sin(np.min(tt)))), np.log10(np.min(rc)), 10)
    rc_ext2 = np.logspace(np.log10(np.max(rc)), np.log10(1.2 * np.max(rr) / np.sin(np.min(tt))), 11)
    rc_ext2 = rc_ext2[1:]
    rc_ext_a = np.hstack([rc_ext1, rc, rc_ext2])
    #     print(len(rc_ext_a))

    qq_ext = np.meshgrid(rc_ext_a, thetac, phic, indexing='ij')

    #
    # extrapolate with a linear fit according to each radial column
    #
    # Set up the blanck array
    nr_dust_spec = int(rhodust.shape[3])
    rhodust_sph_ext = np.zeros([len(rc_ext_a), len(thetac), 1, nr_dust_spec])
    logger.info('the shape of rhodust_sph_ext %s'%(str(rhodust_sph_ext.shape)))
    
    # fill the middle part
    for i_dust in range(nr_dust_spec):
        assert rhodust_sph_ext[10:-10, :, 0, i_dust].shape == rhodust[:, :, 0, i_dust].shape, 'rhodust shape seems wrong [extended %s] vs. [original %s] for species [%s]' % (
            str(rhodust_sph_ext[10:-10, :, 0, i_dust].shape),
            str(rhodust[:, :, 0, i_dust].shape),
            str(i_dust),
            )

    rhodust_sph_ext[10:-10, :, 0, :] = rhodust[:, :, 0, :]

    # Ext rhodust
    for i_dust in range(nr_dust_spec):
        for i_t in range(len(thetac)):
            xdata = rr[:, i_t, 0]
            ydata = rhodust[:, i_t, 0, i_dust]
            ydata[ydata < 1.e-300] = 1.e-300
            
            xdata = xdata[np.isnan(ydata) == 0]
            ydata = ydata[np.isnan(ydata) == 0]

            # extended inner
            xdata_inn = xdata[:10]
            ydata_inn = ydata[:10]
            
            popt, pcov = curve_fit(_linear, np.log10(xdata_inn), np.log10(ydata_inn))

            xfit = rc_ext1
            lg10_yfit = _linear(np.log10(xfit), *popt)
            yfit = 10 ** lg10_yfit

            rhodust_sph_ext[:10, i_t, 0, i_dust] = yfit

            # extended outer
            xdata_out = xdata[-10:]
            ydata_out = ydata[-10:]

            popt, pcov = curve_fit(_linear, np.log10(xdata_out), np.log10(ydata_out))

            xfit = rc_ext2
            lg10_yfit = _linear(np.log10(xfit), *popt)
            yfit = 10 ** lg10_yfit

            rhodust_sph_ext[-10:, i_t, 0, i_dust] = yfit

    return rhodust_sph_ext, qq_ext


def sph2cyl_dust(rc, thetac, phic, rhodust, 
                 nr_cyl=500, nz_cyl=500, 
                 nr_dense=None, ntheta_dense=None, 
                 rc_cyl_set = None, 
                 method_polate1='linear', method_polate2='linear'):
    """
    Performs the conversion from spherical coordinates to cylindrical coordinates.

    Args:
        rc (ndarray): Original radial grid points as a 1D numpy array.
        thetac (ndarray): Original polar angle grid points as a 1D numpy array.
        phic (ndarray): Original azimuthal angle grid points as a 1D numpy array.
        rhodust (ndarray): Original dust density distribution as a 3D+1 numpy array.
        nr_cyl (int, optional): Number of radial grid points in the cylindrical coordinate. Defaults to 500.
        nz_cyl (int, optional): Number of axial grid points in the cylindrical coordinate. Defaults to 500.
        nr_dense (int, optional): Number of radial grid points in the dense spherical coordinate. Defaults to 500.
        ntheta_dense (int, optional): Number of polar angle grid points in the dense spherical coordinate. Defaults to 500.
        method_polate1 (str, optional): Interpolation method for extending the grid in spherical coordinates. Defaults to 'linear'.
        method_polate2 (str, optional): Interpolation method for regridding in cylindrical coordinates. Defaults to 'nearest'. (changed to linear on 01/28)
        
        **NOTE**(Developing)
        rc_cyl_set (ndarry, optional): the cylindrical coordinate we want
        
    Returns:
        tuple: Tuple containing the new radial grid points in cylindrical coordinates as a 1D numpy array, the new axial grid points in cylindrical coordinates as a 1D numpy array, the new meshgrid in cylindrical coordinates, the extended and regridded gas density distribution as a 3D numpy array, and the extended and regridded gas temperature distribution as a 3D numpy array.

    Description:
    This function converts the input dust density distribution (`rhodust`) from spherical coordinates to cylindrical coordinates. First, it extends and samples the grids in the spherical coordinates by performing interpolation based on the specified interpolation method (`method_polate1` default `linear`). This step samples the grid from a COARSE spherical to a DENSE spherical coordinate. Then, it converts the DENSE grids to cylindrical coordinates, and it regrids the gas density and temperature distributions from the DENSE spherical grids to the new cylindrical grids using the specified interpolation method (`method_polate2`).

    Note:
    - The function requires the numpy module to be imported as `np`.
    - The function assumes that the `extend_insphr_dust` function and the `interpolate.griddata` function from the scipy.interpolate module are available.
    - The constants (for example `const.au`) need to be defined before calling this function.
    """
    #
    # extend the rhodust first inorder to cover enough r grid in cylindrical coordinate
    #
    rhodust_sph_ext, qq_ext = extend_inner_sph_dust(rc, thetac, phic, rhodust)

    #
    # Make the meshgrid
    # 
    # For original grid
    qq = np.meshgrid(rc, thetac, phic, indexing='ij')
    rr = qq[0]  # Spherical R 
    tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr = np.pi / 2.e0 - qq[1]
    zz = np.sin(zr) * rr
    nphi = len(phic)
    # For extended grid
    rr_ext = qq_ext[0]  # Spherical R 
    tt_ext = qq_ext[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr_ext = np.pi / 2.e0 - qq_ext[1]
    zz_ext = np.sin(zr_ext) * rr_ext
    #
    # Name all the data in the extended grid
    #
    rr_flat_ext_old = rr_ext[:, :, 0].flatten()
    tt_flat_ext_old = tt_ext[:, :, 0].flatten()
    # zr_flat_ext_old = z_flat_ext_old/x_flat_ext_old
    
    #
    # DENSE grid
    #
    if nr_dense is None:
        nr_dense = nr_cyl
    if ntheta_dense is None:
        ntheta_dense = nz_cyl
        
    # Make Meshgrid
    # rc_dense = np.logspace(np.log10(np.min(rr_ext)), np.log10(np.max(rr_ext)), nr_dense)
    rc_dense = rr_ext[:, -1, 0].copy()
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

    logger.info('%s %s %s', 'the DENSE grid: ', nr_dense, ntheta_dense)
    
    #
    # New Grid for Sampling in the scipy griddata regridding
    # The new grid will exactly in r and z/r grids
    # 
    # rc_new = np.logspace(np.log10(0.95 * np.min(rc)), np.log10(1.05 * np.max(rc)), nr_cyl)
    if rc_cyl_set is None: 
        rc_new = np.logspace(np.log10(0.95 * np.min(rc)), np.log10(1.05 * np.max(rc)), nr_cyl)
    else:
        rc_new = rc_cyl_set
        
    zrc_new = np.linspace(np.min(1 / np.tan(tt)), np.max(1 / np.tan(tt)), nz_cyl)
    zrc_new = zrc_new[::-1]
    # zrc_new = 1/np.tan(tt)
    qq_new = np.meshgrid(rc_new, zrc_new, phic, indexing='ij')
    rq_new = qq_new[0]
    zrq_new = qq_new[1]
    
    nr_dust_spec = int(rhodust.shape[3])
    rhodust_cyl_old = np.zeros([nr_cyl, nz_cyl, nphi, nr_dust_spec])
    
    # define the coordinates
    # from coarse sph to dense sph
    grid_dense_old = (np.log10(rr_flat_ext_old / const.au), tt_flat_ext_old)
    grid_dense_new = (np.log10(rr_dense / const.au), tt_dense)
    
    # define the coordinates
    # from dense sph to dense cyl
    r_flat_cyl_old = rr_dense[:, :, 0].flatten() * np.sin(tt_dense[:, :, 0].flatten())
    z_flat_cyl_old = rr_dense[:, :, 0].flatten() * np.cos(tt_dense[:, :, 0].flatten())
    zr_flat_cyl_old = z_flat_cyl_old / r_flat_cyl_old
    grid_cyl_old = (np.log10(r_flat_cyl_old / const.au), zr_flat_cyl_old)
    grid_cyl_new = (np.log10(rq_new / const.au), zrq_new)
    
    for i_dust in range(nr_dust_spec):
        
        rhodust_sph_ext_idust_t = rhodust_sph_ext[:, :, 0, i_dust]
        rhodust_sph_ext_idust_t[rhodust_sph_ext_idust_t <= 0.0] = np.nan
        rhodust_sph_ext_idust_t = fill_nan_log(rhodust_sph_ext_idust_t)
        rhodust_flat_ext_old_idust = rhodust_sph_ext_idust_t.flatten()
        
        #
        # linear interpolate to setup all the cells in spherical coordinate
        #
        # rhodust_sph_dense_old_idust = np.zeros([nr_dense, ntheta_dense, nphi])
        logvalue = np.log10(rhodust_flat_ext_old_idust)
        grid_rhodust_sph = interpolate.griddata(grid_dense_old, logvalue, grid_dense_new, method=method_polate1)
        rhodust_sph_dense_old_idust = 10 ** grid_rhodust_sph.copy()

        #
        # Name the data in extended DENSE grid
        #
        rhodust_sph_dense_old_idust[:, :, 0] = fill_nan_log(rhodust_sph_dense_old_idust[:, :, 0])
        rhodust_flat_sph_dense_old_idust = rhodust_sph_dense_old_idust[:, :, 0].flatten()
        
        #
        # Regridding to a New Grid
        # The Method is 'cubic' because it is an Oversampling
        # But the 'cubic' method will bring nan value and further destroy the results
        # so now adopt 'linear'
        #
        # method_polate = 'cubic' # now it is defined in the input
        # rhodust_cyl_old_idust = np.zeros([nr_cyl, nz_cyl, nphi])
        logvalue = np.log10(rhodust_flat_sph_dense_old_idust)
        grid_rhodust_cyl = interpolate.griddata(grid_cyl_old, logvalue, grid_cyl_new, method=method_polate2)
        rhodust_cyl_old_idust = 10 ** grid_rhodust_cyl.copy()
        
        rhodust_cyl_old[:, :, :, i_dust] = rhodust_cyl_old_idust
    
    return rc_new, zrc_new, qq_new, rhodust_cyl_old


def cyl2sph_dust(rc, thetac, phic, rr_cyl, zrr_cyl, rhodust_cyl_new, nr_dense=None, ntheta_dense=None,
            method_polate1='linear', method_polate2='linear'):
    """
    Performs the conversion from cylindrical coordinates back to spherical coordinates.

    Args:
        rc (ndarray): Original radial grid points as a 1D numpy array.
        thetac (ndarray): Original polar angle grid points as a 1D numpy array.
        phic (ndarray): Original azimuthal angle grid points as a 1D numpy array.
        rr_cyl (ndarray): Radial grid points in the cylindrical coordinate as a 3D numpy array.
        zrr_cyl (ndarray): Vertical grid points (z/r ratio) in the cylindrical coordinate as a 3D numpy array.
        rhodust_cyl_new (ndarray): Dust density distribution in the cylindrical coordinate as a 3D+1D numpy array.
        nr_dense (int, optional): Number of radial grid points in the dense spherical coordinate. Defaults to 500.
        ntheta_dense (int, optional): Number of polar angle grid points in the dense spherical coordinate. Defaults to 500.
        method_polate1 (str, optional): Interpolation method for sampling back to the dense spherical coordinate. Defaults to 'nearest'. (changed to linear on 01/28)
        method_polate2 (str, optional): Interpolation method for regridding to the original spherical coordinate. Defaults to 'linear'.

    Returns:
        tuple: Tuple containing the regridded gas density distribution in the spherical coordinate as a 3D numpy array and the regridded gas temperature distribution in the spherical coordinate as a 3D numpy array.

    Description:
    This function converts the input dust density distribution (`rhodust_cyl_new`) from cylindrical coordinates back to spherical coordinates. It first samples the input distributions to a DENSE spherical coordinate using the specified interpolation method (`method_polate1`). Then, it regrids the DENSE spherical grids to the original (COARSE) spherical grids using the specified interpolation method (`method_polate2`).

    Note:
    - The function requires the numpy module to be imported as `np`.
    - The function assumes that the `interpolate.griddata` function from the scipy.interpolate module is available.
    - The constants (for example `const.au`) need to be defined before calling this function.
    """

    nr, ntheta, nphi = len(rc), len(thetac), len(phic)

    R_flat_cyl = np.sqrt(rr_cyl.flatten() ** 2 + (zrr_cyl.flatten() * rr_cyl.flatten()) ** 2)
    tt_flat_cyl = np.pi / 2 - np.arctan(zrr_cyl.flatten())
    
    #
    # DENSE grid for first sampling back
    #
    if nr_dense is None:
        nr_dense = rr_cyl.shape[0]
    if ntheta_dense is None:
        ntheta_dense = rr_cyl.shape[1]
    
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
        
    # Make Flat data for further sampling back to COARSE grid
    rr_flat_dense_new = rr_dense[:, :, 0].flatten()
    tt_flat_dense_new = tt_dense[:, :, 0].flatten()
    
    #
    # New Grid for Sampling in the scipy griddata regridding
    # Now the grid is swiched back to the original grids
    # 
    qq = np.meshgrid(rc, thetac, phic, indexing='ij')
    rr = qq[0]  # Spherical R 
    tt = qq[1]  # Angle with z axis ( = pi/2 for the z=0 axis)
    zr = np.pi / 2.e0 - qq[1]
    zz = np.sin(zr) * rr
    
    # define the coordinates
    # from coarse sph to dense sph
    grid_dense_old = (np.log10(R_flat_cyl / const.au), tt_flat_cyl)
    grid_dense_new = (np.log10(rr_dense / const.au), tt_dense)
    
    # define the coordinates
    # from dense sph to dense cyl
    r_flat_cyl_old = rr_dense[:, :, 0].flatten() * np.sin(tt_dense[:, :, 0].flatten())
    z_flat_cyl_old = rr_dense[:, :, 0].flatten() * np.cos(tt_dense[:, :, 0].flatten())
    zr_flat_cyl_old = z_flat_cyl_old / r_flat_cyl_old
    grid_sph_old = (np.log10(rr_flat_dense_new / const.au), tt_flat_dense_new)
    grid_sph_new = (np.log10(rr / const.au), tt)
    
    rhodust_sphr_new = np.zeros([nr, ntheta, nphi, rhodust_cyl_new.shape[-1]])
    for i_dust in range(rhodust_cyl_new.shape[-1]):
        
        rhodust_cyl_idust_t = rhodust_cyl_new[:,:,0,i_dust]
        rhodust_cyl_idust_t = fill_nan_log(rhodust_cyl_idust_t)
        rhodust_i_flat_cyl_new = rhodust_cyl_idust_t.flatten()

        # sampling to the DENSE spherical coordinate
        logvalue = np.log10(rhodust_i_flat_cyl_new)
        grid_dense_rhodust_i = interpolate.griddata(grid_dense_old, logvalue, grid_dense_new, method=method_polate1)
        rhodust_i_sph_dense_new = 10 ** grid_dense_rhodust_i.copy()

        # zr_flat_ext_old = z_flat_ext_old/x_flat_ext_old
        rhodust_i_sph_dense_new[:, :, 0] = fill_nan_log(rhodust_i_sph_dense_new[:, :, 0])
        rhodust_i_dense_new = rhodust_i_sph_dense_new[:, :, 0].flatten()
        
        #
        # Regridding to a New Grid
        # Adopt method of 'linear' because of undersampling
        # 
        # rhodust_i_sphr_new = np.zeros([nr, ntheta, nphi])
        logvalue = np.log10(rhodust_i_dense_new)
        grid_rz_rhodust_i = interpolate.griddata(grid_sph_old, logvalue, grid_sph_new,method=method_polate2)
        rhodust_i_sphr_new = 10 ** grid_rz_rhodust_i.copy()
        # rhodust_i_sphr_new[np.isnan(rhodust_i_sphr_new)] = 0
        rhodust_i_sphr_new[:, :, 0] = fill_nan_log(rhodust_i_sphr_new[:, :, 0])

        rhodust_sphr_new[:,:,:,i_dust] = rhodust_i_sphr_new[:,:,:]
    
    return rhodust_sphr_new


def fill_nan_log(array, method='1D', method_interpolate='linear', verbose=False):
    """developing"""
    
    array = np.log10(array)
    
    # Create a meshgrid of the row and column indices
    rows, cols = np.indices(array.shape)
    
    if method == '1D':

        # Mask valid (non-NaN) values
        valid_mask = ~np.isnan(array)

        # Interpolate NaN values along the first dimension (rows for each column)
        array_filled = array.copy()
        # a column with no valid value at all cannot be interpolated (np.interp
        # fails on an empty sample); it is copied from the nearest valid column
        # afterwards (B2)
        all_nan_cols = np.where(~valid_mask.any(axis=0))[0]
        for col in range(array.shape[1]):  # Loop over each column
            if col in all_nan_cols:
                continue
            # Get the current column
            column = array[:, col]
            
            # Mask for valid (non-NaN) values in the column
            valid_mask = ~np.isnan(column)
            
            # Perform interpolation only if there are NaN values
            if np.any(~valid_mask):  # Check if there are NaN values
                # Interpolate NaN values in the column
                array_filled[:, col] = np.interp(
                    np.arange(len(column)),         # x-coordinates of all values
                    np.arange(len(column))[valid_mask],  # x-coordinates of valid values
                    column[valid_mask]              # Corresponding valid values
                )

        if len(all_nan_cols) > 0:
            good_cols = np.setdiff1d(np.arange(array.shape[1]), all_nan_cols)
            if len(good_cols) == 0:
                logger.warning('fill_nan_in_2d_array_inlog: the array has no valid value; returned unchanged')
            else:
                for col in all_nan_cols:
                    nearest = good_cols[np.argmin(np.abs(good_cols - col))]
                    array_filled[:, col] = array_filled[:, nearest]
                logger.warning(f'fill_nan_in_2d_array_inlog: {len(all_nan_cols)} all-NaN column(s) '
                               f'{all_nan_cols.tolist()} filled from the nearest valid column')
        
    # elif method == '2D':
    else:
        # Flatten the grid and the array
        flat_rows = rows.ravel()
        flat_cols = cols.ravel()
        flat_array = array.ravel()

        # Mask for valid (non-NaN) values
        valid_mask = ~np.isnan(flat_array)

        # Extract valid points and their corresponding values
        valid_points = np.array([flat_rows[valid_mask], flat_cols[valid_mask]]).T
        valid_values = flat_array[valid_mask]

        # Points for NaN values
        nan_points = np.array([flat_rows[~valid_mask], flat_cols[~valid_mask]]).T

        # Perform 2D interpolation using griddata
        filled_values = interpolate.griddata(valid_points, valid_values, nan_points, method=method_interpolate)

        # Fill the NaN positions in the original array
        array_filled = array.copy()
        array_filled[np.isnan(array)] = filled_values
    
    if verbose:
        logger.info("Original array:")
        logger.info(array)
        logger.info("\nArray with NaN values filled:")
        logger.info(array_filled)
    
    return 10**array_filled
