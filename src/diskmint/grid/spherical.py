"""The RADMC-3D spherical (r, theta, phi) grid: cell walls, centres and volumes.

Moved verbatim from ``disk_density.py`` / ``model.Mint`` in v1.8 (the old names still work).
"""

import numpy as np


def refine_inner_edge(x_orig, nlev, nspan):
    """
    Refines the grid by adding points to the inner edges of a given grid.

    Args:
        x_orig (ndarray): Original grid points as a 1D numpy array.
        nlev (int): Number of refinement levels.
        nspan (int): Number of spans or intervals to refine.

    Returns:
        ndarray: Refined grid points as a 1D numpy array.

    Description:
    This function takes an original grid, specified by the `x_orig` array, and refines it by adding
    points to the inner edges of the grid. The refinement is performed `nlev` times, with `nspan`
    specifying the number of spans or intervals to refine. The function uses a midpoint interpolation
    scheme to calculate the new refined points.

    Note:
    - The function modifies the `x_orig` array internally but returns a new array with the refined grid points.
    - The function requires the numpy module to be imported as `np`.

    Example:
    x = np.array([0.0, 1.0, 2.0, 3.0])
    refined_x = grid_refine_inner_edge(x, 3, 2)
    print(refined_x)
    Output: [0.    0.125 0.25  0.375 0.5   0.75  1.    1.5   2.    3.   ]
    """
    x = x_orig.copy()
    rev = x[0] > x[1]
    for ilev in range(nlev):
        x_new = 0.5 * (x[1:nspan + 1] + x[:nspan])
        x_ref = np.hstack((x, x_new))
        x_ref.sort()
        x = x_ref
        if rev:
            x = x[::-1]
    return x


def radial_walls(rin, rout, nr, r_step_max=0.0):
    """
    Generates a radial grid based on the desired surface density profile.

    Args:
        rin (float): Inner radius of the radial grid.
        rout (float): Outer radius of the radial grid.
        nr (int): Number of grid points in the radial direction.
        r_step_max (float): The maximum step lengths for r grid, 
                            if the step lengths is larger in the logspace,
                            it will change to linear space to fullfill this
                            requirement.

    Returns:
        ndarray: The radial grid points.

    Description:
    This function generates a radial grid based on the desired surface density profile. The grid points are computed
    using logarithmically spaced values to capture the range of radial column densities. The grid is defined from the
    inner radius (`rin`) to the outer radius (`rout`) with `nr` number of grid points.
    """

    # collog = np.arange(19, 26, 0.1)  # radial column goes from 1e20-1e26
    # del_rim = 10 ** collog / 1.0e16  # approx n ~ 1e16 at inner ridge to get delta r
    # rinner = del_rim + rin  #
    # rmin = rinner[-1] + del_rim[-1]
    
    # simply use the log space for ri if we don't 
    # want to capture the outer rim
    rmin = rin
    ri = np.logspace(np.log10(rmin), np.log10(rout), nr + 1)
        
    if r_step_max > 0:
        ri_t_log = ri
        
        # Find the index where the difference exceeds r_step_max
        diffs = ri_t_log[1:] - ri_t_log[:-1]
        switch_idx = np.argmax(diffs > r_step_max)

        # If there's a point where the difference exceeds r_step_max, switch to linear
        if switch_idx > 0:
            # Create linear grid from the switch point to the end
            # linear_part = np.linspace(ri_t_log[switch_idx], rout, nr - switch_idx + 1)
            linear_part = np.arange(ri_t_log[switch_idx], rout + r_step_max, r_step_max)
            # Combine the logarithmic part and the linear part
            ri_t = np.concatenate((ri_t_log[:switch_idx + 1], linear_part[1:]))
        else:
            # If no switching is needed, just use the logarithmic grid
            ri_t = ri_t_log

        # Calculate the final number of points
        final_nr = len(ri_t) - 1

        # Print or store the final grid and number of points
        ri = ri_t
        nr = final_nr
        
    return ri, nr


def theta_walls(thetaup, ntheta, ncoarse):
    """
    Set up the grid in a vertical layer to correctly trace the temperature
    for the molecular vertical emitting layers.

    Args:
        thetaup(float): The upper limit of the refined layer in theta coordinates.
        ntheta(int): The number of cells in total
        ncoarse(int): The number of cells in the coarse regions.

    Returns:
        ndarray: The refined grid points in theta coordinates.

    Description:
    This function refines the grid in a vertical layer by generating a set of grid points in theta coordinates.
    The vertical layer is divided into three regions: coarse regions at the top and bottom, and a fine region in between.
    The number of cells in the coarse regions is specified by the `ncoarse` argument, and the grid points are generated
    accordingly using linearly spaced values.
    """
    ncoarse_bottom = int(0.25*ncoarse)
    ths = np.linspace(thetaup, 1.35, int(ncoarse-ncoarse_bottom))
    thh = np.linspace(1.351, 1.5, ntheta + 1 - ncoarse)
    thm = np.linspace(1.510, np.pi / 2.0, ncoarse_bottom)
    thetai = np.concatenate([ths, thh])
    thetai = np.concatenate([thetai, thm])

    return thetai


RADIAL_CENTRES = ('geometric', 'arithmetic')


def radial_centres(ri, kind='geometric'):
    """Radial cell centres from the cell walls ``ri``.

    Args:
        ri (np.ndarray): radial cell walls (nr + 1).
        kind (str): ``'geometric'`` = sqrt(r_i * r_i+1), the DiskMINT default since v1.8 and the centre radmc3dPy
            uses when the model is read back (VHSE, settling, gas temperature, chemistry); ``'arithmetic'`` =
            (r_i + r_i+1) / 2, DiskMINT up to v1.7 (and the RADMC-3D example run_ppdisk_simple_1); use it to
            reproduce old results exactly.

    Returns:
        np.ndarray: nr centres. On a log grid with wall ratio q the two differ by (1 + q) / (2 sqrt q) - 1
        ~ (ln q)^2 / 8: 0.12 % for 100 cells over 0.055-1000 au, 1.4 % for the 30 log cells of the grid paper.
    """
    kind = str(kind).strip().lower()
    if kind == 'geometric':
        return np.sqrt(ri[1:] * ri[:-1])
    if kind == 'arithmetic':
        return 0.5 * ( ri[1:] + ri[:-1] )     # same expression as v1.7, so results stay bit-identical
    raise ValueError('radial_centre must be one of %s, not %r' % (', '.join(RADIAL_CENTRES), kind))


def build_grid(mint, para):
    """Set up the RADMC-3D grid (cell walls, centres, meshes) on ``mint`` (moved from ``Mint.setup_radmc3d_grid``)."""
    # Use the parameters object to set up the radmc3d model grid

    ########################
    # Make the coordinates #
    ########################
    #
    # Griding can always be a issue
    #

    # what we really want is the grids based on collumn density
    mint.ri, mint.nr = radial_walls(para.rin, para.rout, para.nr, para.r_step_max)

    if hasattr(para, 'vertical_ncoarse'):
        #  print("Parameter 'vertical_ncoarse' exists in parameters.")
        pass
    else:
        #  print("Parameter 'vertical_ncoarse' does not exist in parameters.")
        para.vertical_ncoarse = int(0.4 * para.ntheta) # 20 # cells in the coarse regions, all the rest in fine region
    """
    **TO DO**
    add the vertical_ncoarse to default parameters
    also have the ability to set up the vertical emitting layer in the parameters
    """
    mint.thetai  = theta_walls(para.thetaup, para.ntheta, para.vertical_ncoarse)

    #
    # Phi (not important)
    #
    mint.phii     = np.linspace(0.e0,np.pi*2.e0,para.nphi+1)

    #
    # Set the center values now
    #
    # radial centre: para.radial_centre ('geometric' since v1.8, 'arithmetic' = v1.7); see radial_centres
    mint.radial_centre = str(getattr(para, 'radial_centre', None) or 'geometric').lower()
    mint.rc       = radial_centres(mint.ri, mint.radial_centre)
    # cell volumes: para.cell_volume ('exact' since v1.8, 'legacy_approximate' = v1.7); see cell_volumes
    mint.cell_volume = str(getattr(para, 'cell_volume', None) or 'exact').lower()
    mint.thetac   = 0.5 * ( mint.thetai[1:] + mint.thetai[:-1] )
    mint.phic     = 0.5 * ( mint.phii[1:] + mint.phii[:-1] )

    #
    # Renew the numbers of grids at each direction
    #""
    mint.nr       = len(mint.rc)
    mint.ntheta   = len(mint.thetac)
    mint.nphi     = len(mint.phic)

    #
    # Make the grid
    #
    mint.qq       = np.meshgrid(mint.rc,mint.thetac,mint.phic,indexing='ij')
    mint.rr       = mint.qq[0]
    mint.tt       = mint.qq[1] # theta -- vertical
    mint.zr       = np.pi/2.e0 - mint.qq[1]

    ####################################################################
    #### Setup the Coordinate Converting Info for VHSE Computation #####
    ####################################################################

    #  print('grid size: nr, ntheta = ', nr, ntheta)
    mint.nr_cyl_insitu = mint.nr * 3
    mint.ntheta_cyl_insitu = mint.ntheta * 3
    #  print('insitu cylindrical grid size: nr, ntheta = ', nr_cyl_insitu, ntheta_cyl_insitu)

    #############################################################
    #### Setup the Coordinate Converting Info for LIME grid #####
    #############################################################

    # the LIME coordinate info is set up in the
    # Parameter class, it can be modifed here, but be cautious
    # on doing so
    # [NOTE] this nr and nz are in cylindrical coordinate
    # and it needs to be matched with the LIME input file
    mint.nr_cyl_LIME = para.nr_cyl_LIME
    mint.nz_cyl_LIME = para.nz_cyl_LIME

    return 1


CELL_VOLUMES = ('exact', 'legacy_approximate')


def cell_volumes(mint, kind=None):
    """Cell volumes ``mint.vol`` (nr, ntheta, nphi) of the grid, which covers the upper half of the disk only (the
    disk mass is normalised to ``mdiskd / 2`` on it).

    Args:
        mint: model with the grid (``ri``, ``thetai``, ``phii``, ``rr``, ``tt``, ``nr``, ``ntheta``).
        kind (str or None): ``'exact'`` = 2 pi/3 (r_i+1^3 - r_i^3)(cos theta_i - cos theta_i+1) (the volume
            RADMC-3D uses), the default since v1.8; ``'legacy_approximate'`` = dr r_c^2 sin(theta_c) dtheta
            2 pi, DiskMINT up to v1.7. None = ``mint.cell_volume`` (from the ``cell_volume`` parameter).
            The disk mass is normalised with these volumes, so with the approximate ones the model holds more
            than ``mdiskd``: per unit dr the radial factor is too small by (dr)^2/12 (arithmetic r_c) or
            (dr)^2/3 (geometric r_c), i.e. +0.08 % / +0.32 % on the benchmark grid and +0.21 % / +0.87 % on the
            grid-paper grid.
    """
    kind = str(kind or getattr(mint, 'cell_volume', None) or 'exact').strip().lower()
    if kind == 'legacy_approximate':
        # v1.7 code, unchanged (bit-identical results)
        v_grid = mint.v_grid = np.meshgrid(mint.ri, mint.thetai, mint.phii[0], indexing = 'ij')
        vrr         = v_grid[0]
        vtt         = v_grid[1]
        dvrr        = (vrr[1:mint.nr+1] - vrr[0:mint.nr])[:, 0:mint.ntheta]
        dvtt        = (vtt[:, 1:mint.ntheta+1] - vtt[:, 0:mint.ntheta])[0:mint.nr, :]
        #
        # rr is the mid value of the grid of vrr, which should be better than adopting vrr
        # the total vol should be what we are calculating now times 2
        # since only half of the disk (upper part) is calculated
        #
        mint.vol = dvrr * mint.rr * np.sin(mint.tt) * 2*np.pi * mint.rr * dvtt
    elif kind == 'exact':
        ri, thetai = np.asarray(mint.ri), np.asarray(mint.thetai)
        shell = (ri[1:] ** 3 - ri[:-1] ** 3) / 3.0                      # integral of r^2 dr
        cone = np.cos(thetai[:-1]) - np.cos(thetai[1:])                 # integral of sin(theta) dtheta
        # x 2 pi for phi (nphi = 1, axisymmetric); upper half only, like the approximate formula
        mint.vol = (2.0 * np.pi * shell[:, None] * cone[None, :])[:, :, None] * np.ones_like(mint.rr)
    else:
        raise ValueError('cell_volume must be one of %s, not %r' % (', '.join(CELL_VOLUMES), kind))
    return 1
