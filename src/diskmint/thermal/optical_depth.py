"""Optical depth tau_V on the cylindrical grid (input to the chemistry).

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import logging

import numpy as np

from ..dust_properties import opacity

logger = logging.getLogger(__name__)


def optical_depth_cyl(dataT, rr_cyl, zr_cyl, rhodust_cyl, dust_spec_nr, wavelength=0.55,
                 savenames=['taux.dat', 'tauz_up.dat', 'tauz_dn.dat', 'dtauz.dat']):
    """
    **NOTE** currently the scattering coefficients are ignored, because they are neglegible compared to the absorption coeffcients in most cases.
    Calculates the optical depth in cylindrical coordinates. The function calculates the optical depth in three different directions: R direction (taux), upward z direction (tauz_up), and downward z direction (tauz_dn). The calculations are done in cylindrical coordinates.

    Args:
        dataT: The data file read in by radmc3dPy.
        rr_cyl (ndarray): Radial grid points in cylindrical coordinates.
        zr_cyl (ndarray): Vertical grid points (z/r) in cylindrical coordinates.
        rhodust_cyl (ndarray): Dust density distribution in cylindrical coordinates.
        dust_spec_nr (int): Number of dust species.
        wavelength (float, optional): Wavelength of the observation in micrometers (um). Defaults to 0.55.
        savenames (list, optional): List of filenames to save the calculated optical depth values. Defaults to ['taux.dat', 'tauz_up.dat', 'tauz_dn.dat', 'dtauz.dat'].

    Returns:
        tuple: Tuple containing the calculated optical depth values in cylindrical coordinates: taux, tauz_up, tauz_dn, and dtauz.

    Description:
    This function calculates the optical depth in cylindrical coordinates based on the input data. It first calculates the optical depth in the R direction (taux) using the `getTau` function from the `dataT` object by radmc3dPy. Then, it calculates the optical depth in the upward z direction (tauz_up) and downward z direction (tauz_dn) in cylindrical coordinates. Finally, it saves the calculated optical depth values to the specified filenames.
    
    In short,
    The New way to calculate Tau is done by following:
    
    1. taux (used radmc3dPy methods) -- which is the tau in the R direction to the star, in spherical coordinate
    2. tauz up and down -- tau in z direction is now calculated in cylindrical coordinate

    Note:
    - The function assumes that the `radmc3dPy` module is available and that the `radmc3dDustOpac` class from this module is imported.
    - The function requires the numpy module to be imported as `np`.
    - The constant `const.au` needs to be defined before calling this function.
    """

    ## dataT.getTau(wav=0.55)

    dataT.getTau(idust=[i for i in range(dust_spec_nr)], wav=wavelength)
    taux = dataT.taux[:, :, 0]

    ##################################################
    # Calculate Everything in Cylindrical Coordinate #
    ##################################################

    wav = wavelength # 0.55 #u.um
    tauz_up_cyl = np.zeros([len(rr_cyl), len(zr_cyl)], dtype=np.float64)
    tauz_dn_cyl = np.zeros([len(rr_cyl), len(zr_cyl)], dtype=np.float64)
    dtauz_cyl = np.zeros([len(rr_cyl), len(zr_cyl)], dtype=np.float64)

    #
    # Read Kappa Value at V-band for each dust specie
    #
    for i_dust in range(dust_spec_nr):
        # for i_dust in [6]:
        # opac = radmc3dPy.analyze.radmc3dDustOpac()
        opac = opacity.radmc3dDustOpac()
        mo = opac.readMasterOpac()
        ext = mo['ext']
        scatmat = mo['scatmat']
        opac.readOpac(ext=ext[i_dust], scatmat=None)

        #     taur_idust = np.zeros([dataT.grid.nx, dataT.grid.ny, dataT.grid.nz], dtype = np.float64)
        #     tauz_idust = np.zeros([dataT.grid.nx, dataT.grid.ny, dataT.grid.nz], dtype = np.float64)

        if opac.wav[0][-1] > opac.wav[0][0]:
            kabs = 10. ** np.interp(np.log10(np.array(wav)), np.log10(opac.wav[0]), np.log10(opac.kabs[0]))
        else:
            kabs = 10. ** np.interp(np.log10(np.array(wav)), np.log10(opac.wav[0][::-1]),
                                    np.log10(opac.kabs[0][::-1]))

        if opac.ksca[0][0] > 0:
            if opac.wav[0][-1] > opac.wav[0][0]:
                ksca = 10. ** np.interp(np.log10(np.array(wav)), np.log10(opac.wav[0]), np.log10(opac.ksca[0]))
            else:
                ksca = 10. ** np.interp(np.log10(np.array(wav)), np.log10(opac.wav[0][::-1]),
                                        np.log10(opac.ksca[0][::-1]))

        logger.info('%s %s', 'Opacity at ' + ("%.2f" % wav) + 'um : ', kabs + ksca)

        kappa = kabs + ksca

        # here z is really the z in the cylindrical coordinate

        dum_x = rr_cyl.copy()
        tauz_idust_up = np.zeros([len(rr_cyl), len(zr_cyl)], dtype=np.float64)
        tauz_idust_dn = np.zeros([len(rr_cyl), len(zr_cyl)], dtype=np.float64)
        dtauz_idust = np.zeros([len(rr_cyl), len(zr_cyl)], dtype=np.float64)
        diff_zr = np.abs(zr_cyl[1:] - zr_cyl[:-1])

        # calculate the dtau, not considering the dz and the final tauz now.
        # for better comparison, provide both dtau and dz in the end
        for iz in range(0, len(zr_cyl)):
            dtauz_idust[:, iz] = rhodust_cyl[:, iz, 0, i_dust] * kappa * diff_zr[iz - 1] * dum_x

        tauz_idust_up[:, 0] = rhodust_cyl[:, 0, 0, i_dust] * kappa * diff_zr[0] * dum_x
        for iz in range(1, len(zr_cyl)):
            tauz_idust_up[:, iz] = tauz_idust_up[:, iz - 1] + rhodust_cyl[:, iz, 0, i_dust] * kappa * diff_zr[
                iz - 1] * dum_x

        tauz_idust_dn[:, -1] = rhodust_cyl[:, -1, 0, i_dust] * kappa * diff_zr[-1] * dum_x
        for iz in range(1, len(zr_cyl)):
            tauz_idust_dn[:, -iz - 1] = tauz_idust_dn[:, -iz] + rhodust_cyl[:, -iz - 1, 0, i_dust] * kappa * diff_zr[
                -iz] * dum_x

        # summing up all of the dust subspecies
        dtauz_cyl = dtauz_cyl + dtauz_idust
        tauz_up_cyl = tauz_up_cyl + tauz_idust_up
        tauz_dn_cyl = tauz_dn_cyl + tauz_idust_dn

    # as there is another half of the disk, 
    # so the tauz_dn needs to sum the tauz_up at the bottom
    tauz_up_cyl[np.isnan(tauz_up_cyl)] = 1e-300
    for i_r in range(len(rr_cyl)):
        tauz_dn_cyl[i_r, :] = tauz_dn_cyl[i_r, :] + tauz_up_cyl[i_r, -1]

    np.savetxt(savenames[0], taux)
    np.savetxt(savenames[1], tauz_up_cyl)
    np.savetxt(savenames[2], tauz_dn_cyl)
    np.savetxt(savenames[3], dtauz_cyl)

    return taux, tauz_up_cyl, tauz_dn_cyl, dtauz_cyl
