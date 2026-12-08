"""EXPERIMENTAL (off by default): dust fragmentation limit and radial drift.

Switched on with ``mint.bool_dust_fragmentation`` / ``mint.bool_dust_radial_drifting``; called from
:func:`diskmint.density.density_2d.place_dust_sizes`. Moved verbatim from that function in v1.8 (the blocks
became these two functions; same statements, same order).
"""

import copy
import logging

import numpy as np

from .. import constants as const

logger = logging.getLogger(__name__)


def apply_fragmentation_limit(mint, para, rhodust_a, rhod_total_input, tgas_input, verbose=False):
    """Remove grains larger than the fragmentation size a_frag(r) and give their mass to the smaller ones.

    a_frag = 2/(3 pi) * u_frag^2 / (alpha c_s^2) * Sigma_gas / rho_grain, with c_s from the midplane T_gas
    (``para.vel_frag``, ``para.visc_alpha``, ``para.rhobulk``). NOTE under development.

    Returns:
        (rhodust_a, rhodust_a_orig): the new densities per size bin, and a copy of the input.
    """
    """NOTE under development"""
    if verbose:
        logger.info('start redistribute dust based on the fragmentation threshold')

    #-------------  NEED THESE INPUTS ------------------
    # these input values will be put in the parameter array
    ufrag   = para.vel_frag   # [cm/s] Fragmentation threshold (test value: 400.0, plan to adopt: 100.0)
    alphat  = para.visc_alpha # [unitless] Viscous alpha (test value: 0.001)
    rhogr   = para.rhobulk    # [g cm^-3] Grain material density being used (test value: 2.3)

    assert tgas_input.shape == rhod_total_input.shape, 'the input tgas shape does not match the input rhod shape, check the input!'

    # midplane temperature
    tgas_mid = np.ones(list(tgas_input.shape))
    for j_height in np.arange(mint.ntheta):
        tgas_mid[:, j_height, 0] = tgas_input[:, -1, 0]

    # nr = nr
    na = np.size(mint.a_ave) # = para.nr_dust_1 + para.nr_dust_2

    # Thermal speed squared
    cs2  = const.kk * tgas_mid / (const.mu) # H2 thermal speed

    # Max garain size at this radius
    # this is for defining what would be the max grain sizes at such radii
    # and then also define the radial profile of the dust emission extents
    afrag = (2.0/(3.0*np.pi)) * (ufrag**2.0/(alphat*cs2)) * (1.0/rhogr) * (mint.sigmagas_setup) # (mint.sigmad * mint.ratio_g2d)
    afrag[np.isnan(afrag)] = 1e-199
    afrag[afrag < 1e-199] = 1e-199

    # Redistribute mass in grains with size > afrag
    rhodust_a_orig = copy.deepcopy(rhodust_a)
    rhodust_a_t = copy.deepcopy(rhodust_a)
    for ir in range(mint.nr):
        for iz in range(mint.ntheta):
            adum = np.ones(na)
            for ia in range(na):
                if mint.a_ave[ia] > afrag[ir, iz, 0]:
                    adum[ia] = 0

            # mass in dust grains below this value
            rhod_tot_below_afrag = np.sum(rhodust_a_t[ir,iz,0,:]*adum[:])
            # print(rhod_tot_below_afrag)

            if rhod_tot_below_afrag > 0.0:
                mass_increase = rhod_total_input[ir,iz,0]/rhod_tot_below_afrag
                # print(mass_increase)

                # Re-normalize sigmas to add mass from size > afrag
                rhodust_a_t[ir,iz,0,:] = rhodust_a_t[ir,iz,0,:] * adum[:] * mass_increase

    # set to the output   
    rhodust_a = rhodust_a_t
    return rhodust_a, rhodust_a_orig


def apply_radial_drift(mint, para, rhodust_a, verbose=False):
    """Move the mass of grains with a >= ``para.a_drift`` from outside ``para.radius_drift`` (au) inside.

    NOTE: recommend only use radial drift or fragmentation at a time for now.

    Returns:
        (rhodust_a, rhodust_a_orig): the new densities per size bin, and a copy of the input.
    """
    """
    NOTE: recommend only use radial drift or fragmentation at a time for now
    (developing) use fragmentation and drifting together
    """
    if verbose:
        logger.info('start redistribute dust based on the radial drift threshold')

    #-------------  NEED THESE INPUTS ------------------
    # these input values will be put in the parameter array
    a_drift = para.a_drift # cm. The grains that are larger than this size will be drifted in
    radius_drift = para.radius_drift # au. The grains that needs to be drifted will be dirfted inside this radius.

    # Redistribute mass in grains with size > a_drift into the radius_drift
    rhodust_a_orig = copy.deepcopy(rhodust_a)
    rhodust_a_t = copy.deepcopy(rhodust_a)

    # find the index for rc
    select_outside_radii = mint.rc > radius_drift
    select_inside_radii = mint.rc <= radius_drift

    # nr = nr
    na = np.size(mint.a_ave) # = para.nr_dust_1 + para.nr_dust_2
    # iterate through the disk
    mass_drift_in = 0.0
    for ia in range(na):
        # for each size, we drift the grains that are larger than a_drift
        # by putting all the masses of these grains ths is outside of radius_drift
        # inside. We add the masses equally to all the grains inside the radius_drift
        # because the grain collisional time scale is very short
        # and they will become equalibrium states in a short time
        if mint.a_ave[ia] >= a_drift:
            if verbose:
                logger.info('the %.2f cm dust grain drifted in'%(mint.a_ave[ia]))
                logger.info('this is dust grain #%i'%(ia))

            # mass_increase = Mtotal / old_Minside 
            # 2 * (rhod_total_input * mint.vol).sum(0).sum(0).sum(0)
            # mass_increase = (rhodust_a_t[:, :, 0, ia] * mint.vol[:, :, 0]).sum(0).sum(0)/(rhodust_a_t[select_inside_radii, :, 0, ia] * mint.vol[select_inside_radii, :, 0]).sum(0).sum(0)

            # if verbose:
            #     print(mass_increase)

            mass_drift_in += (rhodust_a_t[select_outside_radii, :, 0, ia] * mint.vol[select_outside_radii, :, 0]).sum(0).sum(0)

            # set the smallest boundary of the rhodust
            # it is rhogas_minimum (1 molecule/cm^3) and gtd=100
            rhodust_a_t[select_outside_radii, :, 0, ia] = const.mu * 0.01 * mint.fracs[ia] # 1e-199

    if verbose:
        logger.info('the mass drifted in is')
        logger.info('%s %s', mass_drift_in/const.ms, '[ms]')

    # sum up the mass inside, which was the previous mass inside before the drifting
    rhodust_all_t = rhodust_a_t.sum(3)
    mass_was_inside = (rhodust_all_t[select_inside_radii, :, 0] * mint.vol[select_inside_radii, :, 0]).sum(0).sum(0)

    # calculate the mass increase, this should be the value applied to all the grains
    mass_increase = mass_drift_in/mass_was_inside

    if verbose:
        logger.info('the mass that was previously inside was')
        logger.info('%s %s', mass_was_inside/const.ms, '[ms]')
        logger.info('the mass increase fraction is')
        logger.info(mass_increase)

    rhodust_a_t[select_inside_radii, :, 0, :] = rhodust_a_t[select_inside_radii, :, 0, :] * (1 + mass_increase)

    # # redistribute these mass to the radii inside
    # rhodust_all_t = rhodust_a_t.sum(3)
    # total_mass_inside_for_alla = (rhodust_all_t[select_inside_radii, :, 0] * mint.vol[select_inside_radii, :, 0]).sum(0).sum(0)
    # for j_a in range(na):
    #     fraction_inside_ja_to_alla = \
    #         (rhodust_a_t[select_inside_radii, :, 0, j_a] * mint.vol[select_inside_radii, :, 0]).sum(0).sum(0)/total_mass_inside_for_alla
    #     rhodust_a_t[select_inside_radii, :, 0, j_a] = rhodust_a_t[select_inside_radii, :, 0, ia] * mass_increase * fraction_inside_ja_to_alla

    # rhodust_a_t[select_outside_radii, :, 0, ia] = 0.0

    rhodust_a = rhodust_a_t
    return rhodust_a, rhodust_a_orig
