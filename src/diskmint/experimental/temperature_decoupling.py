"""EXPERIMENTAL (off by default, ``mint.bool_temp_decouple``): gas-dust temperature decoupling.

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import numpy as np

from .. import constants as const


def _heat_balance_viscous(Tgas, nbin, Tdust, ndsd, Omega, alpha_h=0.01):
    """
    **NOTE** This function is currently not used. Put here for reference.
    The function that would be used to calculate gas temperature from collisional thermal equilibrium
    this is the function that considers the viscous heating term

    Args:
        Tgas (float): Gas temperature.
        nbin (int): Number of bins in the dust size distribution.
        Tdust (ndarray): Array of dust temperatures as a 1D numpy array.
        ndsd (ndarray): Array of dust surface area distribution (n_d(a) pi a^2) values as a 1D numpy array.
        Omega (float): Angular velocity.
        alpha_h (float, optional): Viscosity parameter. Defaults to 0.01.

    Returns:
        float: gas temperature with viscous heating.

    Description:
    This function describes the gas-dust thermal equilibrium including considering viscous heating.

    Note:
    - The function requires the numpy module to be imported as `np`.
    - The default value of `alpha_h` is set to 0.01.
    """

    gamma_visc = 2.25 * alpha_h * Tgas * Omega
    v_H2 = np.sqrt(8 * const.kk * Tgas / (np.pi * const.mu))  # sound speed of H molecule
    # here we use the mu as the mean molecule as 3.8e-24 (overall mean molecular mass)
    func = gamma_visc / (0.3 * v_H2 * 2 * np.pi)  # add the normalized viscuos heating term
    #     print(func, v_H2, const.mu)
    for i in range(nbin):
        func = func - (ndsd[i] * (Tgas - Tdust[i]))

    return func


def apply_temperature_decoupling(para, rc, thetac, Tgas):
    """Raise T_gas above T_dust inside ``para.R_temp_trans`` (au) by up to ``para.fact_Tgas_2_Tdust``, with a
    linear transition, above (pi/2 - theta) > 0.02. ``Tgas`` is changed in place and returned.

    Called from :func:`diskmint.thermal.gas_temperature.solve_gas_temperature` when ``bool_temp_decouple``.
    Moved verbatim from there in v1.8.
    """
    R_temp_trans = para.R_temp_trans
    fact_Tgas_2_Tdust = para.fact_Tgas_2_Tdust

    # # Tgas_new[:, :, 0] = smooth_gas_temp(rc / const.au, thetac, Tgas[:, :, 0], nr_regridr=0.2)
    # index_radius = rc < R_temp_trans
    # Tgas[index_radius, :, 0] = Tgas[index_radius, :, 0] * fact_Tgas_2_Tdust

    """
    **NOTE**
    now the vertical cut of 0.12 is a hard cut for testing
    in the future I will update the number according to the Av values

    Below is
    flavor ZERO, simply set the jump for transition
    """
    # index_zr     = (np.pi/2.0 - thetac) > 0.12
    # index_radius = rc/const.au < R_temp_trans

    # Tgas[np.ix_(index_radius, index_zr, [0])] *= fact_Tgas_2_Tdust

    """
    **NOTE**
    flavor ONE, set up the transition smoother
    """
    # Calculate the condition based on thetac
    index_zr = (np.pi/2.0 - thetac) > 0.02

    # Assuming rc, const, Tgas, thetac, and R_temp_trans are defined
    # Define the transition range around R_temp_trans
    transition_start = R_temp_trans - 0.9*R_temp_trans
    transition_end = R_temp_trans

    # Convert rc to the same units as R_temp_trans for comparison (assuming au)
    r_in_au = rc / const.au

    # Initialize the factor array with ones
    smooth_factor = np.ones_like(r_in_au)

    # Indices for the smooth transition based on radius
    transition_indices = (r_in_au >= transition_start) & (r_in_au <= transition_end)

    # Calculate the smooth factor for the transition range (linear for simplicity)
    # Linear transition: (r - start) / (end - start) * (fact - 1) + 1
    smooth_factor[transition_indices] = ((transition_end - r_in_au[transition_indices]) /
                                        (transition_end - transition_start) *
                                        (fact_Tgas_2_Tdust - 1)) + 1

    # Apply the full factor beyond the transition end
    smooth_factor[r_in_au < transition_start] = fact_Tgas_2_Tdust

    # Now, apply this factor to Tgas, considering both the radius and thetac conditions
    for i in range(len(r_in_au)):
        for j in range(len(index_zr)):
            if index_zr[j]:
                # Multiply by the smooth factor if index_zr[j] is True
                Tgas[i, j, 0] *= smooth_factor[i]
    return Tgas
