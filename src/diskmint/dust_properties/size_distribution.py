"""Dust size distribution of the model: the mass fractions, mean sizes and number densities of the size bins
(``fracs.inp``, ``aave.inp``, ``ndsd.inp``, ``fracs_numb.inp``): compute them, or read them back.

Moved verbatim from ``model.Mint`` in v1.8 (``mint.setup_dust_info`` / ``mint.readin_dust_info`` call these).
"""

import logging

import numpy as np
import os

logger = logging.getLogger(__name__)


def compute_size_distribution(mint, para, bool_savefile=False):
    """
    # calculate the neccessary dust information here
    # it can also be setup by directly reading dust parameters file
    # the info that is needed including
    # fracs: mass fractions of dust species
    # a_ave: average dust radius of dust dpecies
    # fracs_nb: the number fractions of dust species
    # ndsd: nd(a) * pi * a**2
    # all these parameters should be setup when generating the dust
    # opacity files to prevent any mistakes, which we recommand to do
    # but we also keep the option of calculating them here
    """

    def _pow_integral(x, y, exp):
        # Computes (x**exp - y**exp) / exp, with the correct limiting form
        # ln(x/y) when exp -> 0 (i.e. when pla = k+1 for integer k).
        if abs(exp) < 1e-10:
            return np.log(x / y)
        return (x**exp - y**exp) / exp

    def massdust_i(amax, amin, rhobulk = 2.5, pla = 3.5):
        # rhobulk = 2.5 # assume in the unit of [g cm^-3]
        # pla     = 3.x # fitted from long wavelengths SED

        md = 4*np.pi/3*rhobulk * _pow_integral(amax, amin, 4-pla)

        return md

    def numbdust_i(amax, amin, rhobulk = 2.5, pla = 3.5):
        # rhobulk = 2.5 # assume in the unit of [g cm^-3]
        # pla     = 3.x # fitted from long wavelengths SED

        nd   = _pow_integral(amax, amin, 1-pla)

        return nd

    def ndsd_i(amax, amin, rhobulk = 2.5, pla = 3.5):
        # rhobulk = 2.5 # assume in the unit of [g cm^-3]
        # pla     = 3.x # fitted from long wavelengths SED
        # ndsd = nd * a**2 = a**(-pla) * a**2 = a**(2-pla)
        # ndsd_i = int ndsd = a**(3-pla)/(3-pla)

        ndsd = _pow_integral(amax, amin, 3-pla) # I don't need nd, we just need ndsd here.

        return ndsd

    def a_average(amax, amin, pla = 3.5):
        # pla = 3.5 for MRN
        # pla = 3.x fitted from long wavelengths SED

        a_ave = _pow_integral(amax, amin, 2-pla) / _pow_integral(amax, amin, 1-pla)

        return a_ave

    pla     = para.pla_dustsize
    # q_h     = para.pla_dustsize
    rhobulk = para.rhobulk

    #
    # Save fracs and a_ave Part
    #
    a_ave    = []
    fracs_nb = []
    """**TODO** [DEV] enalbling the feature of set the fracs in the parameters file"""
    fracs    = [] # para.fracs # fracs can be setup in the parameters file
    ndsd     = [] # para.fracs # ndsd can be setup in the parameters file;
    # if the fracs is provided, then ndsd needs to be provided manually

    # ai_sm = np.logspace(np.log10(para.amin_1), np.log10(para.amax_1), para.nr_dust_1 + 1)
    # ai_bg = np.logspace(np.log10(para.amin_2), np.log10(para.amax_2), para.nr_dust_2 + 1)
    # ai    = np.hstack([ai_sm[:-1], ai_bg])
    # size-bin edges of each dust population in use (a population with
    # nr_dust_* = 0 is skipped, so its amin/amax need not be valid)
    ai_pops = [np.logspace(np.log10(pop['amin']), np.log10(pop['amax']), pop['nr'] + 1)
               for pop in para.dust_populations()]
    """
    **TODO**
    in current version, only one uniform dust composition
    is supported, will add more versatile treatment in the future
    """
    # ai = ai_sm.copy()

    #  print('input paras:', amin_1, amax_1, amin_2, amax_2, nr_dust_1, nr_dust_2, pla)


    if len(fracs) == 0:
        logger.info('Computing Frations of Dust Species Assuming in the same Slope')

        for ai in ai_pops:
            mass_dustfrac_all = massdust_i(np.max(ai), np.min(ai), rhobulk = rhobulk, pla=pla)
            numb_dustfrac_all = numbdust_i(np.max(ai), np.min(ai), rhobulk = rhobulk, pla=pla)

            # set up the fractions for each dust sub-species
            for i in range(len(ai) - 1):
                ai_max = ai[i+1]
                ai_min = ai[i]

                a_ave.append(a_average(ai_max, ai_min, pla=pla))
                fracs.append(massdust_i(ai_max, ai_min, rhobulk = rhobulk, pla=pla)/mass_dustfrac_all)
                fracs_nb.append(numbdust_i(ai_max, ai_min, rhobulk = rhobulk, pla=pla)/numb_dustfrac_all)
                ndsd.append(ndsd_i(ai_max, ai_min, rhobulk = rhobulk, pla=pla))

    else:
        """
        **TODO** the part below might not work as designed so far.
        """
        logger.info('%s %s', 'Using User Provided Dust Mass Fractions as:', fracs)

        for ai in ai_pops:
            # set up the fractions for each dust sub-species
            for i in range(len(ai) - 1):
                ai_max = ai[i+1]
                ai_min = ai[i]
                a_ave_t = a_average(ai_max, ai_min, pla=pla)
                a_ave.append(a_ave_t)
                fracs_nb.append(fracs[i]/(4/3*np.pi*rhobulk*a_ave_t**3))

        fracs_nb = np.array(fracs_nb)/np.sum(np.array(fracs_nb))

    mint.a_ave    = a_ave.copy()
    mint.fracs    = fracs.copy()
    mint.fracs_nb = fracs_nb.copy()
    mint.ndsd     = ndsd.copy()

    mint.dust_spec_nr = len(fracs)

    if bool_savefile:
        np.savetxt('aave.inp', a_ave)
        np.savetxt('fracs.inp', fracs)
        np.savetxt('fracs_numb.inp', fracs_nb)
        np.savetxt('ndsd.inp', ndsd)

    return 1


def read_size_distribution(mint, file_dir, \
                     file_aave='aave.inp', file_fracs='fracs.inp',\
                     file_fracs_numb='fracs_numb.inp', file_ndsd='ndsd.inp'):
    """
    # readin the neccessary dust information here
    # it can also be setup by directly reading dust parameters file
    # the info that is needed including
    # fracs: mass fractions of dust species
    # a_ave: average dust radius of dust dpecies
    # fracs_nb: the number fractions of dust species
    # ndsd: nd(a) * pi * a**2
    # all these parameters should be setup when generating the dust
    # opacity files to prevent any mistakes, which we recommand to do
    """

    #################################
    #### Read Dust Species Info #####
    #################################

    a_ave    = np.loadtxt(os.path.join(file_dir,file_aave)) # mass fracs of dust species
    fracs    = np.loadtxt(os.path.join(file_dir,file_fracs)) # average dust radius of dust species
    fracs_nb = np.loadtxt(os.path.join(file_dir,file_fracs_numb)) # number fracs of dust species
    ndsd     = np.loadtxt(os.path.join(file_dir,file_ndsd)) # n_d(a) pi a^2

    if len(fracs.shape) == 0:
        fracs = np.array([fracs])

    if len(a_ave.shape) == 0:
        a_ave = np.array([a_ave])

    if len(fracs_nb.shape) == 0:
        fracs_nb = np.array([fracs_nb])

    if len(ndsd.shape) == 0:
        ndsd = np.array([ndsd])

    mint.a_ave    = a_ave.copy()
    mint.fracs    = fracs.copy()
    mint.fracs_nb = fracs_nb.copy()
    mint.ndsd     = ndsd.copy()

    mint.dust_spec_nr = len(fracs)

    return 1
