"""Physical and astronomical constants used by DiskMINT (cgs units)."""
#
# Name of the unit system
#
unitsystem = "CGS"
#
# Some natural and astronomy constants
#
au  = 1.49598e13     # Astronomical Unit       [cm]
pc  = 3.08572e18     # Parsec                  [cm]
ms  = 1.98892e33     # Solar mass              [g]
ts  = 5.78e3         # Solar temperature       [K]
ls  = 3.8525e33      # Solar luminosity        [erg/s]
rs  = 6.96e10        # Solar radius            [cm]
gg  = 6.67408e-8     # Gravitational constant  [cm^3/g/s^2]
GG  = gg             # alias of gg
sigma_SB = 5.67e-5   # Stefan-Boltzmann constant
mp  = 1.6726e-24     # Mass of proton          [g]
kk  = 1.3807e-16     # Bolzmann's constant     [erg/K]
mu  = 2.3*mp         # Mean Molecular Weight   [g]
mu_atom = 1.27*mp    # Mean Atomic Weight      [g]
hh  = 6.626e-27      # Planck's constant       [erg.s]
eV  = 1.602e-12      # Electronvolt            [erg]
clum = 2.998792e10   # The Speed of Light      [cm/s]
# NOTE: clum, eV and sigma_SB differ slightly from cc, ev and ss below.
# Both sets are used in the code; unifying them changes results (plan B18).


# gg = 6.672e-8   # Gravitational constant
# mp = 1.6726e-24  # Mass of proton [g]
me = 9.1095e-28  # Mass of electron [g]
# kk = 1.3807e-16  # Bolzmann's constant [erg/K]
# hh = 6.6262e-27  # Planck's constant [erg.s]
ee = 4.8032e-10  # Unit charge
cc = 2.99792458e10  # Light speed [cm/s]
st = 6.6524e-25  # Thmpson cross-section [cm^2]
ss = 5.6703e-5   # Stefan-Boltzmann const [erg/cm^2/K^4/s]
aa = 7.5657e-15  # 4 * ss / cc
#
# Gas constants
#
muh2 = 2.3000e0   # Mean molecular weight (H2 + He + metals)
#
# Alternative units
#
ev = 1.6022e-12  # Electronvolt [erg]
kev = 1.6022e-9   # Kilo electronvolt [erg]
micr = 1e-4        # Micron [cm]
km = 1e5         # Kilometer [cm]
angs = 1e-8        # Angstrom [cm]
#
# Astronomical constants
#
# ls = 3.8525e33    # Solar luminosity [erg/s]
# rs = 6.96e10      # Solar radius [cm]
# ms = 1.99e33      # Solar mass [g]
# au = 1.496e13     # Astronomical unit [cm]
# pc = 3.08572e18   # Parsec [cm]
mea = 5.9736e27   # Mass of Earth [g]
rea = 6.375e8     # Equatorila radius of Earth [cm]
mmo = 7.347e25    # Mass of Moon [g]
rmo = 1.738e8     # Radius of Moon [cm]
dmo = 3.844e10    # Distance earth-moon (center-to-center) [cm]
mju = 1.899e30    # Mass of Jupiter
rju = 7.1492e9    # Equatorial radius of Jupiter [cm]
dju = 7.78412e13  # Distance Jupiter-Sun [cm]
#
# Time units
#
year = 3.1536e7    # Year [s]
hour = 3.6000e3    # Hour [s]
day = 8.6400e4    # Day  [s]
