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
sigma_SB = 5.670374419e-5  # Stefan-Boltzmann constant [erg/cm^2/K^4/s] (CODATA 2018; was 5.67e-5)
mp  = 1.6726e-24     # Mass of proton          [g]
kk  = 1.3807e-16     # Bolzmann's constant     [erg/K]
mu  = 2.3*mp         # Mean Molecular Weight   [g]
mu_atom = 1.27*mp    # Mean Atomic Weight      [g]
hh  = 6.626e-27      # Planck's constant       [erg.s]
eV  = 1.602176634e-12  # Electronvolt          [erg] (CODATA 2018; was 1.602e-12)
clum = 2.99792458e10  # The Speed of Light      [cm/s] (exact; was 2.998792e10)
# v1.8 (B18): clum/cc, eV/ev and sigma_SB/ss used to have different values;
# each pair now has one value (cc, ev, ss below are aliases).


# gg = 6.672e-8   # Gravitational constant
# mp = 1.6726e-24  # Mass of proton [g]
me = 9.1095e-28  # Mass of electron [g]
# kk = 1.3807e-16  # Bolzmann's constant [erg/K]
# hh = 6.6262e-27  # Planck's constant [erg.s]
ee = 4.8032e-10  # Unit charge
cc = clum           # Light speed [cm/s]
st = 6.6524e-25  # Thmpson cross-section [cm^2]
ss = sigma_SB      # Stefan-Boltzmann const [erg/cm^2/K^4/s]
aa = 4 * ss / cc   # radiation constant [erg/cm^3/K^4]
#
# Gas constants
#
muh2 = 2.3000e0   # Mean molecular weight (H2 + He + metals)
#
# Alternative units
#
ev = eV             # Electronvolt [erg]
kev = 1e3 * eV      # Kilo electronvolt [erg]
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
