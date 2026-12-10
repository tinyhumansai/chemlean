"""The constants of nature.

The first five are exact by definition: they define the SI units. The last is measured.
"""

from chemlean import *

speed_of_light = quantity("299792458 m/s")
planck = quantity("6.62607015e-34 J s")
elementary_charge = quantity("1.602176634e-19 C")
boltzmann = quantity("1.380649e-23 J/K")
avogadro = quantity("6.02214076e23 mol^-1")

gas_constant = avogadro * boltzmann
faraday = avogadro * elementary_charge

# Measured (CODATA 2022), with a standard uncertainty of 0.00015e-11.
gravitational = quantity("6.67430e-11 m^3 kg^-1 s^-2")


@theorem
def gas_constant_value():
    return gas_constant == quantity("8.31446261815324 J/mol/K")


@theorem
def faraday_value():
    return faraday == quantity("96485.3321233100184 C/mol")
