"""Gas so hot that its atoms are torn apart, and what the freed charges do together.

Free electrons and ions shield each other's charge, swing together at one frequency, turn back radio
waves, drag a magnetic field along, and push on it. This program holds those facts against raw
physics where it can: sheets of electrons pulled back from their ions and followed in time, and
the states of a box counted one by one. It also asks how hot a gas must be to ionize (Saha), and
when a fusion plasma holds its own heat (Lawson).
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_e, _k, _h = _constants.elementary_charge, _constants.boltzmann, _constants.planck
_eps, _mu = _constants.vacuum_permittivity, _constants.vacuum_permeability
_particles = use("particles")
_m_e, _m_p = _particles.electron.mass, _particles.proton.mass
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_expansion = use("expansion")
_electromagnetism = use("electromagnetism")
_statistical = use("statistical_mechanics")

_PLANCK = "Planck 2018 results VI, table 2, TT,TE,EE+lowE+lensing, https://arxiv.org/abs/1807.06209"
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))


# Shielding

def debye_length(density, temperature):
    """How far a charge is felt in a plasma of electrons at rest against fixed ions."""
    return sqrt(_eps * _k * temperature / (density * _e**2))


def debye_number(density, temperature):
    """How many electrons are in a sphere with the Debye length as its radius."""
    return 4 * pi / 3 * density * debye_length(density, temperature) ** 3


def _many_in_the_sphere(potential, charge_, distance, density, temperature):
    """The Debye sphere holds at least ten electrons.

    The ideal-gas pressure of a plasma then misses the pull between charges by under 1%: with
    N electrons in the sphere that misses about 0.08 / N of it (Debye and Hueckel).
    """
    return debye_number(density, temperature) >= 10


@law(when=_many_in_the_sphere)
def debye_shielding(potential, charge_, distance, density, temperature):
    """A test charge has the potential of Coulomb times exp(-distance / Debye length).

    Approximate: it takes the charge to be small, so that e times the potential is below k T.
    """
    reach = debye_length(density, temperature)
    return agrees(potential, _constants.coulomb * charge_ / distance * exp(-distance / reach))
