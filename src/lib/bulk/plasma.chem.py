"""Gas so hot that its atoms are torn apart, and what the freed charges do together.

Free electrons and ions shield each other's charge, swing together at one frequency, turn back
radio waves, drag a magnetic field along, and push on it. Two formulas are held against raw
physics: sheets of electrons pulled back from their ions and followed in time, and the states of
a box counted one by one. Saha's equation says how hot a gas must be to ionize, and Lawson's
condition when a fusion plasma holds its own heat.
"""

from chemlean import *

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

_PLANCK = "Planck 2018 results VI, table 2, https://arxiv.org/abs/1807.06209"
_JET = "Keilhacker et al., JET-P(98)36, https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP98036.pdf"
_NRL = "NRL Plasma Formulary, as printed in UWFDM-1268, https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fdm1268.pdf"
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))


def debye_length(density, temperature):
    """How far a charge is felt in electrons that move, against ions that stay put."""
    return sqrt(_eps * _k * temperature / (density * _e**2))


def debye_number(density, temperature):
    """How many electrons are in a sphere with the Debye length as its radius."""
    return 4 * pi / 3 * density * debye_length(density, temperature) ** 3


def _many_in_the_sphere(potential, charge_, distance, density, temperature):
    """The Debye sphere holds at least ten electrons, so charges feel a smooth cloud."""
    return debye_number(density, temperature) >= 10


@law(when=_many_in_the_sphere)
def debye_shielding(potential, charge_, distance, density, temperature):
    """A charge has the Coulomb potential times exp(-distance / Debye length), as seen in a plasma.

    Approximate: it takes the charge to be small, so that e times the potential is below k T.
    The correction to the cloud is of the order of one over the electrons in the sphere.
    """
    reach = debye_length(density, temperature)
    return agrees(potential, _constants.coulomb * charge_ / distance * exp(-distance / reach))


def plasma_frequency(density):
    """How many radians a second the electrons swing, when pulled back from the ions."""
    return sqrt(density * _e**2 / (_eps * _m_e))


def _pull_back_a_slab(density):
    """Six sheets of electrons sit among ions that stay still, and are pulled back and let go.

    Each sheet feels half the charge on its left less half the charge on its right, over the
    permittivity (Gauss). The sheets start 2% to 12% of their spacing from rest, and are followed
    in small steps until the mean of their places crosses zero. That takes a quarter of the swing.
    """
    sheets, gap = 6, quantity("1 mm")
    length, charge = sheets * gap, _e * density * gap
    rest = [(2 * i + 1) * gap / 2 for i in range(sheets)]
    place = [(r + gap * (1 + i) / 50) * _ROUND for i, r in enumerate(rest)]

    def pushes(place):
        total = []
        for i, x in enumerate(place):
            left = _e * density * x - charge * i
            right = _e * density * (length - x) - charge * (sheets - 1 - i)
            total.append(-_e * (left - right) / (2 * _eps) / _m_e)
        return total

    speed = [quantity("0 m/s")] * sheets
    rate = pushes(place)
    step, passed = sqrt(gap / 50 / abs(rate[0])) / 40, 0
    while True:
        speed = [v + a * step / 2 for v, a in zip(speed, rate, strict=True)]
        place = [x + v * step for x, v in zip(place, speed, strict=True)]
        rate = pushes(place)
        speed = [v + a * step / 2 for v, a in zip(speed, rate, strict=True)]
        passed += 1
        away = sum(x - r for x, r in zip(place, rest, strict=True)) / sheets
        if away < 0 * away:
            return 4 * (passed * step - away / (sum(speed) / sheets))


@reduction(
    of=_pull_back_a_slab,
    tried=[quantity("1e10 m^-3"), quantity("1e12 m^-3"), quantity("3e17 m^-3")],
    within=exact("1e-4"),
)
def plasma_period(density):
    """Electrons pulled back from the ions swing at the plasma frequency, whatever the size.

    The electrons are cold: they move only because of the pull. Warm ones also carry the swing
    along as a wave, which this leaves out.
    """
    return 2 * pi / plasma_frequency(density)


@law
def radio_reflection(reflected, frequency, peak_density):
    """A wave sent up is turned back exactly when its frequency is below the plasma frequency.

    Approximate: it leaves out the magnetic field of the Earth and collisions, which absorb waves.
    """
    return reflected == (2 * pi * frequency < plasma_frequency(peak_density))


_CODATA_LIKE = "the Maxwell-Boltzmann ionization law"


def thermal_density(temperature):
    """The density of electrons at which one fits in the room that heat gives each (de Broglie)."""
    base = 2 * pi * _m_e * _k * temperature / _h**2
    return base * sqrt(base)


ionization_energy = -_hydrogen.energy(1, _isotopes.isotope(H, 1))
"""What it takes to pull the electron off a hydrogen atom, which is 13.6 eV."""


def saha_share(density, temperature):
    """The share of hydrogen that is ionized, for `density` atoms and ions together per volume."""
    ratio = thermal_density(temperature) * exp(-ionization_energy / (_k * temperature)) / density
    return (sqrt(ratio**2 + 4 * ratio) - ratio) / 2


def _hot_enough_to_be_ionic(share, density, temperature):
    """The Debye sphere of the freed electrons holds at least ten of them."""
    return debye_number(share * density, temperature) >= 10


@law(when=_hot_enough_to_be_ionic)
def saha_equation(share, density, temperature):
    """Electrons times ions over atoms equals thermal density times exp(-energy / k T) (Saha).

    Approximate: it holds in equilibrium, which a gas that cools quickly does not reach.
    The ground state of hydrogen has two states and a free electron two, which cancel.
    """
    rest = 1 - share
    ratio = share * share * density / rest
    return agrees(ratio, thermal_density(temperature) * exp(-ionization_energy / (_k * temperature)))


def _count_states_of_a_box(side, temperature):
    """Add up exp(-E / k T) over every state of an electron in a box with hard walls.

    A state is three whole numbers, and E is h^2 (a^2 + b^2 + c^2) / (8 m side^2). The sum is a
    cube of one sum, which stops when the terms are below one in 10^26.
    """
    step = _h**2 / (8 * _m_e * side**2 * _k * temperature)
    total, number = exact(0), 1
    while True:
        term = exp(-step * number**2)
        total += term
        if term < exact("1e-26"):
            return total**3
        number += 1


def _box_is_large(side, temperature):
    """The box is at least 100 thermal wavelengths wide, which is about the width of 2 sheets."""
    return side * sqrt(2 * pi * _m_e * _k * temperature) >= 100 * _h


@reduction(
    of=_count_states_of_a_box,
    when=_box_is_large,
    tried=[(quantity("100 nm"), quantity("5777 K")), (quantity("60 nm"), quantity("20000 K"))],
    within=exact("0.02"),
)
def states_of_a_box(side, temperature):
    """The number of states that a free electron can use is the room it has over a cube of
    one thermal wavelength: side^3 times the thermal density.

    Counting leaves the walls out of reach by half a wavelength, which costs 1.5% at the edge.
    """
    return side**3 * thermal_density(temperature)
