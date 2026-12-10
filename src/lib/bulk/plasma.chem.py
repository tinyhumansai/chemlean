"""Gas so hot that its atoms are torn apart, and what the freed charges do together.

Free electrons and ions shield each other's charge, swing together at one frequency, turn back
radio waves, drag a magnetic field along, and push on it. Two formulas are held against raw
physics: sheets of electrons pulled back from their ions and followed in time, and the states of
a box counted one by one. Saha's equation says how hot a gas must be to ionize, and Lawson's
condition when a fusion plasma holds its own heat.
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
    """The box is at least 100 thermal wavelengths wide."""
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


_HELIUM_SHARE = exact("0.2454")  # Planck 2018 VI, the helium mass fraction from nucleosynthesis.
_BARYONS = measured("0.02237(15)", _PLANCK)  # Omega_b h^2, where h is the Hubble rate over 100.
_FLAT_AT_UNIT_H = _expansion.critical_density(quantity("100 km/s") / _expansion.megaparsec)


def early_hydrogen_density(temperature, baryons=exact("0.02237")):
    """Hydrogen atoms and ions per volume when the background glow had this temperature.

    The baryons of today (`baryons` is their share times h squared, Planck's 0.02237 unless
    told) dilute as the cube of the size, and the glow cools as one over it. Helium is left out:
    it is neutral then.
    """
    today = (1 - _HELIUM_SHARE) * baryons * _FLAT_AT_UNIT_H / (_m_p + _m_e)
    return today * (temperature / _expansion.background_temperature) ** 3


def half_ionized_temperature(density_at):
    """The temperature at which Saha's equation leaves half the hydrogen ionized.

    `density_at(T)` gives the hydrogen per volume at that temperature. It is found by halving
    the range from 2000 K to 6000 K, which leaves it to about 0.02 K. The shares are taken at
    their middle values, so the doubt in the constants is not carried: try other inputs to see
    how much it matters.
    """
    low, high = quantity("2000 K"), quantity("6000 K")
    for _ in range(18):
        half = (low + high) / 2
        if middle(saha_share(density_at(half), half)) < exact("1/2"):
            low = half
        else:
            high = half
    return (low + high) / 2


def magnetic_pressure(field):
    """The push of a magnetic field, which is also its energy per volume."""
    return field**2 / (2 * _mu)


def alfven_speed(field, mass_density):
    """How fast a kink travels along a field line that is loaded with matter (Alfven)."""
    return field / sqrt(_mu * mass_density)


def plasma_beta(pressure, field):
    """How the pressure of the plasma compares with that of the field."""
    return pressure / magnetic_pressure(field)


def magnetic_reynolds(conductivity, speed, length):
    """How many times longer a field takes to seep through the matter than the matter to move."""
    return _mu * conductivity * speed * length


def _field_does_not_slip(before, after, reynolds):
    """Seeping through takes at least 100 times longer than the flow, so the field is dragged."""
    return reynolds >= 100


@law(when=_field_does_not_slip)
def frozen_in_field(before, after, reynolds):
    """When matter is squeezed across a field, the field grows with the density (Alfven).

    Each case is a pair of the field and the density of the matter that carries it. The field
    over the density does not change. Approximate: the seep makes up about one part in the
    Reynolds number.
    """
    (field_a, density_a), (field_b, density_b) = before, after
    return agrees(field_a / density_a, field_b / density_b)


@law
def pressure_balance(inside_pressure, inside_field, outside_field):
    """In a long column held by a field along it, pressure plus field pressure is the same.

    The field must not change along the column, and the plasma does not flow.
    """
    return agrees(inside_pressure + magnetic_pressure(inside_field), magnetic_pressure(outside_field))


def alpha_energy():
    """The energy of the helium nucleus from deuterium and tritium, from their masses.

    The neutron takes the rest of the energy, and they share it in inverse to their mass
    (momentum is conserved).
    """
    deuteron, triton = _isotopes.isotope(H, 2).mass, _isotopes.isotope(H, 3).mass
    helium, neutron = _isotopes.isotope(He, 4).mass, _particles.neutron.mass
    freed = (deuteron + triton - helium - neutron) * _constants.speed_of_light**2
    return freed * neutron / (neutron + helium)


def ignition_product(temperature, reactivity):
    """The density times confinement time that a deuterium-tritium plasma needs to ignite.

    A fifth of the energy of each reaction heats the plasma (the helium nuclei), and the rest
    escapes with the neutrons. Half the ions are deuterium and half tritium, and the heat of
    the plasma is 3 n k T for ions and electrons together. `temperature` is an energy.
    """
    return 12 * temperature / (reactivity * alpha_energy())


def _table_of_reactivities(ignites, density, temperature, confinement, reactivity):
    """The temperature is between 1 and 100 keV, where the reactivity table reaches."""
    return quantity("1 keV") <= temperature <= quantity("100 keV")


@law(when=_table_of_reactivities)
def lawson_criterion(ignites, density, temperature, confinement, reactivity):
    """A deuterium-tritium plasma ignites exactly when n T tau is at least 12 T^2 / (<sigma v> E).

    E is the energy of the helium nucleus. Approximate: light given off by the electrons is left
    out, and it would make the condition harder to meet.
    """
    needed = ignition_product(temperature, reactivity) * temperature
    return ignites == (density * temperature * confinement >= needed)
