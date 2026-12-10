"""The universe as a whole, averaged over its largest scales.

`size` is how large distances between galaxies are, compared with today: 1 now, and smaller
in the past. The measured numbers depend on the standard model of cosmology, in which most
matter is dark and most energy is dark energy. Nobody knows what either one is.
"""

from chemlean import *

_constants = use("constants")
_c = _constants.speed_of_light
_curved = use("curved_spacetime")
_orbits = use("orbits")

_PLANCK = "Planck 2018 results VI, table 2, with lensing"

parsec = 648000 / pi * quantity("1 au")
megaparsec = 1_000_000 * parsec
hubble_constant = measured("67.4(5) km/s", _PLANCK) / megaparsec
matter_share = measured("0.315(7)", _PLANCK)
dark_energy_share = 1 - matter_share
background_temperature = measured("2.7255(6) K", "Fixsen, ApJ 707, 916 (2009)")


def expansion_rate(size):
    """The rate at which distances grow, when the universe had this size (Friedmann).

    It leaves out radiation, which mattered only when `size` was below about 1/1000.
    """
    return hubble_constant * sqrt(matter_share / size**3 + dark_energy_share)


def _after_radiation(rate, size):
    """Distances were over a hundredth of what they are today."""
    return size > exact("1/100")


@law(when=_after_radiation)
def friedmann(rate, size):
    """What fills the universe sets how fast it expands. Space on the whole is flat."""
    return agrees(rate, expansion_rate(size))


def _nearby(speed, distance):
    """The galaxy moves away at less than a tenth of the speed of light."""
    return speed * 10 < _c


@law(when=_nearby)
def hubble_law(speed, distance):
    """Galaxies move away from us in proportion to their distance.

    On average only: nearby galaxies also have motions of their own, of some hundreds of km/s.
    """
    return agrees(speed, hubble_constant * distance)


def redshift(size):
    """How much the light that left at that time has been stretched since then."""
    return 1 / size - 1


def temperature_at(size):
    """How hot the glow that fills the universe was."""
    return background_temperature / size


def critical_density(rate):
    """The density at which space is flat."""
    return 3 * rate**2 / (8 * pi * _constants.gravitational)


def age(size=1):
    """The time since the beginning, when the universe had this size."""
    ratio = sqrt(dark_energy_share / matter_share * exact(size) ** 3)
    return 2 * log(ratio + sqrt(ratio**2 + 1)) / (3 * hubble_constant * sqrt(dark_energy_share))


@theorem
def the_universe_is_about_13_8_billion_years_old():
    """Planck gives 13.787 billion years, with an uncertainty of 0.020."""
    found = age()
    return agrees(found, quantity("13.787e9 yr")) and quantity("12.5e9 yr") < found < quantity(
        "15.5e9 yr"
    )


@theorem
def the_age_adds_up_from_the_expansion():
    """A short step in size takes a time that the Friedmann equation fixes."""
    step = exact("1e-6")
    passed = age(1 + step) - age(1)
    return agrees(passed * friedmann_rate_now(), step) and friedmann(hubble_constant, exact(1))


def friedmann_rate_now():
    """The expansion rate today."""
    return expansion_rate(exact(1))


@theorem
def a_galaxy_at_100_megaparsecs_leaves_at_6740_kilometres_per_second():
    speed, away = quantity("6740 km/s"), 100 * megaparsec
    return hubble_law(speed, away) and not hubble_law.applies(quantity("1e5 km/s"), away)


@theorem
def flat_space_expands_at_its_own_escape_speed():
    """Take a ball of space at the critical density. Its edge just barely escapes."""
    rate, radius = quantity("2.2e-18 s^-1"), megaparsec
    mass_ = critical_density(rate) * 4 * pi * radius**3 / 3
    return agrees(_orbits.escape_speed(_constants.gravitational * mass_, radius), rate * radius)


@theorem
def the_edge_of_expansion_is_its_own_schwarzschild_radius():
    """Where space recedes at light speed, the mass inside fits `curved_spacetime` exactly."""
    rate = quantity("2.2e-18 s^-1")
    radius = _c / rate
    mass_ = critical_density(rate) * 4 * pi * radius**3 / 3
    return agrees(_curved.schwarzschild_radius(_constants.gravitational * mass_), radius)


@theorem
def space_holds_about_five_atoms_per_cubic_metre():
    """That is the critical density today, counted as hydrogen. Most of it is not atoms."""
    atoms = critical_density(hubble_constant) / (mass(H) * _constants.dalton)
    return quantity("4.5 m^-3") < atoms < quantity("5.5 m^-3")


@theorem
def the_oldest_light_comes_from_a_glowing_gas():
    """It left when distances were 1090 times smaller, at about 2970 K."""
    size = exact("1/1090")
    return redshift(size) == 1089 and abs(temperature_at(size) - quantity("2971 K")) < quantity(
        "3 K"
    )
