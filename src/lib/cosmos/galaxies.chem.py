"""Galaxies: how fast stars circle, what clouds and lumps do under their own weight, and how a mass bends light.

Stars in a galaxy's outskirts move faster than the matter we see can hold. Here that is stated
as a measurement, with Newton's law and the visible mass on one side and the speeds on the other.
It says that more mass is there, or that gravity differs. It does not say which. Clouds collapse
when they are longer than the Jeans length, lumps in a matter universe grow in step with its size,
brighter galaxies spin faster (an observed tendency), and a mass bends light into a ring.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_c, _G = _constants.speed_of_light, _constants.gravitational
_calculus = use("calculus")
_curved = use("curved_spacetime")
_expansion = use("expansion")
_orbits = use("orbits")
_simulation = use("simulation")
_stars = use("stars")

kiloparsec = 1000 * _expansion.parsec
solar_mass = _stars.solar_mass
_PLANCK_MATTER = exact("0.315")  # the middle of Planck 2018 VI, table 2: 0.315(7)
_SPARC = "Lelli, McGaugh, Schombert 2016, AJ 152, 157 (SPARC), astroweb.cwru.edu/SPARC"


def circular_speed(pull, radius):
    """The speed of a circular orbit round a round mass, where `pull` is G times the mass inside."""
    return _orbits.orbit_speed(radius, radius, pull)


def enclosed_pull(speed, radius):
    """G times the mass inside a circular orbit, from its speed. Round mass only."""
    return speed**2 * radius


@law
def round_mass_sets_the_speed(speed, radius, pull):
    """A star circling a round mass moves at the speed that the mass inside gives it, to 2%.

    Approximate: the 2% allows for orbits that are a little oval.
    """
    return abs(speed / circular_speed(pull, radius) - 1) < exact("1/50")


def visible_speed(gas, disk, bulge):
    """The speed that gas and stars alone would give, adding the pulls of the three parts.

    SPARC gives the speed of each part from its light (stars) or its radio emission (gas), solving
    for the pull of a flat disk. `disk` and `bulge` are for one sun of mass per sun of light, and
    SPARC's fiducial values rescale them. The gas pull can be negative where gas lies outside.
    """
    pull = gas * abs(gas) + exact("1/2") * disk**2 + exact("7/10") * bulge**2
    return sqrt(pull)


@law
def visible_matter_sets_the_speed(observed, gas, disk, bulge):
    """Newton's law with only the visible matter gives the speed, to a tenth.

    Nature does not obey this in the outskirts of spiral galaxies. The law is here to be tested.
    """
    return abs(observed - visible_speed(gas, disk, bulge)) < observed / 10


def _flat(speed_in, radius_in, speed_out, radius_out):
    """The speeds at the two radii differ by less than 4%."""
    return abs(speed_out - speed_in) * 25 < speed_in


@law(when=_flat)
def mass_grows_with_distance(speed_in, radius_in, speed_out, radius_out):
    """Where the speed stays the same, the mass inside grows in proportion to the distance."""
    ratio = enclosed_pull(speed_out, radius_out) / enclosed_pull(speed_in, radius_in)
    return abs(ratio / (radius_out / radius_in) - 1) < exact("1/10")


def virial_mass(spread, radius):
    """The mass inside a radius for galaxies that move alike in all directions in a 1/r^2 cloud.

    `spread` is the spread of speeds along the line of sight (isothermal sphere, Jeans equation).
    """
    return 2 * spread**2 * radius / _G


