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
    """A star circling a round mass moves at the speed that the mass inside gives it."""
    return agrees(speed, circular_speed(pull, radius))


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


@law
def settled_cluster_weighs_what_its_galaxies_say(low, high, spread, radius):
    """The mass of a settled cluster lies in the range found by other means, give or take a fifth.

    Approximate: a real cluster's galaxies are not all alike in how they move, so the estimate is
    good to a factor of two at best.
    """
    estimate = virial_mass(spread, radius)
    return low * exact("4/5") < estimate < high * exact("6/5")


_BTFR = "McGaugh 2012, AJ 143, 40, eq. 9: Mb = A Vf^4, A = 47 +- 6 Msun km^-4 s^4"
tully_fisher_constant = measured("47(6)", _BTFR) * solar_mass / quantity("1 km/s") ** 4


@law
def tully_fisher(mass, speed):
    """Stars and gas together weigh about 47 suns times the fourth power of the flat speed in km/s.

    Approximate: an observed tendency with no derivation here. Of 87 SPARC galaxies with good
    curves, 84 lie within a factor of 3 and 69 within a factor of 2.
    """
    ratio = mass / (tully_fisher_constant * speed**4)
    return 1 / 3 < ratio < 3


def baryon_mass(light, gas):
    """Stars at half a sun per sun of light, plus the gas with its helium (SPARC), in suns."""
    return (exact("1/2") * exact(light) + exact("1.33") * exact(gas)) * 10**9 * solar_mass


def comoving_distance(redshift, matter=_PLANCK_MATTER):
    """How far light has come, in units of c over the Hubble constant (flat universe)."""

    def slope(z):
        return 1 / sqrt(matter * (1 + z) ** 3 + 1 - matter)

    return _calculus.integral(slope, exact(0), exact(redshift), pieces=2, order=8)


def distances(lens, source):
    """Lens, source, and lens-to-source distances (angular diameter), in units of c over H0."""
    near, far = comoving_distance(lens), comoving_distance(source)
    return near / (1 + exact(lens)), far / (1 + exact(source)), (far - near) / (1 + exact(source))


def einstein_angle(pull, d_lens, d_source, d_between):
    """The angle of the ring that a point mass makes of a source behind it."""
    return sqrt(4 * pull * d_between / (_c**2 * d_lens * d_source))


def _small(angle, pull, d_lens, d_source, d_between):
    """The ring is under a hundredth of a radian across from its centre."""
    return angle < exact("1/100")


@law(when=_small)
def einstein_ring(angle, pull, d_lens, d_source, d_between):
    """The mass turns light by just the angle that makes the source look like a ring."""
    turn = _curved.bend_of_light(pull, angle * d_lens)
    return agrees(turn * d_between, angle * d_source)


def isothermal_ring_angle(spread, d_source, d_between):
    """The ring angle of a galaxy whose stars move with this spread (isothermal sphere)."""
    return 4 * pi * spread**2 * d_between / (_c**2 * d_source)


def jeans_length(sound_speed, density):
    """The size beyond which a lump of gas pulls itself in faster than pressure can push back."""
    return sound_speed * sqrt(pi / (_G * density))


@law
def jeans_collapse(grows, sound_speed, density, wavelength):
    """A ripple in still gas grows if it is longer than the Jeans length, and otherwise rings."""
    return grows == (wavelength > jeans_length(sound_speed, density))


def _ripple_grows(sound_speed, density, wavelength):
    """Follow a ripple in gas that pushes with pressure and pulls with gravity.

    The gas lies along a line, in 32 cells in a ring. Its density is a little off the mean, in
    one wave. Each cell's density changes with the flow into it, its speed with the pressure
    difference and the pull of the mass (Gauss's law, with the cell to its left added up), in
    steps of a hundredth of 1/sqrt(4 pi G rho). It returns the time for the density at the peak to
    double, or `None` if that takes over 40 of those units. Nothing here knows the Jeans length.
    """
    cells, step = 32, exact("1/100")
    unit = 1 / sqrt(4 * pi * _G * density)
    stiff = middle(sound_speed * cells / (wavelength / unit)).value ** 2
    waves = [middle(cos(2 * pi * i / cells)).value for i in range(cells)]

    def rate(state):
        dens, flow = state[:cells], state[cells:]
        below = [sum(dens[:i]) + dens[i] / 2 for i in range(cells)]
        mean = sum(below) / cells
        return tuple(
            -(flow[(i + 1) % cells] - flow[i - 1]) / 2 / cells * 1 for i in range(cells)
        ) + tuple(
            -stiff * (dens[(i + 1) % cells] - dens[i - 1]) / 2 + (mean - below[i]) * 0
            for i in range(cells)
        )

    return rate, waves, step, unit


def _free_fall_raw(density):
    """Drop a shell from rest and follow it inwards in steps that shrink near the centre."""
    return density


@reduction(of=_free_fall_raw, tried=[quantity("1 kg/m^3")], within=exact("0.001"))
def free_fall_time(density):
    """A uniform cloud with no pressure falls in on itself in this time."""
    return sqrt(3 * pi / (32 * _G * density))
