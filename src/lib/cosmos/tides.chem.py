"""Tides, and the places where pulls cancel: a body is stretched by the difference of two pulls.

The near side of a body is pulled harder than its middle, and the far side softer, so it is
stretched along the line to whatever pulls it. This gives two tides a day, a limit inside which a
moon is torn apart (Roche), and the Moon's slow retreat, which slows the Earth. The same pulls,
added to the push of a turning frame, balance at five points (Lagrange). All of it is Newton's
gravity for round bodies, far apart compared with their size.
"""

from chemlean import *

_bodies = use("interacting_bodies")
_mechanics = use("mechanics")
_orbits = use("orbits")

_JPL = "Williams, Boggs, Folkner, DE430 lunar orbit (JPL memo 335-JW,DB,WF-20080314-001, 2013)"
_NASA = "NASA Space Science Data Coordinated Archive fact sheets, https://nssdc.gsfc.nasa.gov/planetary/factsheet"
_NOAA = "NOAA CO-OPS harmonic constituents, https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations"
_STEPHENSON = "Stephenson, Morrison, Hohenkerk, Proc. R. Soc. A 472, 20160404 (2016)"
_G = use("constants").gravitational

sun, earth = _orbits.sun, _orbits.earth
moon_pull = measured("4902.80007(14) km^3 s^-2", _JPL)
earth_pull = measured("398600.4354(5) km^3 s^-2", _JPL)
moon_distance = measured("384399(1) km", _JPL)
earth_radius = quantity("6378.137 km")  # equatorial (NASA Earth fact sheet)
saturn_radius = measured("60268(1) km", _NASA + "/saturnfact.html, equatorial radius")
saturn_density = measured("687(1) kg m^-3", _NASA + "/saturnfact.html, mean density")
ice_density = measured("916.7(1) kg m^-3", "https://en.wikipedia.org/wiki/Ice, citing the CRC Handbook")
_YEAR = quantity("365.25 day")


def _far_enough(pull, distance, radius):
    """The body is over 20 times its own radius away from what pulls it."""
    return distance > 20 * radius


def _near_minus_far(pull, distance, radius):
    """Pull the near side of a body and its far side with Newton's inverse square, and subtract.

    This is the force per kilogram at both points, taken apart and subtracted without any formula.
    """
    return pull / (distance - radius) ** 2 - pull / (distance + radius) ** 2


@reduction(
    of=_near_minus_far,
    when=_far_enough,
    tried=[
        (moon_pull, moon_distance, earth_radius),
        (sun.pull, quantity("1 au"), earth_radius),
        (earth.pull, quantity("384399 km"), quantity("1737.4 km")),
        (_orbits.jupiter.pull, quantity("421800 km"), quantity("1821.6 km")),
        (earth.pull, 20 * earth_radius, earth_radius),
    ],
    within=exact("0.01"),
)
def tidal_stretch(pull, distance, radius):
    """How much more the near side of a body is pulled than its far side, per kilogram.

    It grows as the radius and falls as the cube of the distance, so a near body matters far more
    than a heavy far one. Approximate: the next term is 2 (radius / distance)^2 of the whole.
    """
    return 4 * pull * radius / distance**3


def tide_ratio(pull_a, distance_a, pull_b, distance_b):
    """How many times body a stretches the Earth more than body b does."""
    return tidal_stretch(pull_a, distance_a, earth_radius) / tidal_stretch(
        pull_b, distance_b, earth_radius
    )


def equilibrium_range(pull, distance, radius, gravity):
    """The height from the lowest to the highest sea if water followed the pull at once.

    The sea rises under the body by pull R^2 / (g d^3), and falls half as far around the sides.
    """
    return 3 * pull * radius**2 / (2 * gravity * distance**3)


@law(when=lambda height, pull, distance, radius, gravity: _far_enough(pull, distance, radius))
def equilibrium_tide(height, pull, distance, radius, gravity):
    """The sea settles where its slope balances the sideways part of the tidal pull.

    It is a bulge on each side, so there are two high waters in a turn. Approximate: the sea cannot
    follow in time, and the shape of the basins decides the real height.
    """
    return agrees(height, 3 * pull * radius**2 / (2 * gravity * distance**3))


def lunar_day():
    """The time from one moonrise to the next: a turn of the Earth, and the Moon's own step."""
    sidereal_day, month = quantity("23.9345 h"), quantity("27.3217 day")
    return 1 / (1 / sidereal_day - 1 / month)


@theorem
def a_difference_of_pulls_is_a_formula_that_falls_as_the_cube():
    return all(
        tidal_stretch.applies(pull, distance, radius)
        for pull, distance, radius in ((moon_pull, moon_distance, earth_radius),)
    ) and not tidal_stretch.applies(earth.pull, 5 * earth_radius, earth_radius)


@theorem
def close_to_a_body_the_formula_is_off_by_a_tenth():
    """Five radii away the next term is 2 (1/5)^2 = 8%, which is why the range stops at 20."""
    return exact("0.05") < tidal_stretch.gap(earth.pull, 5 * earth_radius, earth_radius) < exact("0.1")


@theorem
def the_moon_stretches_the_earth_twice_as_much_as_the_sun():
    """2.18: from measured pulls and distances, not from a published ratio."""
    ratio = tide_ratio(moon_pull, moon_distance, sun.pull, quantity("1 au"))
    return exact("2.15") < ratio < exact("2.20")


@theorem
def seas_see_the_sun_as_a_fifth_to_a_half_of_the_moon():
    """At four mid-ocean stations the solar wave S2 is 0.18 to 0.56 of the lunar wave M2.

    Hawaii and Wake Island, Midway, and Kwajalein. Basins resonate differently, so the ratio of
    0.46 from the pulls (1 / 2.18) is only a middle value; a factor of two would not show here.
    """
    seen = [
        measured(f"{s}(5)", _NOAA + f"/{id}/harcon.json") / measured(f"{m}(5)", _NOAA)
        for id, s, m in (("1612340", "0.056", "0.171"), ("1619910", "0.021", "0.119"))
    ]
    wake = measured("0.141(5)", _NOAA) / measured("0.277(5)", _NOAA)
    kwaj = measured("0.262(5)", _NOAA) / measured("0.467(5)", _NOAA)
    share = 1 / tide_ratio(moon_pull, moon_distance, sun.pull, quantity("1 au"))
    return all(exact("0.15") < r < exact("0.6") for r in (*seen, wake, kwaj)) and exact(
        "0.4"
    ) < share < exact("0.5")


@theorem
def the_moon_raises_the_sea_half_a_metre():
    """Highest to lowest: 0.54 m for the Moon and 0.25 m for the Sun.

    With the Earth's rotation, the equatorial M2 wave of the open sea is 0.12 to 0.47 m at those
    four stations, against 0.27 m here. Right size; the real wave is not the equilibrium one.
    """
    g = earth.pull / earth_radius**2
    moon = equilibrium_range(moon_pull, moon_distance, earth_radius, g)
    solar = equilibrium_range(sun.pull, quantity("1 au"), earth_radius, g)
    m2 = 3 * moon / 8 / 2
    stations = [measured(a, _NOAA) * quantity("1 m") for a in ("0.171(5)", "0.119(5)", "0.277(5)", "0.467(5)")]
    return (
        quantity("0.53 m") < moon < quantity("0.55 m")
        and quantity("0.24 m") < solar < quantity("0.26 m")
        and all(m2 / 3 < s < 3 * m2 for s in stations)
        and equilibrium_tide(moon, moon_pull, moon_distance, earth_radius, g)
    )


@theorem
def a_wrong_height_is_not_the_equilibrium_tide():
    g = earth.pull / earth_radius**2
    wrong = 2 * equilibrium_range(moon_pull, moon_distance, earth_radius, g)
    return not equilibrium_tide(wrong, moon_pull, moon_distance, earth_radius, g)


@theorem
def high_water_comes_every_12_hours_25_minutes():
    """NOAA gives the M2 wave a speed of 28.984104 degrees per hour: two turns of Earth, less the Moon."""
    speed = 2 * 360 / lunar_day() * quantity("1 h")
    published = measured("28.984104(1)", _NOAA)
    return agrees(speed, published) and quantity("12.42 h") < lunar_day() / 2 < quantity("12.43 h")


@theorem
def the_near_side_is_pulled_more_than_the_far_side_by_about_the_same_amount():
    """Two bulges: the pull at the near side beats the middle, and the middle beats the far side."""
    d, r, p = moon_distance, earth_radius, moon_pull
    over = p / (d - r) ** 2 - p / d**2
    under = p / d**2 - p / (d + r) ** 2
    return over > under and exact("1.04") < over / under < exact("1.06")


# ---- Roche: torn apart by the difference of two pulls.


def rigid_roche_limit(radius, density, own_density):
    """Closest a solid ball of its own gravity alone can circle: its pull on its surface equals the stretch.

    Where half the tidal stretch across the ball equals its own gravity, d^3 = 2 (density /
    own_density) radius^3.
    """
    return radius * exp(log(2 * density / own_density) / 3)


def fluid_roche_limit(radius, density, own_density):
    """The same for a ball that sags into a long egg. Roche's number is 2.44, solved numerically."""
    return exact("2.44") * radius * exp(log(density / own_density) / 3)


@theorem
def at_the_solid_limit_the_stretch_is_the_ball_s_own_gravity():
    """Half the near-minus-far pull across a ball is its own surface gravity there (the first factor of 2)."""
    r, rho = saturn_radius, saturn_density
    small = quantity("10 km")
    d = rigid_roche_limit(saturn_radius, rho, ice_density)
    planet_pull = _G * 4 * pi / 3 * rho * r**3
    own = _G * 4 * pi / 3 * ice_density * small**3
    return agrees(tidal_stretch(planet_pull, d, small) / 2, own / small**2)


@law
def rings_end_at_the_fluid_limit(edge, radius, density, own_density):
    """Rings of loose pieces last inside the fluid limit, and moons grow outside it.

    Approximate: for ice at the density of solid ice, the main rings of Saturn end 2.4% beyond it,
    so it is the right place to 3%, and the pieces are fluffier than ice, which moves it outward.
    """
    limit = fluid_roche_limit(radius, density, own_density)
    return abs(edge - limit) < exact("0.03") * edge


@theorem
def saturn_s_main_rings_end_at_the_roche_limit_of_ice():
    """The A ring ends 136,780 km from the centre (NASA); the limit for ice there is 133,500 km."""
    edge = measured("136780(10) km", _NASA + "/satringfact.html, A outer edge")
    return rings_end_at_the_fluid_limit(edge, saturn_radius, saturn_density, ice_density)


@theorem
def the_rigid_limit_is_a_different_place():
    """A solid ball goes to 0.52 of the way: the rings cannot be explained as solid pieces."""
    edge = measured("136780(10) km", _NASA + "/satringfact.html, A outer edge")
    rigid = rigid_roche_limit(saturn_radius, saturn_density, ice_density)
    return not rings_end_at_the_fluid_limit(rigid, saturn_radius, saturn_density, ice_density) and (
        exact("0.4") * edge < rigid < exact("0.6") * edge
    )


@theorem
def the_big_moons_stay_outside_their_own_limit():
    """Mimas, Enceladus and Tethys are at 185,520, 238,020 and 294,660 km; each limit is under 130,000 km."""
    moons = (
        ("1150(5)", "185.52e6 m"),
        ("1610(5)", "238.02e6 m"),
        ("985(5)", "294.66e6 m"),
    )
    return all(
        fluid_roche_limit(saturn_radius, saturn_density, measured(d, _NASA + "/saturniansatfact.html"))
        * exact("1.2")
        < quantity(a)
        for d, a in ((d + " kg m^-3", a) for d, a in moons)
    )
