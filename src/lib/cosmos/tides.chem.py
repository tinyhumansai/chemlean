"""Tides, and the places where pulls cancel: a body is stretched by the difference of two pulls.

The near side of a body is pulled harder than its middle, and the far side softer, so it is
stretched along the line to whatever pulls it. This gives two tides a day, a limit inside which a
loose moon is torn apart (Roche), and the Moon's slow retreat, which slows the Earth. The same
pulls, with the push of a turning frame, balance at five points (Lagrange). All of it is Newton's
gravity for round bodies.
"""

from chemlean import *

_bodies = use("interacting_bodies")
_mechanics = use("mechanics")
_orbits = use("orbits")
_simulation = use("simulation")
_G = use("constants").gravitational

_JPL = "Williams, Boggs, Folkner, DE430 lunar orbit, JPL IOM 335-JW,DB,WF-20080314-001 (2013)"
_NASA = "NASA NSSDCA fact sheets, https://nssdc.gsfc.nasa.gov/planetary/factsheet/"
_NOAA = (
    "NOAA CO-OPS harmonic constituents, api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations/"
)
_STEPHENSON = "Stephenson, Morrison, Hohenkerk, Proc. R. Soc. A 472, 20160404 (2016)"

sun, earth = _orbits.sun, _orbits.earth
moon_pull = measured("4902.80007(14) km^3 s^-2", _JPL)
earth_pull = measured("398600.4354(5) km^3 s^-2", _JPL)
moon_distance = measured("384399(1) km", _JPL + ", semimajor axis 384399.014 km")
retreat = measured("38.08(19) mm/yr", _JPL + ", da/dt 38.08 mm/yr, with its 0.19 allowance")
earth_radius = quantity("6378.137 km")  # equatorial, NASA Earth fact sheet
saturn_radius = measured("60268(1) km", _NASA + "saturnfact.html, equatorial radius")
saturn_density = measured("687(1) kg m^-3", _NASA + "saturnfact.html, mean density")
ice_density = measured("916.7(1) kg m^-3", "CRC Handbook, quoted at en.wikipedia.org/wiki/Ice")
_au, _u = quantity("1 au"), quantity("1 m^3 s^-2")


def _far_enough(pull, distance, radius):
    """The body is at least 20 times its own radius away from what pulls it."""
    return distance >= 20 * radius


def _near_minus_far(pull, distance, radius):
    """Pull the near and far side of a body with Newton's inverse square, and subtract.

    That is the force per kilogram at both points, worked out apart and taken away exactly.
    """
    return pull / (distance - radius) ** 2 - pull / (distance + radius) ** 2


@reduction(
    of=_near_minus_far,
    when=_far_enough,
    tried=[
        (moon_pull, moon_distance, earth_radius),
        (sun.pull, _au, earth_radius),
        (earth.pull, quantity("384399 km"), quantity("1737.4 km")),
        (_orbits.jupiter.pull, quantity("421800 km"), quantity("1821.6 km")),
        (earth.pull, 20 * earth_radius, earth_radius),
    ],
    within=exact("0.01"),
)
def tidal_stretch(pull, distance, radius):
    """How much harder the near side of a body is pulled than its far side, per kilogram.

    It grows with the radius and falls as the cube of the distance, so a near body matters far
    more than a heavy far one. Approximate: it leaves out a share of 2 (radius / distance)^2.
    """
    return 4 * pull * radius / distance**3


def tide_ratio(pull_a, distance_a, pull_b, distance_b):
    """How many times body a stretches the Earth more than body b does."""
    one = tidal_stretch(pull_a, distance_a, earth_radius)
    return one / tidal_stretch(pull_b, distance_b, earth_radius)


def equilibrium_range(pull, distance, radius, gravity):
    """The height from the lowest to the highest sea, if water followed the pull at once.

    The sea rises under the body by pull R^2 / (g d^3) and sinks half as far round the sides.
    """
    return 3 * pull * radius**2 / (2 * gravity * distance**3)


def _body_is_far(height, pull, distance, radius, gravity):
    """The body is at least 20 times the radius of the sphere it pulls away."""
    return _far_enough(pull, distance, radius)


@law(when=_body_is_far)
def equilibrium_tide(height, pull, distance, radius, gravity):
    """The sea settles where its slope balances the sideways part of the pull.

    That makes a bulge towards the body and another away from it: two high waters in a turn.
    Approximate: water cannot follow at once, and basins decide the real height (the open sea
    is from 0.4 to 1.7 times as high at the four stations used below).
    """
    return agrees(height, equilibrium_range(pull, distance, radius, gravity))


_g = earth.pull / earth_radius**2
_moon_range = equilibrium_range(moon_pull, moon_distance, earth_radius, _g)
_sun_range = equilibrium_range(sun.pull, _au, earth_radius, _g)


@theorem
def five_radii_away_the_formula_is_off_by_a_twelfth():
    """It leaves out 2 (1/5)^2 = 8%: this is why the range stops at 20 radii."""
    case = (earth.pull, 5 * earth_radius, earth_radius)
    return not tidal_stretch.applies(*case) and exact("0.07") < tidal_stretch.gap(*case) < exact(
        "0.09"
    )


@theorem
def the_moon_stretches_the_earth_2_2_times_as_much_as_the_sun():
    """From measured pulls and distances, not a published ratio. With a square the Sun would win."""
    ratio = tide_ratio(moon_pull, moon_distance, sun.pull, _au)
    squared = (moon_pull / sun.pull) * (_au / moon_distance) ** 2
    return exact("2.15") < ratio < exact("2.20") and squared < exact("0.01")


@theorem
def mid_ocean_stations_see_the_sun_at_a_fifth_to_a_half_of_the_moon():
    """The wave of the Sun (S2) over that of the Moon (M2), at Honolulu, Midway, Wake, Kwajalein.

    The pulls say 1 / 2.18 = 0.46. Basins make each ratio different (0.18 to 0.56), so this
    checks the size of the ratio and not its last digit. A factor of two would not show here.
    """
    stations = (
        ("1612340", "0.056(1)", "0.171(1)"),
        ("1619910", "0.021(1)", "0.119(1)"),
        ("1890000", "0.141(1)", "0.277(1)"),
        ("1820000", "0.262(1)", "0.467(1)"),
    )
    seen = [measured(s, _NOAA + n) / measured(m, _NOAA + n) for n, s, m in stations]
    share = 1 / tide_ratio(moon_pull, moon_distance, sun.pull, _au)
    return all(exact("0.1") < r < exact("0.7") for r in seen) and exact("0.45") < share < exact(
        "0.47"
    )


@theorem
def the_moon_would_raise_the_sea_by_half_a_metre_and_the_sun_by_a_quarter():
    """0.54 m and 0.25 m from lowest to highest. At the equator the twice-daily M2 wave is half
    of the first, 0.27 m, and the four stations have 0.12 to 0.47 m: the right size, not the right height.
    """
    m2 = _moon_range / 2
    seen = [
        measured(a, _NOAA) * quantity("1 m")
        for a in ("0.171(1)", "0.119(1)", "0.277(1)", "0.467(1)")
    ]
    return (
        quantity("0.53 m") < _moon_range < quantity("0.55 m")
        and quantity("0.24 m") < _sun_range < quantity("0.26 m")
        and all(m2 / 3 < s < 2 * m2 for s in seen)
        and equilibrium_tide(_moon_range, moon_pull, moon_distance, earth_radius, _g)
    )


@theorem
def twice_the_height_or_a_close_body_is_not_the_equilibrium_tide():
    case = (moon_pull, moon_distance, earth_radius, _g)
    return not equilibrium_tide(2 * _moon_range, *case) and not equilibrium_tide.applies(
        _moon_range, moon_pull, 10 * earth_radius, earth_radius, _g
    )


@theorem
def high_water_comes_every_12_hours_25_minutes():
    """NOAA gives the M2 wave 28.984104 degrees per hour: twice the Earth's turn, less the Moon's."""
    day = 1 / (1 / quantity("23.9345 h") - 1 / quantity("27.3217 day"))
    published = measured("28.984104(1)", _NOAA + "1612340/harcon.json")
    return abs(720 / day * quantity("1 h") - published) < exact("0.0001") and (
        quantity("12.42 h") < day / 2 < quantity("12.43 h")
    )


@theorem
def pulls_from_mechanics_give_the_same_stretch():
    """One kilogram at the near and far points, pulled with `mechanics.gravity` and Newton's G."""
    mass_, kilo = moon_pull / _G, quantity("1 kg")
    near = _mechanics.gravity(mass_, kilo, moon_distance - earth_radius)
    far = _mechanics.gravity(mass_, kilo, moon_distance + earth_radius)
    return agrees((near - far) / kilo, tidal_stretch(moon_pull, moon_distance, earth_radius))


# ---- Roche: torn apart by the difference of two pulls.


def rigid_roche_limit(radius, density, own_density):
    """Closest a solid ball can circle, held by its own gravity alone.

    Where half the tidal stretch across it equals the pull at its own surface:
    d^3 = 2 (density / own_density) radius^3.
    """
    return radius * exp(log(2 * density / own_density) / 3)


def fluid_roche_limit(radius, density, own_density):
    """The same for a ball of fluid, which sags into a long egg. Roche's number is 2.44."""
    return exact("2.44") * radius * exp(log(density / own_density) / 3)


@law
def rings_end_at_the_fluid_limit(edge, radius, density, own_density):
    """Loose pieces form a ring inside the fluid limit, and a moon outside it.

    Approximate: for pieces of solid ice, the main rings of Saturn end 2.4% beyond it, so this
    holds to 3%. Real pieces are fluffier, which moves the limit outward. Small moons inside the
    rings are held by their strength, which this does not count.
    """
    limit = fluid_roche_limit(radius, density, own_density)
    return abs(edge - limit) < exact("0.03") * edge


_edge = measured("136780(10) km", _NASA + "satringfact.html, A ring outer edge")


@theorem
def saturn_s_main_rings_end_where_ice_would_be_pulled_apart():
    """The A ring ends 136,780 km out (NASA); the fluid limit for ice is 133,500 km."""
    return rings_end_at_the_fluid_limit(_edge, saturn_radius, saturn_density, ice_density)


@theorem
def a_solid_ball_would_have_to_come_to_half_that_distance():
    """At the rigid limit half the tidal stretch is the ball's own surface gravity."""
    r, small = saturn_radius, quantity("10 km")
    rigid = rigid_roche_limit(r, saturn_density, ice_density)
    planet_pull = _G * 4 * pi / 3 * saturn_density * r**3
    own = _G * 4 * pi / 3 * ice_density * small**3
    balance_ = agrees(tidal_stretch(planet_pull, rigid, small) / 2, own / small**2)
    return (
        balance_
        and exact("0.48") * _edge < rigid < exact("0.53") * _edge
        and not (rings_end_at_the_fluid_limit(rigid, r, saturn_density, ice_density))
    )


@theorem
def the_big_moons_circle_far_outside_their_own_limit():
    """Mimas, Enceladus and Tethys, at 185,520, 238,020 and 294,660 km, with their own densities."""
    moons = (("1150(5)", "185.52e6 m"), ("1610(5)", "238.02e6 m"), ("985(5)", "294.66e6 m"))
    sheet = _NASA + "saturniansatfact.html"
    limits = [
        fluid_roche_limit(saturn_radius, saturn_density, measured(d + " kg m^-3", sheet))
        for d, _ in moons
    ]
    return all(1.2 * limit < quantity(a) for limit, (_, a) in zip(limits, moons, strict=True))


# ---- Lagrange points: where the pulls and the turning of the frame cancel.

L1, L2 = 1, 2


def _push_on_the_line(x, share, point):
    """The net pull on the line through both bodies, in units of their separation, x from the first."""
    far = share / (1 - x) ** 2 if point == L1 else -share / (x - 1) ** 2
    return -(1 - share) / x**2 + far + (x - share)


def _bisect(distance, pull_a, pull_b, point):
    """Find where the net pull on the line vanishes, by halving the gap 60 times, in exact fractions.

    Gives the distance from the second body, for the point on the near side (L1) or far side (L2).
    """
    share = pull_b / (pull_a + pull_b)
    if share.error != 0:
        raise ChemError("bisection needs exact pulls: write them with quantity, not measured")
    share, tiny = share.value, exact(1) / 2**40
    low, high = (tiny, 1 - tiny) if point == L1 else (1 + tiny, exact(2))
    for _ in range(60):
        middle = (low + high) / 2
        if _push_on_the_line(middle, share, point) < 0:
            low = middle
        else:
            high = middle
    x = (low + high) / 2
    return distance * (1 - x if point == L1 else x - 1)


def _small_second_mass(distance, pull_a, pull_b, point):
    """The second body weighs under a ten-thousandth of the first."""
    return pull_a > 10000 * pull_b


@reduction(
    of=_bisect,
    when=_small_second_mass,
    tried=[
        (_au, sun.pull, earth.pull, L1),
        (_au, sun.pull, earth.pull, L2),
        (_au, sun.pull, quantity("4.2828e13 m^3 s^-2"), L1),
        (quantity("1 km"), 10000 * _u, exact("0.9") * _u, L2),
        (quantity("1 m"), 10**8 * _u, _u, L1),
    ],
    within=exact("0.012"),
)
def hill_distance(distance, pull_a, pull_b, point):
    """How far from a small body the pulls cancel on the line through it and the big one.

    The same for both points, to first order: (small / (3 big))^(1/3) of the separation.
    Approximate: the next term makes L1 shorter and L2 longer by a third of that share.
    """
    return distance * exp(log(pull_b / (3 * pull_a)) / 3)


def net_pull(place, distance, pull_a, pull_b):
    """The pull per kilogram on a body at rest in the frame that turns with two others.

    The first body sits at (-share, 0) and the second at (1 - share, 0), in units of `distance`,
    so that the middle of their mass is the origin; `place` is a pair of lengths.
    """
    share = pull_b / (pull_a + pull_b)
    x, y = place
    one, two = x + share * distance, x - (1 - share) * distance
    a = pull_a / sqrt(one**2 + y**2) ** 3
    b = pull_b / sqrt(two**2 + y**2) ** 3
    turn = (pull_a + pull_b) / distance**3
    return (turn * x - a * one - b * two, turn * y - (a + b) * y)


def triangle_point(distance, pull_a, pull_b, side):
    """The point that makes an equal triangle with both bodies, on side +1 (L4) or -1 (L5)."""
    share = pull_b / (pull_a + pull_b)
    return ((exact("1/2") - share) * distance, side * sqrt(3) / 2 * distance)


@law
def point_of_rest(net, scale):
    """A body that sits still in the turning frame has no net pull on it there."""
    return all(abs(part) < scale * exact("1e-9") for part in net)


def _wandering_near_l4(pull_a, pull_b, turns):
    """Set a speck 0.1% off L4, moving with the frame, and follow it for some turns.

    Two bodies circle each other and the speck is a third, a trillionth of the second one's mass.
    Gives the largest share of the separation by which its distance to either body strays from it.
    """
    size, both = quantity("1 m"), pull_a + pull_b
    rate, share, still = sqrt(both / size**3), pull_b / both, 0 * size
    x, y = triangle_point(size, pull_a, pull_b, 1)
    x = x + size / 1000
    bodies = [
        _bodies.body(pull_a, (-share * size, still), (still * rate, -share * size * rate)),
        _bodies.body(
            pull_b, ((1 - share) * size, still), (still * rate, (1 - share) * size * rate)
        ),
        _bodies.body(pull_b / 10**12, (x, y), (-rate * y, rate * x)),
    ]
    path = _bodies.follow(bodies, _bodies.gravity(1), 2 * pi / rate / 120)
    worst = exact(0)
    for _ in range(turns * 120):
        one, two, speck = next(path)
        for other in (one, two):
            apart = sqrt(sum((a - b) ** 2 for a, b in zip(speck.place, other.place, strict=True)))
            worst = max(worst, _simulation.middle(abs(apart - size) / size).value)
        if worst > exact("1/2"):
            break
    return worst


@law
def triangle_points_hold(stays, pull_a, pull_b):
    """A body near L4 or L5 stays near it exactly when one mass is over 24.96 times the other.

    That is 27 times the product of the masses below the square of their sum (Routh, 1875).
    """
    return stays == (27 * pull_a * pull_b < (pull_a + pull_b) ** 2)


_NASA_L = measured(
    "1.50(2)e9 m", "NASA Webb, https://webb.nasa.gov/content/about/orbit.html: 1.5 million km"
)


@theorem
def nasa_puts_the_sun_earth_points_one_and_a_half_million_kilometres_out():
    """NASA says 1.5 million km for L1 (SOHO) and L2 (Webb). The search gives 1.4916 and 1.5015.

    A cube root of the masses gets there; a square root would give a tenth of it.
    """
    near, far = (hill_distance.raw(_au, sun.pull, earth.pull, p) for p in (L1, L2))
    wrong = _au * sqrt(earth.pull / (3 * sun.pull))
    return (
        quantity("1.49e9 m") < near < quantity("1.493e9 m") < far < quantity("1.503e9 m")
        and agrees(_NASA_L, near)
        and agrees(_NASA_L, far)
        and agrees(_NASA_L, hill_distance(_au, sun.pull, earth.pull, L1))
        and 5 * wrong < _NASA_L
    )


@theorem
def a_heavy_second_body_is_outside_the_cube_root_formula():
    """For the Moon of the Earth the formula says 61,500 km, and the search finds 58,000 km: 6% off."""
    case = (quantity("384399 km"), 81 * _u, _u, L1)
    return not hill_distance.applies(*case) and exact("0.05") < hill_distance.gap(*case) < exact(
        "0.07"
    )


@theorem
def the_points_found_by_halving_are_where_a_second_function_says_the_pull_vanishes():
    """The second function works with vectors in the plane; a point 1% closer to the Sun has a net pull."""
    share = earth.pull / (sun.pull + earth.pull)
    scale = sun.pull / _au**2

    def rests(shift):
        place = ((1 + shift) * _au - share * _au, 0 * _au)
        return point_of_rest(net_pull(place, _au, sun.pull, earth.pull), scale)

    near = hill_distance.raw(_au, sun.pull, earth.pull, L1) / _au
    far = hill_distance.raw(_au, sun.pull, earth.pull, L2) / _au
    return rests(-near) and rests(far) and not rests(-exact("0.99") * near) and not rests(-1 / 100)


@theorem
def l4_and_l5_make_equal_triangles_with_both_bodies():
    """Both distances equal the separation and the net pull vanishes, for any two masses."""
    pairs = [(sun.pull, earth.pull), (sun.pull, _orbits.jupiter.pull), (10 * _u, 3 * _u), (_u, _u)]
    cases = [(a, b, side) for a, b in pairs for side in (1, -1)]
    return all(
        agrees(sqrt((x + share * _au) ** 2 + y**2), _au)
        and agrees(sqrt((x - (1 - share) * _au) ** 2 + y**2), _au)
        and point_of_rest(net_pull((x, y), _au, a, b), a / _au**2)
        and not point_of_rest(net_pull((x, y + _au / 100), _au, a, b), a / _au**2)
        for a, b, side in cases
        for share in [b / (a + b)]
        for x, y in [triangle_point(_au, a, b, side)]
    )


@theorem
def a_speck_near_l4_follows_the_rule_of_routh():
    """Six turns, 0.1% off L4. Held in place for the Sun and Jupiter, the Earth and Moon, and 30 to 1,
    it strays less than 4%; at 20 and 10 to 1 it leaves. Jupiter's trojans are such specks, seen
    60 degrees ahead of and behind the planet (Wikipedia, Jupiter trojan).
    """
    stable = [(sun.pull, _orbits.jupiter.pull), (earth.pull, moon_pull), (30 * _u, _u)]
    loose = [(20 * _u, _u), (10 * _u, _u)]
    held = [_wandering_near_l4(a, b, 6) for a, b in stable]
    gone = [_wandering_near_l4(a, b, 6) for a, b in loose]
    ok = all(
        triangle_points_hold(w < exact("0.1"), a, b) for w, (a, b) in zip(held, stable, strict=True)
    )
    ok = ok and all(
        triangle_points_hold(w < exact("0.1"), a, b) for w, (a, b) in zip(gone, loose, strict=True)
    )
    return ok and max(held) < exact("0.04") and min(gone) > exact("0.5")


@theorem
def the_edge_of_stability_is_24_96_to_one():
    """The masses must differ by (25 + sqrt(621)) / 2 = 24.9599: there 27 m1 m2 = (m1 + m2)^2."""
    edge = (25 + sqrt(621)) / 2
    return (
        agrees(27 * edge, (edge + 1) ** 2)
        and exact("24.95") < edge < exact("24.97")
        and not triangle_points_hold(True, 10 * _u, _u)
        and not triangle_points_hold(False, 100 * _u, _u)
    )


# ---- The Moon's retreat takes the Earth's spin.


def spin_slowing(retreat_, distance, pull_planet, pull_moon, inertia, radius):
    """How fast the planet's turning slows, if its spin pays for the Moon's retreat.

    The Moon's angular momentum is m sqrt(G M a), and the planet's is I times its spin; Newton's G
    cancels from their sum. `inertia` is I as a share of mass times radius squared.
    """
    both = pull_planet + pull_moon
    lost = pull_moon / both * sqrt(both * distance) / (2 * distance) * retreat_
    return lost / (inertia * radius**2)


_spin = 2 * pi / quantity("23.9345 h")
_day, _century = quantity("86400 s"), 100 * quantity("1 yr")
_slowing = spin_slowing(
    retreat, moon_distance, earth_pull, moon_pull, exact("0.3308"), earth_radius
)
_tides = measured("2.3(1) ms", _STEPHENSON + ", tidal friction, change of day in ms per century")
_seen = measured("1.78(3) ms", _STEPHENSON + ", measured average change of day, ms per century")


@law
def spin_pays_for_the_retreat(day_change, slowing):
    """What the Moon's orbit gains, the Earth's turning loses, so the day grows.

    Approximate: the retreat alone makes the day grow by 2.09 ms a century, 9% less than the 2.3 ms
    that tidal friction is thought to cause. The Sun's tide takes the rest, and is not worked out here.
    """
    grown = _day * slowing / _spin * _century
    return agrees(day_change, grown, within=exact("0.25") * day_change)


@theorem
def the_moon_goes_away_by_3_8_centimetres_a_year():
    """NASA says 3.8; the laser ranging of the DE430 fit gives 3.808."""
    return agrees(retreat, quantity("3.8 cm/yr"), within=quantity("1 mm/yr"))


@theorem
def the_retreat_slows_the_day_by_about_two_milliseconds_a_century():
    """2.1 ms from the angular momentum alone, against 2.3 ms from tides; not twice or half that."""
    grown = _day * _slowing / _spin * _century
    return (
        spin_pays_for_the_retreat(_tides, _slowing)
        and quantity("2.0 ms") < grown < quantity("2.2 ms")
        and not spin_pays_for_the_retreat(_tides, 2 * _slowing)
        and not spin_pays_for_the_retreat(_tides, _slowing / 2)
    )


@theorem
def eclipses_show_less_slowing_than_the_tides_because_the_land_is_rising():
    """The day grew by 1.78 ms a century since 720 BC, not 2.1: ground freed of ice still rebounds."""
    return _day * _slowing / _spin * _century > _seen


@theorem
def kepler_gives_the_month_to_a_third_of_a_percent():
    """With both pulls, 27.285 days against 27.3217. The Sun pulls at the Moon too, left out here."""
    month = _orbits.orbit_period(moon_distance, earth_pull + moon_pull)
    return abs(month / quantity("27.3217 day") - 1) < exact("0.003")


# ---- Locked rotation.


@law
def keeps_step_with_its_orbit(rotation, orbit, turns, orbits):
    """Tides slow a body's spin until it turns a whole number of times in a whole number of orbits.

    The Moon turns once for each orbit; Mercury, on an eccentric orbit, three times in two.
    """
    return agrees(turns * rotation, orbits * orbit)


@theorem
def the_moon_turns_once_in_each_orbit():
    """NASA: 655.720 hours to turn, and 27.3217 days to circle the Earth."""
    sheet = _NASA + "moonfact.html"
    turn, orbit = measured("655.720(1) h", sheet), measured("27.3217(1) day", sheet)
    return keeps_step_with_its_orbit(turn, orbit, 1, 1) and not keeps_step_with_its_orbit(
        turn, orbit, 2, 1
    )


@theorem
def mercury_turns_three_times_in_two_orbits_and_the_earth_does_not_keep_step():
    mercury = _NASA + "mercuryfact.html"
    spin, year = measured("1407.6(1) h", mercury), measured("87.969(1) day", mercury)
    earth_turn, earth_year = (
        measured("23.9345(1) h", _NASA + "earthfact.html"),
        measured("365.256(1) day", _NASA + "earthfact.html"),
    )
    return (
        keeps_step_with_its_orbit(spin, year, 3, 2)
        and not keeps_step_with_its_orbit(spin, year, 1, 1)
        and not keeps_step_with_its_orbit(earth_turn, earth_year, 1, 1)
    )
