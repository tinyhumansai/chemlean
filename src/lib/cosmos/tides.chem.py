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
_ICE = "CRC Handbook, as quoted at https://en.wikipedia.org/wiki/Ice"

sun, earth = _orbits.sun, _orbits.earth
moon_pull = measured("4902.80007(14) km^3 s^-2", _JPL)
moon_distance = measured("384399(1) km", _JPL + ", semimajor axis 384399.014 km")
retreat = measured("38.08(19) mm/yr", _JPL + ", da/dt 38.08 mm/yr, with its own 0.19 allowance")
earth_radius = quantity("6378.137 km")  # equatorial, NASA Earth fact sheet
saturn_radius = measured("60268(1) km", _NASA + "saturnfact.html, equatorial radius at 1 bar")
saturn_density = measured("687(1) kg m^-3", _NASA + "saturnfact.html, mean density")
ice_density = measured("916.7(1) kg m^-3", _ICE)
_au = quantity("1 au")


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
    return tidal_stretch(pull_a, distance_a, earth_radius) / tidal_stretch(
        pull_b, distance_b, earth_radius
    )


def equilibrium_range(pull, distance, radius, gravity):
    """The height from the lowest to the highest sea, if water followed the pull at once.

    The sea rises under the body by pull R^2 / (g d^3) and sinks half as far round the sides.
    """
    return 3 * pull * radius**2 / (2 * gravity * distance**3)


def _tide_is_slow_and_far(height, pull, distance, radius, gravity):
    """The body is at least 20 times the radius of the sphere it pulls away."""
    return _far_enough(pull, distance, radius)


@law(when=_tide_is_slow_and_far)
def equilibrium_tide(height, pull, distance, radius, gravity):
    """The sea settles where its slope balances the sideways part of the pull.

    That makes a bulge towards the body and another away from it: two high waters in a turn.
    Approximate: water cannot follow at once, and basins decide the real height (the open sea is
    from 0.4 to 1.7 times as high at the four stations used below).
    """
    return agrees(height, equilibrium_range(pull, distance, radius, gravity))


def lunar_day():
    """The time from one moonrise to the next: the Earth turns once more than the Moon does."""
    return 1 / (1 / quantity("23.9345 h") - 1 / quantity("27.3217 day"))


_g = earth.pull / earth_radius**2
_sun_range = equilibrium_range(sun.pull, _au, earth_radius, _g)
_moon_range = equilibrium_range(moon_pull, moon_distance, earth_radius, _g)


@theorem
def a_difference_of_pulls_is_a_cube_law_for_far_bodies():
    return tidal_stretch.applies(moon_pull, moon_distance, earth_radius) and not (
        tidal_stretch.applies(earth.pull, 5 * earth_radius, earth_radius)
    )


@theorem
def five_radii_away_the_formula_is_off_by_a_twelfth():
    """It leaves out 2 (1/5)^2 = 8%: this is why the range stops at 20 radii."""
    gap = tidal_stretch.gap(earth.pull, 5 * earth_radius, earth_radius)
    return exact("0.07") < gap < exact("0.09")


@theorem
def the_moon_stretches_the_earth_2_2_times_as_much_as_the_sun():
    """From measured pulls and distances, and not from a published ratio. The cube matters:

    with a square the Sun would win, by a factor of 1/100.
    """
    ratio = tide_ratio(moon_pull, moon_distance, sun.pull, _au)
    squared = (moon_pull / sun.pull) * (_au / moon_distance) ** 2
    return exact("2.15") < ratio < exact("2.20") and squared < exact("0.01")


@theorem
def mid_ocean_stations_see_the_sun_at_a_fifth_to_a_half_of_the_moon():
    """The wave of the Sun (S2) over that of the Moon (M2), at Honolulu, Midway, Wake, Kwajalein.

    The pulls say 1 / 2.18 = 0.46. Basins make each ratio different (0.18 to 0.56), so this
    checks the size of the ratio, and not the 5% that settles it. A factor of two would not show.
    """
    seen = [
        measured(s, _NOAA + id + "/harcon.json") / measured(m, _NOAA + id + "/harcon.json")
        for id, s, m in (
            ("1612340", "0.056(1)", "0.171(1)"),
            ("1619910", "0.021(1)", "0.119(1)"),
            ("1890000", "0.141(1)", "0.277(1)"),
            ("1820000", "0.262(1)", "0.467(1)"),
        )
    ]
    share = 1 / tide_ratio(moon_pull, moon_distance, sun.pull, _au)
    return all(exact("0.1") < r < exact("0.7") for r in seen) and exact("0.45") < share < exact(
        "0.47"
    )


@theorem
def the_moon_would_raise_the_sea_by_half_a_metre_and_the_sun_by_a_quarter():
    """0.54 m and 0.25 m from lowest to highest. At the equator the twice-daily M2 wave is half of the first, 0.27 m; the sea has 0.12 to 0.47 m."""
    m2 = _moon_range / 2
    stations = [
        measured(a, _NOAA + "harcon.json") * quantity("1 m")
        for a in ("0.171(1)", "0.119(1)", "0.277(1)", "0.467(1)")
    ]
    return (
        quantity("0.53 m") < _moon_range < quantity("0.55 m")
        and quantity("0.24 m") < _sun_range < quantity("0.26 m")
        and all(m2 / 3 < s < 2 * m2 for s in stations)
        and equilibrium_tide(_moon_range, moon_pull, moon_distance, earth_radius, _g)
    )


@theorem
def twice_the_height_is_not_the_equilibrium_tide():
    wrong = 2 * _moon_range
    return not equilibrium_tide(wrong, moon_pull, moon_distance, earth_radius, _g)


@theorem
def the_equilibrium_tide_is_not_covered_for_a_close_body():
    return not equilibrium_tide.applies(_moon_range, moon_pull, 10 * earth_radius, earth_radius, _g)


@theorem
def high_water_comes_every_12_hours_25_minutes():
    """NOAA gives the M2 wave 28.984104 degrees per hour: twice the Earth's turn, less the Moon's."""
    speed = 2 * 360 / lunar_day() * quantity("1 h")
    published = measured("28.984104(1)", _NOAA + "1612340/harcon.json")
    return abs(speed - published) < exact("0.0001") and quantity(
        "12.42 h"
    ) < lunar_day() / 2 < quantity("12.43 h")


@theorem
def the_pull_of_a_near_and_far_bulge_are_about_equal():
    """Two bulges: the near side beats the middle by 1.05 times what the middle beats the far side."""
    d, r, p = moon_distance, earth_radius, moon_pull
    over = p / (d - r) ** 2 - p / d**2
    under = p / d**2 - p / (d + r) ** 2
    return over > under and exact("1.04") < over / under < exact("1.06")


@theorem
def pulls_from_mechanics_give_the_same_stretch():
    """One kilogram at the near and far points, pulled with `mechanics.gravity` and Newton's G."""
    mass_ = moon_pull / _G
    near = _mechanics.gravity(mass_, quantity("1 kg"), moon_distance - earth_radius)
    far = _mechanics.gravity(mass_, quantity("1 kg"), moon_distance + earth_radius)
    return agrees(
        (near - far) / quantity("1 kg"), tidal_stretch(moon_pull, moon_distance, earth_radius)
    )


# ---- Roche: torn apart by the difference of two pulls.


def rigid_roche_limit(radius, density, own_density):
    """Closest a solid ball can circle, held by its own gravity alone.

    Where half the tidal stretch across it equals the pull at its own surface, d^3 = 2 (density /
    own_density) radius^3.
    """
    return radius * exp(log(2 * density / own_density) / 3)


def fluid_roche_limit(radius, density, own_density):
    """The same for a ball of fluid, which sags into a long egg. Roche's number is 2.44."""
    return exact("2.44") * radius * exp(log(density / own_density) / 3)


@theorem
def at_the_solid_limit_half_the_stretch_is_the_ball_s_own_gravity():
    r, small = saturn_radius, quantity("10 km")
    d = rigid_roche_limit(r, saturn_density, ice_density)
    planet_pull = _G * 4 * pi / 3 * saturn_density * r**3
    own = _G * 4 * pi / 3 * ice_density * small**3
    return agrees(tidal_stretch(planet_pull, d, small) / 2, own / small**2)


@law
def rings_end_at_the_fluid_limit(edge, radius, density, own_density):
    """Loose pieces form a ring inside the fluid limit, and a moon outside it.

    Approximate: for pieces of solid ice, the main rings of Saturn end 2.4% beyond it, so this
    holds to 3%. Real pieces are fluffier, which moves the limit outward. Small moons inside the
    rings are held by their strength, which this does not count.
    """
    limit = fluid_roche_limit(radius, density, own_density)
    return abs(edge - limit) < exact("0.03") * edge


_A_EDGE = measured("136780(10) km", _NASA + "satringfact.html, A outer edge")


@theorem
def saturn_s_main_rings_end_where_ice_would_be_pulled_apart():
    """The A ring ends 136,780 km out (NASA); the fluid limit for ice is 133,500 km."""
    return rings_end_at_the_fluid_limit(_A_EDGE, saturn_radius, saturn_density, ice_density)


@theorem
def a_solid_ball_would_have_to_come_much_closer():
    rigid = rigid_roche_limit(saturn_radius, saturn_density, ice_density)
    return not rings_end_at_the_fluid_limit(rigid, saturn_radius, saturn_density, ice_density) and (
        exact("0.48") * _A_EDGE < rigid < exact("0.53") * _A_EDGE
    )


@theorem
def the_big_moons_circle_far_outside_their_own_limit():
    """Mimas, Enceladus and Tethys, at 185,520, 238,020 and 294,660 km, with their own densities."""
    moons = (("1150(5)", "185.52e6 m"), ("1610(5)", "238.02e6 m"), ("985(5)", "294.66e6 m"))
    return all(
        fluid_roche_limit(
            saturn_radius,
            saturn_density,
            measured(rho + " kg m^-3", _NASA + "saturniansatfact.html"),
        )
        * exact("1.2")
        < quantity(a)
        for rho, a in moons
    ) and not rings_end_at_the_fluid_limit(
        quantity("185.52e6 m"), saturn_radius, saturn_density, ice_density
    )


# ---- Lagrange points: where the pulls and the turning of the frame cancel.

L1, L2 = 1, 2


def _exact_share(pull_a, pull_b):
    """The second body's share of both pulls, as an exact fraction."""
    share = pull_b / (pull_a + pull_b)
    if share.error != 0:
        raise ChemError("the points are found by bisection with exact pulls; round the pulls first")
    return share.value


def _push_on_the_line(x, share, point):
    """The net pull along the line, with distances in units of the separation, at x from the first body."""
    near = -(1 - share) / x**2
    far = share / (1 - x) ** 2 if point == L1 else -share / (x - 1) ** 2
    return near + far + (x - share)


def _bisect(distance, pull_a, pull_b, point):
    """Find where the net pull on the line vanishes, by halving the gap 60 times, in exact fractions.

    Gives the distance from the second body, for the point on the near side (L1) or the far side (L2).
    """
    share = _exact_share(pull_a, pull_b)
    tiny = exact(1) / 2**40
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
        (quantity("1 km"), exact(10000) * quantity("1 m^3 s^-2"), quantity("0.9 m^3 s^-2"), L2),
        (quantity("1 m"), exact(10**8) * quantity("1 m^3 s^-2"), quantity("1 m^3 s^-2"), L1),
    ],
    within=exact("0.012"),
)
def hill_distance(distance, pull_a, pull_b, point):
    """How far from a small body the pulls cancel on the line through it and the big one.

    The same distance for both points, to first order: (small / (3 big))^(1/3) of the separation.
    Approximate: the next term makes L1 shorter and L2 longer by a third of that share.
    """
    return distance * exp(log(pull_b / (3 * pull_a)) / 3)


def net_pull(place, distance, pull_a, pull_b):
    """The pull per kilogram on a body at rest in the frame that turns with two others.

    The big body sits at (-share, 0) and the small one at (1 - share, 0), in units of `distance`,
    so that the middle of their mass is at the origin; `place` is a pair of lengths.
    """
    share = pull_b / (pull_a + pull_b)
    turn = (pull_a + pull_b) / distance**3
    x, y = place
    one, two = x + share * distance, x - (1 - share) * distance
    a = pull_a / sqrt(one**2 + y**2) ** 3
    b = pull_b / sqrt(two**2 + y**2) ** 3
    return (turn * x - a * one - b * two, turn * y - (a + b) * y)


def triangle_point(distance, pull_a, pull_b, side):
    """The point that makes an equal triangle with both bodies, on side +1 (L4) or -1 (L5)."""
    share = pull_b / (pull_a + pull_b)
    return ((exact("1/2") - share) * distance, side * sqrt(3) / 2 * distance)


@law
def point_of_rest(net, scale):
    """A body that sits still in the turning frame has no net pull on it there."""
    return all(abs(part) < scale * exact("1e-9") for part in net)


def _stays_near_the_triangle_point(pull_a, pull_b, turns):
    """Set a speck 0.1% off L4 with the speed of the frame, follow it for some turns, and see how far it goes.

    Two bodies circle each other, and the speck is a third that weighs a trillionth of the second.
    Gives the largest share of the separation by which its distance to either body differs from it.
    """
    size, both = quantity("1 m"), pull_a + pull_b
    rate = sqrt(both / size**3)
    share = pull_b / both
    x, y = triangle_point(size, pull_a, pull_b, 1)
    x = x + size / 1000
    bodies = [
        _bodies.body(pull_a, (-share * size, 0 * size), (0 * size * rate, -share * size * rate)),
        _bodies.body(
            pull_b, ((1 - share) * size, 0 * size), (0 * size * rate, (1 - share) * size * rate)
        ),
        _bodies.body(pull_b / 10**12, (x, y), (-rate * y, rate * x)),
    ]
    steps = 120
    path = _bodies.follow(bodies, _bodies.gravity(1), 2 * pi / rate / steps)
    worst = exact(0)
    for _ in range(turns * steps):
        one, two, speck = next(path)
        for other in (one, two):
            gap = sqrt(sum((a - b) ** 2 for a, b in zip(speck.place, other.place, strict=True)))
            off = _simulation.middle(abs(gap - size) / size).value
            if off > worst:
                worst = off
        if worst > exact("1/2"):
            break
    return worst


@law
def triangle_points_hold(stays, pull_a, pull_b):
    """A body near L4 or L5 stays near it exactly when the heavier mass is over 24.96 times the other.

    That is 27 times the product of the masses below the square of their sum (Routh, 1875).
    """
    return stays == (27 * pull_a * pull_b < (pull_a + pull_b) ** 2)


_u = quantity("1 m^3 s^-2")
_SUN_EARTH_L = measured(
    "1.50(2)e9 m", "NASA Webb, https://webb.nasa.gov/content/about/orbit.html: 1.5 million km"
)


@theorem
def the_formula_and_the_search_agree_for_a_planet_and_its_sun():
    """L1 and L2 of the Earth are 1.4916 and 1.5015 million km out. The formula has 1.4966 for both."""
    near = hill_distance.raw(_au, sun.pull, earth.pull, L1)
    far = hill_distance.raw(_au, sun.pull, earth.pull, L2)
    return (
        quantity("1.49e9 m")
        < near
        < quantity("1.493e9 m")
        < quantity("1.50e9 m")
        < far
        < quantity("1.503e9 m")
    )


@theorem
def nasa_puts_the_sun_earth_points_one_and_a_half_million_kilometres_out():
    """NASA says 1.5 million km for L1 (SOHO) and L2 (Webb). A cube root of the masses gets that, and a square root would not."""
    wrong = _au * sqrt(earth.pull / (3 * sun.pull))
    return (
        agrees(_SUN_EARTH_L, hill_distance(_au, sun.pull, earth.pull, L1))
        and agrees(_SUN_EARTH_L, hill_distance.raw(_au, sun.pull, earth.pull, L2))
        and agrees(_SUN_EARTH_L, hill_distance.raw(_au, sun.pull, earth.pull, L1))
        and wrong > 5 * _SUN_EARTH_L
    )


@theorem
def a_heavy_second_body_is_outside_the_cube_root_formula():
    """For the Moon of the Earth the formula says 61,500 km, and the search finds 58,000 km: 6% off."""
    case = (quantity("384399 km"), 81 * _u, _u, L1)
    gap = hill_distance.gap(*case)
    return not hill_distance.applies(*case) and exact("0.05") < gap < exact("0.07")


@theorem
def the_points_between_two_bodies_are_where_the_pulls_cancel():
    """Checked with a second function, that works with vectors in the plane."""
    far = quantity("1 au")
    spots = [
        (far - hill_distance.raw(far, sun.pull, earth.pull, L1), 0 * far),
        (far + hill_distance.raw(far, sun.pull, earth.pull, L2), 0 * far),
    ]
    share = earth.pull / (sun.pull + earth.pull)
    scale = sun.pull / far**2
    return all(
        point_of_rest(net_pull((x - share * far, y), far, sun.pull, earth.pull), scale)
        for x, y in spots
    )


@theorem
def a_point_that_is_not_a_lagrange_point_feels_a_net_pull():
    far = quantity("1 au")
    place = (far * exact("0.99") - earth.pull / (sun.pull + earth.pull) * far, 0 * far)
    return not point_of_rest(net_pull(place, far, sun.pull, earth.pull), sun.pull / far**2)


@theorem
def l4_and_l5_make_equal_triangles_with_both_bodies():
    """Distances to both bodies equal their separation, and the net pull vanishes, for any two masses."""
    far = quantity("1 au")
    pairs = [(sun.pull, earth.pull), (sun.pull, _orbits.jupiter.pull), (10 * _u, 3 * _u), (_u, _u)]
    return all(
        agrees(sqrt((x + share * far) ** 2 + y**2), far)
        and agrees(sqrt((x - (1 - share) * far) ** 2 + y**2), far)
        and point_of_rest(net_pull((x, y), far, a, b), a / far**2)
        for a, b in pairs
        for side in (1, -1)
        for share in [b / (a + b)]
        for x, y in [triangle_point(far, a, b, side)]
    )


@theorem
def a_point_off_the_triangle_feels_a_pull():
    far = quantity("1 au")
    x, y = triangle_point(far, sun.pull, earth.pull, 1)
    return not point_of_rest(
        net_pull((x, y + far / 100), far, sun.pull, earth.pull), sun.pull / far**2
    )


@theorem
def a_speck_near_the_triangle_of_the_sun_and_jupiter_stays_near_it():
    """Six turns, 0.1% off L4 and moving with the frame. It never strays more than 4%. Jupiter's trojans do this.

    Observed: asteroids librate 60 degrees ahead of and behind Jupiter (Wikipedia, Jupiter trojan).
    """
    worst = _stays_near_the_triangle_point(sun.pull, _orbits.jupiter.pull, 6)
    return worst < exact("0.04") and triangle_points_hold(
        worst < exact("0.1"), sun.pull, _orbits.jupiter.pull
    )


@theorem
def the_earth_and_moon_are_stable_too_and_thirty_to_one_is_close_to_the_edge():
    return all(
        triangle_points_hold(_stays_near_the_triangle_point(a, b, 6) < exact("0.1"), a, b)
        and _stays_near_the_triangle_point(a, b, 6) < exact("0.1")
        for a, b in ((earth.pull, quantity("4902.8 km^3 s^-2")), (30 * _u, _u))
    )


@theorem
def twenty_to_one_and_ten_to_one_are_unstable_and_the_speck_leaves():
    return all(
        triangle_points_hold(_stays_near_the_triangle_point(a, _u, 6) < exact("0.1"), a, _u)
        and _stays_near_the_triangle_point(a, _u, 6) > exact("0.5")
        for a in (20 * _u, 10 * _u)
    )


@theorem
def saying_that_ten_to_one_is_stable_is_false():
    return not triangle_points_hold(True, 10 * _u, _u) and not triangle_points_hold(
        False, 100 * _u, _u
    )


@theorem
def the_edge_of_stability_is_24_96_to_one():
    """The two bodies must differ by (25 + sqrt(621)) / 2 = 24.9599: 27 m1 m2 = (m1 + m2)^2 there."""
    edge = (25 + sqrt(621)) / 2
    return agrees(27 * edge, (edge + 1) ** 2) and exact("24.95") < edge < exact("24.97")


# ---- The Moon's retreat takes the Earth's spin.


def spin_slowing(retreat, distance, pull_planet, pull_moon, inertia, radius):
    """How fast the planet's turning slows, if the Moon's orbit gets all that it loses.

    The Moon's angular momentum is m sqrt(G M a) (with both pulls, to be exact), and the planet's
    is I times its spin. Their sum stays put; Newton's G cancels from the sum. `inertia` is the
    planet's moment of inertia as a share of mass times radius squared.
    """
    both = pull_planet + pull_moon
    return (
        pull_moon / both * sqrt(both * distance) / (2 * distance) * retreat / (inertia * radius**2)
    )


def day_grows_by(slowing, day, spin):
    """How much longer the day is a century later."""
    return day * slowing / spin * 100 * _YEAR


_spin = 2 * pi / quantity("23.9345 h")
_loss = spin_slowing(retreat, moon_distance, earth_pull, moon_pull, exact("0.3308"), earth_radius)
_tidal_day = measured(
    "2.3(1) ms", _STEPHENSON + ", rate of lod change from tidal friction, ms per century"
)
_seen_day = measured("1.78(3) ms", _STEPHENSON + ", average measured lod change, ms per century")


@law
def spin_pays_for_the_retreat(day_change, slowing):
    """What the Moon's orbit gains, the Earth's turning loses: it explains the slowing of the day.

    Approximate: from the retreat alone the day grows by 2.09 ms a century, 9% less than the
    2.3 ms that tidal friction is thought to cause. The Sun's tide takes the rest, and is not worked out here.
    """
    return agrees(
        day_change,
        day_grows_by(slowing, quantity("86400 s"), _spin),
        within=exact("0.25") * day_change,
    )


@theorem
def the_moon_goes_away_by_3_8_centimetres_a_year():
    """NASA says 3.8; the lunar laser ranging of JPL gives 3.808."""
    return agrees(retreat, quantity("3.8 cm/yr"), within=quantity("1 mm/yr"))


@theorem
def the_retreat_slows_the_day_by_about_two_milliseconds_a_century():
    """2.1 ms a century from the angular momentum alone, against 2.3 ms from the laser data and tides."""
    return spin_pays_for_the_retreat(_tidal_day, _loss) and quantity("2.0 ms") < day_grows_by(
        _loss, quantity("86400 s"), _spin
    ) < quantity("2.2 ms")


@theorem
def the_clock_of_eclipses_says_less_than_the_tides_because_of_the_rebound_of_the_ground():
    """The day grew by 1.78 ms a century since 720 BC, so the sea does not tell it all: the land rises since the ice age."""
    return day_grows_by(_loss, quantity("86400 s"), _spin) > _seen_day


@theorem
def a_retreat_twice_as_fast_would_not_fit():
    return not spin_pays_for_the_retreat(_tidal_day, 2 * _loss) and not spin_pays_for_the_retreat(
        _tidal_day, _loss / 2
    )


@theorem
def kepler_gives_the_month_to_a_third_of_a_percent():
    """With both pulls, 27.285 days against 27.3217: the Sun pulls at the Moon too, which this leaves out."""
    month = _orbits.orbit_period(moon_distance, earth_pull + moon_pull)
    return abs(month / quantity("27.3217 day") - 1) < exact("0.003")


# ---- Locked rotation.


@law
def keeps_step_with_its_orbit(rotation, orbit, turns, orbits):
    """Tides on a body slow its spin until it turns a whole number of times in a whole number of orbits.

    The Moon turns once for each orbit; Mercury, with an eccentric orbit, three times in two.
    """
    return agrees(turns * rotation, orbits * orbit)


@theorem
def the_moon_turns_once_in_each_orbit():
    """NASA: 655.720 hours to turn, and 27.3217 days to circle the Earth."""
    return keeps_step_with_its_orbit(
        measured("655.720(1) h", _NASA + "moonfact.html"),
        measured("27.3217(1) day", _NASA + "moonfact.html"),
        1,
        1,
    )


@theorem
def mercury_turns_three_times_in_two_orbits_and_the_earth_does_not_keep_step():
    mercury = (
        measured("1407.6(1) h", _NASA + "mercuryfact.html"),
        measured("87.969(1) day", _NASA + "mercuryfact.html"),
    )
    earth_turn = (
        measured("23.9345(1) h", _NASA + "earthfact.html"),
        measured("365.256(1) day", _NASA + "earthfact.html"),
    )
    return (
        keeps_step_with_its_orbit(*mercury, 3, 2)
        and not keeps_step_with_its_orbit(*mercury, 1, 1)
        and not keeps_step_with_its_orbit(*earth_turn, 1, 1)
    )
