"""Tides, and the places where pulls cancel: a body is stretched by the difference of two pulls.

The near side of a body is pulled harder than its middle, and the far side softer, so it is
stretched along the line to whatever pulls it. This gives two tides a day, a limit inside which a
loose moon is torn apart (Roche), and the Moon's slow retreat, which slows the Earth. The same
pulls, with the push of a turning frame, balance at five points (Lagrange). It is Newton's gravity.
"""

from chemlean import *
from chemlean.units import middle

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
# The memo lists "Dissipation da/dt 38.08+-0.04 mm/yr", derived from its fit to lunar laser ranging.
retreat = measured("38.08(4) mm/yr", _JPL + ", Dissipation da/dt, 38.08+-0.04 mm/yr")
# One unit in the last digit, as NASA gives no allowance (the WGS 84 value, fixed by definition).
earth_radius = measured("6378.137(1) km", _NASA + "earthfact.html, equatorial radius")
_sidereal_day = measured("23.9345(1) h", _NASA + "earthfact.html, sidereal rotation period")
_moon_radius = measured("1737.4(1) km", _NASA + "moonfact.html, volumetric mean radius")
# Io, as a test case for the reduction below; a bound on a small difference would swamp it.
_io_distance = measured("421800(100) km", _NASA + "joviansatfact.html, Io semi-major axis")
_io_radius = measured("1821.5(1) km", _NASA + "joviansatfact.html, Io radius")
_revolution = measured("27.3217(1) day", _NASA + "moonfact.html, revolution period")
saturn_radius = measured("60268(1) km", _NASA + "saturnfact.html, equatorial radius")
saturn_density = measured("687(1) kg m^-3", _NASA + "saturnfact.html, mean density")
ice_density = measured("916.7(1) kg m^-3", "CRC Handbook, quoted at en.wikipedia.org/wiki/Ice")
_au, _u = quantity("1 au"), quantity("1 m^3 s^-2")
_m, _g, _rho = quantity("1 m"), quantity("1 m s^-2"), quantity("1 kg m^-3")


def _need_positive(unit, **named):
    """Refuse a length, pull, or density that is zero or negative, or in the wrong unit."""
    for name, value in named.items():
        if not value > 0 * unit:
            raise ChemError(f"the {name.replace('_', ' ')} must be above zero: it is {value}")


def _far_enough(pull, distance, radius):
    """The pull and radius are above zero, and the body is at least 20 times its radius away."""
    return pull > 0 * _u and radius > 0 * _m and distance >= 20 * radius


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
        (earth.pull, moon_distance, middle(_moon_radius)),
        (_orbits.jupiter.pull, middle(_io_distance), middle(_io_radius)),
        (earth.pull, 20 * middle(earth_radius), middle(earth_radius)),
    ],
    within=exact("0.01"),
)
def tidal_stretch(pull, distance, radius):
    """How much harder the near side of a body is pulled than its far side, per kilogram.

    It grows with the radius and falls as the cube of the distance, so a near body matters far
    more than a heavy far one. Approximate: it leaves out a share of 2 (radius / distance)^2.
    """
    return 4 * pull * radius / distance**3


def equilibrium_range(pull, distance, radius, gravity):
    """The height from the lowest to the highest sea, if water followed the pull at once.

    The sea rises under the body by pull R^2 / (g d^3) and sinks half as far round the sides.
    """
    _need_positive(_u, pull=pull)
    _need_positive(_m, distance=distance, radius=radius)
    _need_positive(_g, gravity=gravity)
    return 3 * pull * radius**2 / (2 * gravity * distance**3)


def _body_is_far(height, pull, distance, radius, gravity):
    """The gravity is above zero, and the body is at least 20 times the radius it pulls away."""
    return gravity > 0 * _g and _far_enough(pull, distance, radius)


@law(when=_body_is_far)
def equilibrium_tide(height, pull, distance, radius, gravity):
    """The sea settles where its slope balances the sideways part of the pull.

    That makes a bulge towards the body and another away from it: two high waters in a turn.
    This is the ideal sea, not a forecast: water cannot follow at once, and basins decide the
    real height. The twice-daily waves at the four stations used below are from 0.4 to 1.8 times
    the equatorial one of this ideal sea, so a measured height is never held to it.
    """
    return agrees(height, equilibrium_range(pull, distance, radius, gravity))


@theorem
def the_moon_stretches_the_earth_2_2_times_as_much_as_the_sun():
    """From measured pulls and distances, not a published ratio. With a square the Sun would win.

    In the sea it is not as clean: the Sun's wave is 0.18 to 0.56 of the Moon's at four mid-ocean
    stations (NOAA), as basins differ, so a factor of two in this ratio would not show there.
    """
    moon = tidal_stretch(moon_pull, moon_distance, earth_radius)
    ratio = moon / tidal_stretch(sun.pull, _au, earth_radius)
    squared = (moon_pull / sun.pull) * (_au / moon_distance) ** 2
    near = (earth.pull, 5 * earth_radius, earth_radius)
    return (
        exact("2.15") < ratio < exact("2.20")
        and squared < exact("0.01")
        and not tidal_stretch.applies(*near)
        and not tidal_stretch.applies(moon_pull, moon_distance, -earth_radius)
        and exact("0.07") < tidal_stretch.gap(*near) < exact("0.09")
    )


@theorem
def the_moon_would_raise_the_sea_by_half_a_metre_and_the_sun_by_a_quarter():
    """0.54 m and 0.25 m from lowest to highest, for an ideal sea.

    A Moon over the equator would make a twice-daily wave there of half the range: 0.27 m high,
    from the middle to the top. The M2 waves that NOAA lists at four mid-ocean stations (21, 28,
    19, and 9 degrees from the equator) are 0.12 to 0.47 m high, 0.4 to 1.8 times that. The Moon's
    real path, the latitude, and the basins are not worked out, so this shows the size and no more.
    """
    g = earth.pull / earth_radius**2
    moon = equilibrium_range(moon_pull, moon_distance, earth_radius, g)
    solar = equilibrium_range(sun.pull, _au, earth_radius, g)
    # M2 amplitudes in metres at Honolulu, Midway, Wake, and Kwajalein (NOAA 1612340, 1619910,
    # 1890000, 1820000), to one unit in the last digit.
    seen = [
        measured(a, _NOAA) * quantity("1 m")
        for a in ("0.171(1)", "0.119(1)", "0.277(1)", "0.467(1)")
    ]
    wave = moon / 2
    case = (moon_pull, moon_distance, earth_radius, g)
    return (
        quantity("0.53 m") < moon < quantity("0.55 m")
        and quantity("0.24 m") < solar < quantity("0.26 m")
        and all(exact("0.4") * wave < s < exact("1.8") * wave for s in seen)
        and not equilibrium_tide(2 * moon, *case)
        and not equilibrium_tide.applies(moon, moon_pull, 10 * earth_radius, earth_radius, g)
    )


@theorem
def high_water_comes_every_12_hours_25_minutes():
    """NOAA gives the M2 wave 28.984104 degrees an hour: twice the Earth's turn, less the Moon's."""
    day = 1 / (1 / _sidereal_day - 1 / _revolution)
    published = measured("28.984104(1)", _NOAA + "1612340/harcon.json")
    return agrees(720 / day * quantity("1 h"), published) and (
        quantity("12.42 h") < day / 2 < quantity("12.43 h")
    )


@theorem
def mechanics_pulls_at_the_near_and_far_side_give_the_same_stretch():
    """One kilogram at both points, pulled with `mechanics.gravity` and Newton's G."""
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
    _need_positive(_m, radius=radius)
    _need_positive(_rho, density=density, own_density=own_density)
    return radius * exp(log(2 * density / own_density) / 3)


def fluid_roche_limit(radius, density, own_density):
    """The same for a ball of fluid, which sags into a long egg. Roche's number is 2.44."""
    _need_positive(_m, radius=radius)
    _need_positive(_rho, density=density, own_density=own_density)
    return exact("2.44") * radius * exp(log(density / own_density) / 3)


@law
def rings_end_at_the_fluid_limit(edge, radius, density, own_density):
    """Loose pieces form a ring inside the fluid limit, and a moon outside it.

    Approximate: for pieces of solid ice, the main rings of Saturn end 2.4% beyond it. The 3% is
    set from that one case, so it is a bound on what Saturn shows and not an independent test.
    Real pieces are fluffier, which moves the limit outward. Small moons inside the
    rings are held by their strength, which this does not count.
    """
    _need_positive(_m, edge=edge)
    limit = fluid_roche_limit(radius, density, own_density)
    return abs(edge - limit) < exact("0.03") * edge


@theorem
def saturn_s_main_rings_end_where_ice_would_be_pulled_apart():
    """The A ring ends 136,780 km out (NASA); the fluid limit for ice is 133,500 km.

    A solid ball would hold to half that distance, where half the tidal stretch is its own
    surface gravity. Mimas, the first big moon, circles at 185,520 km: 1.5 times its own limit.
    """
    edge = measured("136780(10) km", _NASA + "satringfact.html, A ring outer edge")
    r, small, mimas = (
        saturn_radius,
        quantity("10 km"),
        measured("185520(10) km", _NASA + "saturniansatfact.html, Mimas semi-major axis"),
    )
    rigid = rigid_roche_limit(r, saturn_density, ice_density)
    planet_pull = _G * 4 * pi / 3 * saturn_density * r**3
    own = _G * 4 * pi / 3 * ice_density * small**3
    own_limit = fluid_roche_limit(
        r,
        saturn_density,
        measured("1150(10) kg m^-3", _NASA + "saturniansatfact.html, Mimas density"),
    )
    return (
        rings_end_at_the_fluid_limit(edge, r, saturn_density, ice_density)
        and not rings_end_at_the_fluid_limit(rigid, r, saturn_density, ice_density)
        and exact("0.48") * edge < rigid < exact("0.53") * edge
        and agrees(tidal_stretch(planet_pull, rigid, small) / 2, own / small**2)
        and exact("1.4") * own_limit < mimas
        and not rings_end_at_the_fluid_limit(mimas, r, saturn_density, ice_density)
    )


# ---- Lagrange points: where the pulls and the turning of the frame cancel.

L1, L2 = 1, 2


def _bisect(distance, pull_a, pull_b, point):
    """Find where the net pull on the line through both bodies vanishes, halving a gap 60 times.

    Works in units of the separation and in exact fractions. Gives the distance from the second
    body, for the point on the near side (L1) or on the far side (L2).
    """
    share = pull_b / (pull_a + pull_b)
    if share.error != 0:
        raise ChemError("bisection needs exact pulls: write them with quantity, not measured")
    share, tiny = share.value, exact(1) / 2**40
    low, high = (tiny, 1 - tiny) if point == L1 else (1 + tiny, exact(2))
    for _ in range(60):
        x = (low + high) / 2
        far = share / (1 - x) ** 2 if point == L1 else -share / (x - 1) ** 2
        if -(1 - share) / x**2 + far + (x - share) < 0:
            low = x
        else:
            high = x
    x = (low + high) / 2
    return distance * (1 - x if point == L1 else x - 1)


def _small_second_mass(distance, pull_a, pull_b, point):
    """The distance is above zero, and the second weighs under a ten-thousandth of the first."""
    return point in (L1, L2) and distance > 0 * _m and pull_b > 0 * _u and pull_a > 10000 * pull_b


@reduction(
    of=_bisect,
    when=_small_second_mass,
    tried=[
        (_au, sun.pull, earth.pull, L1),
        (_au, sun.pull, earth.pull, L2),
        (_au, sun.pull, earth.pull / 10, L1),
        (quantity("1 km"), 10000 * _u, exact("0.9") * _u, L2),
        (quantity("1 m"), 10**8 * _u, _u, L1),
    ],
    within=exact("0.012"),
)
def hill_distance(distance, pull_a, pull_b, point):
    """How far from a small body the pulls cancel on the line through it and the big one.

    The same for both points, to first order: (small / (3 big))^(1/3) of the separation.
    Approximate: the next term makes L1 shorter and L2 longer by a third of that share. At the
    edge of the range, a ten-thousandth, the gap is 1.1% for both points, under the 1.2% allowed.
    """
    return distance * exp(log(pull_b / (3 * pull_a)) / 3)


def net_pull(place, distance, pull_a, pull_b):
    """The pull per kilogram on a body at rest in the frame that turns with two others.

    The first body sits at (-share, 0) and the second at (1 - share, 0), in units of `distance`,
    so that the middle of their mass is the origin; `place` is a pair of lengths.
    """
    _need_positive(_m, distance=distance)
    _need_positive(_u, pull_a=pull_a, pull_b=pull_b)
    try:
        x, y = place
    except (TypeError, ValueError):
        raise ChemError("the place must be a pair of lengths, (x, y)") from None
    share = pull_b / (pull_a + pull_b)
    one, two = x + share * distance, x - (1 - share) * distance
    a = pull_a / sqrt(one**2 + y**2) ** 3
    b = pull_b / sqrt(two**2 + y**2) ** 3
    turn = (pull_a + pull_b) / distance**3
    return (turn * x - a * one - b * two, turn * y - (a + b) * y)


def triangle_point(distance, pull_a, pull_b, side):
    """The point that makes an equal triangle with both bodies, on side +1 (L4) or -1 (L5)."""
    _need_positive(_m, distance=distance)
    _need_positive(_u, pull_a=pull_a, pull_b=pull_b)
    share = pull_b / (pull_a + pull_b)
    return ((exact("1/2") - share) * distance, side * sqrt(3) / 2 * distance)


@law
def point_of_rest(net, pull, distance):
    """A body that sits still in the turning frame has no net pull on it there.

    "No pull" means under a billionth of the pull of a body of weight `pull`, at `distance`.
    """
    _need_positive(_m, distance=distance)
    _need_positive(_u, pull=pull)
    return all(abs(part) < pull / distance**2 * exact("1e-9") for part in net)


def _wandering_near_l4(pull_a, pull_b, turns, per_turn=120):
    """Set a speck 0.1% off L4, moving with the frame, and follow it for some turns.

    Two bodies circle each other and the speck is a third, a trillionth of the second one's mass.
    Gives the largest share of the separation by which its distance to either body strays from it.
    """
    size, both = quantity("1 m"), pull_a + pull_b
    rate, share, still = sqrt(both / size**3), pull_b / both, 0 * size
    x, y = triangle_point(size, pull_a, pull_b, 1)
    circle = [(-share * size, -share), ((1 - share) * size, 1 - share)]
    bodies = [
        _bodies.body(m, (a, still), (still * rate, b * size * rate))
        for m, (a, b) in zip((pull_a, pull_b), circle, strict=True)
    ]
    bodies.append(_bodies.body(pull_b / 10**12, (x + size / 1000, y), (-rate * y, rate * x)))
    path = _bodies.follow(bodies, _bodies.gravity(1), 2 * pi / rate / per_turn)
    worst = exact(0)
    for _ in range(turns * per_turn):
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
    _need_positive(_u, pull_a=pull_a, pull_b=pull_b)
    return stays == (27 * pull_a * pull_b < (pull_a + pull_b) ** 2)


@theorem
def nasa_puts_the_sun_earth_points_one_and_a_half_million_kilometres_out():
    """NASA says 1.5 million km for L1 (SOHO) and L2 (Webb). The search gives 1.4916 and 1.5015.

    A cube root of the masses gets there; a square root would give a tenth of it. For the Moon
    of the Earth the formula is outside its range, and 6% off: 61,500 km against 58,000 km. The
    Moon case takes the middle of the ratio of the two measured pulls, because the search needs
    exact ones; that ratio is known to about a part in 1e8, far under the 6%.
    """
    # "1.5 million kilometers", rounded to two digits, so the true value is within half a unit
    # (0.05e9 m) of it. The bound of 0.06e9 m, three times 0.02e9, covers that.
    hill = hill_distance(_au, sun.pull, earth.pull, L1)
    said = measured("1.50(2)e9 m", "NASA Webb, https://webb.nasa.gov/content/about/orbit.html")
    near, far = (hill_distance.raw(_au, sun.pull, earth.pull, p) for p in (L1, L2))
    wrong = _au * sqrt(earth.pull / (3 * sun.pull))
    moon = (moon_distance, middle(earth_pull / moon_pull) * _u, _u, L1)
    return (
        quantity("1.49e9 m") < near < quantity("1.493e9 m") < far < quantity("1.503e9 m")
        and all(agrees(x, said) for x in (near, far, hill))
        and 5 * wrong < said
        and not hill_distance.applies(*moon)
        and exact("0.05") < hill_distance.gap(*moon) < exact("0.07")
    )


@theorem
def the_points_found_by_halving_are_where_the_vector_pull_vanishes():
    """`net_pull` works with vectors in the plane. A point 1% off feels a net pull."""
    share = earth.pull / (sun.pull + earth.pull)

    def rests(shift):
        place = ((1 + shift - share) * _au, 0 * _au)
        return point_of_rest(net_pull(place, _au, sun.pull, earth.pull), sun.pull, _au)

    near = hill_distance.raw(_au, sun.pull, earth.pull, L1) / _au
    far = hill_distance.raw(_au, sun.pull, earth.pull, L2) / _au
    return rests(-near) and rests(far) and not rests(-exact("0.99") * near) and not rests(-1 / 100)


@theorem
def l4_and_l5_make_equal_triangles_with_both_bodies():
    """Both distances equal the separation and the net pull vanishes, for any two masses."""
    pairs = [(sun.pull, earth.pull), (sun.pull, _orbits.jupiter.pull), (10 * _u, 3 * _u), (_u, _u)]
    return all(
        agrees(sqrt((x + share * _au) ** 2 + y**2), _au)
        and agrees(sqrt((x - (1 - share) * _au) ** 2 + y**2), _au)
        and point_of_rest(net_pull((x, y), _au, a, b), a, _au)
        and not point_of_rest(net_pull((x, y + _au / 100), _au, a, b), a, _au)
        for a, b in pairs
        for side in (1, -1)
        for share in [b / (a + b)]
        for x, y in [triangle_point(_au, a, b, side)]
    )


@theorem
def a_speck_near_l4_follows_the_rule_of_routh():
    """Six turns, 0.1% off L4. For the Sun and Jupiter, the Earth and Moon, and 30 to 1 it strays
    under 4%; at 20 and 10 to 1 it leaves. Jupiter's trojans are such specks, seen 60 degrees
    ahead of and behind the planet (Wikipedia, Jupiter trojan). The edge is at (25 + sqrt(621)) / 2
    = 24.9599 to 1, where 27 m1 m2 = (m1 + m2)^2.

    The path is stepped, 120 steps a turn, and its bounds do not cover the steps. With 4 times as
    many steps the largest strays are 1.79%, 0.73%, and 0.98% instead of 1.79%, 0.85%, and 1.06%,
    and the two that leave stay beyond 50%. The Earth and Moon pull is the middle of a measured one.
    """
    moon = middle(moon_pull)
    stable = [(sun.pull, _orbits.jupiter.pull), (earth.pull, moon), (30 * _u, _u)]
    cases = [
        (a, b, _wandering_near_l4(a, b, 6)) for a, b in [*stable, (20 * _u, _u), (10 * _u, _u)]
    ]
    edge = (25 + sqrt(621)) / 2
    return (
        all(triangle_points_hold(worst < exact("0.1"), a, b) for a, b, worst in cases)
        and max(worst for *_, worst in cases[:3]) < exact("0.04")
        and min(worst for *_, worst in cases[3:]) > exact("0.5")
        and agrees(27 * edge, (edge + 1) ** 2)
        and not triangle_points_hold(True, 10 * _u, _u)
        and not triangle_points_hold(False, 100 * _u, _u)
    )


# ---- The Moon's retreat takes the Earth's spin, and its rotation is locked.


def spin_slowing(retreat_, distance, pull_planet, pull_moon, inertia, radius):
    """How fast the planet's turning slows, if its spin pays for the Moon's retreat.

    The Moon's angular momentum is m sqrt(G M a), and the planet's is I times its spin; Newton's G
    cancels from their sum. `inertia` is I as a share of mass times radius squared.
    """
    _need_positive(_m, distance=distance, radius=radius)
    _need_positive(_u, pull_planet=pull_planet, pull_moon=pull_moon)
    _need_positive(quantity("1"), inertia=inertia)
    both = pull_planet + pull_moon
    lost = pull_moon / both * sqrt(both * distance) / (2 * distance) * retreat_
    return lost / (inertia * radius**2)


_spin, _day, _century = 2 * pi / _sidereal_day, quantity("86400 s"), 100 * quantity("1 yr")
_slowing = spin_slowing(
    retreat,
    moon_distance,
    earth_pull,
    moon_pull,
    measured("0.3308(1)", _NASA + "earthfact.html, moment of inertia I/MR^2"),
    earth_radius,
)


@law
def spin_pays_for_the_retreat(day_change, slowing):
    """What the Moon's orbit gains, the Earth's turning loses, so the day grows.

    Approximate: the Moon's part is 75% to 100% of the whole. The retreat alone makes the day
    grow by 2.09 ms a century, 9% less than the 2.3 ms that tidal friction is calculated to cause.
    The Sun's tide slows the Earth without moving the Moon, so it is the part that is missing. Its
    torque goes as the square of its wave, and the Sun's wave is 0.46 of the Moon's, so it may add
    21% (0.46 squared, by the ideal sea; not worked out here).
    """
    grown = _day * slowing / _spin * _century
    return exact("3/4") * day_change < grown < day_change


@theorem
def the_moon_goes_away_by_3_8_centimetres_a_year_and_slows_the_day_by_2_ms_a_century():
    """NASA says 3.8 cm; the DE430 fit gives 3.808. The angular momentum alone gives 2.09 ms a
    century, against 2.3 ms calculated for tidal friction. Eclipses and occultations show only
    1.78 ms; the paper blames post-glacial rebound and coupling of the core and mantle, which
    this does not work out. Neither a retreat twice as fast nor half as fast fits the 2.3 ms.
    """
    # Calculated by the paper, not measured: "the calculated change is +2.3+-0.1 ms/cy".
    # The +-0.1 is not used.
    tides = quantity("2.3 ms")
    seen = measured("1.78(3) ms", _STEPHENSON + ", average rate of change of the day, ms/cy")
    grown = _day * _slowing / _spin * _century
    return (
        agrees(retreat, measured("3.8(1) cm/yr", _NASA + "moonfact.html, recession rate"))
        and spin_pays_for_the_retreat(tides, _slowing)
        and quantity("2.0 ms") < grown < quantity("2.2 ms")
        and grown > seen
        and not spin_pays_for_the_retreat(tides, 2 * _slowing)
        and not spin_pays_for_the_retreat(tides, _slowing / 2)
    )


@law
def keeps_step_with_its_orbit(rotation, orbit, turns, orbits):
    """Tides slow a body's spin until it turns a whole number of times in a whole number of orbits.

    The Moon turns once for each orbit; Mercury, on an eccentric orbit, three times in two.
    """
    return agrees(turns * rotation, orbits * orbit)


@theorem
def the_moon_turns_once_per_orbit_and_mercury_three_times_in_two():
    """NASA: the Moon takes 655.720 h to turn and 27.3217 days to circle; Mercury 1407.6 h and
    87.969 days. The Earth, at 23.9345 h and 365.256 days, keeps no step.
    """
    moon, mercury, home = (_NASA + n + "fact.html" for n in ("moon", "mercury", "earth"))
    turn, orbit = measured("655.720(1) h", moon), measured("27.3217(1) day", moon)
    spin, year = measured("1407.6(1) h", mercury), measured("87.969(1) day", mercury)
    day, circuit = measured("23.9345(1) h", home), measured("365.256(1) day", home)
    return (
        keeps_step_with_its_orbit(turn, orbit, 1, 1)
        and not keeps_step_with_its_orbit(turn, orbit, 2, 1)
        and keeps_step_with_its_orbit(spin, year, 3, 2)
        and not keeps_step_with_its_orbit(spin, year, 1, 1)
        and not keeps_step_with_its_orbit(day, circuit, 1, 1)
    )
