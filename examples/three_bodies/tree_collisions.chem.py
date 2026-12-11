"""draft"""

from chemlean import *

_raw = use("interacting_bodies")

_g = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m, _m3 = unknown("m", "kg", above=0), unknown("m3", "kg", above=0)
_gap, _up, _low = unknown("s", "m", above=0), unknown("H", "m"), unknown("z", "m")
_vx, _vz, _vh = unknown("u", "m/s"), unknown("w", "m/s"), unknown("h", "m/s")
_tug = _g * _m * (_m + 4 * _m3)


def _flat_bodies():
    one = _raw.body(_m, [-_gap / 2, _low], [-_vx, _vz])
    two = _raw.body(_m, [_gap / 2, _low], [_vx, _vz])
    three = _raw.body(_m3, [0 * _gap, _low + _up], [0 * _vx, _vz + _vh])
    return one, two, three


@theorem
def the_gap_is_pulled_in():
    """s'' = -(2 G m / s^2 + G m3 s / d^3), d the distance of the third from each."""
    one, two, three = _flat_bodies()
    pull = _raw.gravity(_g)
    first = (pull(one, two)[0] + pull(one, three)[0]) / _m
    second = (pull(two, one)[0] + pull(two, three)[0]) / _m
    d = sqrt(_gap**2 / 4 + _up**2)
    gaps = [sqrt(_gap**2) >= _gap, sqrt(_gap**2) <= _gap]
    with given(d > 0):
        return show(second - first == -(2 * _g * _m / _gap**2 + _g * _m3 * _gap / d**3), using=gaps)


@theorem
def the_pull_is_at_least_that_of_the_pair():
    """So s'' <= -2 G m / s^2."""
    d = unknown("d", "m", above=0)
    third = _g * _m3 * _gap / d**3
    return show(-(2 * _g * _m / _gap**2 + third) <= -2 * _g * _m / _gap**2, using=[third >= 0])


@theorem
def the_energy_bounds_the_gap():
    """E + G m (m + 4 m3) / s >= 0 for any places and speeds with the mirror, in a plane."""
    one, two, three = _flat_bodies()
    every = 2 * _m + _m3
    d = sqrt(_gap**2 / 4 + _up**2)
    far = unknown("d", "m", above=0)
    with given(far**2 == _gap**2 / 4 + _up**2, 2 * far >= _gap):
        move = (
            _m * _m * (2 * _vx) ** 2 / (2 * every)
            + _m * _m3 * (_vx**2 + _vh**2) / (2 * every) * 2
        )
        energy = move - _g * _m * _m / _gap - 2 * _g * _m * _m3 / far
        return show(energy + _tug / _gap >= 0, using=[_vx**2 >= 0, _vh**2 >= 0, 2 * far >= _gap])


@theorem
def with_energy_below_zero_the_pull_has_a_floor():
    """If E < 0 and E + T/s >= 0, with T = G m (m + 4 m3), then 2 G m / s^2 >= 2 G m E^2 / T^2."""
    spare = unknown("-E", "kg m^2 s^-2", above=0)
    with given(_tug / _gap - spare >= 0):
        return show(
            2 * _g * _m / _gap**2 >= 2 * _g * _m * spare**2 / _tug**2,
            using=[_gap * spare <= _tug, _tug**2 >= (_gap * spare) ** 2],
        )


@theorem
def a_gap_that_bends_in_reaches_zero():
    """If s'' <= -k for ever, with k > 0, then s <= s0 + s0' t - k t^2 / 2."""
    clock, size, rate, bend = unknown("t"), unknown("s"), unknown("s'"), unknown("s''")
    first, pace, least = unknown("s0"), unknown("s0'"), unknown("k", above=0)
    return lasts(
        [(clock, 1), (size, rate), (rate, bend)],
        always=[clock > -1],
        never_falls=[
            clock >= 0,
            pace - least * clock - rate >= 0,
            first + pace * clock - least * clock**2 / 2 - size >= 0,
        ],
        throughout=[bend <= -least],
    )


@theorem
def that_bound_goes_below_zero():
    """At any time t above 1 with k t / 2 > s0 + |s0'|."""
    clock, first, pace = unknown("t"), unknown("s0", above=0), unknown("s0'")
    least, speed = unknown("k", above=0), unknown("|s0'|")
    with given(pace <= speed, speed >= 0, clock > 1, least * clock / 2 > first + speed):
        return show(
            first + pace * clock - least * clock**2 / 2 < 0,
            using=[
                pace * clock <= speed * clock,
                first * clock > first,
                clock * (least * clock / 2 - first - speed) > 0,
            ],
        )


@theorem
def a_small_enough_floor_is_given_by_a_formula():
    """E f^2 + T f < c^2/m for f = (c^2/m) / (2 (T + w)), where w^2 = E (c^2/m), E >= 0, T > 0, c != 0.

    So the floor `f` in `the_two_never_meet` can be written down, whatever the energy.
    """
    most, tug, twist = unknown("E or 0"), unknown("T", above=0), unknown("c^2/m", above=0)
    root = unknown("w", above=-1)
    with given(most >= 0, root >= 0, root**2 == most * twist):
        least = twist / (2 * (tug + root))
        return show(
            most * least**2 + tug * least < twist,
            using=[least * (tug + root) == twist / 2, root * least <= twist / 2, tug * least <= twist / 2],
        )


_a, _b, _c = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_side = unknown("a", "m", above=0)
_root3 = unknown("sqrt3", above=0)


@theorem
def an_equilateral_triangle_is_pulled_straight_at_its_centre():
    """Corners at (0, 0), (a, 0), (a/2, a sqrt3/2): each is pulled to the centre of mass by G M / a^3.

    M is the whole mass. So a(i) = -(G M / a^3) (x(i) - c), for every i and any three masses.
    """
    places = [[0 * _side, 0 * _side], [_side, 0 * _side], [_side / 2, _side * _root3 / 2]]
    masses = [_a, _b, _c]
    bodies = [_raw.body(m, p, [0 * _side / quantity("1 s")] * 2) for m, p in zip(masses, places, strict=True)]
    whole = _a + _b + _c
    pull = _raw.gravity(_g)
    centre = [sum(m * p[k] for m, p in zip(masses, places, strict=True)) / whole for k in range(2)]
    claims = []
    with given(_root3**2 == 3):
        roots = [
            sqrt(_side**2) == _side,
            sqrt(_side**2 / 4 + _side**2 * _root3**2 / 4) == _side,
        ]
        for one, place in zip(bodies, places, strict=True):
            others = [x for x in bodies if x is not one]
            force = [sum(pull(one, o)[k] for o in others) / one.mass for k in range(2)]
            want = [-_g * whole / _side**3 * (place[k] - centre[k]) for k in range(2)]
            claims += [show(f == w, using=roots) for f, w in zip(force, want, strict=True)]
    return all(claims)
