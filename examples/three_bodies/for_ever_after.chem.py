"""After the last step: what an answer says then is true at every later time.

A part of `for_ever.chem.py`, which says how the parts fit together. All of it is shown from the
gravity of the library, for any masses, places, and speeds in three directions. Nothing rests on
Lean, or on another program that does.

**One fact is open, and it is not here**: `a_motion_goes_on_from_each_state` is now shown in
`fact_one_step_exists`, from the bounds on gravity and the Picard guesses, up to one `sorry` there,
`a_uniform_limit_of_paths_is_a_path`, which is a fact of real analysis with nothing about gravity in
it. Until that is shown, "for ever" and "only a collision can end it" rest on it. This file cannot
use `fact_the_motion_goes_on`, which uses this one for the uniqueness of a motion, so it uses
`fact_one_step_exists`, which uses neither.

**What a reader has to check**, as the machine does not:

- *Sums of parts.* `_adds_up` shows that a formula is a sum of products, and that no factor is
  below zero. That the sum is then not below zero is left to the reader.
- *Names.* Facts about places are handed to `lasts`, which knows only numbers such as R and r. The
  same function, such as `_slowing`, writes a fact in both places, so only its inputs can be wrong.
- *Moments.* Facts under `throughout` are shown for every state in which no two bodies meet. So they
  hold at each moment up to a collision, and they need nothing else.
- *Directions.* Places have three parts here. A line or a plane is the case in which some are 0.
  "Stays together" needs no more, as `out`, `turn`, and the axis span three. The solvers take starts
  in four directions or more too. For "thrown out" and "flies apart" those are **not covered**.
"""

from chemlean import *

_raw = use("interacting_bodies")
_fates = use("three_body_fates")
_step = use("fact_one_step_exists")

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_pair, _all = _m1 + _m2, _m1 + _m2 + _m3
_HALF = exact("1/2")


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _size(arrow):
    return sqrt(sum(a**2 for a in arrow))


def _less(one, other):
    return [a - b for a, b in zip(one, other, strict=True)]


def _from(start, times, arrow):
    return [a + times * b for a, b in zip(start, arrow, strict=True)]


def _turned(one, other):
    """What is left of one arrow across the other: all zero if they point the same way."""
    (a, b, c), (x, y, z) = one, other
    return [a * y - b * x, a * z - c * x, b * z - c * y]


def _short_of(one, other, sizes=None):
    """Factors that make |a| |b| - a.b, which is |(|b| a - |a| b)|^2 over 2 |a| |b|."""
    a, b = sizes or (_size(one), _size(other))
    return [(1 / (2 * a * b), [b * x - a * y]) for x, y in zip(one, other, strict=True)]


def _adds_up(formula, *parts):
    """The formula is the sum of these products, and no factor of them is below zero.

    Each part is a tuple of factors. One in a list stands for its square, which never is. So the
    formula is not below zero either.
    """
    total = 0
    for factors in parts:
        whole = 1
        for factor in factors:
            if isinstance(factor, list):
                whole = whole * factor[0] ** 2
            else:
                show(factor >= 0)
                whole = whole * factor
        total = total + whole
    return show(formula == total)


def _pulled(bodies):
    """How fast each velocity changes, with the pulls of the library."""
    pull = _raw.gravity(_strength)
    gains = []
    for one in bodies:
        pulls = [pull(one, other) for other in bodies if other is not one]
        gains.append([sum(forces) / one.mass for forces in zip(*pulls, strict=True)])
    return gains


# --- Any three bodies: what stays the same, and how their size grows. ---

_masses = (_m1, _m2, _m3)
_places = [_arrow(f"x{i}", "m") for i in (1, 2, 3)]
_speeds = [_arrow(f"v{i}", "m/s") for i in (1, 2, 3)]
_three = [_raw.body(m, x, v) for m, x, v in zip(_masses, _places, _speeds, strict=True)]
_PAIRS = ((0, 1), (0, 2), (1, 2))
_apart = [_size(_less(_places[j], _places[i])) for i, j in _PAIRS]


def _motion():
    """Newton's law for the three, as rates."""
    rates = []
    for place, speed, gain in zip(_places, _speeds, _pulled(_three), strict=True):
        rates += [*zip(place, speed, strict=True), *zip(speed, gain, strict=True)]
    return rates


def _by_pairs(arrows):
    """The sum over pairs of m1 m2 |difference|^2 / M, for a place or a velocity of each body."""
    return sum(
        _masses[i] * _masses[j] / _all * sum(a**2 for a in _less(arrows[j], arrows[i]))
        for i, j in _PAIRS
    )


@theorem
def the_energy_stays_the_same():
    """What `energy` in `three_body_fates` works out never changes while no two meet.

    So the energy of the exact start may be used at any later time, as `fate` does.
    """
    with given(*(d > 0 for d in _apart)):
        return show(change(_fates.energy(_three, _strength), _motion()) == 0)


@theorem
def the_size_by_pairs_is_that_about_the_centre():
    """I, the sum of m |x|^2 about the common centre, is the sum over pairs of m1 m2 d^2 / M."""
    centre = [
        sum(m * x for m, x in zip(_masses, way, strict=True)) / _all
        for way in zip(*_places, strict=True)
    ]
    size = sum(
        m * sum(a**2 for a in _less(x, centre)) for m, x in zip(_masses, _places, strict=True)
    )
    return show(size == _by_pairs(_places))


def _bending(bend, total):
    """I'' - 2 E, which is twice the energy of motion."""
    return bend - 2 * total


@theorem
def the_size_bends_up():
    """I'' = 2 T + 2 E (Lagrange and Jacobi), so I'' is at least 2 E.

    T is the energy of motion as seen from the common centre, and E is what `energy` works out.
    """
    with given(*(d > 0 for d in _apart)):
        rates = _motion()
        bend = change(change(_by_pairs(_places), rates), rates)
        total = _fates.energy(_three, _strength)
        squares = [
            (_masses[i] * _masses[j] / _all, [a])
            for i, j in _PAIRS
            for a in _less(_speeds[j], _speeds[i])
        ]
        return _adds_up(_bending(bend, total), *squares)


_clock = unknown("t", "s")
_size_now, _growth = unknown("I", "kg m^2"), unknown("I'", "kg m^2 s^-1")
_bend, _bend_rate = unknown("I''", "kg m^2 s^-2"), unknown("I'''", "kg m^2 s^-3")
_size_first = unknown("I at the start", "kg m^2", above=0)
_growth_first = unknown("I' at the start", "kg m^2 s^-1")
_spare_energy = unknown("E", "kg m^2 s^-2", above=0)


def _parabola(time):
    return _size_first + _growth_first * time + _spare_energy * time**2


@theorem
def the_size_outgrows_a_parabola():
    """I >= I(0) + I'(0) t + E t^2 at every later time, until two meet. Here E > 0."""
    return lasts(
        [(_clock, exact(1)), (_size_now, _growth), (_growth, _bend), (_bend, _bend_rate)],
        always=[],
        never_falls=[
            _clock >= 0,
            _growth >= _growth_first + 2 * _spare_energy * _clock,
            _size_now >= _parabola(_clock),
        ],
        throughout=[_bending(_bend, _spare_energy) >= 0],
    )


@theorem
def the_parabola_passes_any_size():
    """It is above any size S from the time 2 |I'(0)| / E + sqrt(2 S / E) on."""
    wanted = unknown("S", "kg m^2", above=0)
    slow, enough = 2 * abs(_growth_first) / _spare_energy, sqrt(2 * wanted / _spare_energy)
    later = unknown("more", "s")
    with given(later >= 0):
        time = slow + enough + later
        return (
            show(abs(_growth_first) + _growth_first >= 0)
            and show(_spare_energy * enough**2 == 2 * wanted)
            and _adds_up(
                _parabola(time) - wanted,
                (_size_first,),
                (_spare_energy * _HALF, slow + later + 2 * enough, slow + later),
                (_spare_energy * _HALF, time, later + enough),
                (time, abs(_growth_first) + _growth_first),
            )
        )


@theorem
def a_large_size_needs_a_large_distance():
    """If no two are farther apart than L, then I is at most L^2 times the sum of m1 m2 / M."""
    most = unknown("L", "m", above=0)
    sizes = [unknown(f"d{i}{j}", "m", above=0) for i, j in ((1, 2), (1, 3), (2, 3))]
    with given(*(d <= most for d in sizes)):
        shares = [_masses[i] * _masses[j] / _all for i, j in _PAIRS]
        size = sum(share * d**2 for share, d in zip(shares, sizes, strict=True))
        return _adds_up(
            most**2 * sum(shares) - size,
            *((share, most - d, most + d) for share, d in zip(shares, sizes, strict=True)),
        )


# --- Thrown out. ---
#
# The leaver is the third body. It is at D from the centre c of the pair. One of the pair is at
# -m2 s from that centre and the other at m1 s, so that s is their distance apart over m1 + m2. Any
# three places can be written so.

_c, _d, _s = _arrow("c", "m"), _arrow("D", "m"), _arrow("s", "m/kg")
_cv, _dv, _sv = _arrow("c'", "m/s"), _arrow("D'", "m/s"), _arrow("s'", "m/kg/s")
_leaving = [
    _raw.body(_m1, _from(_c, -_m2, _s), _from(_cv, -_m2, _sv)),
    _raw.body(_m2, _from(_c, _m1, _s), _from(_cv, _m1, _sv)),
    _raw.body(_m3, _from(_c, 1, _d), _from(_cv, 1, _dv)),
]
_to_each = [_less(_leaving[2].place, one.place) for one in _leaving[:2]]
_from_each = [_size(way) for way in _to_each]
_far, _near = _size(_d), _size(_less(_leaving[1].place, _leaving[0].place))
# The distance from the leaver to the nearer one of the pair. It changes without a jump.
_nearer = unknown("e", "m", above=0)


def _leaving_motion():
    """Newton's law, for the centre of the pair, the leaver seen from there, and s."""
    one, two, three = _pulled(_leaving)
    centre = [(_m1 * a + _m2 * b) / _pair for a, b in zip(one, two, strict=True)]
    leaver, within = _less(three, centre), [x / _pair for x in _less(two, one)]
    places, speeds = [*_c, *_d, *_s], [*_cv, *_dv, *_sv]
    return [
        *zip(places, speeds, strict=True),
        *zip(speeds, [*centre, *leaver, *within], strict=True),
    ]


def _no_meeting():
    """No two meet, the leaver is not at the centre of the pair, and e is what it stands for."""
    return _far > 0, _near > 0, *(d > 0 for d in _from_each), *(d >= _nearer for d in _from_each)


_leaving_case = [
    *[_strength == quantity("1 m^3 kg^-1 s^-2"), *(m == quantity("1 kg") for m in _masses)],
    *[c == quantity("0 m") for c in _c],
    *[d == quantity(size) for d, size in zip(_d, ["9 m", "2 m", "6 m"], strict=True)],
    *[s == quantity(size) for s, size in zip(_s, ["1 m/kg", "0 m/kg", "0 m/kg"], strict=True)],
    _nearer == quantity("1 m"),
]


# The facts, each as a formula that is never below zero. Facts about places use them with the
# formulas of `_leaving`, and `lasts` uses them with plain numbers.


def _slowing(gain, nearer, pull):
    """R'' >= -G M / e^2."""
    return gain + pull / nearer**2


def _binding(near, speed, nearer, total, inner, outer, share):
    """G m1 m2 / r >= n R'^2 / 2 - G m3 (m1 + m2) / e - E, with n = m3 (m1 + m2) / M."""
    return inner / near + outer / nearer + total - share * speed**2 / 2


def _triangle(far, near, nearer):
    """e >= R - r."""
    return nearer + near - far


@theorem
def the_pull_on_the_leaver_is_bounded():
    """Gravity slows the leaver by at most G M / e^2, wherever the three are."""
    with given(*_no_meeting(), example=_leaving_case):
        rates = _leaving_motion()
        speed = change(_far, rates)
        push, parts = _strength * _all / _pair, []
        for mass, way, apart in zip((_m1, _m2), _to_each, _from_each, strict=True):
            pull = push * mass / (_far * apart**3)
            parts += [(pull, *some) for some in _short_of(_d, way, (_far, apart))]
            parts.append((push * mass / (_nearer**2 * apart**2), apart - _nearer, apart + _nearer))
        across = [(1 / _far**3, [a]) for a in _turned(_d, _dv)]
        gap = _slowing(change(speed, rates), _nearer, _strength * _all)
        return _adds_up(gap, *across, *parts)


@theorem
def the_pair_is_bound_by_at_least_this():
    """The energy within the pair cannot be too high, as motion takes some and E is all there is."""
    with given(*_no_meeting(), example=_leaving_case):
        speed, share = change(_far, _leaving_motion()), _m3 * _pair / _all
        total = _fates.energy(_leaving, _strength)
        inner, outer = _strength * _m1 * _m2, _strength * _m3 * _pair
        return _adds_up(
            _binding(_near, speed, _nearer, total, inner, outer, share),
            *((_m1 * _m2 * _pair * _HALF, [a]) for a in _sv),
            *((share * _HALF / _far**2, [a]) for a in _turned(_d, _dv)),
            *(
                (_strength * _m3 * mass / (apart * _nearer), apart - _nearer)
                for mass, apart in zip((_m1, _m2), _from_each, strict=True)
            ),
        )


@theorem
def the_leaver_stays_away_from_both():
    """(d + r)^2 >= R^2 for the distance d from the leaver to either of the pair."""
    size = _size(_s)
    near = _pair * size
    with given(size > 0, *(d > 0 for d in _from_each)):
        done = show(near == _near)
        for other, way, apart, sign in zip((_m2, _m1), _to_each, _from_each, (-1, 1), strict=True):
            along = [sign * x for x in _s]
            done = done and _adds_up(
                (apart + near) ** 2 - _far**2,
                *((2 * other, *some) for some in _short_of(way, along, (apart, size))),
                (2 * (_pair - other), apart, size),
                (_pair - other, _pair + other, [size]),
            )
    return done


@theorem
def the_nearer_one_is_at_least_so_far():
    """So e >= R - r, as e is one of the two distances. It ends the theorem before."""
    far, near = unknown("R", "m", above=0), unknown("r", "m", above=0)
    with given((_nearer + near) ** 2 >= far**2):
        return show(_triangle(far, near, _nearer) >= 0)


# Now the same as plain numbers, of which the facts above are known.

_pull = unknown("G M", "m^3 s^-2", above=0)
_inner = unknown("G m1 m2", "kg m^3 s^-2", above=0)
_outer = unknown("G m3 (m1 + m2)", "kg m^3 s^-2", above=0)
_share = unknown("n", "kg", above=0)
_energy = unknown("E", "kg m^2 s^-2")
_speed, _gain = unknown("v", "m/s"), unknown("a", "m/s^2")
_gain_rate = unknown("a'", "m/s^3")
_within, _within_rate = unknown("r", "m"), unknown("r'", "m/s")
_gap, _gap_rate = unknown("e", "m"), unknown("e'", "m/s")
_reach = unknown("A", "m", above=0)
# R - A, now and at the start, and so R.
_room, _room_first = unknown("R - A", "m"), unknown("R - A at the start", "m", above=0)
_out, _first = _reach + _room, _reach + _room_first
_least = unknown("w", "m/s", above=0)

_thrown_case = [
    _pull == quantity("1 m^3 s^-2"),
    _inner == quantity("20 kg m^3 s^-2"),
    _outer == quantity("1 kg m^3 s^-2"),
    _share == quantity("1 kg"),
    _energy == quantity("-15 kg m^2 s^-2"),
    _room == quantity("18 m"),
    _speed == quantity("3 m/s"),
    _gain == quantity("0 m/s^2"),
    _gain_rate == quantity("0 m/s^3"),
    _within == quantity("1 m"),
    _within_rate == quantity("0 m/s"),
    _gap == quantity("19 m"),
    _gap_rate == quantity("0 m/s"),
    _reach == quantity("2 m"),
    _room_first == quantity("18 m"),
    _least == quantity("1 m/s"),
]


def _kept(speed, pull, room):
    """The `kept` of `least_speed`: the square of the speed that it gives back."""
    return speed**2 - 2 * pull / room


def _bound(kept, total, outer, share, room):
    """The `bound` of `least_speed`, which is the K of its docstring."""
    return share * kept / 2 - outer / room - total


@theorem
def thrown_out_lasts():
    """If `least_speed` gives w at some moment, then r < A < R and R' > 0 at every later one.

    And R'^2 - 2 G M / (R - A) never falls below w^2. What is given and what is to be true at the
    start are the tests of `least_speed`, see `the_tests_of_least_speed_are_enough`. What holds at
    every moment are the three facts above, and r > 0: the pair has not met.
    """
    with given(_room > 0, _gap > 0, _within > 0, example=_thrown_case):
        bound = _bound(_least**2, _energy, _outer, _share, _room_first)
        with given(bound > _inner / _reach, example=_thrown_case):
            return lasts(
                [
                    *[(_room, _speed), (_speed, _gain), (_gain, _gain_rate)],
                    *[(_within, _within_rate), (_gap, _gap_rate)],
                ],
                always=[_room > 0, _speed > 0, _within < _reach],
                never_falls=[_room >= _room_first, _kept(_speed, _pull, _room) >= _least**2],
                throughout=[
                    _within > 0,
                    _triangle(_out, _within, _gap) >= 0,
                    _slowing(_gain, _gap, _pull) >= 0,
                    _binding(_within, _speed, _gap, _energy, _inner, _outer, _share) >= 0,
                ],
                using=[
                    _gap >= _room,
                    _pull / _room**2 >= _pull / _gap**2,
                    _gain + _pull / _room**2 >= 0,
                    _speed**2 >= _least**2,
                    _share * _speed**2 >= _share * _least**2,
                    _outer / _room_first >= _outer / _gap,
                    _inner / _within > _inner / _reach,
                ],
                example=_thrown_case,
            )


@theorem
def the_leaver_is_faster_than_w_and_never_collides():
    """While `thrown_out_lasts` holds, R' > w, and both of the pair are over R(0) - A away."""
    with given(_room > 0, _speed > 0, _within < _reach, _room >= _room_first):
        with given(_kept(_speed, _pull, _room) >= _least**2, example=_thrown_case):
            faster = show(_speed > _least, using=[_pull / _room > 0])
        with given(_triangle(_out, _within, _gap) >= 0, example=_thrown_case):
            return faster and show(_gap > _room_first)


@theorem
def the_leaver_gets_further_at_least_at_w():
    """R >= R(0) + w t at every later time t, as R' > w all the while."""
    return lasts(
        [(_clock, exact(1)), (_room, _speed), (_speed, _gain)],
        always=[],
        never_falls=[_out >= _first + _least * _clock],
        throughout=[_speed > _least],
    )


@theorem
def the_tests_of_least_speed_are_enough():
    """They imply what `thrown_out_lasts` is given, with A = R / 8, R / 4, or R / 2, and w^2 = kept.

    The code tests r < A, R' > 0, kept > 0, bound > 0, and G m1 m2 / bound < A, each for the worst
    ends of its bounds. So they are true of the true numbers, if those are inside.
    """
    bound, far = unknown("K", "kg m^2 s^-2", above=0), unknown("R", "m", above=0)
    with given(_inner / bound < _reach):
        enough = show(bound > _inner / _reach)
    return enough and all(show(far > far / part) for part in (8, 4, 2))


_sun = quantity("1 m^3 kg^-1 s^-2")  # Strong enough for small things to circle in seconds.


def _start(*rows):
    metre, pace, weight = quantity("1 m"), quantity("1 m/s"), quantity("1 kg")
    return [
        _fates.body(exact(m) * weight, [exact(x) * metre for x in p], [exact(v) * pace for v in q])
        for m, p, q in rows
    ]


@theorem
def least_speed_works_out_these_formulas():
    """It gives the root of `_kept` for one start. For all of them, read it next to `_kept`.

    A pair of masses 1 and 2 is 1 m wide. The third is 30 m from its centre and leaves at 2 m/s.
    """
    start = _start(
        ("1", ("-2/3", 0, 0), (0, "-1", 0)),
        ("2", ("1/3", 0, 0), (0, "1/2", 0)),
        ("1/2", (18, 24, 0), ("6/5", "8/5", 0)),
    )
    far, speed, pull = quantity("30 m"), quantity("2 m/s"), _sun * quantity("3.5 kg")
    inner, outer = _sun * quantity("2 kg^2"), _sun * quantity("1.5 kg^2")
    share, room = quantity("3 kg") / 7, far - far / 8
    kept = _kept(speed, pull, room)
    bound = _bound(kept, _fates.energy(start, _sun), outer, share, room)
    return (
        bound > 0 * bound
        and inner / bound < far / 8
        and agrees(_fates.least_speed(start, _sun, 2), sqrt(kept))
    )


# --- What starts at 0 and grows no faster than in proportion to itself stays at 0. ---
#
# S measures how far a motion is from being alike, or from a mirror. It is a sum of squares. Its
# change is at most K S, where K may change, but is some number at each moment while no two meet.

_odds, _odds_rate = unknown("S", "m^2 s^-2"), unknown("S'", "m^2 s^-3")
_factor, _factor_rate = unknown("K", "s^-1"), unknown("K'", "s^-2")
_beat = unknown("k", "s^-1", above=0)  # Any rate will do. It makes a length into a speed.


@theorem
def what_starts_at_zero_stays_at_zero():
    """If S starts at 0, S >= 0, and S' <= K S, then S stays 0 (Gronwall).

    z and y are helpers that start at 1, with z' = -K z and y' = K y. They are e^-(sum of K dt) and
    its inverse. S z never grows, so S z <= 0, and z > 0. At the start, S z is 0.
    """
    fading, rising = unknown("z"), unknown("y")
    return lasts(
        [
            *[(_odds, _odds_rate), (_factor, _factor_rate)],
            *[(fading, -_factor * fading), (rising, _factor * rising)],
        ],
        always=[fading > 0, rising > 0],
        never_falls=[fading * rising >= 1, -_odds * fading >= 0],
        throughout=[_odds >= 0, _factor * _odds - _odds_rate >= 0],
        using=[fading * (_factor * _odds - _odds_rate) >= 0],
        example=[
            *[_odds == quantity("0 m^2 s^-2"), _odds_rate == quantity("0 m^2 s^-3")],
            *[_factor == quantity("1 s^-1"), _factor_rate == quantity("0 s^-2")],
            *[fading == 1, rising == 1],
        ],
    )


def _toward(way):
    """The arrow of the pull along `way`, with no masses: way / |way|^3."""
    size = _size(way)
    return [x / size**3 for x in way]


def _most_change(one, other):
    """How much a pull can change for each unit of length: (a + b) / (a^2 b^2) for lengths a, b."""
    a, b = _size(one), _size(other)
    return (a + b) / (a**2 * b**2)


def _pulls_differ(one, other):
    """Parts that make L^2 |one - other|^2 - |pull of one - pull of other|^2, L as above."""
    a, b = _size(one), _size(other)
    share = 2 * (a**2 + a * b + b**2) / (a**4 * b**4)
    return [(share, *some) for some in _short_of(one, other, (a, b))]


def _mixed(rate, gap, pace, pull):
    """Parts that make L (k g^2 + p^2 / k) + 2 p.q, but for the square of L |g| less that of |q|.

    g is a gap between two places, p how fast it changes, q a difference of pulls, and L `rate`.
    """
    return [(rate / _beat, [p + _beat * q / rate]) for p, q in zip(pace, pull, strict=True)]


def _pair_odds(rate, gap, pace, pull):
    return rate * (_beat * _dot(gap, gap) + _dot(pace, pace) / _beat) + 2 * _dot(pace, pull)


# --- A start has one motion. ---
#
# Two motions obey the same law. p and q are the arrows from one body to another in each of them.


@theorem
def two_pulls_differ_by_at_most_this():
    """L (k |g|^2 + |g'|^2 / k) + 2 g'.(pull of p - pull of q) >= 0 for one pair, with g = p - q."""
    one, other, pace = _arrow("p", "m"), _arrow("q", "m"), _arrow("g'", "m/s")
    with given(_size(one) > 0, _size(other) > 0):
        gap, pull = _less(one, other), _less(_toward(one), _toward(other))
        rate = _most_change(one, other)
        return _adds_up(
            _pair_odds(rate, gap, pace, pull),
            *_mixed(rate, gap, pace, pull),
            *((_beat / rate, *some) for some in _pulls_differ(one, other)),
        )


def _numbered():
    return list(enumerate(_masses, start=1))


def _others_apart(again):
    """The second body and the third are apart too, in both motions."""
    return (_size(_less(three[2].place, three[1].place)) > 0 for three in (_three, again))


@theorem
def the_gap_between_two_motions_obeys_this():
    """m times the change of the gap between two velocities is the sum of G m1 m2 (p - q).

    The sum is over the two others, and p and q are the pulls in the two motions. This is for the
    first body. The rest differ only in their names.
    """
    again = [_raw.body(m, _arrow(f"y{i}", "m"), _arrow(f"w{i}", "m/s")) for i, m in _numbered()]
    ways = [[_less(x.place, three[0].place) for x in three[1:]] for three in (_three, again)]
    with given(*(_size(way) > 0 for two in ways for way in two), *_others_apart(again)):
        gains = [_pulled(three)[0] for three in (_three, again)]
        pulls = [_less(_toward(p), _toward(q)) for p, q in zip(*ways, strict=True)]
        return all(
            show(_m1 * (a - b) == _strength * _m1 * (_m2 * p + _m3 * q))
            for a, b, p, q in zip(*gains, *pulls, strict=True)
        )


@theorem
def two_motions_part_no_faster_than_this():
    """S' <= K S, where S is the sum of m (k^2 |gap of places|^2 + |gap of velocities|^2).

    K = k + 2 G M (L12 + L13 + L23) / k. Each L is that of `two_pulls_differ_by_at_most_this`, and
    so is what is said of each pair. `the_gap_between_two_motions_obeys_this` gives the rates.
    """
    gaps = [_arrow(f"g{i}", "m") for i in (1, 2, 3)]
    paces = [_arrow(f"h{i}", "m/s") for i in (1, 2, 3)]
    pulls = [_arrow(f"p{i}{j}", "m^-2") for i, j in _PAIRS]
    changes = [unknown(f"L{i}{j}", "m^-3", above=0) for i, j in _PAIRS]
    forces = [[0, 0, 0] for _ in _masses]
    for (i, j), pull in zip(_PAIRS, pulls, strict=True):
        both = _strength * _masses[i] * _masses[j]
        forces[i] = [f + both * p for f, p in zip(forces[i], pull, strict=True)]
        forces[j] = [f - both * p for f, p in zip(forces[j], pull, strict=True)]
    rates = []
    for mass, gap, pace, force in zip(_masses, gaps, paces, forces, strict=True):
        rates += [*zip(gap, pace, strict=True)]
        rates += [(h, f / mass) for h, f in zip(pace, force, strict=True)]
    odds = sum(
        m * (_beat**2 * _dot(g, g) + _dot(h, h))
        for m, g, h in zip(_masses, gaps, paces, strict=True)
    )
    factor = _beat + 2 * _strength * _all * sum(changes) / _beat
    left = factor * odds - change(odds, rates)
    parts = [
        (_beat * m, [_beat * a - b])
        for m, g, h in zip(_masses, gaps, paces, strict=True)
        for a, b in zip(g, h, strict=True)
    ]
    for (i, j), rate, pull in zip(_PAIRS, changes, pulls, strict=True):
        both, third = _strength * _masses[i] * _masses[j], _masses[3 - i - j]
        left = left - both * _pair_odds(
            rate, _less(gaps[j], gaps[i]), _less(paces[j], paces[i]), pull
        )
        for arrows, times in ((gaps, _beat), (paces, 1 / _beat)):
            a, b, c = arrows[i], arrows[j], arrows[3 - i - j]
            parts += [(both * rate * times, [x + y]) for x, y in zip(a, b, strict=True)]
            parts += [
                (2 * _strength * rate * times * _masses[i] * (_masses[i] + third), [x]) for x in a
            ]
            parts += [
                (2 * _strength * rate * times * _masses[j] * (_masses[j] + third), [x]) for x in b
            ]
            parts += [(2 * _strength * rate * times * _all * third, [x]) for x in c]
    return _adds_up(left, *parts)


@theorem
def a_start_has_one_motion():
    """Two motions that obey Newton's law and start alike are alike for as long as both last.

    S starts at 0, S' <= K S, and so S stays 0. Then all gaps are 0, as S is a sum of squares with
    factors above 0. K is some number at each moment, as no two meet.
    """
    return (
        two_pulls_differ_by_at_most_this()
        and the_gap_between_two_motions_obeys_this()
        and two_motions_part_no_faster_than_this()
        and what_starts_at_zero_stays_at_zero()
    )


# --- Stays together: two equal masses that mirror each other. ---
#
# The names are those of `longest_reach`. `out` is the arrow between the two equal bodies, and
# `rise` is twice the arrow from their middle to the third. The axis points along z. With the
# mirror, `out` and its change have no z, and `rise` and its change have no x and no y. The right
# angles that `longest_reach` tests say this of the start, for the axis across `out` and `turn`.

_m = unknown("m", "kg", above=0)
_every = 2 * _m + _m3
_mid, _mid_pace = _arrow("c", "m"), _arrow("c'", "m/s")
_way, _turn = _arrow("out", "m"), _arrow("out'", "m/s")
_rise, _lift = _arrow("rise", "m"), _arrow("rise'", "m/s")


def _even(way, turn, rise, lift):
    """Two equal bodies and a third, from the arrows above."""
    return [
        _raw.body(_m, _from(_mid, -_HALF, way), _from(_mid_pace, -_HALF, turn)),
        _raw.body(_m, _from(_mid, _HALF, way), _from(_mid_pace, _HALF, turn)),
        _raw.body(_m3, _from(_mid, _HALF, rise), _from(_mid_pace, _HALF, lift)),
    ]


_any = _even(_way, _turn, _rise, _lift)
_width = _size(_way)
_up = _less(_any[2].place, _any[0].place)  # From the first to the third.
_down = _less(_any[2].place, _any[1].place)  # From the second to the third.
_sides = _size(_up), _size(_down)


def _even_gains(bodies):
    """How fast `out'` and `rise'` change."""
    one, two, three = _pulled(bodies)
    return _less(two, one), [2 * c - a - b for a, b, c in zip(one, two, three, strict=True)]


def _even_motion():
    out, up = _even_gains(_any)
    middle = [(a + b) / 2 for a, b in zip(*_pulled(_any)[:2], strict=True)]
    return [
        *zip([*_mid, *_way, *_rise], [*_mid_pace, *_turn, *_lift], strict=True),
        *zip([*_mid_pace, *_turn, *_lift], [*middle, *out, *up], strict=True),
    ]


@theorem
def the_mirror_breaks_no_faster_than_this():
    """S' <= K S, where S = k^2 |g|^2 + |g'|^2, and g is how far the three are from the mirror.

    g has the x and y of `rise` and the z of `out`. It is also what is left between the way to the
    third from one, and the turned way from the other. So two pulls differ as in
    `two_pulls_differ_by_at_most_this`, and L is the same. With B = G (2 m + m3) L and
    C = 2 G m / r^3, K is k + (B + C) / k.
    """
    with given(_width > 0, *(d > 0 for d in _sides)):
        off, slip = [_rise[0], _rise[1], _way[2]], [_lift[0], _lift[1], _turn[2]]
        turned = [-_down[0], -_down[1], _down[2]]
        same = show(_size(turned) == _sides[1]) and all(
            show(a - b == g) for a, b, g in zip(_up, turned, off, strict=True)
        )
        pull, change_of_pull = _less(_toward(_up), _toward(turned)), _most_change(_up, turned)
        whole, light = _strength * _every, _strength * _m3
        both, own = whole * change_of_pull, 2 * _strength * _m / _width**3
        factor = _beat + (both + own) / _beat
        odds = _beat**2 * _dot(off, off) + _dot(slip, slip)
        tugs = [whole * pull[0], whole * pull[1], light * pull[2]]
        # Both of these are not below zero: what is left of the bound on the pulls, and 1 / L.
        spare = change_of_pull**2 * _dot(off, off) - _dot(pull, pull)
        product, over = _sides[0] * _sides[1], 1 / sum(_sides)
        inverse = product**2 * over
        return (
            same
            and _adds_up(spare, *_pulls_differ(_up, turned))
            and show(inverse * change_of_pull == 1)
            and _adds_up(
                factor * odds - change(odds, _even_motion()) - _beat * whole * inverse * spare,
                *((_beat, [_beat * a - b]) for a, b in zip(off, slip, strict=True)),
                *((own / _beat, [x]) for x in (_beat * off[0], _beat * off[1], slip[0], slip[1])),
                (own / _beat, [_beat * off[2] + slip[2]]),
                *_mixed(both, off, slip, tugs),
                (_beat / whole, whole - light, whole + light, over, [product], [pull[2]]),
            )
        )


@theorem
def the_mirror_stays():
    """A start with the mirror keeps it, for as long as no two meet.

    Such a start has S = 0, and `what_starts_at_zero_stays_at_zero` says that S stays 0. So this
    needs no word about whether a start has only one motion.
    """
    return the_mirror_breaks_no_faster_than_this() and what_starts_at_zero_stays_at_zero()


@theorem
def the_spin_stays():
    """All the spin about the axis stays the same. With the mirror, it is c = m (out x out') / 2.

    The second term is the spin of the third against the two, which is 0 with the mirror.
    """
    with given(_width > 0, *(d > 0 for d in _sides)):
        pair = _m * (_way[0] * _turn[1] - _way[1] * _turn[0]) / 2
        third = _m * _m3 * (_rise[0] * _lift[1] - _rise[1] * _lift[0]) / (2 * _every)
        return show(change(pair + third, _even_motion()) == 0)


# From here on the mirror is there.

_flat = [_way[0], _way[1], 0 * _way[2]], [_turn[0], _turn[1], 0 * _turn[2]]
_steep = [0 * _rise[0], 0 * _rise[1], _rise[2]], [0 * _lift[0], 0 * _lift[1], _lift[2]]
_mirrored = _even(*_flat, *_steep)
_wide, _side = _size(_flat[0]), _size(_less(_mirrored[2].place, _mirrored[0].place))
_area = _way[0] * _turn[1] - _way[1] * _turn[0]
_spin = _m * _area / 2


def _not_turning():
    """Parts for the energy of motion that is not in the turning: all but c^2 / (m r^2)."""
    along = _way[0] * _turn[0] + _way[1] * _turn[1]
    return (_m / (4 * _wide**2), [along]), (_m * _m3 / (4 * _every), [_lift[2]])


def _floor(strength, mass_, spin_squared):
    """G^2 m^5 / (4 c^2), as in `longest_reach`. The energy of the turning two is above minus it."""
    return strength**2 * mass_**5 / 4 / spin_squared


@theorem
def the_same_distance_to_both():
    """With the mirror, the third is as far from one as from the other."""
    return show(_side == _size(_less(_mirrored[2].place, _mirrored[1].place)))


@theorem
def the_energy_is_above_the_floor_and_the_pull_of_the_third():
    """E + G^2 m^5 / (4 c^2) + 2 G m m3 / d >= 0, for any places and speeds with the mirror."""
    with given(_wide > 0, _side > 0, _area != 0, _spin != 0):
        # The root of c^2 / (m r^2) less the root of the floor, squared. Both are over root m.
        turning = _spin / _wide - _strength * _m**3 / (2 * _spin)
        return _adds_up(
            _fates.energy(_mirrored, _strength)
            + _floor(_strength, _m, _spin**2)
            + 2 * _strength * _m * _m3 / _side,
            (1 / _m, [turning]),
            *_not_turning(),
        )


@theorem
def the_energy_is_high_up_close():
    """E + G m (m + 4 m3) / r >= c^2 / (m r^2), so a given E and c keep the two apart."""
    with given(_wide > 0, _side > 0):
        show(2 * _side - _wide >= 0, using=[4 * _side**2 >= _wide**2])
        return _adds_up(
            _fates.energy(_mirrored, _strength)
            + _strength * _m * (_m + 4 * _m3) / _wide
            - _spin**2 / (_m * _wide**2),
            (2 * _strength * _m * _m3 / (_wide * _side), 2 * _side - _wide),
            *_not_turning(),
        )


_apart_now, _side_now = unknown("r", "m", above=0), unknown("d", "m", above=0)
_tug = unknown("G m (m + 4 m3)", "kg m^3 s^-2", above=0)
_twist = unknown("c^2 / m", "kg m^4 s^-2", above=0)


@theorem
def the_third_cannot_get_away():
    """If E is below minus the floor, d is at most 2 G m m3 over the difference.

    `room` is the difference, and this is what `longest_reach` gives back.
    """
    room, pull = (
        unknown("room", "kg m^2 s^-2", above=0),
        unknown("2 G m m3", "kg m^3 s^-2", above=0),
    )
    with given(pull / _side_now - room >= 0):
        return show(_side_now <= pull / room)


@theorem
def the_two_never_meet():
    """Whatever E is, r stays above any f > 0 with E f^2 + G m (m + 4 m3) f < c^2 / m.

    Here E is the energy, or 0 if that is larger. Every f that is small enough will do, as c is not
    0. And d is at least r / 2, so the third meets neither of them.
    """
    most, least = unknown("E or 0", "kg m^2 s^-2"), unknown("f", "m", above=0)
    small = most * least**2 + _tug * least < _twist
    with given(most >= 0, small, most + _tug / _apart_now - _twist / _apart_now**2 >= 0):
        return show(_apart_now > least)


@theorem
def with_energy_below_zero_the_two_stay_between_these():
    """If E < 0, then c^2 / (G m^2 (m + 4 m3)) < r <= G m (m + 4 m3) / -E, whatever c is."""
    lost = unknown("-E", "kg m^2 s^-2", above=0)
    with given(_tug / _apart_now - lost - _twist / _apart_now**2 >= 0):
        return show(_apart_now > _twist / _tug) and show(_apart_now <= _tug / lost)


@theorem
def longest_reach_works_out_these_formulas():
    """It gives 96/65 for a start of three masses of 1, and so do the formulas above.

    This is one start. That it tests the mirror and works out the same for all has to be read.
    """
    start = _start(
        ("1", (1, 0, 0), (0, 1, 0)),
        ("1", (-1, 0, 0), (0, -1, 0)),
        ("1", (0, 0, 0), (0, 0, "1/2")),
    )
    one, spin = quantity("1 kg"), quantity("2 kg m^2 s^-1")
    room = -_fates.energy(start, _sun) - _floor(_sun, one, spin**2)
    reach = 2 * _sun * one * one / room
    return agrees(reach, exact("96/65") * quantity("1 m")) and agrees(
        _fates.longest_reach(start, _sun), reach
    )


@theorem
def a_third_at_rest_in_the_middle_stays():
    """With the mirror, a third that rests in the middle stays there (Euler's motion).

    S is k^2 h^2 + h'^2 here, with h the z of `rise`, and S' <= K S with K = k + G (2 m + m3) / (k
    d^3). S starts at 0, so it stays 0, as in `the_mirror_stays`. Then `rise` is 0, and d is r / 2.
    So with E < 0 and some spin all three stay together, even where `longest_reach` finds nothing.
    """
    with given(_wide > 0, _side > 0):
        fall = _even_gains(_mirrored)[1][2]
        high, climb, pull = _rise[2], _lift[2], _strength * _every / _side**3
        odds = _beat**2 * high**2 + climb**2
        rate = change(odds, [(high, climb), (climb, fall)])
        return (
            _adds_up(
                (_beat + pull / _beat) * odds - rate,
                (_beat, [_beat * high - climb]),
                (pull / _beat, [_beat * high + climb]),
            )
            and what_starts_at_zero_stays_at_zero()
            and with_energy_below_zero_the_two_stay_between_these()
        )


# --- For ever: how a motion can end. ---


@theorem
def speeds_have_a_ceiling_while_the_bodies_are_apart():
    """If all distances are at least f, then T <= E + G (m1 m2 + m1 m3 + m2 m3) / f.

    T is the sum over pairs of m1 m2 |difference of velocities|^2 / (2 M), so it bounds them all.
    """
    least = unknown("f", "m", above=0)
    with given(*(d >= least for d in _apart)):
        both = [_strength * _masses[i] * _masses[j] for i, j in _PAIRS]
        return _adds_up(
            _fates.energy(_three, _strength) + sum(both) / least - _by_pairs(_speeds) / 2,
            *((b / (least * d), d - least) for b, d in zip(both, _apart, strict=True)),
        )


@theorem
def steps_of_one_length_pass_any_time():
    """After n steps of at least h each, the time is at least n h."""
    time, count = unknown("time", "s"), unknown("n")
    step, least = unknown("step", "s"), unknown("h", "s", above=0)
    return repeats(
        [(time, time + step), (count, count + 1)],
        start=[(time, quantity("0 s")), (count, 0)],
        keeps=[time >= count * least],
        new=[step],
        each=[step >= least],
    )


@theorem
def a_motion_goes_on_from_each_state():
    """A motion goes on from each state with distances at least f and speeds at most V.

    For G, the masses, and any f > 0 and V there is one h > 0 such that each state with all
    distances at least f and all differences of velocities at most V has a motion that obeys the
    gravity of the library for a time h, with distances at least f / 2 in it. It is
    `fact_one_step_exists.one_step_exists` with d = f. It is the theorem of Picard and Lindelof,
    with every constant written out. It is shown there but for one `sorry`, a fact of real analysis
    (completeness, and a uniform limit of paths) that has no gravity in it. The same fact is
    `fact_the_motion_goes_on.the_motion_goes_on_while_it_stays_apart`, with uniqueness.
    **Joined by hand:** the d, g, V of that file are the f, G (m1 + m2 + m3), V of this one, in the
    same units, which that file fixes as in `settled_by_proof`.
    """
    return _step.one_step_exists()


@theorem
def only_a_collision_can_end_the_motion():
    """If a motion cannot go on past a time T, two bodies come as near as one likes before T.

    Suppose not. Then all distances stay above some f > 0, the energy stays the same, and so the
    speeds have a ceiling V. From each state there is a motion for the same time h, so it can be
    followed on from less than h before T, and past it. If the distances stay above f for ever, the
    steps pass any time.

    This says less than Painleve did in 1895. He showed that the distance of some two goes to 0 at
    T, and so ruled out that they come near again and again and part in between. It is all that the
    answers need, with "collide" read in this sense.
    """
    return (
        the_energy_stays_the_same()
        and speeds_have_a_ceiling_while_the_bodies_are_apart()
        and steps_of_one_length_pass_any_time()
        and a_motion_goes_on_from_each_state()
    )


# --- The three answers. ---


@theorem
def thrown_out_is_right():
    """A body for which `least_speed` gives w leaves faster than w for ever, or the pair collides.

    R grows by at least w t in any time t. Both of the pair stay over R(0) - A away from the leaver.
    So if the motion ends, it is the pair that comes as near as one likes.
    """
    return (
        the_energy_stays_the_same()
        and the_pull_on_the_leaver_is_bounded()
        and the_pair_is_bound_by_at_least_this()
        and the_leaver_stays_away_from_both()
        and the_nearer_one_is_at_least_so_far()
        and least_speed_works_out_these_formulas()
        and the_tests_of_least_speed_are_enough()
        and thrown_out_lasts()
        and the_leaver_is_faster_than_w_and_never_collides()
        and the_leaver_gets_further_at_least_at_w()
        and only_a_collision_can_end_the_motion()
    )


@theorem
def flies_apart_is_right():
    """If `energy` is above 0, then for any length L some two are farther apart than L in the end.

    That is so at every moment from some time on, unless two bodies collide before. I passes any
    size and stays above it, and a large I needs a large distance. It may be another two at another
    time, so this does not say which of them leaves, or that one leaves both of the others.
    """
    return (
        the_energy_stays_the_same()
        and the_size_by_pairs_is_that_about_the_centre()
        and the_size_bends_up()
        and the_size_outgrows_a_parabola()
        and the_parabola_passes_any_size()
        and a_large_size_needs_a_large_distance()
        and only_a_collision_can_end_the_motion()
    )


@theorem
def stays_together_is_right():
    """A start for which `longest_reach` gives a length keeps the third within it, for ever.

    The mirror stays, so c and E stay, and they bound d at each moment. The two are then within
    twice that of each other, as r <= 2 d. Nothing collides, so nothing ends the motion.
    """
    return (
        the_mirror_stays()
        and the_spin_stays()
        and the_energy_stays_the_same()
        and the_same_distance_to_both()
        and the_energy_is_above_the_floor_and_the_pull_of_the_third()
        and the_third_cannot_get_away()
        and the_energy_is_high_up_close()
        and the_two_never_meet()
        and longest_reach_works_out_these_formulas()
        and only_a_collision_can_end_the_motion()
    )


@theorem
def an_answer_holds_for_ever():
    """Thrown out, flies apart, and stays together are true from then on, until a collision.

    This is about the true bodies at the moment of the answer. That the bounds of the run hold them
    is for `for_ever_step` to show.
    """
    return thrown_out_is_right() and flies_apart_is_right() and stays_together_is_right()
