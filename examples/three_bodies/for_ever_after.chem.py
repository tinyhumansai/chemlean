"""After the last step: what an answer says then is true at every later time.

A part of `for_ever.chem.py`, which says how the parts fit together. All of it is shown from the
gravity of the library, for any masses, places, and speeds in three directions. Nothing rests on
Lean, or on another program that does.

**One step is open**: `a_motion_goes_on_from_each_state`, a known theorem about equations of motion
that the prover has no words for. Until it is shown, the rest speaks of each motion that obeys
gravity, for as long as it lasts. Only "for ever" and "only a collision can end it" wait for it.

**What a reader has to check**, as the machine does not:

- *Sums of parts.* `_adds_up` shows that a formula is a sum of products, and that no factor is
  below zero. That the sum is then not below zero is left to the reader.
- *Names.* Facts about places are handed to `lasts`, which knows only numbers such as R and r. The
  same function, such as `_slowing`, writes a fact in both places, so only its inputs can be wrong.
- *Moments.* Facts under `throughout` are shown for every state in which no two bodies meet. So they
  hold at each moment up to a collision, and they need nothing else.
- *Directions.* Places have three parts here. A line or a plane is the case in which some are 0.
"""

from chemlean import *

_raw = use("interacting_bodies")
_fates = use("three_body_fates")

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
    centre = [sum(m * x for m, x in zip(_masses, way, strict=True)) / _all for way in zip(*_places, strict=True)]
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
    """R is at most r and the distance from either of the pair, so at most r + e."""
    done, size = True, _size(_s)
    with given(size > 0, *(d > 0 for d in _from_each)):
        for other, way, apart, sign in zip(
            (_m2, _m1), _to_each, _from_each, (1, -1), strict=True
        ):
            along = [sign * x for x in _s]
            done = done and _adds_up(
                (apart + _near) ** 2 - _far**2,
                *((2 * other, *some) for some in _short_of(way, along, (apart, size))),
                (2 * (_pair - other), apart, size),
                (_pair - other, _pair + other, [size]),
            )
    return done


@theorem
def a_larger_square_is_of_a_larger_length():
    """If (d + r)^2 >= R^2, then d + r >= R. This ends `the_leaver_stays_away_from_both`."""
    one, two = unknown("d + r", "m", above=0), unknown("R", "m", above=0)
    with given(one**2 >= two**2):
        return show(one >= two)
