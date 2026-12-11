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


def _adds_up(formula, *parts):
    """The formula is the sum of these products, and no factor of them is below zero.

    Each part is a tuple of factors. So the formula is not below zero.
    """
    total = 0
    for factors in parts:
        whole = 1
        for factor in factors:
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
    centre = [sum(m * x for m, x in zip(_masses, way, strict=True)) / _all for way in zip(*_places)]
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
            (_masses[i] * _masses[j] / _all, a**2)
            for i, j in _PAIRS
            for a in _less(_speeds[j], _speeds[i])
        ]
        return _adds_up(_bending(bend, total), *squares)


_clock, _second = unknown("t", "s"), unknown("one", "")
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
    late, later = unknown("late", "s"), unknown("more", "s")
    with given(late >= 0, later >= 0):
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
