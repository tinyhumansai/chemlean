"""One start, written in whole numbers, that has energy enough to part and never does.

In units where G = 1, two bodies of mass 1 are at (1/2, 0, 0) and (-1/2, 0, 0). They move at 11/10
along y, one each way. A third of mass 1/10 is in the middle and moves at 1/10 along z. So the three
have energy and spin enough for the third to leave for ever. This shows that **it never does**.

`for_ever_fence` shows that a closed curve stands around the middle that the motion never crosses,
but not how far out it is. Here one is found, with a bound on how far off it is.

1. The motion is watched each time that the two are nearest. Let P take one such moment to the next.
2. `_tube` bounds P for all starts up to a size, with complex numbers for the height and its speed.
   There P is a turn and a small rest.
3. `_WAVES` and `_SIZES` describe a curve K with P(K(t)) = K(t + w) up to an error. A search found
   them, and nothing here rests on that search: `_farthest_miss` bounds the error.
4. `an_almost_closed_curve_has_a_true_one_near` says that a true curve is near K, if the error is
   small enough. It is a known theorem with explicit numbers, and the one step that is not shown.
5. `the_miss_is_small_enough` puts our numbers in. The start is inside, so it stays inside.

**What rests on an argument in words.** The docstrings of `_tube`, `_farthest_miss`, and
`_second_number` say why their bounds hold. The prover checks the equations they start from.

**What it does not say.** Only mirrored motion is fenced. A push off the mirror, however small, is
another start, and nothing here is about it.
"""

from fractions import Fraction
from functools import cache as _cache
from math import isqrt as _isqrt
from operator import mul as _mul

from chemlean import *

_fence = use("for_ever_fence")

_ONE = quantity("1")

# --- 1. The start, and the clock. ---

_K = exact("1/20")  # M / (2 m)
_G = 1 + 8 * _K  # The middle of W, for a third that stays in the middle.
_GAP, _PACE, _PUSH = exact(1), exact("11/10"), exact("1/10")
_SPIN = 2 * _PACE * _GAP  # r^2 times the rate of the angle.
_NEAREST = _SPIN**2 / (2 * _GAP)  # W at the start.
_WEIGHT = 4 * _K / (1 + _K)
# At the start h = 0, so y = 0, and Y = W y' = W h' r / l.
_HIGH = _NEAREST * _PUSH * _GAP / _SPIN
_ENERGY = _NEAREST**2 - (2 + 16 * _K) * _NEAREST + _WEIGHT * _HIGH**2


@theorem
def the_start_could_part():
    """H is above -1, so the third has energy and spin enough to leave."""
    return _fence.above_this_energy_the_third_could_leave() and -1 < _ENERGY < 0


@theorem
def a_clock_that_ends_at_the_nearest():
    """Let W = g + z cos a and W' = -z sin a. Then z' = -b sin a and a' = 1 - b cos a / z.

    Here b = k (q - 8) is the pull that a third off the middle lacks, and g = 1 + 8 k. So by the
    clock a, each full turn ends where W' = 0 again, with W above g: where the two are nearest.
    """
    z, k, q = unknown("z", above=0), unknown("k", above=0), unknown("q")
    c, s = unknown("cos a"), unknown("sin a")
    b = k * (q - 8)
    pace = 1 - b * c / z
    rates = [(z, -b * s), (c, -s * pace), (s, c * pace)]
    more = c**2 + s**2 - 1  # It is 0, and stays so.
    return (
        show(change(z * c, rates) == -z * s)
        and show(change(-z * s, rates) == 1 + k * q - (1 + 8 * k + z * c) + b * more)
        and show(change(more, rates) == 0)
    )


@theorem
def the_rest_of_the_pull():
    """y'' by the clock a, less what it is in the middle, where W = W0 and q = 8.

    With u = a', and W = W0 + w, it is y (1 + 7 / W0) (u - 1) / u + y ((8 - q) / W - 7 w / (W0 W)) / u
    up to its sign. `_tube` bounds the two parts one by one.
    """
    y, q, w = unknown("y"), unknown("q"), unknown("w")
    w0, u = unknown("W0", above=0), unknown("u", above=0)
    with given(w0 + w > 0):
        full = (-y + y * (1 - q) / (w0 + w)) / u
        plain = -y * (1 + 7 / w0)
        return show(
            full - plain
            == -y * (1 + 7 / w0) * (1 / u - 1)
            + y * ((8 - q) / (w0 + w) + 7 * w / (w0 * (w0 + w))) / u
        )


# --- 2. The return, for all starts up to a size. ---

_SCALE = exact("3.383399062896")  # x = X * _SCALE, y = Y / _SCALE: a turn is nearly a circle.
_UNIT = exact("0.000579825293100344")  # J = 1 stands for (x^2 + y^2) / 2 = _UNIT.
_SHARE = exact("0.7651118360643")  # The share of a turn for a start next to the middle.
_STEPS = 2000  # Of one turn of the clock.


def _up(x):
    """A short fraction that is at least x."""
    top = x if isinstance(x, (int, Fraction)) else x.most
    return Fraction(-((-top * 10**18) // 1), 10**18)


def _root(x):
    return _up(sqrt(x * _ONE))


def _wide(x, around):
    """All numbers within `around` of those that x may be."""
    low, high = x.least - around, x.most + around
    return Quantity.bounded((low + high) / 2, x.dimension, (high - low) / 2)


def _widest(x):
    return _up(abs(x))


def _linear_series(state, wave, swing, order):
    """The series of a, a', b, b', which obey y'' = -y (1 + 7 / W0) with W0 = g + swing cos."""
    cos_, sin_, share, rows = [wave[0]], [wave[1]], [], [[x] for x in state]
    least = _G + swing * wave[0]
    for n in range(order):
        before = sum((share[i] * cos_[n - i] for i in range(n)), 0 * _ONE)
        share.append(1 / least if n == 0 else -swing * before / least)
        for i in (0, 2):
            bent = sum((share[j] * rows[i][n - j] for j in range(n + 1)), 0 * _ONE)
            rows[i].append(rows[i + 1][n] / (n + 1))
            rows[i + 1].append((-rows[i][n] - 7 * bent) / (n + 1))
        cos_.append(-sin_[n] / (n + 1))
        sin_.append(cos_[n] / (n + 1))
    return rows


def _linear_steps(swing):
    """For each step: a box for a, a', b, b' all through it, and one for cos and sin. Then the end.

    Each number starts with `room` to spare in its box, and no rate in the box is above room / step.
    So none leaves its box within the step.
    """
    step, state, boxes = 2 * pi / _STEPS, [_ONE, 0 * _ONE, 0 * _ONE, _ONE], []
    for i in range(_STEPS):
        wave = (cos(i * step), sin(i * step))
        ahead = [_wide(x, step.most) for x in wave]
        rooms = [24 * step.most] * 4
        box = [_wide(x, r) for x, r in zip(state, rooms, strict=True)]
        rates = [row[1] for row in _linear_series(box, ahead, swing, 1)]
        moved = [_up(abs(x) * step) for x in rates]
        if not all(far <= room for far, room in zip(moved, rooms, strict=True)):
            raise ChemError("the steps are too long for these bounds")
        # A tighter box, as the rates in the first one bound how far each goes.
        box = [_wide(x, far) for x, far in zip(state, moved, strict=True)]
        boxes.append((box, ahead))
        near = _linear_series(state, wave, swing, 8)
        rest = _linear_series(box, ahead, swing, 9)
        state = [
            sum((c * step**n for n, c in enumerate([*row[:9], last[9]])), 0 * _ONE)
            for row, last in zip(near, rest, strict=True)
        ]
    return boxes, state


def _lacking(size, power):
    """(1 - 4 size^2)^(-power / 2) - 1, for power 1 or 3.

    It bounds (1 + 4 y^2)^(-power / 2) - 1 for all complex y up to this size, as it has the same
    powers of y^2, all with a plus.
    """
    inner = 1 - 4 * size**2
    if inner <= 0:
        raise ChemError("the third is too far out for these bounds")
    return _up(1 / (inner ** ((power - 1) // 2) * sqrt(inner * _ONE)) - 1)


def _tube(size):
    """How far P is from the plain turn by _SHARE, for |x|^2 + |y|^2 <= size^2, both complex.

    In the middle, W is W0 = g + swing cos a, and y and y' are a linear map of their start. Write
    them as that map of a start c that moves. With s = W0(0) / _SCALE for the unit of y / y', c
    starts at (x, y) but for a factor of 1 + w / W0, where w is what W has more than W0. Then c
    moves by what `the_rest_of_the_pull` leaves, and z by b sin a. Both are bounded step by step.

    - `early` bounds w at the start. w solves 2 swing w = -w^2 + 8 k W (s(y) - 2) - (4 k / (1 + k))
      Y^2, as H is fixed. The right side takes the disc of all |w| <= early into its inside, so one
      w in it solves this, and it has no jumps or corners in x and y (Earle and Hamilton).
    - `off` bounds z - swing, and `grown` the length of c. In a step no bound is passed for a first
      time, as the rates at the bounds times the step do not reach them.
    - A linear map with determinant 1 has an inverse with the same four numbers.

    The same argument, with no complex numbers, says that z > 0 and a' > 0 for a real start. So it
    does come back to W' = 0, and stays in these bounds on the way.
    """
    swing = _G * sqrt(1 + _ENERGY / _G**2 * _ONE)
    low, first = swing.least, _G + swing
    unit = first / _SCALE
    boxes, end = _linear_steps(swing)
    step = _up(2 * pi / _STEPS)

    early = Fraction(0)
    for _ in range(60):
        place = _up(unit * size * (1 + early / first))
        pushed = 8 * _K * (first + early) * 2 * _lacking(place, 1)
        pushed += _WEIGHT * (first * size / unit) ** 2
        early = _up((early**2 + pushed) / (2 * swing)) + Fraction(1, 10**15)
    place = _up(unit * size * (1 + early / first))
    pushed = 8 * _K * (first + early) * 2 * _lacking(place, 1) + _WEIGHT * (first * size / unit) ** 2
    if not (early**2 + pushed) / (2 * swing) < early:
        raise ChemError("no bound was found for the gap at the start")

    start_off = _up(early / (first - early))
    grown, off = size * (1 + start_off), early
    begun = grown
    for (a, da, b, db), (c, s) in boxes:
        wide = _root((_widest(a) * unit) ** 2 + (_widest(b) / unit) ** 2)
        fast = _root((_widest(da) * unit) ** 2 + (_widest(db) / unit) ** 2)
        turned, other = _widest(c), _widest(s)
        plain = (_G + swing * c).least
        # Bounds for the whole step, tried a little above those at its start.
        tried, spread = _up(grown * exact("1.02")), _up(off * exact("1.02") + size**2 / 100)
        y, p = wide * tried, fast * tried
        lack = 8 * _lacking(_up(y), 3)
        left = low - spread
        slower = _K * lack * turned / left
        near = plain - spread * turned
        if not (slower < 1 and near > 0):
            raise ChemError("the third is too far out for these bounds")
        one = p * slower / (1 - slower)
        two = y * (1 + 7 / plain) * slower + y * (lack + 7 * spread * turned / plain) / near
        grown_to = _up(grown + step * (fast * one + wide * two / (1 - slower)))
        off_to = _up(off + step * _K * lack * other / (1 - slower))
        if not (grown_to <= tried and off_to <= spread):
            raise ChemError("the steps are too long for these bounds")
        grown, off = grown_to, off_to

    # What the linear map lacks of a turn by _SHARE, entry by entry.
    a, da, b, db = end
    angle = 2 * pi * _SHARE
    lacks = (a - cos(angle), b / unit**2 - sin(angle), da * unit**2 + sin(angle), db - cos(angle))
    lacks = _up(sum(abs(x) for x in lacks))
    last = _up(off / (first - off))
    return _up(size * start_off + (grown - begun) + grown * (lacks + last * (1 + lacks)))
