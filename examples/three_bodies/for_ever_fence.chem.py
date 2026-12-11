"""Starts that have energy enough to part and never do, as a fence stands around them.

Two equal masses m mirror each other in an axis, and a third mass M moves along that axis. The
three start in a row, with the third in the middle: then the two go round on ellipses for ever
(Euler). What of a third that starts a little off the middle, or moves a little? Below a certain
energy it cannot leave (`stays_together_is_right` in `for_ever_after`). Above it, it could. This
shows, for four pairs of masses and ellipses above that energy, that **it never does**, if it starts
near enough.

The way is that of Arnold and Moser. The motion is watched each time that the two are nearest. If
the third then turns about the middle by a share of a turn that changes with its distance, closed
curves stand around the middle that the motion never crosses. To know that, four numbers are
needed. None of them is a question of luck, so bounds on them are a proof.

1. `gravity_becomes_two_equations`: with the angle for a clock, gravity is two short equations, and
   from nearest to nearest is one full turn.
2. `_first_orders` works out how the motion near the middle goes, to third order, with bounds.
3. `_turning` reads the four numbers off it.
4. `a_twist_makes_fences`: Moser's theorem. It is known, and it is the one step that is not shown.

**What it does not say.** How near is near enough: Moser's theorem names no distance.
`for_ever_fence_named` finds one for a single start. And only mirrored starts are fenced. Off the mirror, the same motions are known to be unsteady when the
ellipse is a circle (note 4).

**What was known.** M. Shibayama showed the same for ellipses that are nearly circles (RIMS
Kokyuroku, Kyoto, 2009; only a summary was read). There the energy is too low for the third to
leave anyway. We found no source for the long ellipses below, and nobody in the field was asked.
"""

from dataclasses import dataclass as _dataclass
from itertools import accumulate as _accumulate

from chemlean import *

_ORDER = 30  # Powers of the angle in each step.
_ONE = quantity("1")


# --- 1. Gravity, with the angle for a clock. ---

_G = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m, _M = unknown("m", "kg", above=0), unknown("M", "kg", above=0)
_r, _p = unknown("r", "m", above=0), unknown("r'", "m/s")
_h, _k = unknown("h", "m"), unknown("h'", "m/s")
_d, _l = unknown("d", "m", above=0), unknown("l", "m^2/s", above=0)

# The gap r of the two, the height h of the third over their middle, and d from it to each of them.
# l is r^2 times the rate of the angle, and is fixed. d^2 = r^2 / 4 + h^2 gives the rate of d.
_NEWTON = [
    (_r, _p),
    (_p, _l**2 / _r**3 - 2 * _G * _m / _r**2 - _G * _M * _r / _d**3),
    (_h, _k),
    (_k, -_G * (2 * _m + _M) * _h / _d**3),
    (_d, (_r * _p / 4 + _h * _k) / _d),
]


_IN_THE_MIDDLE = [_r == quantity("2 m"), _h == quantity("0 m"), _d == quantity("1 m")]


def _by_angle(formula):
    """How fast a formula changes for each unit of the angle, as angle' = l / r^2."""
    return change(formula, _NEWTON) * _r**2 / _l


def _closeness():
    """W = l^2 / (2 G m r)."""
    return _l**2 / (2 * _G * _m * _r)


@theorem
def gravity_becomes_two_equations():
    """Let W = l^2 / (2 G m r), y = h / r, k = M / (2 m), and q = (r / d)^3. Then by the angle

        W'' = 1 + k q - W     and     y'' = -y + y (1 - q) / W.

    As d^2 = r^2 / 4 + h^2, q is (1/4 + y^2)^(-3/2). Only k is left of all the numbers.
    """
    near, high, pull = _closeness(), _h / _r, (_r / _d) ** 3
    return show(_by_angle(_by_angle(near)) == 1 + _M / (2 * _m) * pull - near) and show(
        _by_angle(_by_angle(high)) == -high + high * (1 - pull) / near
    )


@theorem
def the_energy_by_the_angle():
    """H = W'^2 + W^2 - 2 W - 8 k W s + (4 k / (1 + k)) (W y' - y W')^2 is fixed, with s = r / d.

    So is d^2 - r^2 / 4 - h^2, which is 0 at the start.
    """
    near, high, k = _closeness(), _h / _r, _M / (2 * _m)
    fast, up = _by_angle(near), _by_angle(high)
    total = (
        fast**2
        + near**2
        - 2 * near
        - 8 * k * near * _r / _d
        + 4 * k / (1 + k) * (near * up - high * fast) ** 2
    )
    with given(_d**2 == _r**2 / 4 + _h**2, example=_IN_THE_MIDDLE):
        energy = show(_by_angle(total) == 0)
    return energy and show(change(_d**2 - _r**2 / 4 - _h**2, _NEWTON) == quantity("0 m^2/s"))


# --- 2. Near the middle, to third order. ---
#
# Let y be y1 + y3 + ..., and W be W0 + W2 + ..., by powers of how far off the middle it starts.
# W2 has no odd orders and y no even ones, as turning y to -y turns a motion to a motion.


@theorem
def the_orders_of_the_two_equations():
    """With V = 1 / W0 and g = 1 + 8 k, the orders obey these, and W0 = g (1 + e cos a) does:

        W0'' = g - W0                     y1'' = -y1 (1 + 7 V)
        W2'' = -W2 - 48 k y1^2            y3'' = -y3 (1 + 7 V) + 48 V y1^3 + 7 V^2 W2 y1

    They come from q = 8 - 48 y^2 + ... and 1 / W = V - V^2 W2 + .... What is left out is of order
    4 in each. Here q is bounded through s^2 = 1 / (1 + 4 y^2), so that q = 8 s^3.
    """
    s, y = unknown("s", above=0), unknown("y")
    w0, w = unknown("W0", above=0), unknown("W2")
    with given(s**2 * (1 + 4 * y**2) == 1, s <= 1, example=[s == 1, y == 0]):
        # 8 s^3 - 8 + 48 y^2 is between 0 and 480 y^4, written without a root by x = s.
        small = 1 - s
        pull = show(4 * y**2 * s**2 == small * (1 + s)) and show(
            s**2 * (8 * s**3 - 8 + 48 * y**2)
            == small**2 * (12 + 24 * s + 16 * s**2 + 8 * s**3)  # All above 0.
        )
    with given(w0 + w > 0):
        share = show(1 / (w0 + w) == 1 / w0 - w / w0**2 + w**2 / (w0**2 * (w0 + w)))
    return pull and share


@theorem
def the_third_order_is_put_together_right():
    """Put y = t y1 + t^3 y3 in y (-7 + 48 y^2) (V - t^2 V^2 W2), the part of y'' that is pulled.

    What is not of order 1 or 3 in t, as in `the_orders_of_the_two_equations`, has a factor t^5.
    Likewise 8 - 48 y^2 is 8 - 48 t^2 y1^2 up to t^4. So 7, 48, and 7 are the numbers to use.
    """
    t, one, three = unknown("t"), unknown("y1"), unknown("y3")
    v, w = unknown("V"), unknown("W2")
    y = t * one + t**3 * three
    pulled = y * (-7 + 48 * y**2) * (v - t**2 * v**2 * w)
    first, third = -7 * v * one, -7 * v * three + 48 * v * one**3 + 7 * v**2 * w * one
    rest = (
        7 * v**2 * w * three
        + 48 * v * (3 * one**2 * three + 3 * t**2 * one * three**2 + t**4 * three**3)
        - 48 * v**2 * w * (one + t**2 * three) ** 3
    )
    return show(pulled == t * first + t**3 * third + t**5 * rest) and show(
        y**2 == t**2 * one**2 + t**4 * (2 * one * three + t**2 * three**2)
    )


@theorem
def the_start_of_the_second_order():
    """Where the two are nearest, W' = 0 and W0 = g (1 + e). All starts are to have one energy H.

    With y = x and y' = v there, W2 is then -(32 k W0 x^2 + (4 k / (1 + k)) W0^2 v^2) / (2 g e).
    That makes the second order of H zero, with s = 2 - 4 x^2 + ....
    """
    k, e = unknown("k", above=0), unknown("e", above=0)
    x, v = unknown("x"), unknown("v")
    g = 1 + 8 * k
    w0, weight = g * (1 + e), 4 * k / (1 + k)
    second = -(32 * k * w0 * x**2 + weight * w0**2 * v**2) / (2 * g * e)
    order = 2 * w0 * second - 2 * second - 8 * k * (2 * second - 4 * w0 * x**2)
    return show(order + weight * w0**2 * v**2 == 0)


def _wide(x, around):
    """All numbers within `around` of those that x may be."""
    low, high = x.least - around, x.most + around
    return Quantity.bounded((low + high) / 2, x.dimension, (high - low) / 2)


def _times(one, two, n):
    """The coefficient n of the product of two series."""
    return sum(one[i] * two[n - i] for i in range(n + 1))


# The places of the numbers in a state: y1 for x = 1 and for v = 1, the parts of W2 by x^2, x v,
# v^2, and those of y3 by x^3, x^2 v, x v^2, v^3. After each comes its rate.
_FIRST, _SECOND, _THIRD = (0, 2), (4, 6, 8), (10, 12, 14, 16)


def _series(state, wave, k, e, order):
    """The power series in the angle of all 18 numbers, from a state and (cos a, sin a) there."""
    g = 1 + 8 * k
    cos_, sin_ = [wave[0]], [wave[1]]
    y = [[x] for x in state]
    v, vv, squares, cubes, mixes = [], [], [[], [], []], [[] for _ in _THIRD], [[] for _ in _THIRD]
    least = g * (1 + e * wave[0])  # W0 at the start of the step.
    for n in range(order):
        # V W0 = 1 gives each coefficient of V from those before it.
        v.append(1 / least if n == 0 else -g * e * _times(v, cos_[1:], n - 1) / least)
        vv.append(_times(v, v, n))
        one, two = y[0], y[2]
        a2, ab, b2 = (_times(a, b, n) for a, b in ((one, one), (one, two), (two, two)))
        for part, new in zip(squares, (a2, 2 * ab, b2), strict=True):
            part.append(new)
        # y1^3 and y1 W2, by x^3, x^2 v, x v^2, and v^3.
        a2s, _, b2s = squares
        new = (_times(one, a2s, n), _times(two, a2s, n), _times(one, b2s, n), _times(two, b2s, n))
        for part, value, count in zip(cubes, new, (1, 3, 3, 1), strict=True):
            part.append(count * value)
        w = [y[i] for i in _SECOND]
        for i, part in enumerate(mixes):
            part.append(sum(_times(f, w[j], n) for f, j in ((one, i), (two, i - 1)) if 0 <= j < 3))
        bend = {i: -y[i][n] - 7 * _times(v, y[i], n) for i in (*_FIRST, *_THIRD)}
        for i, square in zip(_SECOND, squares, strict=True):
            bend[i] = -y[i][n] - 48 * k * square[n]
        for i, cube, mix in zip(_THIRD, cubes, mixes, strict=True):
            bend[i] += 48 * _times(v, cube, n) + 7 * _times(vv, mix, n)
        for i, value in bend.items():
            y[i].append(y[i + 1][n] / (n + 1))
            y[i + 1].append(value / (n + 1))
        cos_.append(-sin_[n] / (n + 1))
        sin_.append(cos_[n] / (n + 1))
    return y


def _held(state, wave, k, e, step):
    """A box that the state does not leave in a step, and one for the wave.

    Say that each number starts in the box with `room` to spare on both sides, and that its rate
    anywhere in the box, times the step, is at most `room`. Then there is no first moment at which
    it leaves.
    """
    ahead = [_wide(x, step.most) for x in wave]
    room = [exact("1/1000")] * len(state)
    for _ in range(40):
        box = [_wide(x, r) for x, r in zip(state, room, strict=True)]
        rates = [s[1] for s in _series(box, ahead, k, e, 1)]
        moved = [(abs(rate) * step).most for rate in rates]
        if all(far <= r for far, r in zip(moved, room, strict=True)):
            return box, ahead
        room = [max(r, 2 * far) for far, r in zip(moved, room, strict=True)]
    raise ChemError("the steps are too long for these bounds")


def _first_orders(k, e):
    """The 18 numbers after one full turn, with bounds."""
    g, o, one = 1 + 8 * k, 0 * _ONE, _ONE
    w0 = g * (1 + e)
    by_place = -32 * k * w0 / (2 * g * e)
    by_speed = -4 * k / (1 + k) * w0**2 / (2 * g * e)
    state = [one, o, o, one, by_place, o, o, o, by_speed, o, *[o] * 8]
    # All goes fastest at the far end, where W0 is g (1 - e). More steps only cost time.
    steps = 16 + (16 / (1 - e)).most.__ceil__()
    step = 2 * pi / steps
    for i in range(steps):
        wave = (cos(i * step), sin(i * step)) if i else (one, o)
        box, ahead = _held(state, wave, k, e, step)
        near = _series(state, wave, k, e, _ORDER)
        # Taylor: what is left out is the next term, at some moment within the step.
        rest = _series(box, ahead, k, e, _ORDER + 1)
        state = [
            _sum_of_powers([*row[: _ORDER + 1], last[_ORDER + 1]], step)
            for row, last in zip(near, rest, strict=True)
        ]
    return state


def _sum_of_powers(parts, x):
    """parts[0] + parts[1] x + parts[2] x^2 + ..."""
    *_, total = _accumulate(reversed(parts), lambda so_far, part: so_far * x + part)
    return total


# --- 3. The four numbers. ---


@theorem
def there_and_back_are_alike():
    """The linear part of one return, (x, v) to (a x + b v, c x + d v), has a = d if b is not 0.

    Run backwards, the motion obeys the same two equations. So the return undone is the return with
    v turned to -v before and after, and the one after the other changes nothing.
    """
    a, b, c, d = (unknown(name) for name in "abcd")
    there = ((a, b), (c, d))
    back = ((a, -b), (-c, d))  # With v turned before and after.
    corner = sum(back[0][i] * there[i][1] for i in range(2))  # Of the two in a row: it is 0.
    with given(b != 0, example=[b == 1]):
        return show(corner / b == a - d)


def _turned(one, two):
    """The product of two complex numbers, as pairs."""
    return (one[0] * two[0] - one[1] * two[1], one[0] * two[1] + one[1] * two[0])


@theorem
def a_third_order_is_four_turns():
    """With z = x + i y, any third order in x and y is c0 z^3 + c1 z^2 z* + c2 z z*^2 + c3 z*^3.

    Let f0 x^3 + f1 x^2 y + f2 x y^2 + f3 y^3 be a part of it. Then c1 = (3 f0 - i f1 + f2 - 3 i f3)
    / 8, and the others are as below. Each is written as (real part, imaginary part).
    """
    x, y = unknown("x"), unknown("y")
    f = [unknown(f"f{i}") for i in range(4)]
    z, back = (x, y), (x, -y)
    parts = [
        ((f[0] - f[2]) / 8, (f[3] - f[1]) / 8),
        ((3 * f[0] + f[2]) / 8, -(f[1] + 3 * f[3]) / 8),
        ((3 * f[0] + f[2]) / 8, (f[1] + 3 * f[3]) / 8),
        ((f[0] - f[2]) / 8, (f[1] - f[3]) / 8),
    ]
    total = [0 * x, 0 * x]
    for i, part in enumerate(parts):
        term = part
        for way in [z] * (3 - i) + [back] * i:
            term = _turned(term, way)
        total = [a + b for a, b in zip(total, term, strict=True)]
    whole = f[0] * x**3 + f[1] * x**2 * y + f[2] * x * y**2 + f[3] * y**3
    return show(total[0] == whole) and show(total[1] == 0)


@_dataclass(frozen=True)
class _Turning:
    """What one return does near the middle. `slip`, `spread`, and `growth` have to be 0.

    Each return turns by a share whose cosine is trace / 2, and by `twist` times the square of the
    distance more than that. The distance is in units that depend on the case, so only whether
    `twist` is 0 says something.
    """

    trace: object
    twist: object
    slip: object
    spread: object
    growth: object


def _turning(k, e):
    """What one return does near the middle, for M = 2 k m and an ellipse of shape e.

    After one full turn the two are nearest again up to `late`, as W2' = g e late there. With x and
    v in units that make the linear part a pure turn, the average of the third order over all
    directions is what is left of it after any change of the coordinates (Birkhoff).
    """
    g, y = 1 + 8 * k, _first_orders(k, e)
    a, c, b, d = y[:4]  # By column: what x = 1 becomes, and then what v = 1 does.
    late = [y[i + 1] / (g * e) for i in _SECOND]
    rates = (a, b), (c, d)
    bends = [-x * (1 + 7 / (g * (1 + e))) for x in rates[0]]
    moved = []
    for place, pace in ((0, rates[1]), (1, bends)):
        more = [pace[0] * late[0], pace[0] * late[1] + pace[1] * late[0]]
        more += [pace[0] * late[2] + pace[1] * late[1], pace[1] * late[2]]
        moved.append([y[i + place] + extra for i, extra in zip(_THIRD, more, strict=True)])
    unit = sqrt(-b / c)
    f, h = moved
    across = [f[0] * unit, f[1], f[2] / unit, f[3] / unit**2]
    along = [h[0] * unit**2, h[1] * unit, h[2], h[3] / unit]
    # c1 of `a_third_order_is_four_turns`, for the one plus i times the other.
    real = (3 * across[0] + across[2] + along[1] + 3 * along[3]) / 8
    other = (3 * along[0] + along[2] - across[1] - 3 * across[3]) / 8
    turn = _turned((real, other), (a, b / unit))
    return _Turning(a + d, turn[1], a - d, a * d - b * c - 1, turn[0])


def _may_be_zero(x):
    return x.least <= 0 <= x.most


def _not_zero(x):
    return not _may_be_zero(x)


def _has_a_twist(k, e):
    """Whether the bounds show all that Moser's theorem asks for.

    A turn by a share of 1, 1/2, 1/3, or 1/4 has trace 2, -2, -1, or 0. The last line has to hold
    for any right calculation, so it catches some wrong ones. It does not catch them all: with 47
    for the 48 of y1^3 it still holds, as that is a motion too, though not that of gravity.
    """
    got = _turning(k, e)
    asked = -2 < got.trace < 2 and all(_not_zero(got.trace - x) for x in (-1, 0))
    return (
        asked
        and _not_zero(got.twist)
        and all(_may_be_zero(x) for x in (got.slip, got.spread, got.growth))
    )


def _could_part(k, e):
    """Whether H = -g^2 (1 - e^2) is below 0, and above the -1 that the third needs to leave."""
    return 0 < (1 + 8 * k) ** 2 * (1 - e**2) < 1


@theorem
def above_this_energy_the_third_could_leave():
    """For the motion on ellipses, H = -g^2 (1 - e^2). For a third far away, H can be just over -1.

    At the nearest, W' = 0, y = y' = 0, s = 2, and W = g (1 + e). Far away s is 0 in the end. With
    the two on a circle W = 1 and W' = 0, and with the third at rest there, H = -1. So a motion with
    H above -1 has energy and spin enough for the third to leave, and to move on at some speed.
    """
    k, e = unknown("k", above=0), unknown("e", above=0)
    g = 1 + 8 * k
    near = g * (1 + e)
    return show(near**2 - 2 * near - 8 * k * near * 2 == -(g**2) * (1 - e**2))


@theorem
def a_twist_makes_fences():
    """Moser's theorem, for a map of a small disc round 0 that keeps 0 and area.

    Say that near 0 it turns by a share that is not 1, 1/2, 1/3, or 1/4 of a turn, and that the
    first order of the twist is not 0. Then in each disc round 0, however small, there are closed
    curves round 0 that the map takes to themselves. What starts inside one never leaves it.

    The return from nearest to nearest at one energy is such a map. It keeps the area in h and its
    momentum, as any return of a motion with a fixed energy does (Siegel and Moser, section 22).
    """
    return sorry(
        "known: C. L. Siegel and J. K. Moser, Lectures on Celestial Mechanics (1971), sections 31"
        " to 34; J. Moser, On invariant curves of area-preserving mappings of an annulus, Nachr."
        " Akad. Wiss. Goettingen (1962) 1-20. An analytic map that keeps area, with a fixed point"
        " whose eigenvalue has size 1 and no power 1, 2, 3, or 4 equal to 1, and with a first"
        " Birkhoff coefficient other than 0, has closed invariant curves in each neighbourhood"
    )


# --- 4. Starts that never part. ---

_SHAPES = (
    # M / m, and e: how far from a circle the ellipse of the two is.
    ("1/10", "3/4"),
    ("1/10", "4/5"),
    ("1/10", "9/10"),
    ("1/1000", "1/2"),
)


@theorem
def a_third_near_the_middle_never_leaves():
    """For each pair in `_SHAPES` the three stay together for ever, if the third starts near enough.

    The two have mass m and the third M. At the start the two are nearest, at a gap r, and move
    across it. The third is at a height h over their middle, and moves along the axis at h'. With
    l^2 = G (2 m + 8 M) r / 2 (1 + e) for h = h' = 0, the two go round on ellipses of shape e. Keep
    the energy and the spin of that motion. Then there is a distance such that every start with a
    smaller h and h' stays for ever. All of them have energy and spin enough for the third to leave.

    The energy, the spin, and the numbers in `_turning` change without jumps, and what is asked of
    them has room to spare. So the same is true of all near masses, energies, and spins.
    """
    return (
        gravity_becomes_two_equations()
        and the_energy_by_the_angle()
        and the_orders_of_the_two_equations()
        and the_third_order_is_put_together_right()
        and the_start_of_the_second_order()
        and there_and_back_are_alike()
        and a_third_order_is_four_turns()
        and above_this_energy_the_third_could_leave()
        and all(_could_part(exact(m) / 2, exact(e)) for m, e in _SHAPES)
        and all(_has_a_twist(exact(m) / 2 * _ONE, exact(e) * _ONE) for m, e in _SHAPES)
        and a_twist_makes_fences()
    )


@main
def show_the_four_numbers():
    """The trace, and the twist, for each pair of masses and shapes."""
    for m, e in _SHAPES:
        got = _turning(exact(m) / 2 * _ONE, exact(e) * _ONE)
        print(f"M = {m} m, e = {e}: trace {got.trace}, twist {got.twist}")
