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

**What it does not say.** How near is near enough: Moser's theorem names no distance. And only
mirrored starts are fenced. Off the mirror, the same motions are known to be unsteady when the
ellipse is a circle (note 4). With the third in the middle, at rest, nothing new is claimed.
"""

from itertools import accumulate as _accumulate

from chemlean import *

_ORDER, _STEPS = 30, 72  # Powers of the angle in each step, and steps in one turn.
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
    return show(
        _by_angle(_by_angle(near)) == 1 + _M / (2 * _m) * pull - near
    ) and show(_by_angle(_by_angle(high)) == -high + high * (1 - pull) / near)


@theorem
def the_energy_by_the_angle():
    """H = W'^2 + W^2 - 2 W - 8 k W s + (4 k / (1 + k)) (W y' - y W')^2 is fixed, with s = r / d.

    So is d^2 - r^2 / 4 - h^2, which is 0 at the start.
    """
    near, high, k = _closeness(), _h / _r, _M / (2 * _m)
    fast, up = _by_angle(near), _by_angle(high)
    total = (
        fast**2 + near**2 - 2 * near - 8 * k * near * _r / _d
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
        pull = (
            show(4 * y**2 * s**2 == small * (1 + s))
            and show(
                s**2 * (8 * s**3 - 8 + 48 * y**2)
                == small**2 * (12 + 24 * s + 16 * s**2 + 8 * s**3)  # All above 0.
            )
        )
    with given(w0 + w > 0):
        share = show(1 / (w0 + w) == 1 / w0 - w / w0**2 + w**2 / (w0**2 * (w0 + w)))
    return pull and share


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
        a2s, abs_, b2s = squares
        new = (_times(one, a2s, n), _times(two, a2s, n), _times(one, b2s, n), _times(two, b2s, n))
        for part, value, count in zip(cubes, new, (1, 3, 3, 1), strict=True):
            part.append(count * value)
        w = [y[i] for i in _SECOND]
        for i, part in enumerate(mixes):
            part.append(
                sum(_times(f, w[j], n) for f, j in ((one, i), (two, i - 1)) if 0 <= j < 3)
            )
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
    step = 2 * pi / _STEPS
    for i in range(_STEPS):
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
