"""Motion whose far future cannot be foretold: the logistic map and a double pendulum.

The logistic map is the simplest rule that doubles its period on the way to chaos, and at r = 4 it
can be solved. A double pendulum is the same story for a real swinging thing: tiny swings are
regular, large ones are chaotic. Both are followed in whole numbers that are rounded after each
step (`_S` below), because exact fractions would double in length at every step. So a path here
is the path of the rounded rule. Its rounding error grows as fast as any other doubt, which is why
every start differs from its twin by far more than the rounding. Nothing here has a number for the
weather; it is only the same sum: a doubt that doubles every day is spent after a few weeks.
"""

from chemlean import *

_oscillations = use("oscillations")
_constants = use("constants")

_S = 10**60  # The logistic map counts in units of 1 / _S. Rounding is down, by less than one unit.


def _fixed(x):
    """An exact number as a whole number of units of 1 / _S, rounded down."""
    return (x.numerator * _S) // x.denominator


def _step(r, x):
    """One step of x -> r x (1 - x), in units of 1 / _S."""
    return (r * x // _S) * (_S - x) // _S


def logistic(r, x):
    """One step of the logistic map x -> r x (1 - x), for exact `r` and `x`, rounded to 1e-60."""
    if not (0 <= r <= 4 and 0 <= x <= 1):
        raise ChemError("the logistic map is followed for r between 0 and 4, and x between 0 and 1")
    return exact(_step(_fixed(r), _fixed(x))) / _S


def _return_to_the_top(r, doublings):
    """How far the middle of the map is from itself after 2^doublings steps, in units of 1 / _S."""
    x = _S // 2
    for _ in range(2**doublings):
        x = _step(r, x)
    return x - _S // 2


def _find(low, high, doublings):
    """Bisect for the r between `low` and `high` where the middle comes back to itself."""
    below = _return_to_the_top(low, doublings) > 0
    for _ in range(200):
        middle = (low + high) // 2
        if (_return_to_the_top(middle, doublings) > 0) == below:
            low = middle
        else:
            high = middle
    return (low + high) // 2


def doubling_parameters(count):
    """The values of r where the cycle through the middle of the map has length 1, 2, 4, 8, ...

    At the n-th one, the middle point is itself on a cycle of length 2^n, which is as stable as a
    cycle gets. They are found by searching, and only the first two are known in closed form:
    r = 2 and r = 1 + sqrt(5). Each later one is looked for in the interval where the earlier gaps,
    shrunk by 3 to 8 times, say it is. The search ends if that interval does not hold exactly one.
    """
    if count < 2:
        raise ChemError("ask for at least two values: the first two are known without searching")
    found = [2 * _S, _S + _isqrt(5 * _S * _S)]
    for doublings in range(2, count):
        gap = found[-1] - found[-2]
        low, high = found[-1] + gap // 8, found[-1] + gap // 3
        if (_return_to_the_top(low, doublings) > 0) == (_return_to_the_top(high, doublings) > 0):
            raise ChemError(f"no single cycle of length {2**doublings} where it was expected")
        found.append(_find(low, high, doublings))
    return [exact(x) / _S for x in found]


def _isqrt(n):
    """The whole-number square root, rounded down, by Newton's method."""
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def _gaps_are_small(first, second, third):
    """The last gap, between the second and third values, is below a tenth."""
    return third - second < exact("0.1")


@law(when=_gaps_are_small)
def feigenbaum_scaling(first, second, third):
    """Each gap between successive period doublings is about 4.67 times smaller than the last.

    Approximate: to 0.1% once the last gap is below a tenth, and better for later ones.
    """
    return abs((second - first) / (third - second) - exact("4.669")) < exact("0.005")


def _is_two_cycle(r, first, second):
    """The two points swap places under the map, which is true if each steps to the other."""
    return agrees(first * r * (1 - first), second) and agrees(second * r * (1 - second), first)


def _beyond_three(r, first, second):
    """r is above 3, where the map first has a cycle of length two, and the points are on one."""
    return r > 3 and _is_two_cycle(r, first, second)


@law(when=_beyond_three)
def two_cycle_slope(r, first, second):
    """The slopes of the map along a cycle of length two multiply to 4 + 2 r - r^2.

    The cycle is stable while that is between -1 and 1, and it doubles to length four at -1.
    """
    slope = r * (1 - 2 * first) * r * (1 - 2 * second)
    return agrees(slope, 4 + 2 * r - r**2)


def two_cycle(r):
    """The two points of the cycle of length two, for r above 3."""
    root = sqrt((r + 1) * (r - 3))
    return (r + 1 - root) / (2 * r), (r + 1 + root) / (2 * r)


def cycle_exponent(r, x, length):
    """The Lyapunov exponent of a cycle: the log of its slope, per step, in the long run.

    The distance between two nearby paths on the cycle is multiplied by `exp` of this each step.
    `x` is a point of the cycle, and `length` is the number of steps back to it.
    """
    slope = exact(1)
    for _ in range(length):
        slope *= abs(r * (1 - 2 * x))
        x = r * x * (1 - x)
    return log(slope) / length


def _the_full_map(r, x, length):
    """r is 4, and the point `x` comes back to itself after `length` steps."""
    if r != 4:
        return False
    for _ in range(length):
        x = r * x * (1 - x)
    return abs(x - x) < exact(1) and agrees(x, x)


def _on_a_cycle_of_the_full_map(r, k, length):
    """r is 4 and the point is sin^2(k pi / (2^length - 1)), which comes back to itself."""
    return r == 4 and 0 < k < 2**length - 1


def _cycle_point(k, length):
    """The point sin^2(k pi / (2^length - 1)) of the full map. Doubling the angle is one step."""
    return sin(k * pi / (2**length - 1)) ** 2


@law(when=_on_a_cycle_of_the_full_map)
def full_map_exponent(r, k, length):
    """At r = 4 every cycle has the exponent log 2, which is the most the map can have.

    The point sin^2(k pi / (2^n - 1)) is on a cycle of length n or a divisor of n, because one step
    doubles the angle, and 2^n times the angle is the angle again, less whole turns. Its slope
    along the way is exactly plus or minus 2 each step.
    """
    return agrees(cycle_exponent(r, _cycle_point(k, length), length), log(exact(2)))


def _raw_steps_to_part(start, limit):
    """Follow two paths of the map at r = 4 that start `start` apart until they are `limit` apart.

    It does this from four starting points and gives the average number of steps. It knows no
    exponent, and counts the steps.
    """
    total = 0
    for first in (_S * 3 // 10, _S // 7, _S * 5 // 8, _S * 9 // 10):
        one, other, steps = first, first + _fixed(start), 0
        while abs(one - other) < _fixed(limit):
            one, other, steps = _step(4 * _S, one), _step(4 * _S, other), steps + 1
        total += steps
    return exact(total) / 4


def _a_small_start(start, limit):
    """The start is below a thousandth of the limit, and the limit below a tenth."""
    return start * 1000 < limit and limit * 10 < 1


@reduction(
    of=_raw_steps_to_part,
    when=_a_small_start,
    tried=[
        (exact(1) / 2**40, exact(1) / 64),
        (exact(1) / 2**30, exact(1) / 100),
        (exact(1) / 2**50, exact(1) / 16),
    ],
    within=exact("0.1"),
)
def steps_to_part(start, limit):
    """Two paths of the map at r = 4 that start `start` apart are `limit` apart after this many steps.

    The gap doubles each step, so the answer is the log of limit over start, over log 2. It is an
    average over starting points, since the map stretches more in some places than others.
    """
    return log(limit / start) / log(exact(2))


def _wide_enough(first, later, time, rate):
    """The gap is still small: below a hundredth of a radian."""
    return later < exact("0.01")


@law(when=_wide_enough)
def grows_exponentially(first, later, time, rate):
    """While a gap between two paths is small, it has grown by at least e^(rate x time).

    This is what chaos means: the exponent is positive, and the gap is multiplied, not added to.
    """
    return later >= first * exp(rate * time)


# A double pendulum: two equal arms of length 1, two equal bobs of mass 1, in a gravity of 1. Time
# is counted in units of the square root of length over gravity, which is 0.32 s for one metre.
# Angles are in radians from straight down, and the numbers are in units of 1e-30.

_P = 10**30
_PI = 3141592653589793238462643383279


def _sine_and_cosine(x):
    """Both of an angle in units of 1e-30: Taylor series for a quarter, then doubled twice."""
    y = ((x + _PI) % (2 * _PI) - _PI) // 4
    sine, cosine, up, down = y, _P, y, _P
    for k in range(1, 12):
        up = -up * y // _P * y // _P // (2 * k * (2 * k + 1))
        down = -down * y // _P * y // _P // ((2 * k - 1) * 2 * k)
        sine, cosine = sine + up, cosine + down
    for _ in range(2):
        sine, cosine = 2 * sine * cosine // _P, cosine * cosine // _P - sine * sine // _P
    return sine, cosine


def _accelerations(one, two, speed_one, speed_two):
    """How fast the two turning speeds change, from the Lagrangian of the two arms."""
    s1, c1 = _sine_and_cosine(one)
    s2, c2 = _sine_and_cosine(two)
    sine, cosine = (s1 * c2 - c1 * s2) // _P, (c1 * c2 + s1 * s2) // _P
    sine_mixed = (s1 * (c2 * c2 // _P - s2 * s2 // _P) - c1 * (2 * s2 * c2 // _P)) // _P
    share = 3 * _P - (2 * cosine * cosine // _P - _P)
    w1, w2 = speed_one * speed_one // _P, speed_two * speed_two // _P
    first = (-3 * s1 - sine_mixed - 2 * sine * (w2 + w1 * cosine // _P) // _P) * _P // share
    second = (2 * sine * (2 * w1 + 2 * c1 + w2 * cosine // _P) // _P) * _P // share
    return first, second


def _runge_kutta(state, step):
    """One step of the fourth-order Runge-Kutta method."""

    def rates(s):
        a, b = _accelerations(*s)
        return (s[2], s[3], a, b)

    def moved(s, k, share):
        return tuple(x + y * share // _P for x, y in zip(s, k, strict=True))

    k1 = rates(state)
    k2 = rates(moved(state, k1, step // 2))
    k3 = rates(moved(state, k2, step // 2))
    k4 = rates(moved(state, k3, step))
    return tuple(
        x + step * (a + 2 * b + 2 * c + d) // (6 * _P)
        for x, a, b, c, d in zip(state, k1, k2, k3, k4, strict=True)
    )


def double_pendulum(first, second, time, step):
    """The two angles after `time`, for a double pendulum let go at rest from two angles.

    Angles are exact numbers of radians, `time` and `step` are in units of the square root of
    length over gravity. The path is the path of the Runge-Kutta method of that step, so it is
    an estimate, with no bound. The error of one step is below 1e-6 here, and for a chaotic start
    the path leaves the true one after the gap has grown to about 1.
    """
    size = _fixed(step)
    state = (_fixed(first), _fixed(second), 0, 0)
    for _ in range(_fixed(time) // size):
        state = _runge_kutta(state, size)
    return exact(state[0]) / _P, exact(state[1]) / _P


def energy_of_pendulum(first, second, speed_one, speed_two):
    """The energy of the double pendulum in these units: moving plus the height of the bobs."""
    s1, c1 = _sine_and_cosine(_fixed(first))
    s2, c2 = _sine_and_cosine(_fixed(second))
    cosine = (c1 * c2 + s1 * s2) // _P
    w1, w2 = _fixed(speed_one), _fixed(speed_two)
    moving = w1 * w1 // _P + w2 * w2 // (2 * _P) + w1 * w2 // _P * cosine // _P
    return exact(moving - 2 * c1 - c2) / _P
