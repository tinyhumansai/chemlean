"""Motion whose far future cannot be foretold: the logistic map and a double pendulum.

The logistic map is the simplest rule that doubles its period on the way to chaos, and at r = 4 it
can be solved. A double pendulum is the same story for a real swinging thing: tiny swings are
regular, large ones chaotic. Both are followed in whole numbers rounded after every step, because
exact fractions would double in length each time. A path here is the path of the rounded rule, and
its rounding error grows as fast as any other doubt, so every start is far from its twin compared
with the rounding. The weather is the same sum with no numbers: a doubt that keeps doubling is
spent after a while, and a better start buys only a little more time.
"""

from chemlean import *

_oscillations = use("oscillations")
_constants = use("constants")

_S = 10**60  # The logistic map counts in units of 1 / _S, rounding down.
_P = 10**30  # The pendulum counts in units of 1 / _P, rounding down.
_PI = 3141592653589793238462643383279


def _fixed(x, scale=_S):
    """An exact number as a whole number of units of 1 / scale, rounded down."""
    return (x.numerator * scale) // x.denominator


def _step(r, x):
    """One step of x -> r x (1 - x), in units of 1 / _S."""
    return (r * x // _S) * (_S - x) // _S


def _isqrt(n):
    """The whole-number square root, rounded down, by Newton's method."""
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def _return_to_the_top(r, doublings):
    """How far the middle of the map is from itself after 2^doublings steps, in units of 1 / _S."""
    x = _S // 2
    for _ in range(2**doublings):
        x = _step(r, x)
    return x - _S // 2


def doubling_parameters(count):
    """The values of r where the cycle through the middle of the map has length 1, 2, 4, 8, ...

    At the n-th, the middle point is on a cycle of length 2^n, which is as stable as a cycle gets.
    Only the first two are known in closed form: r = 2 and r = 1 + sqrt(5). Each later one is
    searched for in the interval where the earlier gaps, shrunk 3 to 8 times, say it is, and it is
    an error if that interval does not hold exactly one (the sign of the return does not change).
    """
    if count < 2:
        raise ChemError("ask for at least two values: the first two are known without searching")
    found = [2 * _S, _S + _isqrt(5 * _S * _S)]
    for doublings in range(2, count):
        gap = found[-1] - found[-2]
        low, high = found[-1] + gap // 8, found[-1] + gap // 3
        below = _return_to_the_top(low, doublings) > 0
        if below == (_return_to_the_top(high, doublings) > 0):
            raise ChemError(f"no single cycle of length {2**doublings} where it was expected")
        for _ in range(200):
            middle = (low + high) // 2
            if (_return_to_the_top(middle, doublings) > 0) == below:
                low = middle
            else:
                high = middle
        found.append((low + high) // 2)
    return [exact(x) / _S for x in found]


def _gaps_are_small(first, second, third):
    """The last gap, between the second and third values, is below a tenth."""
    return third - second < exact("0.1")


@law(when=_gaps_are_small)
def feigenbaum_scaling(first, second, third):
    """Each gap between successive period doublings is about 4.67 times smaller than the last.

    Approximate: to 0.5% once the last gap is below a tenth, and better for later ones.
    """
    return abs((second - first) / (third - second) - exact("4.669")) < exact("0.005")


def two_cycle(r):
    """The two points of the cycle of length two, for r above 3."""
    root = sqrt((r + 1) * (r - 3))
    return (r + 1 - root) / (2 * r), (r + 1 + root) / (2 * r)


def _beyond_three(r, first, second):
    """r is above 3, where the map first has a cycle of length two, and the points are on one."""
    swap = agrees(r * first * (1 - first), second) and agrees(r * second * (1 - second), first)
    return r > 3 and swap


@law(when=_beyond_three)
def two_cycle_slope(r, first, second):
    """The slopes of the map along a cycle of length two multiply to 4 + 2 r - r^2.

    The cycle is stable while that is between -1 and 1, and it doubles to length four at -1.
    """
    return agrees(r * (1 - 2 * first) * r * (1 - 2 * second), 4 + 2 * r - r**2)


def cycle_exponent(r, x, length):
    """The Lyapunov exponent of a cycle: the log of its slope, per step.

    Two nearby paths on the cycle part by a factor of `exp` of this each step. `x` is a point of
    the cycle, and `length` is the number of steps back to it.
    """
    slope = exact(1)
    for _ in range(length):
        slope *= abs(r * (1 - 2 * x))
        x = r * x * (1 - x)
    return log(slope) / length


def _on_a_cycle_of_the_full_map(r, k, length):
    """r is 4 and k is a whole number between 0 and 2^length - 1, so that the point is on a cycle."""
    return r == 4 and 0 < k < 2**length - 1


@law(when=_on_a_cycle_of_the_full_map)
def full_map_exponent(r, k, length):
    """At r = 4 every cycle has the exponent log 2, which is the most the map can have.

    The point sin^2(k pi / (2^n - 1)) is on a cycle of n steps or fewer, because one step doubles
    the angle and 2^n times the angle is the angle again, less whole turns. The slope along the way
    is plus or minus 2 each step.
    """
    point = sin(k * pi / (2**length - 1)) ** 2
    return agrees(cycle_exponent(r, point, length), log(exact(2)))


def _raw_steps_to_part(start, limit):
    """Follow two paths of the map at r = 4 that start `start` apart until they are `limit` apart.

    It starts from four points and gives the average number of steps. It knows no exponent.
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
    """Two paths of the map at r = 4, `start` apart, are `limit` apart after this many steps.

    The gap doubles each step, so it is log(limit / start) over log 2. This is an average over
    starts, since the map stretches more in some places than in others.
    """
    return log(limit / start) / log(exact(2))


def _still_small(first, later, time, rate):
    """The later gap is below a hundredth of a radian."""
    return later < exact("0.01")


@law(when=_still_small)
def grows_exponentially(first, later, time, rate):
    """While a gap between two paths is small, it has grown by at least e^(rate x time).

    That is what chaos means: the exponent is positive, and the gap is multiplied, not added to.
    """
    return later >= first * exp(rate * time)


# A double pendulum: two equal arms of length 1, two equal bobs of mass 1, in a gravity of 1. Time
# is in units of the square root of length over gravity, which is 0.32 s for one metre. Angles are
# in radians from straight down.


def _sine_and_cosine(x):
    """Both, for an angle in units of 1 / _P: a series for a quarter of it, then doubled twice."""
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
    mixed = (s1 * (c2 * c2 // _P - s2 * s2 // _P) - c1 * (2 * s2 * c2 // _P)) // _P  # sin(1 - 2 2)
    share = 3 * _P - (2 * cosine * cosine // _P - _P)
    w1, w2 = speed_one * speed_one // _P, speed_two * speed_two // _P
    first = (-3 * s1 - mixed - 2 * sine * (w2 + w1 * cosine // _P) // _P) * _P // share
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


def _state_after(state, time, step):
    """The state after `time`, in whole steps and then one short one, all in units of 1 / _P."""
    for _ in range(time // step):
        state = _runge_kutta(state, step)
    return _runge_kutta(state, time % step) if time % step else state


def double_pendulum(first, second, time, step):
    """Both angles and both turning speeds after `time`, let go at rest from two angles.

    `time` and `step` are in units of the square root of length over gravity. The path is that of
    the Runge-Kutta method with this step, an estimate with no bound. A chaotic start leaves the
    true path once its gap has grown to about 1.
    """
    start = (_fixed(first, _P), _fixed(second, _P), 0, 0)
    after = _state_after(start, _fixed(time, _P), _fixed(step, _P))
    return tuple(exact(x) / _P for x in after)


def gap_history(first, second, nudge, every, count, step):
    """The gap between two double pendulums, `count` times, `every` apart in time.

    The second is let go from the same angles with the first angle larger by `nudge`. The gap is
    the larger of the two differences of angle. Both are followed together.
    """
    one = (_fixed(first, _P), _fixed(second, _P), 0, 0)
    other = (_fixed(first + nudge, _P), _fixed(second, _P), 0, 0)
    size, gaps = _fixed(step, _P), []
    for _ in range(count):
        one = _state_after(one, _fixed(every, _P), size)
        other = _state_after(other, _fixed(every, _P), size)
        gaps.append(exact(max(abs(one[0] - other[0]), abs(one[1] - other[1]))) / _P)
    return gaps


def energy_of_pendulum(first, second, speed_one, speed_two):
    """The energy of the double pendulum in these units: moving plus the height of the bobs."""
    s1, c1 = _sine_and_cosine(_fixed(first, _P))
    s2, c2 = _sine_and_cosine(_fixed(second, _P))
    cosine = (c1 * c2 + s1 * s2) // _P
    w1, w2 = _fixed(speed_one, _P), _fixed(speed_two, _P)
    moving = w1 * w1 // _P + w2 * w2 // (2 * _P) + w1 * w2 // _P * cosine // _P
    return exact(moving - 2 * c1 - c2) / _P


_WIKIPEDIA = "Wikipedia, Feigenbaum constants: https://en.wikipedia.org/wiki/Feigenbaum_constants"
_PRAMANA = "Ambika and Babu Joseph, Pramana 39 (1992) 193, section 3.2, on Libchaber et al. 1982"
_FEIGENBAUM = exact("4.669201609")  # _WIKIPEDIA: 4.669 201 609 102 990 671 853 ...
# MathWorld, Logistic Map, table of cycles: where the cycle of length 2, 4, 8, 16 stops being stable.
_BIFURCATIONS = [exact("3.449490"), exact("3.544090"), exact("3.564407"), exact("3.568750")]
_ACCUMULATION = exact("3.569945672")  # The same table: where the doublings end and chaos begins.

_values = doubling_parameters(10)
_ratios = [(_values[n - 1] - _values[n - 2]) / (_values[n] - _values[n - 1]) for n in range(2, 10)]


def _first_return(r):
    """The number of steps before the middle of the map is back where it started, or 0."""
    x = _fixed(exact(1) / 2)
    for count in range(1, 600):
        x = _step(_fixed(r), x)
        if abs(x - _S // 2) < 10**20:
            return count
    return 0


@theorem
def the_middle_returns_after_twice_as_many_steps_each_time():
    return [_first_return(_values[n]) for n in range(1, 7)] == [2, 4, 8, 16, 32, 64]


@theorem
def the_two_cycle_doubles_at_one_plus_root_six():
    """The slope of a cycle of length two is -1 there, as published: 3.449490 (MathWorld)."""
    r = 1 + sqrt(exact(6))
    first, second = two_cycle(r)
    slope = r * (1 - 2 * first) * r * (1 - 2 * second)
    return agrees(slope, exact(-1)) and abs(r - _BIFURCATIONS[0]) < exact("1e-6")


@theorem
def a_two_cycle_is_stable_only_where_its_slope_says():
    stable, shaky = two_cycle(exact("3.2")), two_cycle(exact("3.5"))
    return (
        cycle_exponent(exact("3.2"), stable[0], 2) < 0 < cycle_exponent(exact("3.5"), shaky[0], 2)
        and not two_cycle_slope.applies(exact(2), exact("0.5"), exact("0.5"))
        and not two_cycle_slope.applies(exact("3.2"), exact("0.3"), exact("0.3"))
    )


@theorem
def the_published_bifurcations_fall_between_the_computed_values():
    """Each cycle loses its stability between its most stable r and that of the next cycle."""
    return all(_values[n] < _BIFURCATIONS[n - 1] < _values[n + 1] for n in range(1, 5))


@theorem
def the_computed_ratio_is_the_published_feigenbaum_number():
    """Nine doublings in, the ratio is off by 2e-6. After the first it was off by 0.04."""
    return (
        abs(_ratios[-1] - _FEIGENBAUM) < exact("1e-5")
        and abs(_ratios[0] - _FEIGENBAUM) > exact("0.01")
        and abs(_ratios[-1] - _FEIGENBAUM) < abs(_ratios[-2] - _FEIGENBAUM) / 4
    )


@theorem
def a_convection_experiment_found_about_that_ratio():
    """Libchaber, Laroche and Fauve measured 4.4 with an error of 0.1 in liquid mercury.

    That is 2.7 sigma from 4.669, so this is agreement within the stated bound (3 sigma) and not
    a test of its digits.
    """
    return agrees(measured("4.4(1)", _PRAMANA), _ratios[-1])


@theorem
def the_gaps_shrink_as_the_law_says_and_run_out_at_the_published_end():
    """The sum of the gaps is finite, and ends at 3.569945672 (MathWorld)."""
    ends = _values[9] + (_values[9] - _values[8]) / (_ratios[-1] - 1)
    return (
        feigenbaum_scaling(_values[6], _values[7], _values[8])
        and not feigenbaum_scaling.applies(_values[0], _values[1], _values[2])
        and not feigenbaum_scaling(_values[6], _values[7], _values[7] + 1 / 1000)
        and abs(ends - _ACCUMULATION) < exact("2e-9")
    )


@theorem
def every_cycle_at_r_equals_four_has_exponent_log_two():
    return all(full_map_exponent(exact(4), k, length) for length in (3, 5, 7) for k in (1, 2)) and (
        not full_map_exponent.applies(exact("3.9"), 1, 3)
        and not full_map_exponent.applies(exact(4), 0, 3)
    )


@theorem
def a_thousand_times_better_start_buys_ten_more_steps():
    """Weather in miniature: precision is paid for in time at a fixed rate, not in proportion."""
    more = _raw_steps_to_part(exact(1) / 2**40, exact(1) / 64)
    less = _raw_steps_to_part(exact(1) / 2**30, exact(1) / 64)
    gain = steps_to_part(exact(1) / 2**40, exact(1) / 64) - steps_to_part(
        exact(1) / 2**30, exact(1) / 64
    )
    return (
        abs(more - less - 10) < 2
        and abs(gain - 10) < exact("1e-9")
        and not steps_to_part.applies(exact(1) / 10, exact(1) / 20)
    )


# The double pendulum. A wide start: both arms high, let go at rest. A gentle one: both near down.
_UP, _LOW, _NUDGE = exact(3), exact("1.5"), exact("1e-10")
_big = gap_history(_UP, _LOW, _NUDGE, 5, 7, exact("0.02"))
_big_fine = gap_history(_UP, _LOW, _NUDGE, 25, 1, exact("0.01"))
_small = gap_history(exact("0.1"), exact("0.1"), _NUDGE, 5, 7, exact("0.02"))


@theorem
def a_tiny_nudge_of_a_wide_swing_grows_a_hundred_thousand_times():
    """The gaps at 5 and 25 time units. The growth rate is about 0.64 a unit, above 0.5."""
    return grows_exponentially(_big[0], _big[4], 20, exact("0.5")) and _big[4] > _big[0] * 10**5


@theorem
def a_gap_that_is_large_is_out_of_the_law():
    """By 35 units the gap is of the order of the swing, and it cannot grow exponentially more."""
    return _big[6] > exact("0.01") and not grows_exponentially.applies(_big[0], _big[6], 30, 1)


@theorem
def the_growth_does_not_depend_on_the_step():
    """Halving the step moves the gap at 25 units by under 2%. The path itself leaves it later."""
    return abs(_big_fine[0] - _big[4]) < _big[4] / 50


@theorem
def a_gentle_swing_stays_regular():
    return max(_small) < 5 * _NUDGE and not grows_exponentially(
        _small[0], _small[4], 20, exact(1) / 2
    )


@theorem
def the_wide_swing_keeps_its_energy_while_chaotic():
    """The real thing conserves energy, so the drift over 40 units measures the steps."""
    start = energy_of_pendulum(_UP, _LOW, exact(0), exact(0))
    later = energy_of_pendulum(*double_pendulum(_UP, _LOW, exact(40), exact("0.02")))
    return abs(later - start) < exact("1e-4")


@theorem
def small_swings_have_the_period_of_a_single_pendulum_over_a_root():
    """In the slow mode the arms swing together and the lower goes root 2 times as far.

    Its period is the single pendulum's over sqrt(2 - sqrt(2)), and `oscillations` gives that one.
    A quarter of it on, the upper arm is straight down, and half of it on, it is on the other side.
    """
    length, g = quantity("1 m"), _constants.standard_gravity
    period = _oscillations.pendulum_period(length, g, exact("0.001")) / sqrt(2 - sqrt(exact(2)))
    quarter = (period / sqrt(length / g) / 4).value
    swing, root = exact("0.001"), exact(_isqrt(2 * _P * _P)) / _P
    one = double_pendulum(swing, swing * root, quarter, exact("0.01"))[0]
    half = double_pendulum(swing, swing * root, quarter * 2, exact("0.01"))[0]
    return abs(one) < swing / 100000 and abs(half + swing) < swing / 1000
