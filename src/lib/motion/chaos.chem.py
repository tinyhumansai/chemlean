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


def _pfixed(x):
    """An exact number as a whole number of units of 1e-30, rounded down."""
    return (x.numerator * _P) // x.denominator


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


def _state_after(state, time, step):
    """The state, as whole numbers of 1e-30, after `time`, going `step` at a time."""
    for _ in range(time // step):
        state = _runge_kutta(state, step)
    if time % step:
        state = _runge_kutta(state, time % step)
    return state


def _as_exact(state):
    return tuple(exact(x) / _P for x in state)


def double_pendulum(first, second, time, step):
    """Both angles and both turning speeds after `time`, let go at rest from two angles.

    Angles are exact numbers of radians, `time` and `step` are in units of the square root of
    length over gravity. The path is the path of the Runge-Kutta method of that step, so it is
    an estimate with no bound. Its error is below 1e-5 per 40 units of time here. A chaotic start
    leaves the true path once its gap has grown to about 1.
    """
    return _as_exact(
        _state_after((_pfixed(first), _pfixed(second), 0, 0), _pfixed(time), _pfixed(step))
    )


def gap_history(first, second, nudge, every, count, step):
    """The gap between two double pendulums, `count` times, `every` apart in time.

    The second is let go from the same angles with the first angle larger by `nudge`. The gap is
    the larger of the two differences of angle. Both are followed together, in one pass.
    """
    one, other = (
        (_pfixed(first), _pfixed(second), 0, 0),
        (_pfixed(first + nudge), _pfixed(second), 0, 0),
    )
    size, gaps = _pfixed(step), []
    for _ in range(count):
        one = _state_after(one, _pfixed(every), size)
        other = _state_after(other, _pfixed(every), size)
        gaps.append(exact(max(abs(one[0] - other[0]), abs(one[1] - other[1]))) / _P)
    return gaps


def energy_of_pendulum(first, second, speed_one, speed_two):
    """The energy of the double pendulum in these units: moving plus the height of the bobs."""
    s1, c1 = _sine_and_cosine(_pfixed(first))
    s2, c2 = _sine_and_cosine(_pfixed(second))
    cosine = (c1 * c2 + s1 * s2) // _P
    w1, w2 = _pfixed(speed_one), _pfixed(speed_two)
    moving = w1 * w1 // _P + w2 * w2 // (2 * _P) + w1 * w2 // _P * cosine // _P
    return exact(moving - 2 * c1 - c2) / _P


_MATHWORLD = "MathWorld, Logistic Map: https://mathworld.wolfram.com/LogisticMap.html"
_WIKIPEDIA = "Wikipedia, Feigenbaum constants: https://en.wikipedia.org/wiki/Feigenbaum_constants"
_PRAMANA = "Ambika and Babu Joseph, Pramana 39 (1992) 193, section 3.2, on Libchaber et al. (1982)"

_values = doubling_parameters(10)
_ratios = [(_values[n - 1] - _values[n - 2]) / (_values[n] - _values[n - 1]) for n in range(2, 10)]
# Published: the value of r where each cycle stops being stable. They are not the values found here.
_BIFURCATIONS = [  # MathWorld, Logistic Map, table of cycles: 2 -> 4, 4 -> 8, 8 -> 16, 16 -> 32.
    exact("3.449490"),
    exact("3.544090"),
    exact("3.564407"),
    exact("3.568750"),
]


def _smallest_return(r):
    """The number of steps before the middle of the map is back where it started, or 0."""
    x = _fixed(exact(1) / 2)
    for count in range(1, 600):
        x = _step(_fixed(r), x)
        if abs(x - _S // 2) < 10**20:
            return count
    return 0


@theorem
def the_middle_returns_after_twice_as_many_steps_each_time():
    return [_smallest_return(_values[n]) for n in range(1, 7)] == [2, 4, 8, 16, 32, 64]


@theorem
def two_cycle_stops_being_stable_at_one_plus_root_six():
    r = 1 + sqrt(exact(6))
    first, second = two_cycle(r)
    return (
        two_cycle_slope(r, first, second)
        and agrees(r * (1 - 2 * first) * r * (1 - 2 * second), exact(-1))
        and abs(r - _BIFURCATIONS[0]) < exact("1e-6")
    )


@theorem
def a_stable_two_cycle_has_a_negative_exponent():
    stable, shaky = two_cycle(exact("3.2")), two_cycle(exact("3.5"))
    return (
        cycle_exponent(exact("3.2"), stable[0], 2) < 0 < cycle_exponent(exact("3.5"), shaky[0], 2)
    )


@theorem
def a_two_cycle_needs_r_above_three():
    return not two_cycle_slope.applies(exact(2), exact("0.5"), exact("0.5")) and not (
        two_cycle_slope.applies(exact("3.2"), exact("0.3"), exact("0.3"))
    )


@theorem
def the_published_bifurcations_fall_between_the_computed_values():
    """Each cycle loses its stability between its most stable r and that of the next cycle."""
    return all(_values[n] < _BIFURCATIONS[n - 1] < _values[n + 1] for n in range(1, 5))


@theorem
def the_computed_ratio_is_the_published_feigenbaum_number():
    """Published: 4.669 201 609 102 990 671 853 ... (Wikipedia). The ratio 9 doublings in is off by 2e-6."""
    published = exact("4.669201609")
    return abs(_ratios[-1] - published) < exact("1e-5") and abs(_ratios[0] - published) > exact(
        "0.01"
    )


@theorem
def the_ratios_close_in_from_both_sides():
    published = exact("4.669201609")
    return (
        _ratios[0] > published > _ratios[3]
        and _ratios[4] < published
        and (abs(_ratios[-1] - published) < abs(_ratios[-2] - published) / 4)
    )


@theorem
def a_convection_experiment_found_about_that_ratio():
    """Libchaber, Laroche and Fauve measured 4.4 with an error of 0.1 (3 sigma gives 4.1 to 4.7).

    The tolerance of the experiment is wide. Its value is 2.7 sigma from the exact one, so
    this is agreement with the theory and not a test of its digits.
    """
    seen = measured("4.4(1)", _PRAMANA)
    return agrees(seen, _ratios[-1])


@theorem
def the_gaps_shrink_as_the_law_says():
    published = exact("4.669201609")
    return feigenbaum_scaling(_values[6], _values[7], _values[8]) and (
        not feigenbaum_scaling.applies(_values[0], _values[1], _values[2])
        and abs(_ratios[0] - published) / published < exact("0.01")
        and not feigenbaum_scaling(_values[1] * 1, _values[2] * 1, _values[2] * 1 + 1 / 1000)
    )


@theorem
def the_gaps_run_out_where_chaos_starts():
    """Past the last doubling the sum of the gaps is finite: it ends at 3.569945672 (MathWorld)."""
    limit = _values[9] + (_values[9] - _values[8]) / (_ratios[-1] - 1)
    return abs(limit - exact("3.569945672")) < exact("2e-9")


@theorem
def every_cycle_at_r_equals_four_has_exponent_log_two():
    return all(full_map_exponent(exact(4), k, length) for length in (3, 5, 7) for k in (1, 2))


@theorem
def the_full_map_law_is_only_for_cycles_at_r_four():
    return not (
        full_map_exponent.applies(exact("3.9"), 1, 3) or full_map_exponent.applies(exact(4), 0, 3)
    )


@theorem
def a_gap_in_the_map_is_doubled_each_step_so_ten_bits_buy_ten_steps():
    """Weather in miniature: measuring a thousand times better buys a fixed time, not a thousand times."""
    more = _raw_steps_to_part(exact(1) / 2**40, exact(1) / 64)
    less = _raw_steps_to_part(exact(1) / 2**30, exact(1) / 64)
    return abs((more - less) - 10) < 2 and abs(
        steps_to_part(exact(1) / 2**40, exact(1) / 64)
        - steps_to_part(exact(1) / 2**30, exact(1) / 64)
        - 10
    ) < exact("1e-9")


@theorem
def the_steps_to_part_formula_refuses_a_start_that_is_not_small():
    return not steps_to_part.applies(exact(1) / 10, exact(1) / 20) and steps_to_part.applies(
        exact(1) / 2**40, exact(1) / 64
    )


@theorem
def sixty_digits_of_the_start_last_about_two_hundred_steps_in_the_map():
    """The rounding of the rule is 1e-60, so any start is that uncertain, and this is as far as it goes."""
    steps = steps_to_part(exact(1) / _S, exact(1) / 20)
    return 190 < steps < 200


# The double pendulum. Chaotic start: both arms nearly up, let go at rest.
_UP, _LOW = exact(3), exact("1.5")
_NUDGE = exact("1e-10")
_big = gap_history(_UP, _LOW, _NUDGE, 5, 7, exact("0.02"))
_big_fine = gap_history(_UP, _LOW, _NUDGE, 25, 1, exact("0.01"))
_small = gap_history(exact("0.1"), exact("0.1"), _NUDGE, 5, 7, exact("0.02"))


@theorem
def a_tiny_nudge_of_a_wide_swing_grows_a_million_times():
    """Gaps at 5 and 25 time units. The growth rate is about 0.64 per unit, well above 0.5."""
    return grows_exponentially(_big[0], _big[4], 20, exact("0.5")) and _big[4] > _big[0] * 10**5


@theorem
def a_gap_that_has_become_large_is_out_of_the_law():
    """By 35 units the gap is of the order of the swing, and it cannot grow exponentially any more."""
    return _big[6] > exact("0.01") and not grows_exponentially.applies(_big[0], _big[6], 30, 1)


@theorem
def the_growth_does_not_depend_on_the_step():
    """Halving the step moves the gap at 25 units by under 2%. The path itself leaves it later."""
    return abs(_big_fine[0] - _big[4]) < _big[4] / 50


@theorem
def a_gentle_swing_does_not_grow_exponentially_but_stays_regular():
    return (
        max(_small) < 5 * _NUDGE
        and not grows_exponentially(_small[0], _small[4], 20, exact("0.5"))
        and _small[4] < exact("0.01")
    )


@theorem
def the_pendulum_keeps_its_energy_while_it_is_chaotic():
    """The energy is conserved by the real thing, so its drift over 40 units measures the steps."""
    start = energy_of_pendulum(_UP, _LOW, exact(0), exact(0))
    later = energy_of_pendulum(*double_pendulum(_UP, _LOW, exact(40), exact("0.02")))
    return abs(later - start) < exact("1e-4")


@theorem
def small_swings_go_round_with_the_period_of_a_single_pendulum_over_a_root():
    """In the slow mode the arms swing together and the lower arm goes root 2 times as far.

    Its period is the single pendulum's divided by sqrt(2 - sqrt(2)). The program `oscillations`
    gives the single pendulum, and the simulation of the double one must be at a quarter of it
    when the upper arm passes through straight down.
    """
    length, g = quantity("1 m"), _constants.standard_gravity
    unit = sqrt(length / g)
    period = _oscillations.pendulum_period(length, g, exact("0.001")) / sqrt(2 - sqrt(exact(2)))
    quarter = (period / unit / 4).value
    swing, root = exact("0.001"), exact(_isqrt(2 * _P * _P)) / _P
    one, _, _, _ = double_pendulum(swing, swing * root, quarter, exact("0.01"))
    wrong, _, _, _ = double_pendulum(swing, swing * root, quarter * 2, exact("0.01"))
    print(float(one), float(wrong), quarter)
    return abs(one) < swing / 1000 and abs(wrong) > swing / 2
