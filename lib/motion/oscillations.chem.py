"""Things that swing back and forth: springs and pendulums, without friction."""

from chemlean import *

_g = use("constants").standard_gravity
_mechanics = use("mechanics")


def spring_period(mass_, stiffness):
    """How long a mass on a spring takes to go there and back. The size does not matter."""
    return 2 * pi * sqrt(mass_ / stiffness)


def position(amplitude_, period, time):
    """Where a swinging body is, starting from its furthest point."""
    return amplitude_ * cos(2 * pi * time / period)


def speed(amplitude_, period, time):
    """How fast it is moving then."""
    return -2 * pi * amplitude_ / period * sin(2 * pi * time / period)


def _small_swing(period, length, gravity, swing):
    """The pendulum swings less than 0.1 radians, about 6 degrees, to each side."""
    return swing * 10 < 1


@law(when=_small_swing)
def small_pendulum(period, length, gravity, swing):
    """The period of a pendulum depends only on its length and on gravity.

    Approximate: the true period is longer, by less than 0.07% in this range.
    """
    simple = 2 * pi * sqrt(length / gravity)
    return abs(period - simple) < simple * exact("0.0007")


def pendulum_period(length, gravity, swing):
    """The period of a pendulum that swings `swing` radians to each side, of any size below pi.

    Gauss showed that it is the small-swing period over the arithmetic-geometric mean of 1
    and cos(swing / 2). The two means below close in on that value from both sides.
    """
    if not 0 <= swing < pi:
        raise ChemError("a pendulum swings less than half a turn to each side")
    high, low = exact(1), cos(exact("1/2") * swing)
    for _ in range(8):
        high, low = (high + low) / 2, sqrt(high * low)
    middle, gap = (high + low) / 2, abs(high - low)
    between = Quantity.bounded(middle.value, middle.dimension, middle.error + gap.most)
    return 2 * pi * sqrt(length / gravity) / between


_metre = quantity("1 m")


@theorem
def a_metre_pendulum_takes_about_two_seconds():
    return abs(pendulum_period(_metre, _g, exact("0.05")) - quantity("2.007 s")) < quantity("1 ms")


@theorem
def a_small_swing_hardly_changes_the_period():
    swing = exact("0.09")
    return small_pendulum(pendulum_period(_metre, _g, swing), _metre, _g, swing)


@theorem
def a_wide_swing_takes_18_percent_longer():
    """The known factor for a swing of 90 degrees is 1.18034."""
    factor = pendulum_period(_metre, _g, pi / 2) / (2 * pi * sqrt(_metre / _g))
    return abs(factor - exact("1.18034")) < exact("0.00001")


@theorem
def the_simple_rule_refuses_wide_swings():
    return not small_pendulum.applies(quantity("2 s"), _metre, _g, exact(1))


@theorem
def a_spring_trades_energy_back_and_forth():
    mass_, stiffness, reach = quantity("2 kg"), quantity("50 N/m"), quantity("10 cm")
    period, time = spring_period(mass_, stiffness), quantity("0.123 s")
    stored = stiffness * position(reach, period, time) ** 2 / 2
    moving = mass_ * speed(reach, period, time) ** 2 / 2
    return agrees(stored + moving, stiffness * reach**2 / 2)


@theorem
def a_spring_obeys_newton():
    """Follow the swing over a short time, and compare its force with `mechanics`."""
    mass_, stiffness, reach = quantity("2 kg"), quantity("50 N/m"), quantity("10 cm")
    period, time, step = spring_period(mass_, stiffness), quantity("0.123 s"), quantity("1 us")
    before, after = (speed(reach, period, time + way * step) for way in (-1, 1))
    pull = -stiffness * position(reach, period, time)
    push = mass_ * (after - before) / (2 * step)
    near = abs(push - pull) < abs(pull) * exact("1e-9")
    return near and _mechanics.newton_second(stiffness * reach, mass_, stiffness * reach / mass_)
