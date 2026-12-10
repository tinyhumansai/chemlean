"""Letting things happen: dice for single events, and small steps in time for smooth change.

A law says what must hold. A simulation starts from how things are set up, lets each small event
happen by its own rule, and looks at what comes out. Nothing in it knows the answer.

What it gives is an estimate and carries no bound. Chance leaves a scatter that shrinks as one over
the root of the number of events, and steps in time leave an error that shrinks with the step. So
a program that uses this should run enough events, try half the step, or compare with a law. Numbers
that were measured go in without their errors, as in `sample`.
"""

from random import Random as _Random

from chemlean import *

_oscillations = use("oscillations")
_FINE = 2**32


class Dice:
    """Chance that can be repeated: the same seed always gives the same events."""

    def __init__(self, seed):
        """Start from a whole number."""
        self._bits = _Random(seed).getrandbits

    def share(self):
        """A number from 0 to 1, each as likely as any other, and never quite 0 or 1."""
        return (self._bits(32) + exact("1/2")) / _FINE

    def below(self, count):
        """A whole number from 0 up to but not including `count`."""
        return self._bits(32) * count // _FINE

    def happens(self, chance):
        """Whether something with this chance happens."""
        return self.share() < middle(chance)

    def one_of(self, chances):
        """One outcome out of a table of chances. They are compared with their own total."""
        ends, total = [], exact(0)
        for outcome, chance in chances.items():
            total += middle(chance)
            ends.append((total, outcome))
        mark = self.share() * total
        return next(outcome for end, outcome in ends if mark < end)

    def scatter(self):
        """A number that is 0 on average with a spread of 1, close to the bell curve.

        It is the sum of twelve shares. No value is further out than 6.
        """
        return sum(self._bits(32) for _ in range(12)) / _FINE - 6

    def direction(self):
        """A direction in space, each as likely as any other, as three parts of length 1."""
        up, turn = 2 * self.share() - 1, 2 * pi * self.share()
        flat = sqrt(1 - up**2)
        return middle(flat * cos(turn)).value, middle(flat * sin(turn)).value, up


def middle(x):
    """The middle of a number's bound, to 24 digits. This is where the error is left behind.

    A short fraction stays as it is. A quantity that rests on a measurement still says so.
    """
    if isinstance(x, int):
        return exact(x)
    plain = not hasattr(x, "dimension")
    value = x if plain else x.value
    above, below = value.numerator.bit_length(), value.denominator.bit_length()
    if max(above, below) > 80:
        scale = exact(2) ** (80 - above + below)
        value = round(value * scale) / scale
    return value if plain else type(x)(value, x.dimension, measured=x.measured)


def follow(rule, start, step, count):
    """The states that a system passes through, from the start on, after each step in time.

    A state is a tuple of numbers or quantities, and `rule` gives how fast each one changes. Each
    step looks at four places along the way (Runge and Kutta), so that half the step leaves about
    a sixteenth of the error.
    """
    states = [tuple(start)]

    def moved(state, slopes, time):
        return tuple(middle(x + time * v) for x, v in zip(state, slopes, strict=True))

    for _ in range(count):
        now = states[-1]
        first = rule(now)
        second = rule(moved(now, first, step / 2))
        third = rule(moved(now, second, step / 2))
        last = rule(moved(now, third, step))
        slopes = [
            (a + 2 * b + 2 * c + d) / 6
            for a, b, c, d in zip(first, second, third, last, strict=True)
        ]
        states.append(moved(now, slopes, step))
    return states


def average(numbers):
    """The mean of a list, and how far chance is likely to have moved that mean."""
    numbers = list(numbers)
    mean = sum(numbers) / len(numbers)
    off = sum((x - mean) ** 2 for x in numbers) / (len(numbers) - 1) / len(numbers)
    return mean, sqrt(off)


@theorem
def dice_are_fair():
    """Over 20,000 throws each, means and spreads are where they should be, within chance."""
    dice = Dice(1)
    shares = [dice.share() for _ in range(20_000)]
    bells = [dice.scatter() for _ in range(20_000)]
    picks = [dice.one_of({"a": exact("1/4"), "b": exact("3/4")}) for _ in range(20_000)]
    ups = [dice.direction()[2] for _ in range(2000)]
    checks = [
        (shares, exact("1/2")),
        ([x**2 for x in shares], exact("1/3")),
        (bells, 0),
        ([x**2 for x in bells], 1),
        ([exact(int(x == "a")) for x in picks], exact("1/4")),
        (ups, 0),
        ([x**2 for x in ups], exact("1/3")),
    ]
    return all(abs(average(xs)[0] - right) < 4 * average(xs)[1] for xs, right in checks)


@theorem
def the_same_seed_gives_the_same_events():
    one, two, other = Dice(7), Dice(7), Dice(8)
    first = [one.below(1000) for _ in range(20)]
    return first == [two.below(1000) for _ in range(20)] != [other.below(1000) for _ in range(20)]


def _swing(steps):
    """Follow a weight on a spring for one whole period, and see how far it is from the start."""
    stiffness, weight = quantity("2 N/m"), quantity("0.5 kg")
    period = middle(_oscillations.spring_period(weight, stiffness))
    start = (quantity("0.1 m"), quantity("0 m/s"))
    states = follow(lambda s: (s[1], -stiffness * s[0] / weight), start, period / steps, steps)
    return abs(states[-1][0] - start[0])


@theorem
def a_weight_on_a_spring_comes_back():
    """The law gives the period. Followed step by step, the weight is back after just that time."""
    return _swing(100) < quantity("0.1 um")


@theorem
def half_the_step_leaves_far_less_error():
    return _swing(40) < _swing(20) / 15


@theorem
def a_falling_ball_is_followed_exactly():
    """Its path is a square of time, which the four places get right."""
    pull = quantity("9.8 m/s^2")
    start = (quantity("0 m"), quantity("0 m/s"))
    last = follow(lambda s: (s[1], pull), start, quantity("0.5 s"), 4)[-1]
    return last[0] == quantity("19.6 m")
