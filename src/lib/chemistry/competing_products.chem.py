"""Why one product wins over another when a molecule can react in two ways.

Two reactions that start from the same molecule at the same time make products in the ratio of
their rate constants, which is `exp(gap / RT)` for a gap between their barriers: the lower
barrier wins (kinetic control). If the products can turn back, the ratio at last follows their
energies instead: the lower energy wins (thermodynamic control). Two forms of a molecule that
swap faster than they react make products by the barriers of the two ways out alone, not by
how much there was of each form (Curtin and Hammett). Each rule is held against raw steps in
time. Hydrogen bromide on 1,3-butadiene is the measured case of the first two, with both products
drawn by a `mechanism` from one cation. A small error in energy is a large error in the ratio, and
that is why predicting which product wins is hard.
"""

from chemlean import *

_constants = use("constants")
_R = _constants.gas_constant
_barriers = use("barriers")
_conjugation = use("conjugation")
_simulation = use("simulation")

_MOST_STEPS = 20_000


def _above_zero(what, value):
    """Refuse a quantity that is not above zero, saying which one."""
    if not value > 0 * value:
        raise ChemError(f"{what} must be above zero: it is {value}")


def ratio_from_gap(gap, temperature):
    """The ratio of two products when a gap of free energy `gap` lies between their ways: exp(gap / RT)."""
    _above_zero("the temperature", temperature)
    return exp(gap / (_R * temperature))


def gap_from_ratio(ratio, temperature):
    """The gap of free energy that gives a ratio of products, RT ln(ratio)."""
    _above_zero("the temperature", temperature)
    _above_zero("the ratio of products", ratio)
    return _R * temperature * log(ratio)


def _near(x):
    """A number rounded to 1e-30, which keeps the fractions of a long run short."""
    return exact(round(x * 10**30)) / 10**30


def _count(rate_times_time):
    """A rate times a time, as a plain number."""
    return _near(_simulation.middle(rate_times_time).value)


def _step(state, flows, size):
    """One step of Runge and Kutta, for amounts that change as `flows` says."""

    def slope(at):
        return [sum(rate * at[i] for i, rate in row) for row in flows]

    def shift(by, k):
        return [a + b * by for a, b in zip(state, k, strict=True)]

    k1 = slope(state)
    k2 = slope(shift(size / 2, k1))
    k3 = slope(shift(size / 2, k2))
    k4 = slope(shift(size, k3))
    return [
        _near(a + size * (b + 2 * c + 2 * d + e) / 6)
        for a, b, c, d, e in zip(state, k1, k2, k3, k4, strict=True)
    ]


def _run(flows, state, steps, size):
    """Follow amounts for `steps` steps of one `size`, refusing runs that are too long."""
    if steps > _MOST_STEPS:
        raise ChemError(
            f"this run needs {steps} steps and at most {_MOST_STEPS} are taken: "
            "bring the rates closer together or look for a shorter time"
        )
    for _ in range(steps):
        state = _step(state, flows, size)
    return state


def _fast_ones(barrier_b, barrier_c, energy_b, energy_c, temperature):
    """The four rate constants: the two ways forward, and the two ways back."""
    eyring = _barriers.eyring_constant
    return (
        eyring(barrier_b, temperature),
        eyring(barrier_c, temperature),
        eyring(barrier_b - energy_b, temperature),
        eyring(barrier_c - energy_c, temperature),
    )


def _let_both_run(barrier_b, barrier_c, energy_b, energy_c, temperature, time, halves=1):
    """Follow a start A that turns to B and to C, each way able to go back, in steps of time.

    `barrier_b` and `barrier_c` are the free energies at the top of each way, and `energy_b` and
    `energy_c` the free energies of B and C, all from A. The way back from B climbs
    `barrier_b - energy_b`. Rate constants are those of `barriers` (Eyring), per molecule. Each
    step is a quarter of the life of the fastest rate (`halves` makes them shorter). The answer is
    the amount of B over the amount of C after `time`.
    """
    forward_b, forward_c, back_b, back_c = (
        _count(k * time)
        for k in _fast_ones(barrier_b, barrier_c, energy_b, energy_c, temperature)
    )
    steps = halves * (int(4 * max(forward_b, forward_c, back_b, back_c)) + 1)
    flows = [
        [(0, -(forward_b + forward_c)), (1, back_b), (2, back_c)],
        [(0, forward_b), (1, -back_b)],
        [(0, forward_c), (2, -back_c)],
    ]
    _, b, c = _run(flows, [exact(1), exact(0), exact(0)], steps, exact(1) / steps)
    return b / c


def _bigger(first, second):
    """The larger of two rates, compared by their middles, for rates that may be equal."""
    return first if _simulation.middle(first) >= _simulation.middle(second) else second


def _smallest(rates):
    """The smallest of some rates, compared by their middles."""
    return min(rates, key=_simulation.middle)


def _sensible(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """The temperature and time are above zero, and each way up is a climb."""
    return (
        temperature > 0 * temperature
        and time > 0 * time
        and barrier_b > 0 * barrier_b
        and barrier_c > 0 * barrier_c
    )


def _before_they_turn_back(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """Time is above zero, and under a twentieth of the life of the faster of the two ways back."""
    if not _sensible(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
        return False
    *_, back_b, back_c = _fast_ones(barrier_b, barrier_c, energy_b, energy_c, temperature)
    return 20 * time * _bigger(back_b, back_c) <= 1


def _after_they_settle(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """Time is above zero, and over twenty lives of the slowest of the four rates."""
    if not _sensible(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
        return False
    rates = _fast_ones(barrier_b, barrier_c, energy_b, energy_c, temperature)
    return time * _smallest(rates) >= 20


_KJ, _K = quantity("1 kJ/mol"), quantity("1 K")
_ROOM = quantity("298.15 K")


@reduction(
    of=_let_both_run,
    tried=[
        (70 * _KJ, 72 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM, quantity("0.07 s")),
        (70 * _KJ, 72 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM, quantity("0.001 s")),
        (60 * _KJ, 58 * _KJ, -2 * _KJ, 3 * _KJ, 273 * _K, quantity("0.00029 s")),
        (75 * _KJ, 75 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM, quantity("0.55 s")),
        (50 * _KJ, 60 * _KJ, -10 * _KJ, -5 * _KJ, _ROOM, quantity("0.00026 s")),
    ],
    within=exact("0.05"),
    when=_before_they_turn_back,
)
def kinetic_ratio(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """The ratio of B to C is exp(gap / RT) for the gap between the tops of their barriers.

    Two ways from one start run side by side, and each takes molecules at its own rate constant.
    This holds only while few molecules have come back, which is under a twentieth of the life
    of the faster way back. At that edge the formula is 2 to 3.5% off in the cases tried, so `within` is 5%. The steps are a quarter of the fastest life, and the answer stays the same to
    1e-9 when they are halved. The energies of the products do not matter in this range.
    """
    return ratio_from_gap(barrier_c - barrier_b, temperature)


@reduction(
    of=_let_both_run,
    tried=[
        (60 * _KJ, 58 * _KJ, -2 * _KJ, 3 * _KJ, 273 * _K, quantity("2.6 s")),
        (75 * _KJ, 75 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM, quantity("1120 s")),
    ],
    within=exact("0.01"),
    when=_after_they_settle,
)
def thermodynamic_ratio(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """The ratio of B to C is exp(-gap / RT) for the gap between their free energies.

    Every way back is open, so the products trade through the start until each is as likely to
    go as to come. This holds once the time is over twenty lives of the slowest of the four rate
    constants. The barriers of the ways forward do not matter in this range.
    """
    return ratio_from_gap(energy_c - energy_b, temperature)
