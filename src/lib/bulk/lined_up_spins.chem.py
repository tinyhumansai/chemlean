"""Spins that point up or down and like to line up: the Ising model, in a chain and on a sheet.

Each spin is +1 or -1, and a pair of neighbours has energy -J if they agree and +J if they do not.
A chain of spins never orders at any temperature above zero. A square sheet does, below a sharp
critical temperature that Onsager found, and Yang gave the size of the order. Mean field, which
lets each spin feel only the average of the rest, finds order where there is none and misses how
fast it grows. Everything here is written with `u`, the chance ratio e^(-2J/kT) of an unlike pair
to a like one, which is a whole fraction at each temperature that the programs try.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_k = _constants.boltzmann
_statistical = use("statistical_mechanics")
_simulation = use("simulation")

_CRITICAL_SOURCE = (
    "Wikipedia, Ising model (Onsager): T_c = 2J / (k ln(1+sqrt 2)) = (2.269185...) J/k"
)
_BOOTSTRAP = "Wikipedia, Ising critical exponents (3D: Chang et al. 2025, arXiv:2411.15300)"
_MAGNETS = "Universal Window for Two Dimensional Critical Exponents, arXiv:0802.0480, table A1"
_CURIE = "supermagnete.de, Curie temperature table"


def strength(coupling, temperature):
    """The coupling in units of kT, which is the one number that sets how aligned spins are."""
    return coupling / (_k * temperature)


def bond_ratio(coupling, temperature):
    """The chance of an unlike pair divided by that of a like pair: e^(-2J/kT)."""
    return _statistical.boltzmann_ratio(2 * coupling, temperature)


def critical_temperature(coupling):
    """The temperature at which a square sheet orders (Onsager): 2J / (k ln(1+sqrt 2))."""
    return 2 * coupling / (_k * log(1 + sqrt(2)))


def _sinh_2k(u):
    return (1 / u - u) / 2


def _tanh_k(u):
    return (1 - u) / (1 + u)


def correlation(u, distance):
    """How much two spins in an endless chain, this far apart, point the same way: tanh(K)^r."""
    return _tanh_k(u) ** distance


def correlation_length(u):
    """The distance over which a chain's spins stop knowing each other, in spacings."""
    return -1 / log(_tanh_k(u))


def energy(u):
    """The energy per spin of an endless square sheet, in units of J (Onsager).

    It is -coth(2K) [1 + (2/pi)(2 tanh^2(2K) - 1) K(k)], with the complete elliptic integral K(k)
    found by the arithmetic-geometric mean. It is a limit at the critical point, so that is refused.
    """
    s = _sinh_2k(u)
    if s == 1:
        raise ChemError("the energy is a limit at the critical point: try a slightly different u")
    c2 = 1 + s**2
    a, b = exact(1), abs(s**2 - 1) / c2
    for _ in range(8):
        a, b = middle((a + b) / 2), middle(sqrt(a * b))
    return -sqrt(c2) / s * (1 + (2 * s**2 / c2 - 1) / a)


def _order(s):
    return sqrt(sqrt(sqrt(1 - s**-4)))


def magnetization(u):
    """The share of spins that agree in an endless sheet below Tc (Yang): (1 - sinh(2K)^-4)^(1/8)."""
    return _order(_sinh_2k(u))


def mean_field_temperature(order, coupling, neighbours):
    """The temperature at which a spin with this many neighbours has this average spin.

    Each spin feels `neighbours` of them, all at the average, and obeys m = tanh(z J m / kT).
    """
    return neighbours * coupling * order / (_k * log((1 + order) / (1 - order)) / 2)


def _tanh(x):
    return (exp(2 * x) - 1) / (exp(2 * x) + 1)


def ring_counts(spins):
    """How many arrangements of a ring of spins have each number of unlike neighbours, by counting."""
    counts, full = [0] * (spins + 1), (1 << spins) - 1
    for state in range(1 << spins):
        turned = (state >> 1) | ((state & 1) << (spins - 1))
        counts[(state ^ turned & full).bit_count()] += 1
    return counts


def sheet_counts(width, height):
    """The same count for a sheet that wraps around at its edges, by going through every state."""
    spins = width * height
    full = (1 << spins) - 1
    last = sum(1 << (row * width + width - 1) for row in range(height))
    counts = [0] * (2 * spins + 1)
    for state in range(1 << spins):
        down = ((state >> width) | (state << (spins - width))) & full
        right = ((state >> 1) & ~last) | ((state << (width - 1)) & last)
        counts[(state ^ down).bit_count() + (state ^ right).bit_count()] += 1
    return counts


def partition(counts, u):
    """The sum over all states of u^(unlike pairs), which is the partition function in units of
    its ground state."""
    return sum(count * u**unlike for unlike, count in enumerate(counts))


_SHEET = sheet_counts(4, 4)
_RING = ring_counts(10)


@law
def chain_correlation(value, coupling, temperature, distance):
    """In an endless chain, spins this far apart agree by tanh(J/kT) to that power."""
    return agrees(value, correlation(bond_ratio(coupling, temperature), distance))


def critical_range(value, coupling, temperature):
    """The sheet is colder than its critical temperature, so that sinh(2J/kT) is above 1."""
    return _sinh_2k(bond_ratio(coupling, temperature)) > 1


@law
def critical_point(coupling, temperature):
    """A square sheet orders where sinh(2J/kT) = 1, which a duality between hot and cold shows."""
    return agrees(_sinh_2k(bond_ratio(coupling, temperature)), 1)


@law(when=critical_range)
def spontaneous_magnetization(value, coupling, temperature):
    """Below its critical temperature a sheet is magnetic with no field, by Yang's formula."""
    return agrees(value, magnetization(bond_ratio(coupling, temperature)))


def ordered_in_mean_field(order, coupling, temperature, neighbours):
    """Mean field has a magnetic solution only when zJ is above kT."""
    return neighbours * strength(coupling, temperature) > 1


@law(when=ordered_in_mean_field)
def mean_field_magnetization(order, coupling, temperature, neighbours):
    """Each spin follows the average of its z neighbours: m = tanh(zJm / kT). Approximate."""
    return agrees(order, _tanh(neighbours * strength(coupling, temperature) * order))


def _ring_of_fourteen(u, distance):
    """Go through all 16,384 states of a ring of 14 spins and average s0 times s_distance."""
    total, together = exact(0), exact(0)
    for unlike, (same, apart) in _AROUND.items():
        weight = u**unlike
        total += weight * (same[0] + apart[0])
        together += weight * (same[distance] - apart[distance])
    return together / total


def _around_ring():
    """For each number of unlike pairs: the states with s0 equal to s_r, and those with it not."""
    spins, table = 14, {}
    for state in range(1 << spins):
        turned = (state >> 1) | ((state & 1) << (spins - 1))
        unlike = (state ^ turned).bit_count()
        same, apart = table.setdefault(unlike, ([0] * 5, [0] * 5))
        for r in range(5):
            (apart if (state ^ (state >> r)) & 1 else same)[r] += 1
    return table


_AROUND = _around_ring()


def not_too_cold(u, distance):
    """The ring's far side is hidden: the spacing is under 3 and tanh(K) to the 8th is under 1/100."""
    return distance <= 3 and _tanh_k(u) ** 8 < exact("1/100")


@reduction(
    of=_ring_of_fourteen,
    tried=[(exact("1/2"), 1), (exact("2/5"), 2), (exact("1/3"), 3), (exact("3/4"), 3)],
    within=exact("0.01"),
    when=not_too_cold,
)
def chain_pair(u, distance):
    """The agreement of two spins in an endless chain is tanh(K) to the power of their spacing."""
    return correlation(u, distance)


def _sheet_energy(u):
    """Go through all 65,536 states of a 4 by 4 sheet that wraps around, and average the energy."""
    pairs = sum(count * unlike * u**unlike for unlike, count in enumerate(_SHEET))
    return -(2 - exact(2) * pairs / partition(_SHEET, u) / 16)


@reduction(
    of=_sheet_energy,
    tried=[exact("1/5"), exact("3/10"), exact("1/3")],
    within=exact("0.005"),
)
def sheet_energy(u):
    """The energy per spin of a large square sheet, in units of J (Onsager).

    Below the critical temperature a 4 by 4 sheet stands in for it to within the share given. Above
    it, loops that run around the small sheet matter and it does not: see the theorems.
    """
    return energy(u)


def _metropolis(u):
    """Let an 8 by 8 sheet that wraps around flip one random spin at a time, and average |m|.

    A flip that lowers the energy is made. One that raises it by 2J n is made with chance u^n.
    From a random start, 500 sweeps are dropped and 2,000 are averaged. The sheet is small: its
    order is rounded off near the critical temperature. The dice are `simulation`'s.
    """
    side, dice = 8, _simulation.Dice(1)
    spins = [1 - 2 * dice.below(2) for _ in range(side * side)]
    chances = {2: u**2, 4: u**4}
    total = 0
    for sweep in range(2500):
        for _ in range(side * side):
            at = dice.below(side * side)
            x, y = at % side, at // side
            agree = spins[at] * (
                spins[(x + 1) % side + side * y]
                + spins[(x - 1) % side + side * y]
                + spins[x + side * ((y + 1) % side)]
                + spins[x + side * ((y - 1) % side)]
            )
            if agree <= 0 or dice.happens(chances[agree]):
                spins[at] = -spins[at]
        if sweep >= 500:
            total += abs(sum(spins))
    return exact(total) / (side * side * 2000)


def below_critical(u):
    """The sheet is colder than its critical temperature: sinh(2K) is above 1."""
    return _sinh_2k(u) > 1


@reduction(
    of=_metropolis,
    tried=[exact("1/10"), exact("1/5"), exact("3/10")],
    within=exact("0.01"),
    when=below_critical,
)
def sheet_order(u):
    """The share of spins in a large sheet that agree, below Tc (Yang)."""
    return magnetization(u)


_J = quantity("10 meV")
_TC = critical_temperature(_J)


@theorem
def a_pair_of_spins_follows_the_boltzmann_distribution():
    """Two spins, with energy -J if alike and +J if not, are unlike u times as often as alike."""
    temperature = quantity("100 K")
    chances = _statistical.populations({"alike": (-_J, 2), "unlike": (_J, 2)}, temperature)
    return _statistical.boltzmann_distribution(
        chances["unlike"] / 2, chances["alike"] / 2, 2 * _J, temperature
    ) and agrees(chances["unlike"] / chances["alike"], bond_ratio(_J, temperature))


@theorem
def counting_a_ring_gives_the_exact_partition_function():
    """For a ring of n spins it is (1 + u)^n + (1 - u)^n, which the counts must also give."""
    return all(
        partition(_RING, u) == (1 + u) ** 10 + (1 - u) ** 10
        for u in (exact("1/10"), exact("1/3"), exact("7/8"))
    )


@theorem
def a_chain_agrees_in_the_ring_where_it_is_long_enough():
    """Inside its range the formula is used. Outside, the ring's far side matters and it is out."""
    cold = exact("1/10")
    return (
        chain_pair(exact("1/2"), 2) == exact("1/9")
        and not chain_pair.applies(cold, 3)
        and not chain_pair.applies(exact("1/2"), 4)
        and chain_pair.gap(cold, 3).most > exact("0.1")
    )


@theorem
def a_chain_with_any_warmth_loses_its_order_far_away():
    """At J/kT = 3.9 spins agree over about 1,200 spacings, but 100,000 spacings away, not at all."""
    u = bond_ratio(_J, quantity("30 K"))
    reach = correlation_length(u)
    return reach > 100 and reach < 100_000 and correlation(u, 100_000) < exact("1e-30")


@theorem
def a_chain_follows_tanh_and_a_wrong_power_fails():
    temperature = quantity("50 K")
    t = correlation(bond_ratio(_J, temperature), 1)
    return (
        chain_correlation(t**3, _J, temperature, 3)
        and not chain_correlation(t**2, _J, temperature, 3)
        and not chain_correlation(t, _J, temperature, 3)
    )


@theorem
def counting_a_small_sheet_finds_the_ground_state_and_its_first_excitations():
    """Two ground states. Turning one of 16 spins costs 4 unlike pairs, and two neighbours, 6."""
    return (
        sum(_SHEET) == 2**16
        and _SHEET[0] == 2
        and _SHEET[4] == 2 * 16
        and _SHEET[6] == 2 * 32
        and all(_SHEET[k] == _SHEET[32 - k] for k in range(33))
    )


@theorem
def the_sheet_is_critical_where_onsager_says():
    """kTc / J is 2.269185 to its published digits, and sinh(2J / kTc) is 1."""
    ratio = _k * _TC / _J
    return (
        abs(ratio - quantity("2.269185")) < quantity("1e-6")
        and critical_point(_J, _TC)
        and not critical_point(_J, _TC * exact("1.1"))
        and not critical_point(_J, _TC * exact("0.9"))
    )


@theorem
def a_sheet_has_order_below_tc_and_the_formula_stops_there():
    cold, warm = _TC * exact("0.8"), _TC * exact("1.1")
    value = magnetization(bond_ratio(_J, cold))
    return (
        spontaneous_magnetization(value, _J, cold)
        and not spontaneous_magnetization(value * exact("0.9"), _J, cold)
        and not spontaneous_magnetization.applies(value, _J, warm)
        and sheet_order.applies(exact("1/5"))
        and not sheet_order.applies(exact("1/2"))
    )


@theorem
def the_order_grows_as_the_eighth_root_of_the_distance_from_tc():
    """Near Tc, M to the 8th is 4 (s - 1) where s = sinh(2K). Moving 256 times further doubles M."""
    near = exact("1e-9")
    return abs(_order(1 + 256 * near) / _order(1 + near) - 2) < exact("1e-6")


@theorem
def a_small_sheet_is_too_round_near_tc_to_stand_for_a_large_one():
    """Just under Tc, the 8 by 8 sheet is 12% too ordered. Above it, a 4 by 4 sheet is 20% off."""
    return sheet_order.gap(exact("0.41")) > exact("0.1") and sheet_energy.gap(
        exact("0.45")
    ) > exact("0.15")


@theorem
def the_energy_at_tc_is_minus_root_two_times_j():
    """Close to the critical point, the energy per spin is -sqrt(2) J, and below it is lower."""
    nearly = exact("29/70")
    return abs(energy(nearly) + sqrt(2)) < exact("0.005") and energy(exact("1/5")) < -sqrt(
        2
    ) < energy(exact("1/2"))


def _slope(order, neighbours):
    """How far below its critical temperature mean field is, as a share of it."""
    return 1 - mean_field_temperature(order, _J, neighbours) / (neighbours * _J / _k)


@theorem
def mean_field_puts_the_critical_point_far_too_high():
    """A square sheet has z = 4: mean field says zJ/k, 76% above Onsager's 2.269 J/k."""
    mean = 4 * _J / _k
    return mean / _TC > exact("1.7") and mean / _TC < exact("1.8")


@theorem
def mean_field_finds_order_in_the_sheet_at_tc_where_there_is_none():
    """At Onsager's Tc, mean field still has more than 90% of spins agreeing, and Yang has none."""
    return (
        mean_field_temperature(exact("0.9"), _J, 4) > _TC
        and mean_field_temperature(exact("0.95"), _J, 4) < _TC
    )


@theorem
def mean_field_is_a_law_only_for_what_it_solves():
    """The temperature above gives the order that satisfies the law, and a wrong one does not."""
    temperature = mean_field_temperature(exact("0.8"), _J, 4)
    return (
        mean_field_magnetization(exact("0.8"), _J, temperature, 4)
        and not mean_field_magnetization(exact("0.5"), _J, temperature, 4)
        and not mean_field_magnetization.applies(exact("0.1"), _J, 5 * temperature, 4)
    )


@theorem
def mean_field_grows_as_the_square_root_where_the_sheet_grows_as_the_eighth():
    """For m = 1/100 and 1/200 the distance from Tc is in the ratio 4: the exponent is 1/2."""
    ratio = _slope(exact("1/100"), 4) / _slope(exact("1/200"), 4)
    return abs(ratio - 4) < exact("0.001")


@theorem
def mean_field_finds_order_in_a_chain_that_has_none():
    """For z = 2, mean field has 96% of spins agree at kT = 0.99 J. In the chain, spins 20 apart do not."""
    temperature = mean_field_temperature(exact("0.96"), _J, 2)
    chain = correlation(bond_ratio(_J, temperature), 20)
    return (
        mean_field_magnetization.applies(exact("0.96"), _J, temperature, 2)
        and temperature < _J / _k
        and chain < exact("0.01")
    )


_TWO_D = {
    k: exact(v)
    for k, v in dict(alpha="0", beta="1/8", gamma="7/4", delta="15", nu="1", eta="1/4").items()
}
_MEAN_FIELD = {
    k: exact(v)
    for k, v in dict(alpha="0", beta="1/2", gamma="1", delta="3", nu="1/2", eta="0").items()
}
_THREE_D = {
    k: measured(v, _BOOTSTRAP)
    for k, v in dict(
        alpha="0.11008708(35)",
        beta="0.32641871(75)",
        gamma="1.23707551(26)",
        delta="4.78984254(27)",
        nu="0.62997097(12)",
        eta="0.036297612(48)",
    ).items()
}
_RB2COF4 = measured("0.119(8)", _MAGNETS)
_K2COF4 = measured("0.123(8)", _MAGNETS)


def _relations_hold(x, dimension):
    """Rushbrooke, Widom, and Fisher; and Josephson's, which holds only in the right dimensions."""
    return (
        agrees(x["alpha"] + 2 * x["beta"] + x["gamma"], 2)
        and agrees(x["gamma"], x["beta"] * (x["delta"] - 1))
        and agrees(x["gamma"], x["nu"] * (2 - x["eta"]))
        and agrees(dimension * x["nu"], 2 - x["alpha"])
    )


@theorem
def exact_exponents_of_the_sheet_obey_the_scaling_relations_in_two_dimensions():
    return (
        _relations_hold(_TWO_D, 2)
        and _relations_hold(_THREE_D, 3)
        and not _relations_hold(_TWO_D, 3)
    )


@theorem
def mean_field_breaks_the_hyperscaling_relation_below_four_dimensions():
    """Its other relations hold. But d nu = 2 - alpha gives 1 for d = 2 and 3/2 for d = 3."""
    return (
        _MEAN_FIELD["alpha"] + 2 * _MEAN_FIELD["beta"] + _MEAN_FIELD["gamma"] == 2
        and 4 * _MEAN_FIELD["nu"] == 2 - _MEAN_FIELD["alpha"]
        and not _relations_hold(_MEAN_FIELD, 2)
        and not _relations_hold(_MEAN_FIELD, 3)
    )


@theorem
def the_exponent_of_the_formulas_is_what_real_flat_magnets_show():
    """Yang's order gives 1/8, and mean field 1/2. Two layered magnets, measured, give 0.12."""
    sheet = log(_order(1 + 256 * exact("1e-9")) / _order(1 + exact("1e-9"))) / log(256)
    mean = log(2) / log(_slope(exact("1/100"), 4) / _slope(exact("1/200"), 4))
    return (
        agrees(sheet, _TWO_D["beta"])
        and agrees(mean, _MEAN_FIELD["beta"])
        and agrees(_RB2COF4, sheet)
        and agrees(_K2COF4, sheet)
        and not agrees(_RB2COF4, mean)
        and not agrees(_K2COF4, mean)
    )


@theorem
def a_three_dimensional_magnet_is_neither_the_sheet_nor_mean_field():
    """The numerical beta for three dimensions lies between the two exact ones."""
    return _TWO_D["beta"] < _THREE_D["beta"] < _MEAN_FIELD["beta"]


_IRON = measured("1043(1) K", _CURIE)
_COBALT = measured("1388(1) K", _CURIE)
_NICKEL = measured("627(1) K", _CURIE)


@theorem
def iron_cobalt_and_nickel_order_far_above_room_temperature_where_a_chain_cannot():
    """These Curie points are data. Each is three-dimensional, so a chain's answer does not apply."""
    room = quantity("300 K")
    return (
        _NICKEL < _IRON < _COBALT
        and _NICKEL > 2 * room
        and correlation(bond_ratio(_k * room, room), 1000) < exact("1e-100")
    )
