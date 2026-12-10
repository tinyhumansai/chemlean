"""How fast reactions go."""

from chemlean import *

_R = use("constants").gas_constant
_equilibrium = use("equilibrium")
_statistical = use("statistical_mechanics")


def rate(constant, concentrations, orders):
    """The rate of a reaction: each concentration raised to its measured order."""
    for concentration, order in zip(concentrations, orders, strict=True):
        constant = constant * concentration**order
    return constant


@law
def rate_law(rate_, constant, concentrations, orders):
    """The rate depends on concentrations through orders that experiments must supply.

    The orders equal the coefficients only if the reaction happens in a single step.
    """
    return agrees(rate_, rate(constant, concentrations, orders))


def left_first_order(start, constant, time):
    """What is left when the rate is proportional to the concentration."""
    return start * exp(-constant * time)


def left_second_order(start, constant, time):
    """What is left when the rate is proportional to the concentration squared."""
    return start / (1 + constant * time * start)


def half_life_first_order(constant):
    """The time for half to react, which does not depend on how much there was."""
    return log(2) / constant


def half_life_second_order(constant, start):
    """The time for half to react, which grows as the reactant runs out."""
    return 1 / (constant * start)


def activation_energy(cold, cold_constant, hot, hot_constant):
    """The energy barrier per mole, from rate constants at two temperatures."""
    return _R * log(hot_constant / cold_constant) / (1 / cold - 1 / hot)


def rate_constant_at(temperature, known_temperature, known_constant, barrier):
    """The rate constant at another temperature (Arrhenius)."""
    return known_constant * exp(barrier / _R * (1 / known_temperature - 1 / temperature))


@law
def arrhenius(constant, temperature, known_constant, known_temperature, barrier):
    """Rates grow with temperature, because more collisions carry enough energy.

    Approximate: within a quarter, over a range in which the rate itself may change 100,000
    times, for a mechanism that does not change with temperature.
    """
    expected = rate_constant_at(temperature, known_temperature, known_constant, barrier)
    return abs(constant - expected) < expected / 4


# Hydrogen iodide coming apart, from OpenStax, Chemistry 2e, example 12.13.
_unit = quantity("1 L/mol/s")
_iodide = {
    quantity("555 K"): exact("3.52e-7") * _unit,
    quantity("575 K"): exact("1.22e-6") * _unit,
    quantity("645 K"): exact("8.59e-5") * _unit,
    quantity("700 K"): exact("1.16e-3") * _unit,
    quantity("781 K"): exact("3.95e-2") * _unit,
}


@theorem
def hydrogen_iodide_follows_arrhenius():
    """The coldest and hottest rates fix the barrier, and the rest fall within a quarter."""
    temperatures = list(_iodide)
    cold, hot = temperatures[0], temperatures[-1]
    barrier = activation_energy(cold, _iodide[cold], hot, _iodide[hot])
    return abs(barrier - quantity("185 kJ/mol")) < quantity("1 kJ/mol") and all(
        arrhenius(_iodide[t], t, _iodide[cold], cold, barrier) for t in temperatures
    )


@theorem
def peroxide_halves_every_six_hours():
    """Measured: 1.000, 0.500, 0.250, 0.125, and 0.0625 mol/L, six hours apart."""
    start, constant = quantity("1 mol/L"), log(2) / quantity("6 h")
    return agrees(half_life_first_order(constant), quantity("6 h")) and agrees(
        left_first_order(start, constant, quantity("24 h")), quantity("0.0625 mol/L")
    )


@theorem
def butadiene_reacts_in_pairs():
    """Measured: 1.00e-2 mol/L falls to 5.04e-3 after 1600 s, and to 2.08e-3 after 6200 s."""
    start, later = quantity("1.00e-2 mol/L"), quantity("5.04e-3 mol/L")
    constant = (1 / later - 1 / start) / quantity("1600 s")
    second = left_second_order(start, constant, quantity("6200 s"))
    first = left_first_order(start, log(start / later) / quantity("1600 s"), quantity("6200 s"))
    measured_ = quantity("2.08e-3 mol/L")
    return abs(second - measured_) < measured_ / 100 and abs(first - measured_) > measured_ / 10


@theorem
def arrhenius_is_the_boltzmann_factor():
    """The change in rate is the change in how many molecules can cross the barrier."""
    cold, hot, barrier = quantity("300 K"), quantity("310 K"), quantity("50 kJ/mol")
    each = barrier / use("constants").avogadro
    share = _statistical.boltzmann_ratio(each, hot) / _statistical.boltzmann_ratio(each, cold)
    return agrees(rate_constant_at(hot, cold, _unit, barrier) / _unit, share)


@theorem
def at_equilibrium_both_directions_go_equally_fast():
    """For one-step reactions, the rate constants divide to give the equilibrium constant."""
    pair, single = molecule(N * 2 + O * 4), molecule(N + O * 2)
    there, back = quantity("2 s^-1"), quantity("100 L/mol/s")
    mixture = {pair: quantity("0.5 mol/L"), single: quantity("0.1 mol/L")}
    constant = there / back / quantity("1 mol/L")
    forward = rate(there, [mixture[pair]], [1])
    return _equilibrium.mass_action(reaction(pair >> 2 * single), mixture, constant) and rate_law(
        forward, back, [mixture[single]], [2]
    )


@theorem
def a_half_life_leaves_half():
    start, constant = quantity("0.02 mol/L"), quantity("0.06 L/mol/s")
    left = left_second_order(start, constant, half_life_second_order(constant, start))
    return left == start / 2


@theorem
def a_wrong_barrier_is_refused():
    """Half the barrier would make hydrogen iodide far too slow when hot."""
    cold, hot = quantity("555 K"), quantity("781 K")
    return not arrhenius(_iodide[hot], hot, _iodide[cold], cold, quantity("92 kJ/mol"))
