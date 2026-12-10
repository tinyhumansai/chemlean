"""Energy, entropy, and which way things go."""

from chemlean import *


@law
def first_law(energy_change, heat_in, work_in):
    """Energy is conserved: a closed system gains exactly the heat and work put into it."""
    return energy_change == heat_in + work_in


@law
def second_law(system_entropy_change, surroundings_entropy_change):
    """The total entropy of a system and its surroundings never decreases."""
    return system_entropy_change + surroundings_entropy_change >= quantity("0 J/K")


def gibbs_change(enthalpy_change, temperature, entropy_change):
    """The change in Gibbs energy at a fixed temperature."""
    return enthalpy_change - temperature * entropy_change


@law
def spontaneous(enthalpy_change, temperature, entropy_change):
    """At fixed temperature and pressure, a change can go by itself if it lowers Gibbs energy.

    This says nothing about how fast it goes.
    """
    change = gibbs_change(enthalpy_change, temperature, entropy_change)
    return change < 0 * change


def reaction_enthalpy(r, formation):
    """The heat of a reaction, from the enthalpy of formation of each species (Hess's law).

    `formation` maps each species to its enthalpy per mole. The values must
    be for the phases you mean, because a species does not record its phase.
    """

    def side(contents):
        return sum(n * formation[s] for s, n in contents.amounts.items())

    return side(r.products) - side(r.reactants)


_methane, _oxygen = molecule(C + H * 4), molecule(O * 2)
_carbon_dioxide, _water = molecule(C + O * 2), molecule(H * 2 + O)
_burn = reaction(_methane + 2 * _oxygen >> _carbon_dioxide + 2 * _water)
# Rounded standard values at 298.15 K, with liquid water.
_formation = {
    _methane: quantity("-74.8 kJ/mol"),
    _oxygen: quantity("0 kJ/mol"),
    _carbon_dioxide: quantity("-393.5 kJ/mol"),
    _water: quantity("-285.8 kJ/mol"),
}


@theorem
def burning_methane_releases_heat():
    return reaction_enthalpy(_burn, _formation) == quantity("-890.3 kJ/mol")


@theorem
def ice_melts_only_when_warm():
    enthalpy, entropy = quantity("6010 J/mol"), quantity("22 J/mol/K")
    warm, cold = quantity("283 K"), quantity("263 K")
    return spontaneous(enthalpy, warm, entropy) and not spontaneous(enthalpy, cold, entropy)


@theorem
def heat_flows_from_hot_to_cold():
    heat, hot, cold = quantity("1200 J"), quantity("400 K"), quantity("300 K")
    return second_law(-heat / hot, heat / cold) and not second_law(heat / hot, -heat / cold)


@theorem
def energy_adds_up():
    return first_law(quantity("70 J"), quantity("100 J"), quantity("-30 J"))
