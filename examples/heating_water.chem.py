"""Building on the library: how much methane does it take to heat a bath?"""

from chemlean import *

conservation = use("conservation")
matter = use("matter")
thermodynamics = use("thermodynamics")

burn = reaction("CH4 + 2 O2 -> CO2 + 2 H2O")
formation = {
    "CH4": quantity("-74.8 kJ/mol"),
    "O2": quantity("0 kJ/mol"),
    "CO2": quantity("-393.5 kJ/mol"),
    "H2O": quantity("-285.8 kJ/mol"),
}

# 150 kg of water, heated by 25 K. Water takes 4.184 J to heat 1 g by 1 K.
heat_needed = quantity("150 kg") * quantity("4.184 J/g/K") * quantity("25 K")
methane_moles = heat_needed / -thermodynamics.reaction_enthalpy(burn, formation)
methane_mass = methane_moles * matter.molar_mass("CH4")


@theorem
def burning_obeys_the_conservation_laws():
    return conservation.atoms_are_conserved(burn) and conservation.mass_is_conserved(burn)


@theorem
def a_bath_takes_about_283_grams():
    return abs(methane_mass - quantity("283 g")) < quantity("1 g")


print(f"methane needed, with no heat lost: {float(methane_mass.to('g')):.0f} g")
