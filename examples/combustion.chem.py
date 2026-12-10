"""Burning methane. Check this with `uv run chemlean examples/combustion.chem.py`."""

from chemlean import *

methane = species("CH4")
water = species("H2O")

# A reaction is rejected unless it conserves every element and the charge.
burn = reaction("CH4 + 2 O2 -> CO2 + 2 H2O")


@theorem
def water_mass():
    return mass(water) == exact("18.015")


@theorem
def mass_is_conserved():
    return mass(burn.reactants) == mass(burn.products)


@theorem
def needs_coefficients():
    return not balanced("CH4 + O2 -> CO2 + H2O")


# Simulate up to 100 firings. The oxygen runs out after three.
vessel = 5 * methane + mixture("6 O2")
after = simulate([burn], vessel, steps=100)


@theorem
def two_methane_left():
    return amount(methane, after) == 2 and amount("O2", after) == 0


@theorem
def nothing_lost():
    return conserved(vessel, after)


print(describe(water))
print(balance("C3H8 + O2 -> CO2 + H2O"))
