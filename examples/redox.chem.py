"""Ions, half-reactions, and isomers."""

from chemlean import *

permanganate = ion(Mn + O * 4, -1)
manganese = ion(Mn, +2)
iron_2, iron_3 = ion(Fe, +2), ion(Fe, +3)
proton = ion(H, +1)
water = molecule(H * 2 + O)

oxidation = reaction(iron_2 >> iron_3 + electron)
reduction = reaction(permanganate + 8 * proton + 5 * electron >> manganese + 4 * water)
overall = balance(permanganate + iron_2 + proton >> manganese + iron_3 + water)


@theorem
def one_permanganate_oxidizes_five_iron():
    return amount(iron_2, overall.reactants) == 5


# Ethanol and dimethyl ether have the same atoms, joined differently.
methyl = C + H * 3
ethanol = molecule(methyl + C + H * 2 + O + H)
ether = molecule(methyl + O + methyl)

assert conserved(ethanol, ether)
assert ethanol != ether
