"""Ions, half-reactions, and isomers. `e^-` is the electron."""

from chemlean import *

oxidation = reaction("Fe^2+ -> Fe^3+ + e^-")
reduction = reaction("MnO4^- + 8 H^+ + 5 e^- -> Mn^2+ + 4 H2O")
overall = balance("MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O")


@theorem
def one_permanganate_oxidizes_five_iron():
    return amount("Fe^2+", overall.reactants) == 5


@theorem
def isomers_differ():
    """Ethanol and dimethyl ether have the same atoms but are different species."""
    ethanol, ether = species("CH3CH2OH"), species("CH3OCH3")
    return conserved(ethanol, ether) and ethanol != ether
