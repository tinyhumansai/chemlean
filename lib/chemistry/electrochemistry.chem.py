"""Chemistry driven by electric charge."""

from chemlean import *

_faraday = use("constants").faraday
_matter = use("matter")


@law
def electrolysis(of, deposited_mass, charge_passed, electrons):
    """The mass an electrode gains is proportional to the charge passed (Faraday).

    `electrons` is how many electrons each particle takes up or gives off. This assumes
    that no charge is lost to side reactions.
    """
    moles_of_electrons = charge_passed / _faraday
    return deposited_mass * electrons == moles_of_electrons * _matter.molar_mass(of)


def cell_gibbs_change(electrons, voltage):
    """The change in Gibbs energy per mole of reaction in a cell at this voltage."""
    return -electrons * _faraday * voltage


@theorem
def two_moles_of_electrons_plate_a_mole_of_copper():
    return electrolysis("Cu", quantity("63.546 g"), 2 * quantity("1 mol") * _faraday, 2)


@theorem
def a_daniell_cell_gives_about_212_kilojoules():
    change = cell_gibbs_change(2, quantity("1.10 V"))
    return abs(change + quantity("212.3 kJ/mol")) < quantity("0.1 kJ/mol")
