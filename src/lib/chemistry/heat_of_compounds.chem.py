"""Kopp's law: a solid compound holds about as much heat as its elements put together.

Neumann and Kopp found that the molar heat capacity of a solid compound is close to the sum of
those of its atoms. It is a sum of one number per atom, so it follows from Dulong and Petit: warm
atoms hold 3R each, whatever they are bound to. This program holds Kopp's law against measured
heat capacities of twelve solids, shows from a chain of springs why warm atoms all hold alike,
and says where it fails: compounds of light and stiff atoms, and any solid that is cold.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_R, _k, _hbar = _constants.gas_constant, _constants.boltzmann, _constants.reduced_planck
_solids = use("solids")
_atoms = use("waves_of_atoms")

_J = quantity("1 J/mol/K")
_room = quantity("298.15 K")


def _heat(number):
    """A molar heat capacity from NIST-JANAF, whose table gives no uncertainty: the bound is
    only the rounding of its last digit."""
    return measured(f"{number}(1) J/mol/K", "NIST-JANAF, 298 K row of the table")


# Kopp's values, in J/mol/K per atom of a solid: Perry's table as printed in the Harvey Mudd
# notes "Estimating Heat Capacities and Latent Heats" (pages.hmc.edu/spjut/E82). All other
# atoms, such as chlorine, bromine and every metal, count 26.
kopp_values = {
    "C": 7.5,
    "H": 9.6,
    "B": 11,
    "Si": 16,
    "O": 17,
    "F": 21,
    "P": 23,
    "S": 26,
    "other": 26,
}


def kopp_atom(symbol):
    """Kopp's own heat capacity for one atom of a solid, as a quantity.

    Elements that his list does not name count 26 J/mol/K, close to 3R.
    """
    if symbol not in {s.__name__ for s in (C, H, B, Si, O, F, P, S)} | {
        "Na",
        "K",
        "Mg",
        "Ca",
        "Al",
        "Cu",
        "Pb",
        "Cl",
        "Br",
    }:
        raise ChemError(f"no Kopp value for {symbol!r}: add it to the table with its source")
    value = kopp_values.get(symbol, kopp_values["other"])
    return exact(str(value)) * _J
