"""A simple, agent-friendly programming language to understand our world.

Specialized for chemistry, physics, and quantum mechanics.

Programs are `*.chem.py` files that start with `from chemlean import *`.

>>> from chemlean import *
>>> print(balance("CH4 + O2 -> CO2 + H2O"))
CH4 + 2 O2 -> CO2 + 2 H2O
"""

from chemlean.chemistry import Mixture, Reaction, Species
from chemlean.errors import ChemError, TheoremError
from chemlean.functions import cos, exp, log, pi, sin, sqrt
from chemlean.language import (
    Law,
    Theorem,
    amount,
    balance,
    balanced,
    charge,
    conserved,
    count,
    describe,
    exact,
    law,
    mass,
    mixture,
    reaction,
    simulate,
    species,
    theorem,
)
from chemlean.library import use
from chemlean.units import Quantity, agrees, measured, quantity

__all__ = [
    "ChemError",
    "Law",
    "Mixture",
    "Quantity",
    "Reaction",
    "Species",
    "Theorem",
    "TheoremError",
    "agrees",
    "amount",
    "balance",
    "balanced",
    "charge",
    "conserved",
    "cos",
    "count",
    "describe",
    "exact",
    "exp",
    "law",
    "log",
    "mass",
    "measured",
    "mixture",
    "pi",
    "quantity",
    "reaction",
    "simulate",
    "sin",
    "species",
    "sqrt",
    "theorem",
    "use",
]
