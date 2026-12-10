"""A simple, agent-friendly programming language to understand our world.

Specialized for chemistry, physics, and quantum mechanics.

Programs are `*.chem.py` files that start with `from chemlean import *`.

>>> from chemlean import *
>>> print(balance("CH4 + O2 -> CO2 + H2O"))
CH4 + 2 O2 -> CO2 + 2 H2O
"""

from chemlean.chemistry import Mixture, Reaction, Species
from chemlean.errors import ChemError, TheoremError
from chemlean.language import (
    Law,
    Theorem,
    Thing,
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
from chemlean.units import Quantity, quantity

__all__ = [
    "Amplitude",
    "ChemError",
    "Law",
    "Mixture",
    "Quantity",
    "Reaction",
    "Species",
    "Theorem",
    "TheoremError",
    "Thing",
    "amount",
    "amplitude",
    "balance",
    "balanced",
    "charge",
    "conserved",
    "count",
    "describe",
    "exact",
    "law",
    "mass",
    "mixture",
    "phase",
    "quantity",
    "reaction",
    "sample",
    "simulate",
    "species",
    "theorem",
    "thing",
    "use",
]
__all__ += atoms.__all__
