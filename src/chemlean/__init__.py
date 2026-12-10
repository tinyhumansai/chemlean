"""A small Lean-inspired language for stating and checking chemistry, written in Python.

Programs are `*.chem.py` files that start with `from chemlean import *`.

>>> from chemlean import *
>>> print(balance("CH4 + O2 -> CO2 + H2O"))
CH4 + 2 O2 -> CO2 + 2 H2O
"""

from chemlean.chemistry import Mixture, Reaction, Species
from chemlean.errors import ChemError, TheoremError
from chemlean.language import (
    Theorem,
    amount,
    balance,
    balanced,
    charge,
    conserved,
    count,
    describe,
    exact,
    mass,
    mixture,
    reaction,
    simulate,
    species,
    theorem,
)

__all__ = [
    "ChemError",
    "Mixture",
    "Reaction",
    "Species",
    "Theorem",
    "TheoremError",
    "amount",
    "balance",
    "balanced",
    "charge",
    "conserved",
    "count",
    "describe",
    "exact",
    "mass",
    "mixture",
    "reaction",
    "simulate",
    "species",
    "theorem",
]
