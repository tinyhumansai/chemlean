"""A simple, agent-friendly programming language to understand our world.

Specialized for chemistry, physics, and quantum mechanics.

Programs are `*.chem.py` files that start with `from chemlean import *`.

>>> from chemlean import *
>>> methane, oxygen = molecule(C + H * 4), molecule(O * 2)
>>> print(balance(methane + oxygen >> molecule(C + O * 2) + molecule(H * 2 + O)))
CH4 + 2 O2 -> CO2 + 2 H2O
"""

from chemlean import atoms
from chemlean.atoms import *
from chemlean.chemistry import Mixture, Reaction, Species, Structure, electron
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
    ion,
    law,
    mass,
    molecule,
    reaction,
    simulate,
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
    "Structure",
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
    "electron",
    "exact",
    "exp",
    "ion",
    "law",
    "log",
    "mass",
    "measured",
    "molecule",
    "pi",
    "quantity",
    "reaction",
    "simulate",
    "sin",
    "sqrt",
    "theorem",
    "use",
]
__all__ += atoms.__all__
