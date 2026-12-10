"""A simple, agent-friendly programming language to understand our world.

Specialized for chemistry, physics, and quantum mechanics.

Programs are `*.chem.py` files that start with `from chemlean import *`.

>>> from chemlean import *
>>> methane, oxygen = molecule(C + H * 4), molecule(O * 2)
>>> print(balance(methane + oxygen >> molecule(C + O * 2) + molecule(H * 2 + O)))
CH4 + 2 O2 -> CO2 + 2 H2O
"""

from chemlean import atoms, molecules
from chemlean.amplitudes import Amplitude, amplitude, phase
from chemlean.atoms import *
from chemlean.bonding import anticlockwise, bond, clockwise, double, ring, single, triple
from chemlean.chemistry import Mixture, Reaction, Species, Structure, electron
from chemlean.errors import ChemError, TheoremError
from chemlean.functions import cos, exp, log, pi, sin, sqrt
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
    formula,
    ion,
    law,
    mass,
    molecule,
    reaction,
    same_bonds,
    sample,
    simulate,
    theorem,
    thing,
)
from chemlean.library import use
from chemlean.molecules import *
from chemlean.units import Quantity, agrees, measured, quantity

__all__ = [
    "Amplitude",
    "ChemError",
    "Law",
    "Mixture",
    "Quantity",
    "Reaction",
    "Species",
    "Structure",
    "Theorem",
    "TheoremError",
    "Thing",
    "agrees",
    "amount",
    "amplitude",
    "anticlockwise",
    "balance",
    "balanced",
    "bond",
    "charge",
    "clockwise",
    "conserved",
    "cos",
    "count",
    "describe",
    "double",
    "electron",
    "exact",
    "exp",
    "formula",
    "ion",
    "law",
    "log",
    "mass",
    "measured",
    "molecule",
    "phase",
    "pi",
    "quantity",
    "reaction",
    "ring",
    "same_bonds",
    "sample",
    "simulate",
    "sin",
    "single",
    "sqrt",
    "theorem",
    "thing",
    "triple",
    "use",
]
__all__ += atoms.__all__
__all__ += molecules.__all__
