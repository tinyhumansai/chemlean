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
from chemlean.chemistry import Mixture, Reaction, Species, Structure, electron
from chemlean.errors import ChemError, TheoremError
from chemlean.functions import cos, exp, log, pi, sin, sqrt
from chemlean.language import (
    Law,
    Main,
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
    ion,
    law,
    main,
    mass,
    molecule,
    reaction,
    sample,
    simulate,
    theorem,
    thing,
)
from chemlean.library import use
from chemlean.molecules import *
from chemlean.reductions import Reduction, reduction
from chemlean.units import Quantity, agrees, measured, quantity

__all__ = [
    "Amplitude",
    "ChemError",
    "Law",
    "Main",
    "Mixture",
    "Quantity",
    "Reaction",
    "Reduction",
    "Species",
    "Structure",
    "Theorem",
    "TheoremError",
    "Thing",
    "agrees",
    "amount",
    "amplitude",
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
    "main",
    "mass",
    "measured",
    "molecule",
    "phase",
    "pi",
    "quantity",
    "reaction",
    "reduction",
    "sample",
    "simulate",
    "sin",
    "sqrt",
    "theorem",
    "thing",
    "use",
]
__all__ += atoms.__all__
__all__ += molecules.__all__
