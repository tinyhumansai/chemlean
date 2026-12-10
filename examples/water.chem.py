"""What water is, as a list of checks. Run it with `uv run chemlean examples/water.chem.py`.

A plain `assert` works like a unit test: the program fails, and says where, if it is false.
Common molecules such as `water` need no definition.
"""

from chemlean import *

from_phases = use("phases")
state, solid, liquid, gas = (
    from_phases.state,
    from_phases.solid,
    from_phases.liquid,
    from_phases.gas,
)
molecules = use("molecules")

# Loose atoms mean the molecule they make.
assert water == H * 2 + O
assert mass(water) == exact("18.015")
assert charge(water) == 0

# Without a temperature, this is at 298.15 K.
assert state(water) == liquid
assert state(water, quantity("250 K")) == solid
assert state(water, quantity("400 K")) == gas

# Its elements are both gases.
assert state(hydrogen) == gas
assert state(oxygen) == gas

# Two lone pairs of electrons push the hydrogen atoms together.
assert molecules.shape(molecules.compound(O, H, H)) == "bent"
