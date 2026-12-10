"""Unit tests for common molecules, one claim per line.

Run them with `uv run chemlean examples/common_molecules.chem.py`. Every false line is reported.
"""

from chemlean import *

molecules = use("molecules")
phases = use("phases")

# Each name means the atoms you would expect.
assert water == H * 2 + O
assert oxygen == O * 2
assert carbon_dioxide == C + O * 2
assert ammonia == N + H * 3
assert methane == C + H * 4
assert glucose == C * 6 + H * 12 + O * 6

# A molecule of oxygen is not an atom of oxygen.
assert oxygen != O
assert count(O, oxygen) == 2

# What they are in a room, at 298.15 K.
assert phases.state(water) == phases.liquid
assert phases.state(ethanol) == phases.liquid
assert phases.state(benzene) == phases.liquid
assert phases.state(bromine) == phases.liquid
assert phases.state(methane) == phases.gas
assert phases.state(oxygen) == phases.gas
assert phases.state(nitrogen) == phases.gas

# And somewhere colder or hotter.
assert phases.state(water, quantity("250 K")) == phases.solid
assert phases.state(water, quantity("400 K")) == phases.gas

# What a mole of them weighs, in grams.
assert mass(water) == exact("18.015")
assert mass(carbon_dioxide) == exact("44.009")
assert mass(glucose) == exact("180.156")

# What they look like.
assert molecules.shape(molecules.compound(O, H, H)) == "bent"
assert molecules.shape(molecules.compound(C, (O, 2), (O, 2))) == "linear"
assert molecules.shape(molecules.compound(C, H, H, H, H)) == "tetrahedral"

# How they react.
assert balanced(2 * hydrogen + oxygen >> 2 * water)
assert balanced(nitrogen + 3 * hydrogen >> 2 * ammonia)
assert balanced(glucose + 6 * oxygen >> 6 * carbon_dioxide + 6 * water)
assert not balanced(methane + oxygen >> carbon_dioxide + water)

# The same atoms, joined differently.
assert butane != isobutane
assert conserved(butane, isobutane)


@main
def describe_some_molecules():
    for substance in (water, carbon_dioxide, glucose):
        print(describe(substance))
