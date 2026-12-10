# Chemlean

**A simple, agent-friendly programming language to understand our world.**
Specialized for chemistry, physics, and quantum mechanics.

You define things such as reactions and quantities, build on the laws of nature, and
state theorems. The checker rejects whatever does not hold. Programs are Python files whose
names end in `.chem.py`. Dividing whole numbers is exact: `1 / 10` is one tenth, not a rounded
float. Use `//` to count whole things.

- [Learn it](https://tinyhumansai.github.io/chemlean/learn/) in fifteen minutes
- [Try it in your browser](https://tinyhumansai.github.io/chemlean/play/), with nothing to install
- [Read the documentation](https://tinyhumansai.github.io/chemlean/)
- [Ask and share in the forum](https://github.com/tinyhumansai/chemlean/discussions), or
  [talk to us on Discord](https://discord.tinyhumans.ai/)

```python
from chemlean import *

methane = molecule(C + H * 4)
oxygen = molecule(O * 2)
carbon_dioxide = molecule(C + O * 2)
water = molecule(H * 2 + O)

# Rejected unless it conserves every element and the charge.
burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)

assert mass(water) == exact("18.015")


@theorem
def oxygen_runs_out():
    after = simulate([burn], 5 * methane + 6 * oxygen, steps=100)
    return amount(oxygen, after) == 0 and amount(methane, after) == 2


@main
def burn_methane():
    print(balance(methane + oxygen >> carbon_dioxide + water))  # CH4 + 2 O2 -> CO2 + 2 H2O
```

`@main` marks where a program starts. It runs last, and only if every claim holds.

Common molecules, these four included, are ready to use without defining them.

A formula is enough to balance and weigh. Draw the bonds with `-` to tell isomers apart:

```python
ethanol = molecule(C(H * 3) - C(H * 2) - O - H)

assert ethanol == read_smiles("OCC")
assert ethanol != C(H * 3) - O - C(H * 3)
```

Leave out a coefficient and the check fails:

```text
bad.chem.py:9: error: not balanced: CH4 + O2 -> CO2 + H2O
  H: 4 on the left, 2 on the right
  O: 2 on the left, 3 on the right
```

It reaches from quantum mechanics to the cosmos. This is the heart of the
[double slit experiment](https://github.com/tinyhumansai/chemlean/blob/main/examples/experiments/double_slit.chem.py), which fires
electrons at two slits one at a time:

```python
through = [through_left_slit(spot), through_right_slit(spot)]

superposition.chance(through)  # nothing records the path: stripes
superposition.chance_if_recorded(through)  # something does: no stripes
```

```text
Both slits open, 3000 electrons
                                          ##
                               #         ###         #
                              ####      #####       ####
                   ###       ######    #######    ######        ##
                  ######    #######   ########    #######    ######
     ######### ###########################################  ########## ########
```

## Use it

With [uv](https://docs.astral.sh/uv/), this checks a program without installing anything
first:

```sh
uvx chemlean water.chem.py
```

Or install the `chemlean` command with `uv tool install chemlean`, or with
`pip install chemlean` into a Python 3.11 or later environment.

To work from a clone of this repository:

```sh
uv sync
uv run chemlean examples                         # every program in a folder
uv run chemlean examples/combustion.chem.py      # one program
uv run chemlean examples/experiments             # the double slit, E = mc^2, and 23 more
```

Checking a program runs it as Python, so only check programs you trust.

The [language reference](https://github.com/tinyhumansai/chemlean/blob/main/docs/specs/language.md) lists everything a program can
say. [`examples/`](https://github.com/tinyhumansai/chemlean/blob/main/examples) has complete programs.

## The laws of nature

[`src/lib/`](https://github.com/tinyhumansai/chemlean/blob/main/src/lib) describes the physical world in the language itself, one program for each part of it:
particles, quantum mechanics, nuclei, atoms, chemistry, matter in bulk, fields, motion, astronomy,
and the cosmos. It goes down to the equations themselves:
it differentiates a field and checks it against Maxwell's equations, or works out the curvature of
a black hole's spacetime and finds that Einstein's equation holds exactly. It also solves atoms and
small molecules from their nuclei and electrons alone. Build on it with `use`:

```python
gases = use("gases")
volume = gases.ideal_gas_volume(quantity("1 bar"), quantity("1 mol"), quantity("273.15 K"))
```

Its formulas are shortcuts for simulations, and it holds them against the real thing. Light bounces
between two mirrors that are pushed, molecules collide in a box, and two stars pull on each other,
all step by step. What comes out must match E = m c^2, the ideal gas law, and Kepler's law. From then
on the formula answers alone, often thousands of times faster:

```python
orbits, sun = use("orbits"), use("orbits").sun
case = quantity("3 au"), exact("0.3"), sun.pull, sun.pull  # two stars on a stretched orbit

year = orbits.two_body_period(*case)  # the formula
assert orbits.two_body_period.gap(*case) < exact("0.0001")  # compared with the simulation
```

Where no formula will do, let time run. Put things into a world, say which rules act, and go to any
millisecond, forwards or backwards:

```python
bodies = use("moving_bodies")
ball = bodies.body(quantity("1 kg"), [quantity("20 m")], [quantity("0 m/s")])

start = world().add("ball", ball).let(bodies.moves, bodies.falls)
later = start.after(quantity("2 s"))

assert later.ball.place[0] < quantity("0.4 m")
assert later.before(quantity("2 s")) == start
```

Fluids flow the same way, cell by cell, by the equations of Navier and Stokes. In
[one example](https://github.com/tinyhumansai/chemlean/blob/main/examples/world_in_time.chem.py),
sand sinks through whirling water. The flow around each grain is too fine to follow, so the drag of
Stokes stands in for it, and the program checks that this makes no difference.

Put two atoms of oxygen side by side, and find that their electrons prefer equal spins, which is
why liquid oxygen sticks to a magnet:

```python
orbitals = use("molecular_orbitals")
distance = exact("2.28")  # Bohr radii, as measured

magnetic = orbitals.in_pairs(O, O, distance, unpaired=2)
paired = orbitals.in_pairs(O, O, distance)
assert magnetic.energy < paired.energy
```

Electrons also dodge each other, which holds molecules together. Let them, and the bond in nitrogen
grows more than three times stronger:

```python
correlation = use("electron_correlation")
nitrogen = orbitals.in_pairs(N, N, exact("2.07"))
mixture = correlation.correlated(nitrogen, cutoff=exact("1e-4"))

atoms = 2 * orbitals.alone(N, unpaired=3)
assert atoms - mixture.energy > 3 * (atoms - nitrogen.energy)
```

Let go of two nuclei, and their electrons pull them into a bond that swings. Nothing about the bond
goes in, and heavy hydrogen comes out slower by the measured factor:

```python
nuclei = use("moving_nuclei")
light = nuclei.waves((H, 1), (H, 1))
heavy = nuclei.waves((H, 2), (H, 2))
assert abs(heavy / light - exact("0.7079")) < exact("0.001")
```

Those bonds are too stiff. Let the electrons dodge each other here too, and OH, which is half of a
molecule of water, swings within 4% of what is measured:

```python
measured_waves = quantity("373776.1 m^-1")  # Huber and Herzberg, in the NIST WebBook

swing = nuclei.dodging_waves((O, 16), (H, 1), unpaired=1)
assert abs(swing / measured_waves - 1) < exact("0.04")
```

The same laws reach the sky. A white dwarf is built shell by shell from nothing but electrons that
refuse to share a state, and comes out as large as the Earth. Light is sent past a black hole until
it is caught, which gives the size of the shadow in the pictures of 2019 and 2022:

```python
dead, paths = use("compact_stars"), use("black_hole_paths")
dwarf = dead.white_dwarf_of(exact("0.573") * use("stars").solar_mass)

assert abs(dwarf.radius / use("orbits").sun.radius - exact("0.0130")) < exact("0.0003")
assert paths.is_caught(exact("5.19")) and not paths.is_caught(exact("5.20"))
```

[One experiment](https://github.com/tinyhumansai/chemlean/blob/main/examples/experiments/picture_of_a_black_hole.chem.py)
draws the black hole itself. Real neutron stars are heavier than this library can explain, since it
lacks the forces between neutrons, and it says so.

A plain `assert` is a unit test. Every false line is reported:

```python
phases = use("phases")

assert water == H - O - H
assert phases.state(water) == phases.liquid
assert phases.state(oxygen) == phases.gas
```

[`examples/common_molecules.chem.py`](https://github.com/tinyhumansai/chemlean/blob/main/examples/common_molecules.chem.py)
tests the common molecules this way.

Units are checked, so mixing up joules and kelvin is an error. Chemlean takes these laws
as given; it tests cases against them and does not prove them.

The [map of the world](https://github.com/tinyhumansai/chemlean/blob/main/docs/specs/world.md) lists every program, where its laws
stop holding, which deeper theory takes over there, what is still missing, and what nobody knows.

## Use it with an agent

- Problems are printed as `file:line: error: message`, and the exit code is 1.
- Every false theorem is reported in one run, and messages say what is out of balance.
- The whole language fits in one page, published as plain text at
  [`llms.txt`](https://tinyhumansai.github.io/chemlean/llms.txt).

## What a checked theorem means

A theorem is checked by exact computation, or with guaranteed bounds on the error of
measured numbers, roots, and waves. It never depends on hidden rounding. So it is a fact
about the specific species, mixtures, and step counts it names. Chemlean cannot
prove a statement about *every* reaction or *every* number of steps. Nor does it know whether a balanced reaction really
happens. See [`docs/adr/0002`](https://github.com/tinyhumansai/chemlean/blob/main/docs/adr/0002-embed-the-language-in-python.md) for
why, and [`ROADMAP.md`](https://github.com/tinyhumansai/chemlean/blob/main/ROADMAP.md) for what is missing.

## License

GPL-3.0-only. See [LICENSE](https://github.com/tinyhumansai/chemlean/blob/main/LICENSE).
