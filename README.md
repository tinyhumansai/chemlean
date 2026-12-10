# Chemlean

**A simple, agent-friendly programming language to understand our world.**
Specialized for chemistry, physics, and quantum mechanics.

In Chemlean you write down something you believe about the physical world, and the computer checks
it. You can say that a reaction balances, that a satellite at 9 km/s stays in orbit, or that liquid
oxygen sticks to a magnet. If a claim is false, the checker names the line and says what is wrong.

It comes with a library of about 90 programs that describe nature, from quarks to the expansion of
the universe. Your own programs can build on any of them.

Chemlean is written inside Python, so if you can read a little Python you can read it. Programs are
files whose names end in `.chem.py`.

- [Learn it](https://tinyhumansai.github.io/chemlean/learn/) in fifteen minutes
- [Try it in your browser](https://tinyhumansai.github.io/chemlean/play/), with nothing to install
- [Read the documentation](https://tinyhumansai.github.io/chemlean/)
- [Ask and share in the forum](https://github.com/tinyhumansai/chemlean/discussions), or
  [talk to us on Discord](https://discord.tinyhumans.ai/)

## A first program

This one burns methane, the main part of natural gas. Save it as `burn.chem.py`:

```python
from chemlean import *

# Build molecules from atoms. `H * 4` is four hydrogen atoms.
methane = molecule(C + H * 4)
oxygen = molecule(O * 2)
carbon_dioxide = molecule(C + O * 2)
water = molecule(H * 2 + O)

# `>>` is the arrow of a reaction. This line is an error unless both sides have
# the same atoms and the same charge.
burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)

# An assert is a claim on one line. `exact` keeps 18.015 from being rounded.
assert mass(water) == exact("18.015")


# A theorem is a claim with a name, and can take several steps.
@theorem
def oxygen_runs_out():
    # Start with 5 methane and 6 oxygen, and let the reaction happen until it stops.
    after = simulate([burn], 5 * methane + 6 * oxygen, steps=100)
    # Each methane uses two oxygen, so three burn and two are left over.
    return amount(oxygen, after) == 0 and amount(methane, after) == 2


# The program starts here, but only if every claim above is true.
@main
def burn_methane():
    # `balance` finds the numbers for you.
    print(balance(methane + oxygen >> carbon_dioxide + water))  # CH4 + 2 O2 -> CO2 + 2 H2O
```

Then check it. With [uv](https://docs.astral.sh/uv/) there is nothing to install first:

```sh
uvx chemlean burn.chem.py
```

```text
CH4 + 2 O2 -> CO2 + 2 H2O
burn.chem.py: ok (1 assertions, 1 theorems)
```

Now forget the two numbers in the reaction, and write
`burn = reaction(methane + oxygen >> carbon_dioxide + water)`. The checker counts the atoms and
tells you which ones do not add up:

```text
burn.chem.py:11: error: not balanced: CH4 + O2 -> CO2 + H2O
  H: 4 on the left, 2 on the right
  O: 2 on the left, 3 on the right
```

Common molecules, these four included, are already defined, so from here on the examples just use
them.

## Install it

```sh
uv tool install chemlean   # the `chemlean` command, on its own
pip install chemlean       # or into a Python 3.11 or later environment
```

It has no other dependencies. Give it a file or a folder:

```sh
chemlean burn.chem.py
chemlean my_programs
```

Checking a program runs it as Python, so only check programs you trust.

## What you can write

### Molecules with bonds

A formula is enough to balance a reaction or weigh something. But drinking alcohol and an old
anaesthetic have the same formula, and only their bonds tell them apart. Draw bonds with `-`:

```python
from chemlean import *

# Brackets hang atoms from another atom, so `C(H * 3)` is a carbon with three hydrogens.
drinking_alcohol = molecule(C(H * 3) - C(H * 2) - O - H)
anaesthetic = molecule(C(H * 3) - O - C(H * 3))

# The same atoms, joined differently.
assert formula(drinking_alcohol) == formula(anaesthetic)
assert drinking_alcohol != anaesthetic

# SMILES is how chemists write molecules as text. It can be read too.
assert drinking_alcohol == read_smiles("OCC")
```

### Numbers with units

Units follow along in every step. Adding joules to kelvin is an error. Dividing whole numbers is
exact: `1 / 10` is one tenth, and not the nearest number a computer can store. Use `//` to count
whole things.

```python
from chemlean import *

# How long does a kettle take to heat a mug of water from 20 to 100 degrees?
water_in_mug = quantity("250 g")
heat_needed = quantity("4.184 J/g/K")  # to warm one gram by one degree
kettle = quantity("2 kW")

time = water_in_mug * heat_needed * quantity("80 K") / kettle

# Grams and degrees cancel, and watts are joules per second, so a time is left.
assert quantity("41 s") < time < quantity("42 s")
```

Measured numbers carry their error with them. If the error is too large to decide a claim, the
checker says so and does not guess.

## The laws of nature

[`src/lib/`](https://github.com/tinyhumansai/chemlean/blob/main/src/lib) describes the physical
world in the language itself. There is a folder each for particles, quantum mechanics, nuclei,
atoms, chemistry, matter in bulk, fields, motion, astronomy, and the cosmos. `use` brings in one
program by name:

```python
from chemlean import *

gases = use("gases")
phases = use("phases")

# How much room does a mole of gas take, at freezing point and normal pressure?
volume = gases.ideal_gas_volume(quantity("1 bar"), quantity("1 mol"), quantity("273.15 K"))
assert quantity("22.7 L") < volume < quantity("22.8 L")

# Is it a liquid or a gas in an ordinary room?
assert phases.state(water) == phases.liquid
assert phases.state(oxygen) == phases.gas
```

Most laws only work within a range. Where that range can be computed, using a law outside it is an
error. The [map of the world](https://github.com/tinyhumansai/chemlean/blob/main/docs/specs/world.md)
lists every program, where its laws stop holding, and which deeper theory takes over there. It also
lists what is still missing, and what nobody knows.

Some programs go down to the equations themselves. One differentiates a field and checks it against
Maxwell's equations. Another works out the curvature of spacetime around a black hole, and finds
that Einstein's equation holds exactly.

### Formulas, compared with the real thing

A formula is a shortcut for something that happens step by step. The library checks its shortcuts
against a simulation: light bounces between two mirrors that are pushed, molecules collide in a box,
two stars pull on each other. The results must match E = m c^2, the ideal gas law, and Kepler's law.
After that the formula answers alone, often thousands of times faster.

```python
from chemlean import *

orbits = use("orbits")
sun = orbits.sun

# Two stars as heavy as the Sun, three times as far apart as the Earth and the Sun,
# on an orbit that is stretched a little (0.3, where 0 is a circle).
stars = quantity("3 au"), exact("0.3"), sun.pull, sun.pull

# How long one round takes, by the formula.
year = orbits.two_body_period(*stars)

# `gap` also moves the stars step by step, and says how far the formula is off.
assert orbits.two_body_period.gap(*stars) < exact("0.0001")
```

### Let time run

Some things have no formula. Put them into a world, say which rules act on them, and go to any
moment, forwards or backwards:

```python
from chemlean import *

bodies = use("moving_bodies")

# A ball of 1 kg, 20 metres up, not moving yet.
ball = bodies.body(quantity("1 kg"), [quantity("20 m")], [quantity("0 m/s")])

# Two rules act on it: it moves, and it falls.
start = world().add("ball", ball).let(bodies.moves, bodies.falls)

# Two seconds later it has almost reached the ground.
later = start.after(quantity("2 s"))
assert later.ball.place[0] < quantity("0.4 m")

# Run time backwards, and everything is where it was.
assert later.before(quantity("2 s")) == start
```

A magnet steers an electron round in a circle. After half a turn, which takes 18 billionths of a
second, it comes straight back:

```python
from chemlean import *

fields = use("charges_in_fields")
electron, e = use("particles").electron, use("constants").elementary_charge
still, off = quantity("0 m/s"), quantity("0 T")

# It starts along x at a million metres per second. The magnetic field points along z.
speed = [quantity("1e6 m/s"), still, still]
fired = fields.charged_body(electron.mass, -e, [quantity("0 m")] * 3, speed)
steered = fields.pushed_by(magnetic=(off, off, quantity("1 mT")))

start = world(tick=quantity("100 ps")).add("electron", fired).let(fields.moves, steered)

# Just as fast as before, and the other way.
assert start.after(quantity("17.9 ns")).electron.velocity[0] < quantity("-0.999e6 m/s")
```

Fluids flow the same way, cell by cell, by the equations of Navier and Stokes. In
[one example](https://github.com/tinyhumansai/chemlean/blob/main/examples/world_in_time.chem.py),
sand sinks through whirling water. The flow around each grain is too fine to follow, so a formula
for its drag stands in for it, and the program checks that this makes no difference.

### Molecules from nothing but nuclei and electrons

The library can solve atoms and small molecules from quantum mechanics. You give it the nuclei, how
far apart they are, and how many electrons are unpaired. Here it finds out why liquid oxygen sticks
to a magnet:

```python
from chemlean import *

orbitals = use("molecular_orbitals")

# Two oxygen atoms, as far apart as measured. The unit is the size of a hydrogen atom.
distance = exact("2.28")

# Electrons are small magnets. In pairs they cancel, and two unpaired ones do not.
magnetic = orbitals.in_pairs(O, O, distance, unpaired=2)
all_paired = orbitals.in_pairs(O, O, distance)

# Nature takes the lower energy, so oxygen is magnetic.
assert magnetic.energy < all_paired.energy
```

Electrons also dodge each other, and that helps to hold molecules together. In nitrogen, taking it
into account makes the bond more than three times stronger:

```python
from chemlean import *

orbitals = use("molecular_orbitals")
correlation = use("electron_correlation")

# First let each electron feel only the average of the others.
nitrogen = orbitals.in_pairs(N, N, exact("2.07"))

# Then let them dodge. The cutoff leaves out arrangements that hardly matter.
dodging = correlation.correlated(nitrogen, cutoff=exact("1e-4"))

# The strength of a bond is the energy it takes to pull the atoms apart.
apart = 2 * orbitals.alone(N, unpaired=3)
assert apart - dodging.energy > 3 * (apart - nitrogen.energy)
```

In benzene the electrons can be arranged in 24 million billion ways, so listing them is hopeless.
But most are several separate events at once, and coupled clusters only need to know each event. For
nitrogen, where both ways can be done, they agree:

```python
from chemlean import *

orbitals = use("molecular_orbitals")
correlation = use("electron_correlation")
clusters = use("coupled_clusters")

nitrogen = orbitals.in_pairs(N, N, exact("2.07"))

# One way lists the arrangements of the electrons, and the other only single events.
listed = correlation.correlated(nitrogen, cutoff=exact("1e-4")).energy
from_events = clusters.estimate(clusters.Clusters(nitrogen))

# In hartrees, the unit of energy in atoms. The bond in nitrogen is about a third of one.
assert abs(from_events - listed) < exact("0.003")
```

[`examples/benzene.chem.py`](https://github.com/tinyhumansai/chemlean/blob/main/examples/benzene.chem.py)
does this for benzene in about half a minute, and finds how much stronger it is than its bonds.

[`examples/carbon_monoxide_and_steam.chem.py`](https://github.com/tinyhumansai/chemlean/blob/main/examples/carbon_monoxide_and_steam.chem.py)
works out the heat of a reaction the same way. Average bond energies get its direction wrong, and the
electrons get it right. Such heats were 15 to 51 kJ/mol off in five reactions, so a small one only
hints at the direction.

Larger molecules need a cheaper way. The energy follows from the density of the electrons alone,
which is how most computed chemistry is done today (density functional theory). Nobody knows the
exact rule, but good guesses cost no more than leaving the dodging out, and get bonds nearly right:

```python
from chemlean import *

orbitals = use("molecular_orbitals")
functionals = use("density_functionals")

nitrogen = orbitals.in_pairs(N, N, exact("2.07"), rich=True)

# This rule looks at the density at each point, and at how fast it changes there.
rule = functionals.sloped
density = functionals.Density(nitrogen, rule)

# Measured, the bond is 958 kJ/mol. With orbitals alone it comes out at 451.
bond = (2 * functionals.alone(N, rule) - density.energy) * functionals.kilojoules
assert abs(bond / quantity("958 kJ/mol") - 1) < exact("0.05")
```

[`examples/bond_strengths.chem.py`](https://github.com/tinyhumansai/chemlean/blob/main/examples/bond_strengths.chem.py)
compares three such rules for four molecules. They are guesses and not bounds: the bond of oxygen
comes out a fifth too strong, and for bonds that are pulled apart the library refuses to use them.

Let go of two hydrogen nuclei, and their electrons pull them into a bond that swings. The program is
told nothing about the bond, and still finds how much slower it swings in heavy hydrogen:

```python
from chemlean import *

nuclei = use("moving_nuclei")

# How fast the bond swings. The second number counts the protons and neutrons.
light = nuclei.waves((H, 1), (H, 1))
heavy = nuclei.waves((H, 2), (H, 2))  # heavy hydrogen, or deuterium

# Measured, heavy hydrogen swings 0.7079 times as fast.
assert abs(heavy / light - exact("0.7079")) < exact("0.001")
```

That compares two bonds with each other. Each one alone comes out too stiff, because the electrons
only feel each other's average here too. Let them dodge, and the bond in OH, which is half of a
molecule of water, swings within 4% of what is measured:

```python
from chemlean import *

nuclei = use("moving_nuclei")

# From Huber and Herzberg, in the NIST WebBook. The unit counts waves of light per metre.
measured_waves = quantity("373776.1 m^-1")

# Oxygen has 8 protons and 8 neutrons here. One electron of OH has no partner.
swing = nuclei.dodging_waves((O, 16), (H, 1), unpaired=1)
assert abs(swing / measured_waves - 1) < exact("0.04")
```

Molecules find their shape as well. Put the nuclei of ammonia down at uneven places, and their
electrons push them into a low pyramid. Chemists get nearly the same angle by counting: groups of
electrons around an atom keep as far apart as they can. Chemlean holds that rule against the nuclei:

```python
from chemlean import *

bond_angle = use("bond_angles").bond_angle

# One nitrogen with three hydrogens, which move until nothing pushes them any more.
simulated = bond_angle.raw(N, (H, H, H))  # 104 degrees, and 106.7 when measured

# Three bonds and one pair of electrons without a bond make four groups.
counted = bond_angle(N, (H, H, H))  # 109.5 degrees
assert abs(counted / simulated - 1) < exact("0.06")
```

### Stars and black holes

The same laws reach the sky. A white dwarf is what is left of a star like the Sun. Nothing holds it
up but electrons that refuse to share a state, and built from them shell by shell, it comes out about
as large as the Earth. Light sent past a black hole is caught if it comes too close, which gives the
size of the shadow in the pictures of 2019 and 2022:

```python
from chemlean import *

dead_stars = use("compact_stars")
paths = use("black_hole_paths")
solar_mass = use("stars").solar_mass
solar_radius = use("orbits").sun.radius

# This one weighs 0.573 suns, as much as 40 Eridani B, a white dwarf near us.
dwarf = dead_stars.white_dwarf_of(exact("0.573") * solar_mass)
assert abs(dwarf.radius / solar_radius - exact("0.0130")) < exact("0.0003")

# How far to the side of the hole light is aimed. The unit is half the radius of the hole.
assert paths.is_caught(exact("5.19"))
assert not paths.is_caught(exact("5.20"))
```

[One experiment](https://github.com/tinyhumansai/chemlean/blob/main/examples/experiments/picture_of_a_black_hole.chem.py)
draws the black hole itself. Real neutron stars are heavier than this library can explain, since it
lacks the forces between neutrons, and it says so.

### Planets that pull on each other

Planets go around the Sun on ellipses, and turn each other's ellipses a little. For Mercury, Newton's
laws give 532 arcseconds a century. Two centuries of sightings gave 574, and the rest is Einstein's:

```python
from chemlean import *

solar_system = use("solar_system")
planets = solar_system.planets
century = quantity("36525 day")
arcsecond = pi / 180 / 3600

# How far the pulls of the seven other planets turn the orbit of Mercury.
turned = sum(
    solar_system.turned_by(planets["mercury"], other) * century / arcsecond
    for name, other in planets.items()
    if name != "mercury"
)
assert 532 < turned < 533
```

The star 51 Pegasi comes and goes by 59 metres a second, because of a planet that nobody sees.
[One experiment](https://github.com/tinyhumansai/chemlean/blob/main/examples/experiments/first_exoplanet.chem.py)
finds it in the numbers of 1995, without being told where to look.

## Famous experiments

[`examples/experiments/`](https://github.com/tinyhumansai/chemlean/blob/main/examples/experiments)
repeats experiments that changed physics and chemistry, such as the eclipse that made Einstein
famous and the first chain reaction. Each compares the library with a published measurement or a
step-by-step simulation, and says where they disagree.

In the [double slit](https://github.com/tinyhumansai/chemlean/blob/main/examples/experiments/double_slit.chem.py),
electrons are fired one at a time at a wall with two slits. This is the heart of it:

```python
from chemlean import *

matter_waves = use("matter_waves")
superposition = use("superposition")
decoherence = use("decoherence")
electron = use("particles").electron

# Electrons are also waves. This is the length of theirs, at the energy of the real experiment.
wavelength = matter_waves.wavelength_at_energy(electron.mass, quantity("600 eV"))
slit_width, screen_distance = quantity("62.3 nm"), quantity("240 mm")


def through(slit_position, spot):
    """The amplitude to reach a spot through one slit. Squared, it is a chance."""
    return matter_waves.opening_amplitude(
        slit_position, slit_width, spot, screen_distance, wavelength, strips=24
    )


# Look at one spot, 20 micrometres from the middle of the screen. There are two ways to it.
spot = quantity("20 um")
ways = [through(quantity("-136.3 nm"), spot), through(quantity("136.3 nm"), spot)]

# If nothing records which slit the electron took, the two ways almost cancel: a dark stripe.
unseen = superposition.chance(ways)
# If something does record it, the chances add, and the stripe is gone.
seen = superposition.chance_if_recorded(ways)
assert unseen < seen / 4

# If half of the interference is left, the stripe is only faint.
faint = decoherence.chance(ways, exact("1/2"))
assert unseen < faint < seen
```

The full program fires 3000 of them and draws where they land:

```text
Both slits open, 3000 electrons
                                          ##
                               #         ###         #
                              ####      #####       ####
                   ###       ######    #######    ######        ##
                  ######    #######   ########    #######    ######
     ######### ###########################################  ########## ########
```

## What a checked claim means

Claims are checked by exact computation, or with guaranteed bounds on the error of measured numbers,
roots, and waves. Hidden rounding never decides one.

There are limits. A theorem is a fact about the molecules, mixtures, and numbers of steps that it
names. Chemlean cannot prove something about every reaction at once. It takes the laws of nature as
given, and tests cases against them without proving them. It also cannot know whether a balanced
reaction really happens. An
[early decision](https://github.com/tinyhumansai/chemlean/blob/main/docs/adr/0002-embed-the-language-in-python.md)
explains why, and the [roadmap](https://github.com/tinyhumansai/chemlean/blob/main/ROADMAP.md) has
what is missing.

## Use it with an agent

The whole language fits on one page, which is published as plain text at
[`llms.txt`](https://tinyhumansai.github.io/chemlean/llms.txt). Give that to your agent. The checker
prints problems as `file:line: error: message` and exits with code 1. It reports every false claim
in one run, so an agent can fix them all before it tries again.

## Work on Chemlean

```sh
git clone https://github.com/tinyhumansai/chemlean
cd chemlean
uv sync
uv run chemlean examples                      # every program in a folder
uv run chemlean examples/combustion.chem.py   # one program
```

The [language reference](https://github.com/tinyhumansai/chemlean/blob/main/docs/specs/language.md)
lists everything a program can say, and
[`examples/`](https://github.com/tinyhumansai/chemlean/blob/main/examples) has complete programs.
[CONTRIBUTING.md](https://github.com/tinyhumansai/chemlean/blob/main/CONTRIBUTING.md) explains how to
send a change.

## License

GPL-3.0-only. See [LICENSE](https://github.com/tinyhumansai/chemlean/blob/main/LICENSE).
