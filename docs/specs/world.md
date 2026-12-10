# The world

- **Status:** Accepted. Every row is defined.

This is the map of the physical world that [`src/lib/`](../../src/lib) describes. It says what
exists, what each theory claims, where each theory stops working, and which deeper theory
takes over there. The map comes first: a program is added here before it is written.

## How to read it

Physics is not one set of rules. It is a set of theories, each good within a range. So each
row below is one program in the library, and has:

- **Things and state:** what exists at this level, and what you must know to describe it.
- **Laws:** what the program claims.
- **Holds when:** its range. "Always" means that no exception is known.
- **Deeper theory:** the program it should agree with inside that range. A dash means that
  the library has nothing deeper.
- **Status:** `defined` if the program holds everything in its row, `partial` if it exists
  but lacks some of it, and `planned` if it does not exist.

Each approximate theory has a theorem that builds on its deeper theory, where the library
has both. A test checks that the two programs are linked. Where a range can be computed, using a law outside it is an error.

Each section is a folder in `src/lib/`. Bring a program in by name alone, as in `use("gases")`.
Names are unique across the library.

## Foundations

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `constants` | the exact SI constants, the gas and Faraday constants, gravity, and measured constants such as the fine-structure constant | how the constants fix one another | always | - | defined |
| `probability` | outcomes and their chances | chances add to 1; independent chances multiply; mean and spread | always | - | defined |
| `spacetime` | events, frames, and intervals | the interval is the same in every frame; time dilation, length contraction, and adding speeds | gravity is negligible | `curved_spacetime` | defined |

## Particles

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `particles` | quarks, leptons, force carriers, the Higgs boson, antiparticles, and common hadrons; mass, charge, spin, and lifetime | a hadron's charge and baryon number come from its quarks | always | - | defined |
| `interactions` | decays and collisions, as particles in and particles out | conservation of energy, momentum, charge, baryon number, and lepton number | always, as far as anyone has seen; each lepton family alone is not conserved by neutrinos | - | defined |

## Quantum

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `superposition` | alternatives, each with a complex amplitude | amplitudes add when nothing records the alternative; the Born rule; chances add when something does | always | - | defined |
| `matter_waves` | a free particle with a momentum | de Broglie waves; amplitude along a path; the uncertainty principle | particles are not created or destroyed | `superposition` | defined |
| `wells` | a particle in a box, a harmonic well, or at a barrier | energy levels; tunnelling | much slower than light | `matter_waves` | defined |
| `spin` | spin-1/2 states, alone or in entangled pairs | measuring along an axis; the limit on local hidden variables (CHSH), and the quantum limit | always | `superposition` | defined |
| `identical_particles` | fermions and bosons; how many fill each state | exclusion; the Fermi-Dirac and Bose-Einstein distributions | the particles do not interact | `superposition` | defined |

## Nuclei

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `isotopes` | nuclei, as protons, neutrons, and atomic mass | mass number; average atomic weight from abundance | always | - | defined |
| `binding` | the energy that holds a nucleus together | mass defect; the semi-empirical mass formula; energy of fission and fusion | the formula suits nuclei heavier than about 20 nucleons | `isotopes` | defined |
| `decay` | unstable nuclei and particles, with a half-life | exponential decay; alpha and beta decay; energy released | there are many nuclei, or the answer is a chance | `interactions` | defined |

## Atoms

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `hydrogen` | one electron around a nucleus, with quantum numbers n, l, and m | energy levels; the Rydberg formula; allowed transitions | one electron and at most 13 protons, ignoring fine structure | `matter_waves` | defined |
| `shells` | the electron configuration of each element | exclusion; filling order; Hund's rule | neutral atoms in their lowest state, with listed exceptions | `identical_particles` | defined |
| `periodic_trends` | ionization energy, electronegativity, and radius | trends along periods and groups | as a tendency, with exceptions | `shells` | defined |

## Chemistry

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `matter` | moles, molar mass, and particles | definite proportions | the isotope mix is the usual one | `isotopes` | defined |
| `conservation` | reactions | conservation of atoms, charge, and mass | chemical reactions; nuclear ones change atoms | `interactions` | defined |
| `molecules` | atoms joined by bonds, with lone pairs | valence and the octet rule; shape from electron pairs; energy from bonds | main-group elements | `shells` | defined |
| `acids` | acids, bases, and water; concentrations | pH; the ionization of water; buffers | dilute solutions | `equilibrium` | defined |
| `kinetics` | reactions with a rate | rate laws; half-life; the Arrhenius equation | the mechanism does not change with temperature | `statistical_mechanics` | defined |
| `equilibrium` | reversible reactions and concentrations | the reaction quotient; mass action | dilute mixtures | `thermodynamics` | defined |
| `electrochemistry` | electrodes, cells, and charge passed | Faraday's law of electrolysis; cell energy; the Nernst equation | no side reactions | `thermodynamics` | defined |

## Matter in bulk

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `gases` | pressure, volume, amount, and temperature | the ideal gas law, Boyle, Charles, and Dalton; the van der Waals correction | low pressure and high temperature | `statistical_mechanics` | defined |
| `thermodynamics` | heat, work, energy, and entropy | the first and second laws; Gibbs energy; Hess's law; the Carnot limit | there are many particles | `statistical_mechanics` | defined |
| `statistical_mechanics` | energy levels and how likely each is | the Boltzmann distribution; entropy from counting; molecular speeds; blackbody radiation | thermal equilibrium | `identical_particles` | defined |
| `phases` | solid, liquid, gas, and the lines between them | latent heat; Clausius-Clapeyron | a vapour near its boiling point, acting as an ideal gas | `thermodynamics` | defined |
| `solids` | crystals, elastic bodies, and band gaps | density from the unit cell; Bragg's law; Hooke's law; heat capacity | small strains; the heat capacity is for warm solids | `identical_particles` | defined |
| `fluids` | pressure, density, speed, and viscosity | hydrostatics; buoyancy; continuity; Bernoulli; the Reynolds number | steady flow, with no friction for Bernoulli | `mechanics` | defined |

## Fields

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `electrostatics` | charges at rest, fields, and potentials | Coulomb's law; superposition; Gauss's law for a sphere | charges at rest | `electromagnetism` | defined |
| `magnetism` | currents and magnetic fields | the field of a wire; the Lorentz force; induction | steady or slowly changing currents | `electromagnetism` | defined |
| `circuits` | voltage, current, resistance, and capacitance | Ohm's law; Kirchhoff's laws; power | a circuit much smaller than the wavelength of its signals | `electromagnetism` | defined |
| `electromagnetism` | electric and magnetic fields in space | Maxwell's equations for plane waves; the energy and pressure of light | many photons | - | defined |
| `light` | waves and photons | wave speed; photon energy; matter waves; the photoelectric effect | in a vacuum | `electromagnetism` | defined |
| `optics` | rays, lenses, slits, and gratings | reflection; Snell's law; the thin lens; interference and diffraction | rays need openings much wider than the wavelength | `electromagnetism` | defined |

## Motion

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `mechanics` | bodies with mass, position, and velocity | Newton's laws; gravity; energy and momentum | much slower than light, in weak gravity, and far larger than an atom | `relativity` | defined |
| `oscillations` | springs and pendulums | simple harmonic motion; the period of a pendulum | small swings | `mechanics` | defined |
| `orbits` | two bodies bound by gravity | Kepler's laws; escape speed; the turning of an ellipse | weak gravity | `curved_spacetime` | defined |
| `relativity` | bodies at any speed, with energy and momentum | energy and momentum; mass and energy; the Doppler shift | gravity is negligible | `spacetime` | defined |

## The cosmos

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `curved_spacetime` | the space around one round, still mass | the Schwarzschild radius; gravitational time dilation; bending of light; precession | outside the mass; the bending and precession formulas need weak gravity | - | defined |
| `stars` | mass, radius, brightness, and temperature | Stefan-Boltzmann; Wien; energy from fusion; the white-dwarf limit | a star acts as a blackbody | `statistical_mechanics` | defined |
| `expansion` | the universe on average, with its density and expansion rate | Hubble's law; the Friedmann equation; redshift | the same everywhere on the largest scales | `curved_spacetime` | defined |

## Experiments

Each is a program in [`examples/experiments/`](../../examples/experiments), and uses what is
listed here. No experiment was written before every program on this map was `defined`, and a
test keeps it that way.

| Experiment | Needs |
| --- | --- |
| double slit | `particles`, `superposition`, `matter_waves`, `probability` |
| photoelectric effect | `light`, `particles` |
| Stern-Gerlach | `spin`, `probability` |
| Bell test | `spin`, `probability` |
| hydrogen spectrum | `hydrogen`, `light` |
| tunnelling | `wells`, `particles` |
| Rutherford scattering | `electrostatics`, `mechanics`, `isotopes` |
| radioactive decay | `decay`, `isotopes`, `probability` |
| blackbody radiation | `statistical_mechanics`, `stars` |
| muon lifetime | `particles`, `spacetime`, `decay` |
| orbit of Mercury | `orbits`, `curved_spacetime` |
| pendulum | `oscillations`, `mechanics` |

## What nobody knows

The library cannot define these, and does not guess:

- **Dark matter:** what makes up most of the mass in galaxies.
- **Dark energy:** why the expansion of the universe is speeding up.
- **Quantum gravity:** how gravity works where quantum effects matter, as inside black holes
  and at the very start of the universe.
- **Measurement:** why a quantum measurement has one outcome. The library uses the Born
  rule, which predicts the chances without explaining them.
- **More matter than antimatter:** how the early universe came to be lopsided.
- **Neutrino masses:** their values. Only the differences between their squares are measured.

## What cannot be computed

Known laws do not make everything computable. Describing many quantum particles exactly takes
effort that grows exponentially with their number, so a glass of water cannot be simulated
from its electrons. Turbulent and chaotic motion loses its predictability over time. Each
experiment uses the level of theory that suits it.

## Outside this map

Biology, geology, weather, and engineering. They rest on these theories but need maps of
their own.
