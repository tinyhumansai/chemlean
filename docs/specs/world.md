# The world

- **Status:** Accepted. Every row is defined. That does not make the map complete: see
  [What is still missing](#what-is-still-missing).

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
has both. A test checks that the two programs are linked. Where a range can be computed, using a law outside it is an error; see
[the ranges](#ranges-that-are-checked).

Each section is a folder in `src/lib/`. Bring a program in by name alone, as in `use("gases")`.
Names are unique across the library.

## Foundations

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `constants` | the exact SI constants, the gas and Faraday constants, gravity, and measured constants such as the fine-structure constant | how the constants fix one another | always | - | defined |
| `probability` | outcomes and their chances | chances add to 1; independent chances multiply; mean and spread | always | - | defined |
| `calculus` | functions as series around a point | slopes and areas of any formula, with guaranteed bounds | smooth functions | - | defined |
| `simulation` | events picked by dice, and motion in small steps | fair dice; paths that follow any rule of change; means and how far luck moves them | estimates without a bound, so enough events and small enough steps | `oscillations` | defined |
| `matrices` | square tables of amplitudes | observables, unitary changes, eigenstates, and energy levels; a whole that remembers the order of its parts | a finite number of states | - | defined |
| `variation` | a state as a mixture of chosen functions | every state has at least the lowest energy (Ritz); a search for the lowest one, whose result is computed again with bounds | the functions are not too much alike | `matrices` | defined |
| `spacetime` | events, frames, and intervals | the interval is the same in every frame; time dilation, length contraction, and adding speeds | gravity is negligible | `curved_spacetime` | defined |

## Particles

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `particles` | quarks, leptons, force carriers, the Higgs boson, antiparticles, and common hadrons; mass, charge, spin, and lifetime | a hadron's charge and baryon number come from its quarks | always | - | defined |
| `interactions` | decays and collisions, as particles in and particles out | conservation of energy, momentum, charge, baryon number, and lepton number | always, as far as anyone has seen; each lepton family alone is not conserved by neutrinos | - | defined |
| `hadrons` | all 305 well established particles made of quarks, with masses and widths | charge, spin, and baryon number from quarks; the mass rules of Gell-Mann | well established particles only | `strong_force` | defined |
| `strong_force` | quarks and gluons in three colors | the algebra of color; the strength at each energy; counting colors; confinement as a string | two loops, so energies well above 1 GeV | - | defined |
| `weak_force` | left-handed particles, and how quarks mix | lifetimes of the muon and tau; the rare decay of the pion; a broken mirror; matter against antimatter | energies far below the mass of the W | `electroweak` | defined |
| `electroweak` | the W, Z, photon, and the Higgs field | masses from the Higgs field; widths of the W and Z; charges that cancel | tree level, with the largest corrections | - | defined |
| `neutrino_oscillation` | three kinds of neutrino and three masses | change on the way, in empty space and in the Sun | they move at nearly the speed of light, as every neutrino seen so far did | `weak_force` | defined |

## Quantum

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `superposition` | alternatives, each with a complex amplitude | amplitudes add when nothing records the alternative; the Born rule; chances add when something does | always | - | defined |
| `mixed_states` | a system that is not fully known, as a matrix of chances and phases | what makes a matrix a state; what is left when a part is out of reach; entropy of a whole and its parts | a finite number of states, up to 16 | `superposition` | defined |
| `measurement` | a measurement, as a matrix for each result | the chance of each result and the state it leaves; uncertainty for any two observables; watched spins turn more slowly | a finite number of states, up to 16; it says what happens and not why | `mixed_states` | defined |
| `matter_waves` | a free particle with a momentum | de Broglie waves; amplitude along a path; the uncertainty principle | particles are not created or destroyed | `schrodinger` | defined |
| `wells` | a particle in a box, a harmonic well, or at a barrier | energy levels; tunnelling | much slower than light | `schrodinger` | defined |
| `schrodinger` | a wave function of any shape in any potential | the equation itself, checked point by point; flow of probability | much slower than light | `dirac` | defined |
| `perturbation` | states under a small disturbance | shifts of energy, linked levels that never cross, and bounds on the lowest level | the disturbance is small compared with the steps between levels | `schrodinger` | defined |
| `time_evolution` | any finite number of states, and the matrix of their energy | the state at any time, with a proven bound on the error; averages change by commutators; leaking into a crowd of levels; two levels swept past each other | the energy does not change in time, or for two levels steadily; an error in the energy adds that error times the time | - | defined |
| `ladder_states` | a swing, or light of one color, counted in quanta | adding and taking away a quantum do not commute, and so place and momentum do not; steady and squeezed states; forces as slopes | a spring that pulls evenly; at most 100 quanta on average | `superposition` | defined |
| `geometric_phase` | a state led around a closed loop, and a charge that passes a hidden field | the phase of a loop (Berry); only the flux inside counts (Aharonov and Bohm) | the loop is slow compared with the gap between levels | `superposition` | defined |
| `open_systems` | a qubit and surroundings that nobody looks at | loss, blur, and noise; which changes can happen at all; the equation of Lindblad; the phase lasts at most twice as long as the energy | surroundings that forget at once, or that stand still | `measurement` | defined |
| `dirac` | an electron at any speed, with four amplitudes | the Dirac equation; spin, antiparticles, and g = 2 | the number of particles does not change | `quantum_electrodynamics` | defined |
| `quantum_electrodynamics` | electrons, positrons, and photons | the magnetism of the electron to twelve digits; Compton scattering and muon pairs from diagrams; the running strength of light | energies where the weak force does not matter | `electroweak` | defined |
| `spin` | spin-1/2 states, alone or in entangled pairs | measuring along an axis; the limit on local hidden variables (CHSH), and the quantum limit | always | `angular_momentum` | defined |
| `angular_momentum` | spins of any size, alone or added | the turning algebra; adding spins; selection by direction | always | - | defined |
| `magnetic_moments` | the magnetism of electrons, protons, neutrons, and nuclei | splitting in a field; resonance; turning of a spin | weak and steady fields | `quantum_electrodynamics` | defined |
| `identical_particles` | fermions and bosons; how many fill each state | exclusion; the Fermi-Dirac and Bose-Einstein distributions | the particles do not interact | `superposition` | defined |
| `many_particles` | how many particles are in each one-particle state | adding and removing fermions and bosons; determinants; electrons written as qubits; two atoms that share a pair | any number of places, but every filling is written out | `identical_particles` | defined |
| `spin_chains` | spins in a ring, each linked to its neighbours | flips that travel as waves; the least energy of a ring in a field; the order that is lost where the field matches the link | rings of a few spins, or the formula for any number | `angular_momentum` | defined |
| `path_integrals` | a particle that takes every way there is, with time cut into slices | the sum over every way as steps in time; Newton's path as the one where the phase stands still; the lowest energy of a well | one particle in one dimension, with a potential that does not depend on its speed | `wells` | defined |
| `quantum_light` | photons counted in each beam, and an atom alone with light | pairs that leave a mirror together; how often photons come together; an atom that trades a photon back and forth | mirrors and boxes that lose nothing | `many_particles` | defined |

## Quantum information

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `qubits` | any number of systems with two states, and circuits of gates that turn them | gates keep the chances; when two circuits do the same; measuring some of the qubits | up to 4096 outcomes with an amplitude, or 8 qubits as a matrix, and no noise | `spin` | defined |
| `physical_qubits` | particles, atoms, light, and circuits that have two levels of their own | levels from spin, charge, mass, and g; pulses as gates; links that make gates of two; the energy of a superconducting qubit | the wave is weak and fits one step only; the rest of the world is left out | `magnetic_moments` | defined |
| `entanglement` | qubits whose whole is known better than its parts | how much a part shares with the rest; when a noisy pair is entangled; one partner at a time | mixtures of two qubits, or any number if the whole is fully known | `mixed_states` | defined |
| `quantum_information` | states that are sent, hidden, or told apart | what can be copied; moving a state and its entanglement; two bits in one qubit; the best guess between two states; a key that shows who listened | always; the key is as safe as its proof by Shor and Preskill, which is quoted | `entanglement` | defined |
| `quantum_algorithms` | a circuit that asks a question about every outcome at once | finding a hidden sum, one among many, a phase, and the factors of 15; the Fourier circuit | gates without errors, and at most 12 qubits | `qubits` | defined |
| `stabilizers` | many qubits, by the products of Pauli matrices that are sure | gates and measurements as changes of a short table, which says the same as the full state | Hadamard gates, quarter turns, and controlled flips, but no eighth of a turn | `qubits` | defined |
| `error_correction` | one qubit that is spread over several | which errors a code can mend; codes of 5, 7, and 9 qubits; a small turn becomes a whole flip or none | the checks themselves are measured without errors | `stabilizers` | defined |
| `nonlocality` | results of measurements far apart | the quantum limit for every state; plans made in advance fail even without averages; no message can be sent | always | `entanglement` | defined |

## Nuclei

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `isotopes` | nuclei, as protons, neutrons, and atomic mass | mass number; average atomic weight from abundance | always | `nuclides` | defined |
| `binding` | the energy that holds a nucleus together | mass defect; the semi-empirical mass formula; energy of fission and fusion | the formula suits nuclei of 40 nucleons and more, to 2% | `isotopes` | defined |
| `fission` | heavy nuclei that a neutron splits | the parts, and the energy at once and later; how many neutrons come out, and when; how likely nuclei of a reactor are to catch, split, or bounce one; the chance that a chain dies out | slow neutrons for the chances to hit; a few common ways to split | `binding` | defined |
| `nuclides` | all 3340 known kinds of nuclei, with mass, half-life, spin, and decays | spins of paired nuclei; which elements have a stable form | as measured up to 2020 | - | defined |
| `shell_model` | protons and neutrons on levels of their own | the magic numbers; spin and parity of a nucleus | one nucleon outside a closed or nearly closed shell | `wells` | defined |
| `decay` | unstable nuclei and particles, with a half-life | exponential decay; alpha, beta, positron, capture, and double beta decay; energy released; chains | there are many nuclei, or the answer is a chance | `interactions` | defined |
| `alpha_tunnelling` | an alpha particle behind a wall of charge | half-life from the energy | heavy nuclei, to a factor of about 100 | `wells` | defined |
| `beta_spectrum` | an electron and a neutrino that share energy | the shape of the spectrum; the lifetime of the neutron | allowed decays, with slow-electron corrections | `weak_force` | defined |
| `gamma_decay` | excited nuclei that give out light | which waves are allowed; rates for each kind; recoil | one nucleon moves; real rates can differ greatly | `light` | defined |
| `nuclear_reactions` | nuclei that collide | thresholds; fusion through the barrier; chain reactions | energies near the Gamow peak | `alpha_tunnelling` | defined |

## Atoms

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `hydrogen` | one electron around a nucleus, with quantum numbers n, l, and m | energy levels; the Rydberg formula; allowed transitions | one electron and at most 13 protons, ignoring fine structure | `schrodinger` | defined |
| `fine_structure` | the small splittings of hydrogen | spin and orbit; the Lamb shift; the 21 cm line; splitting in a field | light atoms with one electron | `dirac` | defined |
| `shells` | the electron configuration of each element | exclusion; filling order; Hund's rule | neutral atoms in their lowest state, with listed exceptions | `identical_particles`, `many_electrons` | defined |
| `periodic_trends` | ionization energy, electronegativity, and radius | trends along periods and groups | as a tendency, with exceptions | `shells`, `many_electrons` | defined |
| `two_electrons` | helium and the hydride ion, with the distance between the two electrons | the energy from above, to a part in 100,000 for helium | a still nucleus, and electrons much slower than light | `identical_particles` | defined |
| `many_electrons` | an orbital for each electron of an atom or ion, up to calcium, and of chromium and copper | the best energy with one orbital each (Hartree and Fock); ionization energies; Hund's rule; why 4s fills before 3d | electrons dodge each other only on average, which leaves out about 1 eV for each pair; light atoms, as electrons are slow | `schrodinger` | defined |

## Chemistry

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `matter` | moles, molar mass, and particles | definite proportions | the isotope mix is the usual one | `isotopes` | defined |
| `conservation` | reactions | conservation of atoms, charge, and mass | chemical reactions; nuclear ones change atoms | `interactions` | defined |
| `molecules` | atoms joined by bonds, with lone pairs | valence and the octet rule; shape from electron pairs; energy from bonds | main-group elements; energies from 67 average bonds, whose totals are up to 17% off in the 28 small molecules compared | `shells`, `isotopes`, `molecular_orbitals` | defined |
| `gaussian_orbitals` | functions on several nuclei, and clouds of charge | every integral for s, p, and d functions, with one bound on the error | s, p, and d functions | `variation` | defined |
| `molecular_orbitals` | molecules of H, He, Li, C, N, and O, as nuclei in places and electrons in shared orbitals | energy, shape, charges, dipole, and magnetism from nothing but the nuclei and electrons | electrons dodge each other only on average, so shapes are good and bonds too weak; nuclei stand still | `many_electrons`, `electron_correlation` | defined |
| `electron_correlation` | electrons of a molecule in a mixture of thousands of arrangements | the energy from above, and an estimate of what is left out; most of the bond energy of nitrogen and water; molecules that come apart into atoms; singlet oxygen | small molecules of H, C, N, and O with the inner electrons in pairs; bonds still come out up to 15% too weak | `covalent_bonds` | defined |
| `moving_nuclei` | nuclei that their electrons push around, moment by moment | none of its own: a bond is the length where nothing pushes, and it swings; heavy isotopes swing slower | H, He, Li, C, N, and O; lengths good to 6%, and swings 10 to 35% too fast, or lengths to 2% and swings up to 4% too slow for H, C, N, and O with electrons that dodge each other; nuclei move without quantum mechanics | `electron_correlation` | defined |
| `covalent_bonds` | two protons with one or two electrons | a proof that they bind; the length, stiffness, and depth of the bond in hydrogen; why spins must be opposite | nuclei stand still, and electrons are slow | `schrodinger` | defined |
| `conjugation` | electrons that step along a chain or around a ring of atoms | levels of chains and rings; the 4 k + 2 rule; bond orders | flat molecules with alternating bonds; the order of levels and not their energies | `molecular_orbitals` | defined |
| `acids` | acids, bases, and water; concentrations | pH; the ionization of water; buffers | dilute solutions | `equilibrium` | defined |
| `kinetics` | reactions with a rate | rate laws; half-life; the Arrhenius equation | the mechanism does not change with temperature | `statistical_mechanics` | defined |
| `equilibrium` | reversible reactions and concentrations | the reaction quotient; mass action | dilute mixtures | `thermodynamics` | defined |
| `electrochemistry` | electrodes, cells, and charge passed | Faraday's law of electrolysis; cell energy; the Nernst equation | no side reactions | `thermodynamics` | defined |

## Matter in bulk

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `gases` | pressure, volume, amount, and temperature | the ideal gas law, Boyle, Charles, and Dalton; the van der Waals correction | low pressure and high temperature | `statistical_mechanics` | defined |
| `colliding_molecules` | equal hard balls in a box, each with a place and a velocity | none of its own: they fly, collide, and bounce off the walls, and pressure comes out | molecules do not attract each other, and keep their shape | `mechanics` | defined |
| `thermodynamics` | heat, work, energy, and entropy | the first and second laws; Gibbs energy; Hess's law; the Carnot limit | there are many particles | `statistical_mechanics` | defined |
| `statistical_mechanics` | energy levels and how likely each is | the Boltzmann distribution; entropy from counting; molecular speeds; blackbody radiation | thermal equilibrium | `identical_particles` | defined |
| `superconductivity` | electrons in pairs that share one state | the gap against the critical temperature; fields stay outside; steps of flux; junctions | weak attraction between electrons; lead and mercury are refused | `superposition` | defined |
| `phases` | solid, liquid, gas, and the lines between them | latent heat; Clausius-Clapeyron | a vapour near its boiling point, acting as an ideal gas | `thermodynamics` | defined |
| `solids` | crystals, elastic bodies, and band gaps | density from the unit cell; Bragg's law; Hooke's law; heat capacity | small strains; the heat capacity is for warm solids | `identical_particles` | defined |
| `fluids` | pressure, density, speed, and viscosity | hydrostatics; buoyancy; continuity; Bernoulli; the Reynolds number | steady flow, with no friction for Bernoulli | `viscous_flow` | defined |
| `blast_waves` | a ball of hot gas that grows into still air | the radius grows as time to the power 2/5; the energy from radius and time; the flow inside, checked against the equations of a moving gas | far more air swept up than the bomb or star weighed, far more pressure than outside, and no light lost | `mechanics` | defined |
| `moving_gas` | an explosion as shells of gas that push each other | the second law of Newton for each shell, and heat from work; a front that forms by itself | round explosions; no light lost; an error from the width of the shells | `mechanics` | defined |
| `diffusion` | small grains in a liquid, kicked by its molecules | the spread from temperature and friction (Einstein); the diffusion equation; blind steps | times far longer than a grain remembers a push; grains on their own | `statistical_mechanics` | defined |
| `flowing_fluid` | a flat sheet of fluid in square cells, in a world with a clock, with walls or without | none of its own: each cell follows Navier and Stokes; whirls that fade, flow between plates, and a box under a sliding lid come out | slower than sound, the same at every depth, so without real turbulence; no whirl smaller than a few cells | `viscous_flow` | defined |
| `viscous_flow` | pressure and velocity at each point of a fluid with friction | the equations of Navier and Stokes, checked against known flows; pipes; creeping drag, and how air slips past tiny drops | the fluid is not squeezed; exact flows are few | `mechanics` | defined |

## Fields

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `electrostatics` | charges at rest, fields, and potentials | Coulomb's law; superposition; Gauss's law for a sphere | charges at rest | `electromagnetism` | defined |
| `magnetism` | currents and magnetic fields | the field of a wire; the Lorentz force; induction | steady or slowly changing currents | `electromagnetism` | defined |
| `circuits` | voltage, current, resistance, and capacitance | Ohm's law; Kirchhoff's laws; power | a circuit much smaller than the wavelength of its signals | `electromagnetism` | defined |
| `electromagnetism` | electric and magnetic fields in space | Maxwell's equations for plane waves; the energy and pressure of light | many photons | `maxwell` | defined |
| `maxwell` | fields from any potential, at any event | all four equations by differentiating; moving charges; flow of energy; gauge symmetry | fields far weaker than 1.3e18 V/m, and many photons | `quantum_electrodynamics` | defined |
| `light` | waves and photons | wave speed; photon energy; matter waves; the photoelectric effect | in a vacuum | `electromagnetism` | defined |
| `polarization` | which way light shakes, and filters and plates | Malus; wave plates; glare; the spin of a photon | light that does not change its color | `angular_momentum` | defined |
| `photon_scattering` | photons that bounce off electrons and atoms | the Compton shift; Klein and Nishina; Rayleigh; making pairs | free electrons, or particles far smaller than the wavelength | `quantum_electrodynamics` | defined |
| `lasers` | atoms that give out and take in light | glow rates; light that makes more light; gain and width of a line | one strong transition | `light` | defined |
| `optics` | rays, lenses, slits, and gratings | reflection; Snell's law; the thin lens; interference and diffraction | rays need openings much wider than the wavelength | `electromagnetism` | defined |

## Motion

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `mechanics` | bodies with mass, position, and velocity | Newton's laws; gravity; energy and momentum | much slower than light, in weak gravity, and far larger than an atom | `relativity` | defined |
| `interacting_bodies` | any number of bodies, each with a mass, a place, and a velocity | none of its own: every pair pushes or pulls, and Newton's second law moves them step by step | much slower than light, with small steps | `mechanics` | defined |
| `moving_bodies` | bodies in a world with a clock, each with a mass, a place, and a velocity | none of its own: falling, pushes between pairs, and drag from what is around add up, forwards or backwards in time | much slower than light, with small ticks; drag only for slow bodies, and never backwards | `mechanics` | defined |
| `least_action` | any system with places and speeds | the rule of Euler and Lagrange; conservation from symmetry | no friction | `relativity` | defined |
| `oscillations` | springs and pendulums | simple harmonic motion; the period of a pendulum | small swings | `mechanics` | defined |
| `orbits` | two bodies bound by gravity | Kepler's laws; escape speed; the turning of an ellipse | weak gravity | `curved_spacetime` | defined |
| `relativity` | bodies at any speed, with energy and momentum | energy and momentum; mass and energy; the Doppler shift | gravity is negligible | `spacetime` | defined |

## The cosmos

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `curved_spacetime` | the space around one round, still mass | the Schwarzschild radius; gravitational time dilation; bending of light; precession | outside the mass; the bending and precession formulas need weak gravity | `einstein_equations` | defined |
| `einstein_equations` | any metric, with its curvature at an event | R = 0 in empty space; matter sets curvature; the metrics of Schwarzschild, Kerr, and Friedmann, exactly | gravity where quantum effects do not matter | - | defined |
| `rotating_black_holes` | black holes with mass and turn | the last orbit; dragging of space; area never shrinks; temperature and entropy | the hole is far larger than a Planck length | `einstein_equations` | defined |
| `gravitational_waves` | two masses that circle each other | power from a changing shape; the chirp; shrinking orbits | slow masses in weak gravity, so not the last moment of a merger | `einstein_equations` | defined |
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
| mass and energy | `binding`, `relativity`, `isotopes`, `light`, `calculus`, `simulation` |
| Chicago pile | `fission`, `decay`, `nuclear_reactions`, `simulation` |
| Trinity test | `blast_waves`, `nuclear_reactions`, `simulation`, `fission`, `moving_gas` |
| Michelson Morley | `spacetime`, `orbits`, `simulation` |
| oil drop | `viscous_flow`, `fluids`, `simulation`, `diffusion` |
| weighing the Earth | `mechanics`, `oscillations`, `orbits`, `simulation` |
| eclipse of 1919 | `curved_spacetime`, `einstein_equations`, `orbits`, `simulation` |
| falling light | `curved_spacetime`, `light`, `relativity`, `simulation` |
| Compton scattering | `photon_scattering`, `light`, `particles`, `simulation`, `interactions` |
| electron diffraction | `matter_waves`, `solids`, `optics`, `superposition`, `simulation` |
| Franck Hertz | `light`, `hydrogen`, `simulation` |
| Brownian motion | `diffusion`, `simulation` |
| burning mercury | `conservation`, `gases`, `matter`, `simulation`, `equilibrium` |

## What is still missing

These are known to science and are not in the library yet, or only in part. An
[audit](../research/coverage/README.md) compares the library with outside lists, subject by subject,
and proposes an order for filling the gaps:

- **Quantum fields in general.** Electrodynamics has two processes at the lowest order and the
  magnetism of the electron, whose higher terms are quoted and not derived. The masses of
  hadrons are quoted too, as computing them takes a supercomputer.
- **Larger molecules.** Counting how electrons dodge each other is done for about 14 electrons and
  30 orbitals. Beyond that takes coupled clusters or density functional theory, which are
  missing. So are molecules with atoms heavier than oxygen. Heavy atoms would also need
  relativity.
- **Nuclear forces.** The shell model and the mass formula stand in for them.
- **Magnets.** Fields, the force on a moving charge, and the magnetism of a spin are here. Magnetic
  materials, the field of a current of any shape, the torque on a compass, coils in circuits, and
  alternating current are missing. Nothing in a world with a clock has a charge, so no simulation has
  an electric or a magnetic force.
- **Everyday mechanics.** Bodies that turn, torque, rubbing friction, strings, sound, and chaos are
  missing.
- **Heat that flows.** Conduction, rising warm fluid, and expansion when warm are missing.
- **Chemistry in water and on surfaces.** Solubility, vapour above mixtures, osmosis, hydrogen bonds,
  oxidation numbers, catalysts, rates from barriers, metal complexes, and the spectra of molecules
  are missing. So are the kinds of reactions of organic chemistry.
- **Quantum computers that make mistakes.** Codes are shown to mend errors on the qubits, but not
  errors of the gates and measurements that do the mending. How large a code must grow for a given
  machine is missing, and so are programs sent to real hardware.
- **Matter in bulk.** Electric conduction, bands from a crystal, waves of atoms, semiconductor
  devices, plasma, glasses, polymers, and the Hall effects are missing, and so is the general theory
  of phase transitions.
- **Fluids with depth.** Fluid is followed as a flat sheet, so there is no turbulence, no surface
  with waves, and nothing that floats pushes back on it.
- **The early universe.** The making of light nuclei, the background radiation's pattern,
  inflation, and the growth of galaxies are missing. Stars have no layers.
- **Strong gravity in motion.** Merging black holes need a supercomputer.

## Shortcuts that were compared

A formula is worth having because it spares us the simulation. Each of these was compared with the
raw physics that it replaces, in which things interact one by one, and differed by at most the
share under "Within". The comparison runs again whenever the library is checked. A test keeps each
line the same as the one in the code.

| Reduction | Program | Raw physics it replaces | Within | Holds when |
| --- | --- | --- | --- | --- |
| `pressure_of_molecules` | `gases` | Let molecules fly, collide, and bounce off the walls, and add up what the walls are given. | 0.02 | The molecules fill less than 1/500 of the box. |
| `front_radius` | `moving_gas` | Cut the air into shells of 1 m, heat the innermost, and let them push each other. | 0.03 | The pressure behind the front is over 10 times the pressure `outside`, ahead of it. |
| `flow_between_plates` | `flowing_fluid` | Push still fluid between two plates, cell by cell, until its speed stops growing. | 0.01 | The flow stays smooth: a Reynolds number below 1000, from the mean speed and the gap. |
| `chance_of_quanta` | `statistical_mechanics` | Give 500 particles the same energy, let them trade it at random, and count who has what. | 0.03 | Always. |
| `halves_at_rest` | `kinetics` | Follow 1000 pairs of molecules that fall apart, while halves that meet join up again. | 0.02 | Always. |
| `bond_length` | `moving_nuclei` | Solve the electrons for one length after another, until the nuclei are not pushed. | 0.06 | The bond joins C, N, or O to another of them or to H, and is single, double, or triple. |
| `swing_time` | `moving_nuclei` | Pull two nuclei apart, let go, and move them as their electrons push, until they turn back. | 0.01 | The atoms are H, He, Li, C, N, or O, and the molecule is not O2, so its electrons pair up. |
| `field_of_shell` | `electrostatics` | Cut a charged shell into 1600 equal pieces, and add up the push of every one. | 0.001 | The place is further from the centre than twice the radius of the shell. |
| `two_body_period` | `orbits` | Let two bodies pull on each other, step by step, and time them from closest to furthest. | 0.0001 | The orbit closes (eccentricity below 1), and is over 1000 times larger than pull / c^2. |
| `vibration_period` | `oscillations` | Join two bodies by a spring, stretch it by a tenth, let go, and time a quarter swing. | 1e-05 | Always. |
| `pendulum_period` | `oscillations` | Let go of the bob and follow it along its arc, step by step, until it hangs straight down. | 1e-05 | The pendulum swings to each side, by less than half a turn. |
| `mass_of_trapped_energy` | `relativity` | Push a box with a pulse of light bouncing in it, and see how hard it resists. | 1e-06 | The box picks up less than a millionth of light speed while light crosses it. |
| `level_around_nucleus` | `schrodinger` | Find the energy at which a wave around a nucleus fades away instead of growing. | 0.002 | The numbers are whole, with protons from 1 up and n > l >= 0. |
| `chance_to_stay` | `time_evolution` | Follow one level that is linked to each of 81 others, by Schroedinger's equation. | 0.03 | At most two lifetimes, below pi / spacing, and over 20 / width; the width is 20 rates. |
| `chance_to_jump` | `time_evolution` | Start in the lower level, sweep the energies past each other in small steps, and look. | 0.01 | The link is not zero, the energies sweep, and the chance to jump is over a thousandth. |
| `phase_of_a_round_trip` | `geometric_phase` | Lead a spin by a slowly turning field, once each way, and compare the two phases. | 0.005 | The field leans from upright by more than nothing and less than a sixth of a turn. |
| `phase_left` | `open_systems` | Link a qubit to spins that are each up and down at once, and look at the qubit alone. | 0.01 | Many links of about the same strength: each turns by at most 0.3, and together by 1. |
| `lowest_energy` | `spin_chains` | Start with every spin along the field, and take away what has more energy, step by step. | 1e-06 | The ring has from 3 to 7 spins, and the field is above a tenth. |
| `errors_in_the_key` | `quantum_information` | Send each bit in each kind, let somebody read it in either kind and send on what they saw. | 0 | The share of the qubits that somebody reads on the way is from 0 to 1. |
| `chance_to_find` | `quantum_algorithms` | Run the circuit: ask, then reverse everything but the even sum, and measure all qubits. | 0 | There are 1 to 6 qubits, and at most 12 steps. |
| `chance_of_each` | `stabilizers` | Run the circuit on the full state, and take the chance of its most likely outcome. | 0 | There are at most 12 qubits, so that every amplitude can be written down. |
| `three_fail` | `error_correction` | Flip the three qubits in each of the eight ways, look after them, and add up the failures. | 0 | The chance that a qubit flips is from 0 to 1. |
| `chance_flipped` | `physical_qubits` | Follow the spin in a field that shakes along one line, 40 steps for each of its rounds. | 0.02 | The wave turns the spin over 40 times more slowly than the spin itself, by 1/5 to 4/5. |
| `circuit_gap` | `physical_qubits` | Let pairs of electrons hop on and off the island, and find the lowest two levels. | 0.005 | The energy of the junction is from 50 to 1000 times that of one charge on the island. |
| `chance_to_arrive` | `path_integrals` | Cut the time into 400 slices, and integrate over every place at each moment between them. | 0.0001 | The time is above zero and at most 3, before half a round (pi) is over. |
| `lowest_swing` | `path_integrals` | Add up every path with the weight exp(-energy * slice), until one slice is like the next. | 0.002 | The strength is from 1/2 to 2, so that slices of 1/10 are short next to a swing. |
| `level_by_area` | `wells` | Guess an energy, follow the wave out from the middle, and count where it crosses zero. | 0.02 | The level is from 2 to 8, and the well grows as the 2nd, 4th, or 6th power. |
| `tunnelling_chance` | `wells` | Follow the wave of a particle through the barrier, one thin slice at a time. | 0.0001 | The energy is above zero and below the barrier, which is far below the rest energy. |

The raw physics is a model too, and starts from the laws of a deeper program. Hard balls obey
Newton, and the wave in a well obeys Schrodinger. Most laws on this map have no raw physics behind
them yet, and are taken as given or checked against another formula. Nothing is simulated for
particles, nuclei, or the cosmos. Molecules find their lengths, but not yet their angles, and only
molecules of two atoms swing. The next ones to add are those whose raw physics is already in the
library.

## Ranges that are checked

"Holds when" above describes a whole program. These laws also compute their own range, and refuse
any case outside it. A test keeps each line the same as the one in the code, and checks that the
library tries every law here both inside its range and outside it.

| Law | Program | Holds when |
| --- | --- | --- |
| `quarks_come_in_three_colors` | `strong_force` | The energy is between 5 and 40 GeV, well below the Z boson, so that only photons matter. |
| `flips_travel` | `spin_chains` | The ring has at least three spins, so each has two neighbours. |
| `box_levels` | `wells` | The particle's energy is below a thousandth of its rest energy. |
| `liquid_drop` | `binding` | The nucleus has at least 40 protons and neutrons. |
| `one_particle_sets_the_spin` | `shell_model` | One of the two numbers is magic, and the other is one more or one less than magic. |
| `decay_goes_downhill` | `decay` | This way to decay was measured, and so were the masses before and after. |
| `geiger_nuttall` | `alpha_tunnelling` | The numbers of protons and neutrons are both even, and it nearly always emits alphas. |
| `fermi_rule` | `beta_spectrum` | The nucleus has at most 10 protons, so that its pull on the electron is gentle. |
| `weisskopf_estimate` | `gamma_decay` | The photon has over 10 keV; below that, electrons of the atom take the energy. |
| `fine_structure_rule` | `fine_structure` | The nucleus has at most 10 protons. |
| `harder_to_ionize_to_the_right` | `periodic_trends` | The two atoms are in the same row of the table. |
| `smaller_to_the_right` | `periodic_trends` | The two atoms are in the same row of the table. |
| `larger_and_looser_below` | `periodic_trends` | The two atoms have the same number of outer electrons, in different rows. |
| `weak_acid` | `acids` | The acid makes at least a hundred times more H+ than water does. |
| `buffer` | `acids` | Both forms are at least a hundred times more common than H+ and OH-. |
| `aromatic` | `conjugation` | The ring has an even number of atoms, so each electron can have a partner. |
| `one_ratio_for_all` | `superconductivity` | The attraction is weak: the gap is below 2 k T_c, which leaves out lead and mercury. |
| `clausius_clapeyron` | `phases` | The temperature is within 5% of the boiling point at one atmosphere. |
| `hooke` | `solids` | The solid stretches by less than a thousandth. |
| `dulong_petit` | `solids` | The solid is warmer than its Einstein temperature. |
| `stokes_drag` | `viscous_flow` | The fluid must flow far more smoothly than in a tap: a Reynolds number below 0.1. |
| `brownian_motion` | `diffusion` | The time is over a thousand times as long as a grain remembers its last push. |
| `blast_wave` | `blast_waves` | The pressure behind the front is over 10 times the pressure `outside`, ahead of it. |
| `currents_balance` | `circuits` | The circuit is at most a tenth as long as the waves its signals would make. |
| `voltages_balance` | `circuits` | The circuit is at most a tenth as long as the waves its signals would make. |
| `rayleigh` | `photon_scattering` | The particle is at most a tenth of a wavelength across. |
| `thin_lens` | `optics` | The opening is over 100 wavelengths wide, so light can be drawn as rays. |
| `momentum_is_conserved` | `mechanics` | Every speed is below a tenth of the speed of light. |
| `energy_of_motion` | `mechanics` | The speed is below a tenth of the speed of light. |
| `small_pendulum` | `oscillations` | The pendulum swings less than 0.1 radians, about 6 degrees, to each side. |
| `kepler_third` | `orbits` | Gravity is weak: the orbit is over 1000 times larger than pull / c^2. |
| `light_bends` | `curved_spacetime` | Light passes over 1000 times further out than pull / c^2. |
| `orbits_turn` | `curved_spacetime` | The closest point of the orbit is over 1000 times further out than pull / c^2. |
| `orbits_shrink` | `gravitational_waves` | The masses move slowly: one orbit takes over 10,000 times G M / c^3. |
| `friedmann` | `expansion` | Distances were over a hundredth of what they are today. |
| `hubble_law` | `expansion` | The galaxy moves away at less than a tenth of the speed of light. |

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
from its electrons. A full state of qubits stops at 12 here if every outcome can happen, and only
circuits without an eighth of a turn go further. Large magnets without a simple pattern, and the
states behind the fractional quantum Hall effect, are out of reach for the same reason. A theorem
about qubits is checked for the number of them that it names, and its docstring says why a finite
check covers every state, where it does. Turbulent and chaotic motion loses its predictability over time. Each
experiment uses the level of theory that suits it.

## Outside this map

Biology, geology, weather, and engineering. They rest on these theories but need maps of
their own.
