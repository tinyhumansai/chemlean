# Coverage: what the library says, against what is known

- **Status:** Audit. Nothing here is built. What the library covers today is only in
  [`docs/specs/world.md`](../../specs/world.md).
- **Date:** 2026-12-10

## Conclusions

1. **No, it does not cover everything, and it is uneven.** The library is strong on particles,
   quantum mechanics, nuclei, relativity, and electrons in atoms and small molecules. It is weak
   on ordinary matter: magnets, plasma, sound, turning bodies, flowing heat, surfaces, solutions,
   catalysts, and most reactions that chemists run.
2. **Magnetism is half covered.** Fields, the force on a moving charge, induction, and the
   magnetism of a spin are there. Magnetic *materials* are not. Nor are coils in circuits, the
   force that turns a compass, or the field of a current of any shape. No simulation has an
   electric or a magnetic force in it. See [Magnetism](#magnetism).
3. **Of 101 named laws of physics and chemistry on an outside list, 42 are covered, 13 in part, and
   46 not at all.** See [Named laws](named-laws.md).
4. **"Every row is defined" must not be read as "everything is covered".** The map says so, but its
   list of what is missing left out most of the gaps found here. They are now on it.
5. **Almost every gap is ordinary work.** The gaps in [the order below](#what-to-build-in-order)
   are textbook laws with published measurements to check against. A few need units or a design
   decision first, and some physics cannot be computed at all.

## How this was done

Every law, formula, and theorem in `src/lib/` was listed from its code: 90 programs, with 168
laws, 14 reductions, and 769 theorems. That list was compared with three others, made by people who
did not know of Chemlean:

- the disciplines and top subjects of PhySH, by which the American Physical Society files its papers
- the list of scientific laws named after people on Wikipedia
- the branches of chemistry in the outline of chemistry on Wikipedia

Each gap was then searched for in the text of the library, under its usual name and in plain words,
because the library calls Brewster's angle `glare_angle_tangent`. The whole library passed its checks
on that day.

**What this cannot show.** Whether a subject is covered is a judgement, made by reading. "Strong"
means that the main laws are there and not that the subject is finished: PhySH alone has over 3,800
entries. This audit asks what is missing. It did not check again that what is there is right.

## Subject by subject

**Strong:** the main laws are there, with measurements. **Part:** some are, with clear holes.
**Missing:** nothing, or a passing mention.

### Physics

| Subject | Now | What is there | What is missing |
| --- | --- | --- | --- |
| Motion and gravity | Part | `mechanics`, `orbits`, `oscillations`, `least_action`, `moving_bodies` | turning bodies, torque, and tops; rubbing friction; turning frames (Coriolis); driven and damped swings; chaos; tides and Lagrange points; Hamilton's equations |
| Waves and sound | Missing | light and matter waves only | strings, sound and its speed, standing waves, beats, the Doppler shift of sound, waves on water |
| Electricity | Part | `electrostatics`, `maxwell`, `circuits` | insulators in a field, alternating current, antennas |
| Magnetism | Part | `magnetism`, `magnetic_moments`, `superconductivity` | see [below](#magnetism) |
| Light | Strong | `light`, `optics`, `polarization`, `lasers`, `photon_scattering` | how a prism spreads color, fibers, light that changes its own color in a crystal |
| Relativity and gravity | Strong | `spacetime`, `relativity`, `curved_spacetime`, `einstein_equations`, `rotating_black_holes`, `gravitational_waves` | mergers, which need a supercomputer; neutron stars from inside |
| Quantum mechanics | Strong | `schrodinger`, `dirac`, `perturbation`, `spin`, `angular_momentum` | scattering, changes over time that lead to the golden rule, phases from a closed path (Aharonov and Bohm) |
| Quantum information | Part | `qubits`, `entanglement`, `nonlocality`, `mixed_states`, `measurement` | lost coherence, teleportation, why states cannot be copied, algorithms, correcting errors |
| Cold atoms and quantum light | Missing | how bosons fill states, in `identical_particles` | condensates, cooling by lasers, single modes of light, superfluids |
| Particles | Strong | `particles`, `hadrons`, `strong_force`, `weak_force`, `electroweak`, `neutrino_oscillation` | decays of the Higgs boson, quarks seen inside the proton, quantum fields in general |
| Nuclei | Strong | `nuclides`, `binding`, `shell_model`, `decay`, `fission`, `nuclear_reactions` | the force between nucleons, nuclei that turn and ring as a whole, how radiation slows in matter, and dose |
| Heat | Part | `thermodynamics`, `statistical_mechanics`, `gases`, `phases` | flow of heat, expansion when warm, the free energy of Helmholtz and Maxwell's relations, the third law, entropy as information |
| Heat out of balance | Part | `diffusion`, `colliding_molecules` | mean free path, the Boltzmann equation, friction and heat flow of a gas, noise |
| Phase transitions | Missing | boiling and melting in `phases` | order, critical points and their exponents, the Ising model |
| Fluids | Part | `fluids`, `viscous_flow`, `flowing_fluid`, `blast_waves`, `moving_gas` | surfaces and drops, waves, sound, rising warm fluid, lift, flow through sand, turbulence |
| Solids | Part | `solids`, `superconductivity` | bands from a crystal, waves of atoms, conduction, the Hall effects, semiconductor devices, bending and breaking |
| Soft matter | Missing | - | polymers, liquid crystals, gels, glasses, foams |
| Plasma | Missing | - | shielding, plasma waves, which atoms are ionized when hot (Saha), fluids that carry current, fusion in a machine |
| Stars and galaxies | Part | `stars`, `expansion` | layers of a star, how stars make elements, the brightest a star can be, galaxies that turn too fast, lenses of gravity |
| The early universe | Missing | a hot glowing gas in `expansion` | the first light nuclei, the pattern of the oldest light, growth of galaxies, inflation |
| Complex systems | Missing | - | chaos, patterns that form by themselves, networks, oscillators that fall into step |

PhySH also lists accelerators, energy technology, and the physics of living things, which the map
leaves out on purpose, and physics education, which is not about nature.

### Chemistry

| Subject | Now | What is there | What is missing |
| --- | --- | --- | --- |
| Atoms and the periodic table | Strong | `shells`, `periodic_trends`, `many_electrons`, `two_electrons` | most atoms heavier than calcium, where electrons are fast |
| Bonds and shapes | Strong | `molecules`, `covalent_bonds`, `molecular_orbitals`, `conjugation` | atoms beyond oxygen in computed molecules, metals |
| Weak attractions | Missing | one number per gas in `gases` | hydrogen bonds, dipoles, the pull between all atoms (London), why water boils so late |
| Amounts and balance | Strong | `matter`, `conservation`, the solver | - |
| Heat of reactions | Part | `thermodynamics`, bond energies in `molecules` | heat at other temperatures, calorimeters |
| Balance of reactions | Part | `equilibrium`, `acids` | what heat and pressure do to a balance, several balances at once, acids with more than one proton |
| Solutions | Missing | - | solubility, gas in water, vapour above a mixture, freezing and boiling points, osmosis, ions that shield one another |
| Rates | Part | `kinetics` | rates from barriers (Eyring), reactions in steps, catalysts, enzymes, chains, reactions that swing |
| Electrochemistry | Part | `electrochemistry` | oxidation numbers, half reactions, a table of voltages, currents and what they cost, corrosion |
| Surfaces | Missing | - | gas that sticks to a surface (Langmuir), soaps, catalysis on metals |
| Light and molecules | Part | swings of two-atom molecules in `moving_nuclei` | turning molecules, swings of larger ones, Raman, color, glow, chemical shifts, light that starts reactions |
| Ionic and metal solids | Missing | density from the unit cell in `solids` | energy of a salt crystal, alloys, phase diagrams |
| Metal complexes | Missing | - | ligands, color and magnetism of transition metals |
| Organic chemistry | Missing | drawing and comparing molecules, with handedness | kinds of reactions, why one product wins, acids and bases among carbon compounds |
| Polymers | Missing | - | chain length, size of a coil, rubber |
| Nuclear chemistry | Strong | `decay`, `nuclides`, `isotopes` | dose |
| Analysis | Missing | - | titration curves, separation, mass spectra |

"Predicting which reactions happen" is out of scope in [`ROADMAP.md`](../../../ROADMAP.md). Organic
chemistry beyond named, measured cases runs into that, so it needs a decision before a program.

## Magnetism

### What is covered

| What | Where |
| --- | --- |
| The field of a long wire, and inside a long coil | `field_of_wire` and `field_in_coil` in `magnetism` |
| The force on a moving charge (Lorentz), and the circle it follows | `lorentz_force` and `circle_radius` in `magnetism` |
| The pull between two wires | `force_between_wires` in `magnetism` |
| Voltage from a changing field (Faraday, Lenz) | `induction` in `magnetism` |
| No magnetic poles; all four equations at any event | `maxwell` and `electromagnetism` |
| Magnetism as electricity seen while moving; the far field of a small magnet | `maxwell` |
| The magnetism of electrons, protons, and nuclei; resonance, as in a hospital scanner | `magnetic_moments` |
| The force on a small magnet in an uneven field | `push` in `magnetic_moments` |
| Splitting of spectral lines in a field (Zeeman) | `fine_structure` |
| Why the electron has g = 2, and the small extra | `dirac` and `quantum_electrodynamics` |
| Fields kept out of superconductors, flux in steps | `superconductivity` |
| Which atoms have unpaired electrons, and that oxygen is magnetic | `shells` and `molecular_orbitals` |

### What is missing

| What | Why it matters |
| --- | --- |
| The field of a current of any shape (Biot and Savart), such as a loop | only two ideal shapes are there, and they are not compared with pieces of current added up |
| The force on a wire in a field, and the torque on a loop or a compass | every motor and every compass |
| Coils in circuits, energy in a magnetic field, transformers, alternating current | half of electrical engineering |
| Magnetic materials: weak ones (Curie), strong ones (Curie and Weiss), and those that push back | why iron sticks to a magnet |
| Why spins line up at all, the Curie point, magnets that remember | the best understood phase transition |
| The sideways voltage in a conductor (Hall), and its quantum steps | how charge carriers are counted |
| Light from charges that turn (Larmor, synchrotron) | antennas, and why atoms need quantum mechanics |
| Fluids that carry current, plasma held by fields | the Sun, auroras, fusion machines |
| The phase that a hidden field gives a wave (Aharonov and Bohm) | shows that potentials are more than a tool |

### Magnetic forces in a world with a clock

The bodies of `moving_bodies` have a mass, a place, and a velocity, but no charge. `pushes` comes with
gravity and springs. So nothing that moves in the library feels a magnet, and `circle_radius` is not
held against a charge that is followed round.

Two things were tried for this audit, and neither is part of the library:

- **A charge in a steady field needs no new words.** A `@rule` that calls `force_on_charge` moved an
  electron through 0.56 of a turn in a field of 1 mT. With 100 ticks of 200 ps, it came within
  0.00002 of the exact circle, as a share of the radius and of the speed.
- **Two moving charges cannot use `pushes`.** It gives each pair equal and opposite forces, as Newton's
  third law says. Let one charge move towards a second one that moves across its path. The magnetic
  force on one is zero, and on the other it is not. The fields carry the missing momentum, so a
  simulation needs the fields too, and not only the bodies.

## What to build, in order

Names are proposals. The order puts first what is asked for most, rests on what exists, and can be
compared with raw physics, as [ADR 0010](../../adr/0010-hold-formulas-against-raw-physics.md) asks.
As [`AGENTS.md`](../../../AGENTS.md) says, each gets its row on the map first, in the change that
writes it.

### 1. Magnetism

| Program | What it would say | Check against |
| --- | --- | --- |
| `currents` | the field of any shape of current; the force on a wire; the torque on a loop | `field_of_wire` and `field_in_coil`, as reductions from many short pieces |
| `charges_in_fields` | a world in which steady fields steer charges: circles, drifts, magnetic mirrors | `circle_radius`, as a reduction |
| `coils` | inductance, energy in a field, transformers, alternating current, resonance | Faraday's law, step by step |
| `magnetic_materials` | Curie and Curie-Weiss, materials that push back, how much a field lines up | measured susceptibilities |
| `lined_up_spins` | the Ising model: order, the critical point, and what is left of it in a small sample | Onsager's exact point in two dimensions |
| `conduction` | resistance from collisions (Drude), the Hall voltage, heat and charge carried together | measured Hall coefficients |

### 2. The everyday world

| Program | What it would say |
| --- | --- |
| `turning_bodies` | torque, moments of inertia, tops, rolling, turning frames |
| `waves` | strings, sound, standing waves, beats, the Doppler shift, waves on water |
| `heat_flow` | conduction (Fourier), cooling, rising warm air, expansion when warm |
| `surfaces` | surface tension, drops and bubbles, rise in thin tubes |
| `chaos` | driven swings, the double pendulum, how fast small errors grow |

### 3. Chemistry in water and on surfaces

| Program | What it would say |
| --- | --- |
| `weak_attractions` | dipoles, hydrogen bonds, the pull between all atoms |
| `solutions` | solubility, gas in water, vapour above mixtures, freezing and boiling points, osmosis |
| `oxidation` | oxidation numbers, half reactions, standard voltages |
| `barriers` | rates from the top of a barrier (Eyring), reactions in steps |
| `catalysts` | catalysts, enzymes, gas on a surface |
| `molecular_spectra` | how molecules turn, swing, take in light, and answer in a magnet |
| `ionic_crystals` | the energy of a salt, from adding up its ions |
| `metal_complexes` | ligands, color, and magnetism of transition metals |

### 4. Deeper into matter

| Program | What it would say |
| --- | --- |
| `bands` | levels of a crystal, metals and insulators, junctions and transistors |
| `waves_of_atoms` | sound in crystals, heat capacity when cold (Debye), expansion |
| `plasma` | shielding, plasma waves, ionization when hot, fluids that carry current, fusion in a machine |
| `open_systems` | how coherence is lost |
| `quantum_information` | teleportation, why states cannot be copied |
| `scattering` | waves that bounce off a force, and the golden rule from the Schrodinger equation |
| `cold_atoms` | condensates, cooling by lasers, superfluids |
| `radiating_charges` | light from charges that speed up, antennas, synchrotrons |

### 5. The sky

Since this audit, `inside_stars` was built as `star_interiors` and `compact_stars`, and the limit of
brightness is in `accretion`.

| Program | What it would say |
| --- | --- |
| `inside_stars` | balance of weight and pressure, layers, the brightest star, neutron stars |
| `first_minutes` | neutrons and protons that freeze out, and the first helium |
| `oldest_light` | when the universe became clear, and the size of spots in its oldest light |
| `galaxies` | how fast they turn, what that says about dark matter, clouds that collapse |
| `tides` | tides, Lagrange points, how close a moon can come |

## What needs a decision first

- **The test that every row is `defined`.** `test_the_whole_world_is_defined` fails if the map has a
  `planned` row. So proposals are listed here and not on the map. Either keep that, or change the
  test to ask it only of programs that an experiment needs.
- **Units.** `rad`, `S`, `Sv`, `Gy`, `lm`, `lx`, and `kat` are unknown to `quantity`. Torque and
  energy would share one unit, as `Hz` and `Bq` do now, so a torque could be added to an energy. The
  [conclusions](../conclusions.md) proposed kinds of quantities for this.
- **Fields in space.** Two-way magnetic forces, plasma, and antennas need a field on a grid with a
  clock. `flowing_fluid` shows that a grid works for a flat sheet.
- **Predicting reactions,** as said above.
- **Living things, the Earth, and weather** stay outside the map.

## What will stay missing

- **Open questions:** dark matter, dark energy, quantum gravity, and the others under "What nobody
  knows" on the map. How superconductors with a high critical temperature work belongs there too.
- **Known but out of reach:** hadron masses from quarks, merging black holes, turbulence, and large
  molecules solved exactly. The laws can be stated. The simulation that would test them cannot run in
  about a second.

## Sources

Read on 2026-12-10:

- American Physical Society, [PhySH](https://github.com/physh-org/PhySH), `physh.ttl`
- Wikipedia, [List of scientific laws named after people](https://en.wikipedia.org/wiki/List_of_scientific_laws_named_after_people)
- Wikipedia, [Outline of chemistry](https://en.wikipedia.org/wiki/Outline_of_chemistry)
