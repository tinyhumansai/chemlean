# Named laws

- **Status:** Audit, part of [Coverage](README.md).
- **Date:** 2026-12-10

Wikipedia lists scientific laws
[named after people](https://en.wikipedia.org/wiki/List_of_scientific_laws_named_after_people). Of
these, 101 entries are about physics or chemistry: **90 are covered, 11 in part, and 0 not at all**.

The list is a yardstick that nobody here chose, and not a fair one. It leaves out laws without a
name on them, and counts Bernoulli and Umov alike. Left out of the count are mathematics, computing,
geology, weather, biology, rules of thumb, and fits to groups of galaxies or planets. Laws that share
one entry count once, and six fits for how metals bend and break count as one.

## Covered

The program named holds the law or a theorem that shows it.

| Law | Program |
| --- | --- |
| Ampère's circuital law | `electromagnetism` |
| Archimedes' principle | `fluids` |
| Arrhenius equation | `kinetics` |
| Avogadro's law | `gases` |
| BBGKY hierarchy | `crowd_correlations` |
| Bell's theorem | `spin` |
| Bernoulli's principle | `fluids` |
| Biot-Savart law | `currents` |
| Bogoliubov transformation | `paired_excitations` |
| Boltzmann equation | `gas_out_of_balance` |
| Born's law | `superposition` |
| Boyle's law | `gases` |
| Bragg's law | `solids` |
| Carnot's theorem | `thermodynamics` |
| Chandrasekhar limit | `stars` |
| Charles's law | `gases` |
| Coulomb's law | `electrostatics` |
| Curie's law | `magnetic_materials` |
| Curie-Weiss law | `magnetic_materials` |
| D'Alembert's paradox and principle | `ideal_flow`, `guided_motion` |
| Dalton's law | `gases` |
| Darcy's law | `seeping_flow` |
| Dirac equation | `dirac` |
| Doppler effect | `waves` |
| Ehrenfest's theorem | `time_evolution` |
| Einstein's relativity | `einstein_equations` |
| El-Sayed rule | `glowing_molecules` |
| Faraday's laws | `electromagnetism` |
| Faxén's law | `uneven_flow` |
| Fermat's principle | `least_time` |
| Fermi's golden rule | `time_evolution` |
| Fick's law | `diffusion` |
| Fourier's law | `heat_flow` |
| Gauss's law | `electromagnetism` |
| Graham's law | `escaping_gas` |
| Green's law | `shoaling_waves` |
| Haüy's law | `crystal_shapes` |
| Heisenberg's uncertainty principle | `matter_waves` |
| Hellmann-Feynman theorem | `energy_slopes` |
| Helmholtz's theorems | `ideal_flow` |
| Henry's law | `solutions` |
| Hess's law | `thermodynamics` |
| Hollomon, Ludwik, Swift, Voce, Zener-Hollomon, and Basquin (bending and breaking of metals) | `bent_metals` |
| Hooke's law | `solids` |
| Hopkinson's law | `magnetic_circuits` |
| Hubble's law | `expansion` |
| Hund's rules | `many_electrons` |
| Jurin's law | `surfaces` |
| Kasha's rule | `glowing_molecules` |
| Kepler's laws | `orbits` |
| Kirchhoff's laws | `circuits`, `heat_flow` |
| Kopp's law | `heat_of_compounds` |
| Lagrangian points | `tides` |
| Lambert's cosine law | `rough_surfaces` |
| Lamm equation | `settling` |
| Langmuir equation | `catalysts` |
| Larmor formula | `radiating_charges` |
| Leidenfrost effect | `hovering_drops` |
| Lenz's law | `electromagnetism` |
| Mach reflection | `leaning_shocks` |
| Mitscherlich's law | `crystal_shapes` |
| MSW effect | `neutrino_oscillation` |
| Nernst equation | `electrochemistry` |
| Newton's laws | `mechanics`, `heat_flow` |
| Noether's theorem | `least_action` |
| Ohm's law | `circuits` |
| Ostwald dilution law | `acids` |
| Pauli exclusion principle | `identical_particles` |
| Planck's law | `statistical_mechanics` |
| Poiseuille's law | `viscous_flow` |
| Raman scattering | `molecular_spectra` |
| Raoult's law | `solutions` |
| Saha equation | `statistical_mechanics`, `starlight`, `plasma`, `oldest_light` |
| Schrödinger equation | `schrodinger` |
| Seebeck effect | `heat_to_voltage` |
| Sérsic's law | `galaxy_shapes` |
| Snell's law | `optics` |
| Sokolov-Ternov effect | `self_polarizing_beams` |
| Sommerfeld-Kossel law | `stripped_atoms` |
| Stefan-Boltzmann law | `statistical_mechanics` |
| Stokes' law | `viscous_flow` |
| Stoletov's law | `photocurrents` |
| Torricelli's law | `fluids` |
| Umov effect | `rough_surfaces` |
| Van der Waals equation | `gases` |
| Vlasov equation | `charged_crowds` |
| Von Neumann entropy | `mixed_states` |
| Weinberg-Witten theorem | `massless_limits` |
| Wien's law | `statistical_mechanics` |
| Young-Laplace equation | `surfaces` |

Covered does not mean held as firmly as the rest. Some stand in a narrower form than their name says:

- **Leidenfrost effect:** the gap under a drop and its lifetime come out of the right size only.
- **Faxén's law:** the drag in even flow was measured. The part from a flow that curves is shown by
  algebra and by sums over the ball, and no measurement of it was found.
- **Lamm equation:** Svedberg's mass was measured on two proteins. The moving boundary is held only
  against cells that count every particle.
- **Boltzmann equation:** for gases with four or nine velocities. Of a real gas, only argon's
  ratio of viscosity to heat flow was compared, from tables that may lean on the same theory.
- **BBGKY hierarchy:** exact for averages of powers of the places and speeds of one and two
  particles, in small made-up crowds. Nothing measured.
- **Vlasov equation:** the waves and how they die are held against sheets of charge and a published
  calculation, and not against a measured plasma.
- **Graham's law:** his own runs of 1846 were jets, outside the range. Inside it the law is held
  against molecules drawn at random.
- **Metals:** the curves are fits. Their range is the test that each constant came from.
- **Umov effect:** only for ground of one kind whose albedos are within a quarter of each other. The
  Moon follows a steeper rule across a wider range.
- **Fermat's principle:** of the laws that follow from it, refraction was compared with a
  measurement only in which material bends light more.
- **Kasha's and El-Sayed's rules:** rules of thumb, with a size put on them. The second leans on
  published calculations for one of its molecules.
- **Sérsic's law:** a fit, which fails in the core of a large galaxy.
- **Mitscherlich's law:** a tendency. Of 13 pairs of like salts 12 share a form.
- **Weinberg-Witten theorem:** a theorem about theories, so nothing can be measured. That no such
  current exists for photons or W bosons is read from a table, not shown.
- **Sokolov-Ternov effect:** the two rates are taken from the paper, and the one ring whose measured
  time could be worked out again takes 16% less time than they say.
- **Kopp's law:** within 10% for salts that are warm enough, and not for light, stiff solids.

## In part

| Law | What is there |
| --- | --- |
| Beer-Lambert law | by distance only, not by how much is dissolved |
| Gay-Lussac's law | pressure against temperature only, not combining volumes |
| Gibbs-Helmholtz equation | heat and entropy taken as fixed |
| Hohenberg-Kohn theorem | shown for one electron and used for molecules, not proved |
| Huygens-Fresnel principle | flat openings far away only |
| Joule's laws | power from voltage and current only |
| Le Chatelier's principle | amounts only, not heat or pressure |
| Markovnikov's rule | propene and isobutene only, by the energies of cations and not by measured products |
| Maupertuis's principle | in the form of Euler and Lagrange |
| Maxwell's equations and relations | the equations, not the relations of heat |
| Pascal's law | only as pressure that grows with depth |

## Missing

None of the list since 2026-12-11. The laws in part are still in part, and the list leaves out laws
without a name on them: see [what is missing by subject](README.md#subject-by-subject).
