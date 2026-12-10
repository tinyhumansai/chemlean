# quantum

Quantum mechanics: amplitudes, matter waves, the Schroedinger and Dirac equations, spin and angular momentum, identical particles, photons, and how all of these change in time. It builds on `foundations` (`calculus`, `constants`, `matrices`, `simulation`), `particles` (`particles`), `motion` (`oscillations`, `relativity`), `atoms` (`hydrogen`), `bulk` (`statistical_mechanics`, `superconductivity`), and `fields` (`electromagnetism`).

| Program | What it claims |
| --- | --- |
| [`angular_momentum`](angular_momentum.chem.py) | Angular momentum in steps: the turning algebra for spins of any size, and how two of them add. |
| [`decoherence`](decoherence.chem.py) | Interference that fades: records in the surroundings, stripes against knowledge of the path, and a trembling phase. |
| [`dirac`](dirac.chem.py) | The electron at any speed: the Clifford rule, the Dirac equation, antiparticles, and spin. |
| [`geometric_phase`](geometric_phase.chem.py) | Phases that depend on the way taken: a spin led around a loop (Berry), and a charge that passes a hidden field (Aharonov and Bohm). |
| [`identical_particles`](identical_particles.chem.py) | Fermions and bosons: exclusion, and how many particles fill each state. |
| [`ladder_states`](ladder_states.chem.py) | Quanta added and taken away one at a time: why place and momentum do not commute, and steady and squeezed states. |
| [`magnetic_moments`](magnetic_moments.chem.py) | Spins as magnets: level splitting in a field, resonance, and the turning of a spin. |
| [`matter_waves`](matter_waves.chem.py) | Moving particles as waves: de Broglie wavelength and the uncertainty principle. |
| [`measurement`](measurement.chem.py) | What a measurement finds and leaves behind: sharp and unsharp ones, uncertainty for any two observables, and watched spins. |
| [`mixed_states`](mixed_states.chem.py) | Systems that are not fully known: mixtures, parts of something larger, and entropy in bits. |
| [`open_systems`](open_systems.chem.py) | Qubits touched by their surroundings: loss, blur, noise, how long energy and phase last, and the echo. |
| [`perturbation`](perturbation.chem.py) | Systems that cannot be solved exactly: small changes, and guaranteed bounds on the lowest level. |
| [`quantum_electrodynamics`](quantum_electrodynamics.chem.py) | Light and charges as photon exchange: the magnetism of the electron, Klein-Nishina scattering, and muon pairs. |
| [`schrodinger`](schrodinger.chem.py) | The equation for slow quantum particles, checked point by point: stationary states, motion, and the flow of probability. |
| [`spin`](spin.chem.py) | Spin one half: measuring along any axis, the half-angle rule, and the local limit (CHSH) against the quantum limit. |
| [`superposition`](superposition.chem.py) | The central rule: amplitudes add unless something records the alternative, then chances add. |
| [`time_evolution`](time_evolution.chem.py) | States that change in time, with a proven error: commutators as rates, the golden rule, and levels swept past each other. |
| [`wells`](wells.chem.py) | A particle in a box, a harmonic well, or at a barrier in one dimension: energy levels and tunnelling. |

## How to check

```sh
uv run chemlean src/lib/quantum
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
