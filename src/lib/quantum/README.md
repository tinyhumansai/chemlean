# quantum

Quantum mechanics: amplitudes, matter waves, the Schroedinger and Dirac equations, spin and angular momentum, identical particles, cold atoms, scattering, and photons. It builds on `foundations` (`calculus`, `constants`, `matrices`, `simulation`), `particles` (`particles`), `motion` (`relativity`), `atoms` (`hydrogen`), `bulk` (`statistical_mechanics`), `nuclei` (`isotopes`), and `fields` (`electromagnetism`, `electrostatics`, `lasers`).

| Program | What it claims |
| --- | --- |
| [`angular_momentum`](angular_momentum.chem.py) | Angular momentum in steps: the turning algebra for spins of any size, and how two of them add. |
| [`decoherence`](decoherence.chem.py) | Interference that fades: records in the surroundings, stripes against knowledge of the path, and a trembling phase. |
| [`cold_atoms`](cold_atoms.chem.py) | Cold bosons condense when counted levels run out, laser cooling has a Doppler and a recoil floor, and a fluid whose excitations cost more than speed times momentum flows without friction, with whirls in steps of h / m. |
| [`dirac`](dirac.chem.py) | The electron at any speed: the Clifford rule, the Dirac equation, antiparticles, and spin. |
| [`identical_particles`](identical_particles.chem.py) | Fermions and bosons: exclusion, and how many particles fill each state. |
| [`magnetic_moments`](magnetic_moments.chem.py) | Spins as magnets: level splitting in a field, resonance, and the turning of a spin. |
| [`matter_waves`](matter_waves.chem.py) | Moving particles as waves: de Broglie wavelength and the uncertainty principle. |
| [`measurement`](measurement.chem.py) | What a measurement finds and leaves behind: sharp and unsharp ones, uncertainty for any two observables, and watched spins. |
| [`mixed_states`](mixed_states.chem.py) | Systems that are not fully known: mixtures, parts of something larger, and entropy in bits. |
| [`perturbation`](perturbation.chem.py) | Systems that cannot be solved exactly: small changes, and guaranteed bounds on the lowest level. |
| [`quantum_electrodynamics`](quantum_electrodynamics.chem.py) | Light and charges as photon exchange: the magnetism of the electron, Klein-Nishina scattering, and muon pairs. |
| [`scattering`](scattering.chem.py) | Waves that bounce off a force: phase shifts of a hard ball and a square well, the low-energy area 4 pi a^2, the optical theorem, Born, and Rutherford. |
| [`schrodinger`](schrodinger.chem.py) | The equation for slow quantum particles, checked point by point: stationary states, motion, and the flow of probability. |
| [`spin`](spin.chem.py) | Spin one half: measuring along any axis, the half-angle rule, and the local limit (CHSH) against the quantum limit. |
| [`superposition`](superposition.chem.py) | The central rule: amplitudes add unless something records the alternative, then chances add. |
| [`wells`](wells.chem.py) | A particle in a box, a harmonic well, or at a barrier in one dimension: energy levels and tunnelling. |

## How to check

```sh
uv run chemlean src/lib/quantum
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
