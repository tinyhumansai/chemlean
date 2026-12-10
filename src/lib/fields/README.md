# fields

Electric and magnetic fields and light: Maxwell's equations, static fields, circuits, optics, polarization, lasers, photon scattering, and noise. It builds on `foundations` (`calculus`, `constants`, `errors`, `matrices`, `probability`, `simulation`), `quantum` (`angular_momentum`, `matter_waves`, `quantum_electrodynamics`, `spin`), `particles` (`interactions`, `particles`), `motion` (`mechanics`, `relativity`), `atoms` (`hydrogen`), `nuclei` (`isotopes`), and `bulk` (`diffusion`, `statistical_mechanics`). `bulk`, `nuclei`, and `quantum` in turn use `light` or `electromagnetism` from here.

| Program | What it claims |
| --- | --- |
| [`circuits`](circuits.chem.py) | Voltage, current, resistance, and capacitance: Ohm's law and the balance of currents and voltages. |
| [`electromagnetism`](electromagnetism.chem.py) | Electric and magnetic fields as Maxwell's equations describe them: Gauss, Faraday, and Ampere-Maxwell laws, and light as a wave. |
| [`electrostatics`](electrostatics.chem.py) | Electric charges at rest: Coulomb's law, and the field of charges and shells. |
| [`lasers`](lasers.chem.py) | How atoms glow and how light makes more light: balance with heat, and why lasers need an upside-down gas. |
| [`light`](light.chem.py) | Light and its energy: wave speed, and the photoelectric effect. |
| [`magnetism`](magnetism.chem.py) | Steady currents and their magnetic fields: the Lorentz force and induction. |
| [`maxwell`](maxwell.chem.py) | All of Maxwell's equations, checked by differentiating fields at points in space and time. |
| [`noise`](noise.chem.py) | What makes readings tremble: thermal noise, shot noise, the luck of counting, and hum, which is not noise. |
| [`optics`](optics.chem.py) | Light at surfaces, lenses, slits, and gratings: reflection, Snell's law, the thin lens, and gratings. |
| [`photon_scattering`](photon_scattering.chem.py) | A photon meets matter: Compton and Rayleigh scattering. |
| [`polarization`](polarization.chem.py) | Which way light shakes, and how filters and crystals change it: Malus's law, and filters only take away. |

## How to check

```sh
uv run chemlean src/lib/fields
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
