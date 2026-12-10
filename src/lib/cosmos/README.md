# cosmos

Gravity and the universe: curved spacetime around a mass, Einstein's equations, expansion, the first minutes, the oldest light, stars, galaxies, tides, gravitational waves, and rotating black holes. It builds on `foundations` (`calculus`, `constants`, `simulation`, `spacetime`), `motion` (`interacting_bodies`, `mechanics`, `orbits`), `nuclei` (`beta_spectrum`, `binding`, `decay`, `isotopes`), `atoms` (`hydrogen`, `periodic_trends`), `quantum` (`quantum_electrodynamics`), `fields` (`photon_scattering`), `particles` (`particles`), and `bulk` (`statistical_mechanics`).

| Program | What it claims |
| --- | --- |
| [`curved_spacetime`](curved_spacetime.chem.py) | Space and time around one round, still mass (Schwarzschild): gravity slows time, light bends, and orbits turn. |
| [`einstein_equations`](einstein_equations.chem.py) | Gravity as curvature, checked by computing the curvature itself: empty space, and matter tells space how to curve. |
| [`expansion`](expansion.chem.py) | The universe as a whole: the Friedmann equation and Hubble's law. |
| [`first_minutes`](first_minutes.chem.py) | Weak reactions sort neutrons and protons until the expansion outruns them, neutrons decay until photons are too few to split deuterium, and the steps in time give a helium share of 0.258 against 0.245 seen, because the rule for when deuterium starts to form is crude, with 0.013 more for each neutrino family. |
| [`galaxies`](galaxies.chem.py) | Stars in the outskirts of galaxies move faster than visible matter holds, and gas clouds, lumps in the universe, and rings of lensed light follow from gravity, checked against SPARC, SLACS, and Coma. |
| [`gravitational_waves`](gravitational_waves.chem.py) | Ripples from masses circling each other: orbits shrink at the rate the waves carry off. |
| [`inside_stars`](inside_stars.chem.py) | A star's weight is held up by pressure, which gives a floor under its central pressure, the Lane-Emden profile and the virial theorem, a limit on its power, and a smallest radius for its mass, checked against measured stars and pulsars. |
| [`oldest_light`](oldest_light.chem.py) | The glow of the sky: its photons and perfect blackbody, when atoms formed (Saha, off by 18% in redshift), three measurements of the dipole, and the sound horizon, spot angle, first peak and flatness. |
| [`rotating_black_holes`](rotating_black_holes.chem.py) | Black holes that turn and why they are warm: horizons never shrink, and the laws of black holes match those of heat. |
| [`stars`](stars.chem.py) | Stars: brightness, temperature, lifetime, and what they leave behind; white dwarfs stay below the limit. |
| [`tides`](tides.chem.py) | A body is stretched by the difference of two pulls, which gives two tides a day, the Roche limit at Saturn's rings, the Lagrange points (found by halving, and L4 followed in time), and the Moon's retreat that slows the Earth. |

## How to check

```sh
uv run chemlean src/lib/cosmos
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
