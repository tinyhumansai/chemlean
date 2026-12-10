# astronomy

Planets and their moons, here and at other stars, and stars, what they leave behind, and gas that falls onto it. Each star is built shell by shell from the laws of gases, quantum mechanics, and gravity. It builds on `foundations` (`calculus`, `constants`, `simulation`), `quantum` (`identical_particles`, `quantum_electrodynamics`), `nuclei` (`binding`, `isotopes`), `particles` (`particles`), `bulk` (`gases`, `statistical_mechanics`), `motion` (`interacting_bodies`, `moving_bodies`, `orbits`), and `cosmos` (`black_hole_paths`, `curved_spacetime`, `rotating_black_holes`).

| Program | What it claims |
| --- | --- |
| [`accretion`](accretion.chem.py) | Gas that falls onto a black hole: how bright it may shine, how hot its disc is, and how fast the hole grows. |
| [`compact_stars`](compact_stars.chem.py) | Dead stars, built from cold fermions: white dwarfs and neutron stars, and the mass above which nothing holds. |
| [`exoplanets`](exoplanets.chem.py) | Planets of other stars, from how their star comes and goes and how its light dips: mass, size, and warmth. |
| [`solar_system`](solar_system.chem.py) | The Sun, its eight planets, and the large moons: where they are, what they weigh, and how they pull on each other. |
| [`star_interiors`](star_interiors.chem.py) | The inside of a star, built shell by shell: the squeeze and heat in its middle, and the energy that binds it. |
| [`stars`](stars.chem.py) | Stars: brightness, temperature, lifetime, and what they leave behind; white dwarfs stay below the limit. |
| [`tides`](tides.chem.py) | Tides: the sea, comets and moons that break up, places of balance, and days that grow longer. |

Gravity itself, black holes, and the universe as a whole are in [`cosmos`](../cosmos/README.md).

## How to check

```sh
uv run chemlean src/lib/astronomy
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
