# astronomy

Stars, what they leave behind, and gas that falls onto it. Each star is built shell by shell from the laws of gases, quantum mechanics, and gravity. It builds on `foundations` (`calculus`, `constants`, `simulation`), `quantum` (`identical_particles`, `quantum_electrodynamics`), `nuclei` (`binding`, `isotopes`), `particles` (`particles`), `bulk` (`gases`, `statistical_mechanics`), `motion` (`orbits`), and `cosmos` (`black_hole_paths`, `curved_spacetime`, `rotating_black_holes`).

| Program | What it claims |
| --- | --- |
| [`accretion`](accretion.chem.py) | Gas that falls onto a black hole: how bright it may shine, how hot its disc is, and how fast the hole grows. |
| [`compact_stars`](compact_stars.chem.py) | Dead stars, built from cold fermions: white dwarfs and neutron stars, and the mass above which nothing holds. |
| [`star_interiors`](star_interiors.chem.py) | The inside of a star, built shell by shell: the squeeze and heat in its middle, and the energy that binds it. |
| [`stars`](stars.chem.py) | Stars: brightness, temperature, lifetime, and what they leave behind; white dwarfs stay below the limit. |

Gravity itself, black holes, and the universe as a whole are in [`cosmos`](../cosmos/README.md).

## How to check

```sh
uv run chemlean src/lib/astronomy
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
