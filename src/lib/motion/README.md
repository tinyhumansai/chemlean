# motion

Classical motion for things much slower than light, plus relativistic energy and momentum: Newton's laws, bodies that interact, oscillations, orbits, and least action. It builds on `foundations` (`calculus`, `constants`, `spacetime`). Inside the layer, `mechanics` comes first and the others build on it.

| Program | What it claims |
| --- | --- |
| [`interacting_bodies`](interacting_bodies.chem.py) | Bodies that push and pull on each other, followed step by step; momentum is kept and the way back leads to the start. |
| [`least_action`](least_action.chem.py) | Motion from one rule: paths of least action give Newton, inverse-square gravity, and conserved quantities. |
| [`mechanics`](mechanics.chem.py) | Motion, force, and gravity at low speed: Newton's second and third laws, momentum, and energy of motion. |
| [`orbits`](orbits.chem.py) | Orbits of a light body around a heavy one: Kepler's third law and equal areas. |
| [`oscillations`](oscillations.chem.py) | Springs and pendulums without friction: the small-pendulum period and where it stops holding. |
| [`relativity`](relativity.chem.py) | Energy and momentum at any speed, without gravity: how they fit together, and where Newton falls short. |

## How to check

```sh
uv run chemlean src/lib/motion
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
