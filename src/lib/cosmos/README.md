# cosmos

Gravity and the universe: curved spacetime around a mass, Einstein's equations, expansion, gravitational waves, and black holes. It builds on `foundations` (`calculus`, `constants`, `simulation`, `spacetime`), `motion` (`orbits`), `particles` (`particles`), and `astronomy` (`stars`).

| Program | What it claims |
| --- | --- |
| [`black_hole_paths`](black_hole_paths.chem.py) | Light and bodies close to a black hole, followed step by step: its shadow, the last orbit, and falling in. |
| [`curved_spacetime`](curved_spacetime.chem.py) | Space and time around one round, still mass (Schwarzschild): gravity slows time, light bends, and orbits turn. |
| [`einstein_equations`](einstein_equations.chem.py) | Gravity as curvature, checked by computing the curvature itself: empty space, and matter tells space how to curve. |
| [`expansion`](expansion.chem.py) | The universe as a whole: the Friedmann equation and Hubble's law. |
| [`gravitational_waves`](gravitational_waves.chem.py) | Ripples from masses circling each other: orbits shrink at the rate the waves carry off. |
| [`rotating_black_holes`](rotating_black_holes.chem.py) | Black holes that turn and why they are warm: horizons never shrink, and the laws of black holes match those of heat. |

## How to check

```sh
uv run chemlean src/lib/cosmos
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
