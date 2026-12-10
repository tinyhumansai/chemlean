# foundations

The tools every other layer reaches for: the exact constants, calculus with bounds, probability, errors, matrices, variational search, simulation, and special relativity. Three programs use programs from other layers: `spacetime` uses `constants`, `variation` uses `matrices`, and `simulation` uses `oscillations` (in `motion`) to check its time steps. Everything else here stands alone.

| Program | What it claims |
| --- | --- |
| [`calculus`](calculus.chem.py) | Derivatives and integrals with guaranteed error bounds, and no step size (product rule, fundamental theorem). |
| [`constants`](constants.chem.py) | The constants of nature: exact SI values, the gas and Faraday constants, and measured ones such as the fine-structure constant. |
| [`errors`](errors.chem.py) | How far off a result is likely to be: scatter that shrinks when repeated, offsets that do not, and errors passed through a formula. |
| [`matrices`](matrices.chem.py) | Matrices as states and measurements: observables, unitary changes, Pauli matrices, and eigenvalues within bounds. |
| [`probability`](probability.chem.py) | Chance: a distribution adds up to 1, independent chances multiply, and rare events follow Poisson. |
| [`simulation`](simulation.chem.py) | Dice for single events and small time steps for smooth change, checked against exact answers. |
| [`spacetime`](spacetime.chem.py) | Special relativity without gravity: the same interval in every frame, time dilation, and length contraction. |
| [`variation`](variation.chem.py) | Finding the lowest state by guessing and then bounding what the guess is worth; no state is below the lowest. |

## How to check

```sh
uv run chemlean src/lib/foundations
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
