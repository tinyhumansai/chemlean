# Roadmap

## Works today

- formulas, ions, and electrons; exact molar masses; atom and charge counts
- reactions checked for balance, and a solver that finds coefficients
- stoichiometric simulation
- theorems checked by exact computation
- quantities with checked units, and programs that build on other programs
- `lib/`: a first library of natural laws

## Next

- molecular structure: atoms, bonds, and valence checks (species are only formulas now)
- phases such as `(aq)`, hydrates, isotopes, and `[ ]` in formulas
- roots, exponentials, logarithms, and waves with guaranteed error bounds
  ([ADR 4](docs/adr/0004-bound-the-error-of-inexact-numbers.md))
- the rest of `lib/`, as laid out in the [map of the world](docs/specs/world.md)
- experiments as programs, starting with the double slit, once the map is defined
- rates, equilibria, and energies

## Out of scope for now

- proving statements for all reactions or all step counts, which needs a proof kernel
- predicting which reactions happen
