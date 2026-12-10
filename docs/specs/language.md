# The language

- **Status:** Implemented

## Programs

A program is a Python file named `*.chem.py` that starts with
`from chemlean import *`. `chemlean FILE...` runs each one and reports problems as
`file:line: error: message`. It exits with 1 if there were any. Given a folder, it
checks every program inside.

Every false theorem is reported. Any other error stops that program, because later
lines may depend on the one that failed. Float literals are rejected before the
program runs: `18.015` is not exactly 18.015, so write `exact("18.015")`.

## Notation

| Write | Meaning |
| --- | --- |
| `H2O`, `Ca(OH)2` | a formula; element symbols are case-sensitive, so `CO` is not `Co` |
| `Na^+`, `SO4^2-` | an ion |
| `e^-` | the electron |
| `2 H2 + O2` | a mixture; the `+` needs spaces around it |
| `2 H2 + O2 -> 2 H2O` | a reaction; `→` also works |

Two species are equal when their formulas are written the same way and have the
same charge. So the isomers `CH3CH2OH` and `CH3OCH3` differ, but so do `H2O` and
`HOH`. Use `conserved` to compare atoms instead.

Species and mixtures also combine with operators: `2 * hydrogen + oxygen >> 2 * water`.

## Vocabulary

Every function that takes a species, mixture, or reaction also takes its notation.

| Name | Result |
| --- | --- |
| `species(x)`, `mixture(x)` | the value the notation describes |
| `reaction(x)` | the reaction; an error unless it is balanced |
| `balanced(x)` | whether a reaction conserves every element and the charge |
| `balance(x)` | the reaction with its smallest whole coefficients |
| `mass(x)` | exact molar mass in g/mol; an error for elements with no standard weight |
| `charge(x)` | net charge |
| `count(element, x)` | number of atoms of an element |
| `amount(species, x)` | how much of a species a mixture holds |
| `conserved(x, y)` | whether two mixtures have the same atoms and charge |
| `simulate(reactions, start, steps)` | the mixture after up to `steps` firings |
| `describe(x)` | a printable summary |
| `exact(text)` | an exact number |
| `@theorem` | checks that a function returns `True` |

A reaction also has `.reactants`, `.products`, and `.reverse()`.

## Limits

- `simulate` fires the first reaction in the list whose reactants are all present.
  It has no rates, temperatures, or equilibria.
- Masses use the abridged IUPAC standard atomic weights and neglect the mass of
  electrons that ions gain or lose.
- `balance` fails if the coefficients are not unique up to scale.
