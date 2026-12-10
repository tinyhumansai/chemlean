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
| `quantity(text)` | an exact number with a unit, such as `quantity("8.314 J/mol/K")` |
| `measured(text, source)` | a measured number, such as `measured("9.1093837139(28)e-31 kg", "CODATA 2022")` |
| `agrees(x, y)` | whether two quantities could be equal, given their errors |
| `sqrt(x)` | square root; also of a quantity whose unit is a square |
| `exp(x)`, `log(x)` | e to a power, and the natural logarithm |
| `sin(x)`, `cos(x)`, `pi` | waves, with angles in radians |
| `@law` | states a rule of nature; call it with a concrete case to test it |
| `use(name)` | checks another program and returns what it defines |

A reaction also has `.reactants`, `.products`, and `.reverse()`.

## Quantities

Quantities keep their units through arithmetic. Adding or comparing different kinds,
such as metres and seconds, is an error. `energy.to("kJ/mol")` gives the plain number,
and `energy.show("kJ/mol")` prints it.

Units are SI, plus `g`, `L`, `bar`, `atm`, `cal`, `eV`, `min`, and `h`, with the usual
prefixes. Write one unit after each `/`: `J/mol/K`, or `J mol^-1 K^-1`.

## Error bounds

Most quantities are exact. Measured numbers, roots, and waves are not, so each carries a
bound on its error: the true value is never further away than that. Arithmetic widens the
bound as needed, and printing shows it, as in `1.414213562 ± 3.8e-10`.

- `<`, `>`, and `==` answer only when the bounds settle the question. If they overlap, the
  comparison is an error, never a guess.
- `agrees(x, y)` asks whether the bounds overlap. This is weaker than equality: a large
  error makes it easy to pass. So `agrees(sqrt(2) ** 2, 2)` is true, and
  `sqrt(2) ** 2 == 2` is an error.
- To check that two numbers are close, compare the gap:
  `abs(x - y) < quantity("0.1 pm")`.
- In `measured`, the digits in brackets are the standard uncertainty in the last digits. The
  bound is three times that. Results are sound if the true value is no further off.
- Bounds assume the worst and never cancel, so `x - x` is not exactly zero if `x` is inexact.

## Laws and the library

A law is a function that says whether a concrete case obeys it. Its docstring is
required, and says what the law claims and when it applies:

```python
gases = use("gases")


@theorem
def squeezing_a_gas():
    return gases.boyle(quantity("1 atm"), quantity("2 L"), quantity("2 atm"), quantity("1 L"))
```

`use("gases")` looks for `gases.chem.py` beside your program first, then in the
library. Names that start with `_` stay private. The
[map of the world](https://github.com/tinyhumansai/chemlean/blob/main/docs/specs/world.md)
lists every program in the library, what it claims, and where it holds.

## Limits

- Chemlean takes laws as given. Testing a case against a law does not show that nature
  obeys it, and several laws are approximations, as their docstrings say.
- `simulate` fires the first reaction in the list whose reactants are all present.
  It has no rates, temperatures, or equilibria.
- Masses use the abridged IUPAC standard atomic weights and neglect the mass of
  electrons that ions gain or lose.
- `balance` fails if the coefficients are not unique up to scale.
