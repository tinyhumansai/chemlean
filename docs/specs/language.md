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
| `@law` | states a rule of nature; call it with a concrete case to test it |
| `@law(when=range)` | the same, for a law whose range can be computed |
| `thing(name, ...)` | something that exists, with its properties: `thing("photon", charge=0, spin=1)` |
| `amplitude(re, im)` | a complex quantum amplitude, with `.probability` and `.conjugate` |
| `phase(angle)` | the amplitude of size one at an angle in radians |
| `sample(chances, n, seed)` | `n` random outcomes, the same every time for one seed |
| `use(name)` | checks another program and returns what it defines |

A reaction also has `.reactants`, `.products`, and `.reverse()`.

## Quantities

Quantities keep their units through arithmetic. Adding or comparing different kinds,
such as metres and seconds, is an error. `energy.to("kJ/mol")` gives the plain number.

Units are SI, plus `g`, `L`, `bar`, `atm`, `cal`, `eV`, `min`, and `h`, with the usual
prefixes. Write one unit after each `/`: `J/mol/K`, or `J mol^-1 K^-1`.

## Laws and the library

A law is a function that says whether a concrete case obeys it. Its docstring is
required, and says what the law claims and when it applies:

```python
gases = use("gases")


@theorem
def squeezing_a_gas():
    return gases.boyle(quantity("1 atm"), quantity("2 L"), quantity("2 atm"), quantity("1 L"))
```

If the range of a law can be computed, state it too. It takes the same case as the law, and
its docstring names the range. Using the law outside it is an error, not `False`:

```python
def slow(energy, mass, speed):
    """The speed is below a tenth of the speed of light."""
    return speed < quantity("3e7 m/s")


@law(when=slow)
def newton_kinetic(energy, mass, speed):
    """The energy of motion is half the mass times the speed squared."""
    return energy == mass * speed**2 / 2
```

`use("gases")` looks for `gases.chem.py` beside your program first, then in every folder of
the library. Names that start with `_` stay private. These programs are in the library:

| Program | Holds |
| --- | --- |
| `constants` | the exact SI constants, the gas and Faraday constants, and gravity |
| `matter` | moles, molar mass, particles, and definite proportions |
| `conservation` | conservation of atoms, charge, and mass |
| `gases` | the ideal gas law, Boyle, Charles, and Dalton |
| `thermodynamics` | the first and second laws, Gibbs energy, and Hess's law |
| `equilibrium` | the reaction quotient and the law of mass action |
| `electrochemistry` | Faraday's law of electrolysis and cell energy |
| `mechanics` | Newton's second and third laws, gravity, and energy of motion and mass |
| `light` | wave speed, photon energy, and matter waves |

## Limits

- Chemlean takes laws as given. Testing a case against a law does not show that nature
  obeys it, and several laws are approximations, as their docstrings say.
- Everything is exact, so laws that need logarithms, exponentials, or roots cannot be
  stated yet. That leaves out the Nernst and Arrhenius equations.

- `simulate` fires the first reaction in the list whose reactants are all present.
  It has no rates, temperatures, or equilibria.
- Masses use the abridged IUPAC standard atomic weights and neglect the mass of
  electrons that ions gain or lose.
- `balance` fails if the coefficients are not unique up to scale.
