# Chemlean

**A simple, agent-friendly programming language to understand our world.**
Specialized for chemistry, physics, and quantum mechanics.

You define things such as reactions and quantities, build on the laws of nature, and
state theorems. The checker rejects whatever does not hold. Programs are ordinary Python
files whose names end in `.chem.py`.

Documentation: <https://tinyhumansai.github.io/chemlean/>

```python
from chemlean import *

methane = molecule(C + H * 4)
oxygen = molecule(O * 2)
carbon_dioxide = molecule(C + O * 2)
water = molecule(H * 2 + O)

# Rejected unless it conserves every element and the charge.
burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)

assert mass(water) == exact("18.015")


@theorem
def oxygen_runs_out():
    after = simulate([burn], 5 * methane + 6 * oxygen, steps=100)
    return amount(oxygen, after) == 0 and amount(methane, after) == 2


print(balance(methane + oxygen >> carbon_dioxide + water))  # CH4 + 2 O2 -> CO2 + 2 H2O
```

Leave out a coefficient and the check fails:

```text
bad.chem.py:9: error: not balanced: CH4 + O2 -> CO2 + H2O
  H: 4 on the left, 2 on the right
  O: 2 on the left, 3 on the right
```

## Use it

You need [uv](https://docs.astral.sh/uv/) and Python 3.11 or later.

```sh
uv sync
uv run chemlean examples                         # every program in a folder
uv run chemlean examples/combustion.chem.py      # one program
```

Checking a program runs it as Python, so only check programs you trust.

The [language reference](https://github.com/tinyhumansai/chemlean/blob/main/docs/specs/language.md) lists everything a program can
say. [`examples/`](https://github.com/tinyhumansai/chemlean/blob/main/examples) has complete programs.

## The laws of nature

[`lib/`](https://github.com/tinyhumansai/chemlean/blob/main/lib) states rules the world runs on, in the language itself: conservation,
gases, thermodynamics, equilibrium, electrochemistry, mechanics, and light. Build on them
with `use`:

```python
gases = use("gases")
volume = gases.ideal_gas_volume(quantity("1 bar"), quantity("1 mol"), quantity("273.15 K"))
```

Units are checked, so mixing up joules and kelvin is an error. Chemlean takes these laws
as given; it tests cases against them and does not prove them.

The library is growing to cover the physical world, from particles to the cosmos. The
[map of the world](https://github.com/tinyhumansai/chemlean/blob/main/docs/specs/world.md) shows what is defined, what is planned, and what
nobody knows.

## Use it with an agent

- Problems are printed as `file:line: error: message`, and the exit code is 1.
- Every false theorem is reported in one run, and messages say what is out of balance.
- The whole language fits in one page, published as plain text at
  [`llms.txt`](https://tinyhumansai.github.io/chemlean/llms.txt).

## What a checked theorem means

A theorem is checked by exact computation, or with guaranteed bounds on the error of
measured numbers, roots, and waves. It never depends on hidden rounding. So it is a fact
about the specific species, mixtures, and step counts it names. Chemlean cannot
prove a statement about *every* reaction or *every* number of steps. Nor does it know whether a balanced reaction really
happens. See [`docs/adr/0002`](https://github.com/tinyhumansai/chemlean/blob/main/docs/adr/0002-embed-the-language-in-python.md) for
why, and [`ROADMAP.md`](https://github.com/tinyhumansai/chemlean/blob/main/ROADMAP.md) for what is missing.

## License

GPL-3.0-only. See [LICENSE](https://github.com/tinyhumansai/chemlean/blob/main/LICENSE).
