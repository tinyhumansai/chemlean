# Proofs for every case

A theorem about methane says nothing about ethane. `unknown` gives a number that nobody has chosen, so what is
shown with it holds for every one:

```python
from chemlean import *

m, n = unknown("m", "kg", above=0), unknown("n", "kg", above=0)

assert m * n / (m + n) < m
assert (m + n) / 2 >= sqrt(m * n)
```

Unknowns go into the laws of the library like any other quantity, with their units.
[`every_case.chem.py`](../../examples/every_case.chem.py) uses the gravity of the library to show that three
bodies keep their energy, whatever they weigh and wherever they are.

## The words

| Write | Meaning |
| --- | --- |
| `unknown("m", "kg", above=0)` | a number with a name to print and a unit, above a bound if there is one |
| `with given(x > y, y > 0):` | what is assumed inside the block |
| `show(claim, using=[...])` | shows a claim, with formulas whose squares may help, or claims to show first |
| `change(formula, [(x, v), (v, a)])` | how fast a formula changes, if `x` changes at the rate `v`, and `v` at `a` |
| `lasts(rates, always=[...], never_falls=[...])` | what is true at the start is true at every later time |

A comparison of unknowns is a claim, and asking whether it is true asks for a proof:

- **True** if it holds in every case.
- **False** if it fails in every case.
- **An error** otherwise. It names a case where the claim fails if it finds one, as in
  `'x^2 > 0' does not hold in every case: it fails for x = 0`. If not, it says that nothing was shown, which does
  not mean that the claim is false.

## What lasts

`lasts` is for motion, where nobody has a formula for the path. A body goes straight up from a planet, at a
speed whose square is above `2 G M / R` by at least `c`:

```python
from chemlean import *

pull = unknown("G M", "m^3 s^-2", above=0)
far, speed = unknown("R", "m"), unknown("v", "m/s")
start, slowest = unknown("start", "m", above=0), unknown("w", "m/s", above=0)
spare = unknown("c", "m^2 s^-2")


@theorem
def it_never_comes_back():
    with given(spare > slowest**2, far > 0):
        return lasts(
            [(far, speed), (speed, -pull / far**2)],
            always=[speed > slowest, far > start / 2],
            never_falls=[far >= start, speed**2 - 2 * pull / far >= spare],
        )
```

It shows two things. While all of `always` is true, nothing in `never_falls` falls. And if those in `always`
were only just true, then `never_falls` would make them true with room to spare. So there is no first time at
which one fails. All of them have to be true at the start, which is for you to check in a case of your own.

What is given about something that moves is not used, and neither is what it is `above`, as both may be true only
at the start. A fact of nature that holds at every moment, such as a bound on a force, goes in
`throughout=[...]`. **It is assumed, and not shown.**

## What it assumes

`chemlean --evidence` lists what each claim assumes: what is given, what has to be true at the start, and what is
said to hold at every moment.

```text
  theorem 'it_never_comes_back': rests on assumptions
    given: '- w^2 + c > 0'
    given: 'R > 0'
    at the start: 'v - w > 0'
    at the start: 'R - 1/2 start > 0'
    at the start: 'R - start >= 0'
    at the start: '(- 2 G M + R v^2 - R c) / (R) >= 0'
```

So that nothing goes missing, `given` and `lasts` have to be in the body of the theorem or `assert` itself, and
not in a helper or a generator. What a number is `above` is part of what the number is, and is not listed.

## What you have to trust

- **The search is not trusted.** A proof is a list of products of known facts and squares that add up to the
  claim. Another piece of code multiplies it out and compares, so a search that errs loses proofs and makes no
  false ones.
- **This is trusted:** the arithmetic of formulas, the rules for roots and for change, and the rule of `lasts`.
  They are in `src/chemlean/prover.py`, with the reason for each beside it. No one has checked them with another
  prover.
- **We tried to fool it.** Of random claims with random things given, it showed 409. None failed on the cases
  tried. Of random motions, `lasts` showed 239, and none failed in 5,917 runs that followed them in small steps.
  Versions that we broke on purpose were caught in both ways. This finds mistakes, and cannot show that there
  are none. Reviews found eight ways to a false theorem, which are now refused. Four of them hung on what had
  been written before: after `abs(sqrt(x))`, the root of `x` was taken to exist for every `x`.
- **What can never be true is refused.** From `x > 1` and `x < 0` anything follows. So one case has to meet all
  that is given. If none is found, name one: `given(..., example=[x == 2, y == 1])`.

## Limits

- It knows sums, products, quotients, whole powers, roots, and sizes. It has no waves, exponentials, or
  logarithms of an unknown, no sums of unknown length, and no limits.
- `lasts` takes for granted that the motion goes on, and that what moves does so without a jump. It says nothing
  after a collision.
- A motion needs something to show. `lasts` with no claim in `always` and none in `never_falls` is refused.
- Numbers have to be exact, so `pi` and measured numbers are refused.
- Many facts at once are slow. A claim about 14 unknowns took 45 seconds with every step named. `using` helps.
- It shows what follows from a law, and not that nature obeys it.
