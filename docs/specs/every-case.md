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
| `happens(goal, rates, counts_down=..., by=...)` | the goal comes true in the end, if the motion goes on |
| `repeats(steps, start=[...], keeps=[...])` | what is true at the start, and is kept by each step, is true after any number of steps |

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

## What happens in the end

`lasts` says that something stays true. `happens` says that something comes true. Two bodies close in on each
other, at a speed `v` that nobody knows, but that is at least `w`:

```python
from chemlean import *

gap, speed = unknown("s", "m"), unknown("v", "m/s")
least, push = unknown("w", "m/s", above=0), unknown("a", "m s^-2")


@theorem
def they_meet():
    return happens(
        gap <= quantity("0 m"),
        [(gap, speed), (speed, push)],
        counts_down=gap,
        by=least,
        throughout=[speed <= -least],
    )
```

`counts_down` is a formula of your choice. While the goal is not met, it has to be at least zero and to fall at a
rate of at least `by`, which is fixed and above zero. So if the motion goes on for longer than
`counts_down / by`, as it was at the start, the goal has been met. A goal with `<` may be met only just after
that time: with `y' = -1` from `y = 5`, `y < 0` is not yet true at 5. Falling is not enough: `x' = -x` falls
for ever and never gets to 0.

- `throughout` holds what is true at every moment until then. **It is assumed, and not shown.** Often `lasts`
  shows it, in a theorem of its own.
- **Some of what has no rate is taken as fixed,** here and in `lasts`: an unknown in a formula that is followed over
  time (`counts_down`, `always`, `never_falls`) or in `by`, one that something is given about, and one that is
  `above` a number. `--evidence` names each of those. If one is not fixed, give it a rate, as the speed has above.
  A rate that nobody knows is an unknown too, such as `push`. Any other may be another number at each moment.
- There are two other ways out: the motion ends first, as at a collision, or something in `throughout` stops
  being true first. With a goal that no motion can meet, such as a gap below zero, one of these has to come.
- It does not say that the goal stays true after that.

## Any number of steps

A sum can have any number of terms. `repeats` says what one more step does, and what stays true:

```python
from chemlean import *

total, bound = unknown("total"), unknown("bound")
term, size = unknown("term"), unknown("size")


@theorem
def a_sum_is_at_most_the_sum_of_the_sizes():
    return repeats(
        [(total, total + term), (bound, bound + size)],
        start=[(total, 0), (bound, 0)],
        keeps=[total <= bound, -total <= bound],
        new=[term, size],
        each=[term <= size, -term <= size],
    )
```

It shows each claim in `keeps` at the start. Then it takes all of them as given, for numbers that nobody has
chosen, and shows each for what one step makes of those numbers. So they hold after one step, after two, and so
on. This is *proof by induction*. All the steps in the list happen at once.

- `new` names what is another number at each step, such as the next term. Anything else is the same all along.
- `each` holds what is true of those at every step. **It is assumed, and not shown.** It may speak of what
  changes too, so take care that it is not what you set out to show.
- What is given about a number that changes or is new is not used, and neither is what a changing one is `above`.
- A start or a step that may have no value is refused, such as a step to `1 / x` where `keeps` does not say that
  `x` is not 0.
- A true claim is refused if one step alone does not keep it. Then `keeps` has to say more. To show that
  `(x.y)^2` is at most `|x|^2 |y|^2`, it has to say too that both of those are at least 0.

## What it assumes

`chemlean --evidence` lists what each claim assumes: what is given, what has to be true at the start, what is
said to hold at every moment or step, and what is taken as fixed.

```text
  theorem 'it_never_comes_back': rests on assumptions
    given: '- w^2 + c > 0'
    given: 'R > 0'
    at the start: 'v - w > 0'
    at the start: 'R - 1/2 start > 0'
    at the start: 'R - start >= 0'
    at the start: '(- 2 G M + R v^2 - R c) / (R) >= 0'
    taken as fixed, having no rate: G M, c, start, w
```

So that nothing goes missing, `given`, `lasts`, `happens`, and `repeats` have to be in the theorem or `assert`
itself, and not in a helper outside it. `given` cannot be in a generator either. What a number is `above` is part of what
the number is, and is not listed, but for a number that is new at each step.

## What you have to trust

- **The search is not trusted.** A proof is a list of products of known facts and squares that add up to the
  claim. Another piece of code multiplies it out and compares, so a search that errs loses proofs and makes no
  false ones.
- **This is trusted:** the arithmetic of formulas, the rules for roots and for change, and the rules of `lasts`,
  `happens`, and `repeats`. They are in `src/chemlean/prover.py`, with the reason for each beside it. No one has checked them
  with another prover.
- **We tried to fool it.** Of random claims with random things given, it showed 409. None failed on the cases
  tried. Of random motions, `lasts` showed 239, and none failed in 5,917 runs that followed them in small steps.
  Of random sums and steps, `repeats` showed over 1,000, and none failed in about 200,000 exact steps. Versions
  that we broke on purpose were caught in all three ways. Of random motions, `happens` showed over 1,000. None
  failed in about 9,000 runs, with forces picked to hold it up, and four broken versions were caught. Of 1,301 claims
  whose evidence names nothing as fixed, none failed when the unknowns without a rate changed at random. Of those
  whose evidence names one, 41% failed when that one did. This finds mistakes, and cannot show that there are
  none. Reviews found eight ways to a false theorem, which are now refused. Four of
  them hung on what had been written before: after `abs(sqrt(x))`, the root of `x` was taken to exist for every `x`.
- **What can never be true is refused.** From `x > 1` and `x < 0` anything follows. So one case has to meet all
  that is given. If none is found, name one: `given(..., example=[x == 2, y == 1])`.

## Limits

- It knows sums, products, quotients, whole powers, roots, and sizes. It has no waves, exponentials, or
  logarithms of an unknown, and no limits. `happens` says that a value is reached, and not that one is only
  come near to.
- `lasts` takes for granted that the motion goes on, and that what moves does so without a jump. It says nothing
  after a collision.
- A motion needs something to show. `lasts` with no claim in `always` and none in `never_falls` is refused.
- Numbers have to be exact, so `pi` and measured numbers are refused.
- Many facts at once are slow. A claim about 14 unknowns took 45 seconds with every step named. `using` helps.
- It shows what follows from a law, and not that nature obeys it.
