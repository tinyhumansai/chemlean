# The search for proofs: what it refused, and how long it takes

A claim about unknown numbers is shown by a [search](../../specs/every-case.md#what-the-search-finds). Work on
other things wrote down eight claims that it refused or was slow on. This page has the time for each, before and
after [ADR 26](../../adr/0026-search-further-for-proofs.md), and what random claims did to it.

- **All eight are now shown, or refused with a case.** Five were refused, one had no case, and two took 7 and 9
  seconds, which now take 0.2 and 1.5.
- **No claim that is false was shown.** Of 900 random claims, 255 were shown, and none of them failed on 240,349
  exact cases.
- **It is faster where it was slow, and seldom slower.** Of 300 random claims, 40 got no answer in 20 seconds
  before, and 3 after. The largest loss on one claim was 0.6 seconds.

## The claims

Each ran in a process of its own, on one core of a laptop. About 0.1 seconds of each time is Python starting.
"Before" is `main` at `6f233186`, and the search is the same at `2fab9080`, which this change is on. Unknowns
are any number, but for `p`, `q`, `r`, which are above zero.

| Claim | Before | After |
| --- | --- | --- |
| `x * y >= 0`, given `x <= 0, y < 0` | 0.11 s, refused | 0.11 s, shown |
| `x * y * z < 0`, given all three below zero | 0.11 s, refused | 0.10 s, shown |
| `(a - b) * (c - d) >= 0`, given `a >= b, c >= d` | 0.12 s, refused | 0.11 s, shown |
| `x**2 > 0`, given `x != 0` | 0.11 s, refused | 0.10 s, shown |
| `x**2 == y**2`, given `x == y` | 0.12 s, refused | 0.11 s, shown |
| `(x + y + z)**2 >= 0` | 0.27 s, refused | 0.10 s, shown |
| `(x + y + z)**2 + 1 > 0` | no answer in 60 s | 0.10 s, shown |
| the triangle inequality for three numbers, from the one for two | 1.78 s, refused | 0.15 s, shown |
| `abs(x) + abs(y) >= abs(x + y)`, given `y < 0`, then `x / y <= 2` | 7.03 s, shown | 0.16 s, shown |
| `w - 30 > 0`, given `w > 0, w - 1 > 0, ..., w - 29 > 0` | 0.73 s, refused | 0.11 s, fails for `w = 30` |
| Schur: `p (p - q) (p - r) + q (q - p) (q - r) + r (r - p) (r - q) >= 0` | 9.40 s, shown | 1.46 s, shown |
| `P2 == P1 / 2`, given `P1 V1 == n R T`, `P2 V2 == n R T`, `V2 == 2 V1` | 0.19 s, no case found | 0.22 s, shown |

The same kinds of claim with units, and three that were shown before:

| Claim | Before | After |
| --- | --- | --- |
| two charges below zero have a product above it | 0.10 s, refused | 0.10 s, shown |
| a speed that is not zero gives `m v**2 / 2 > 0 J` | 0.10 s, refused | 0.10 s, shown |
| equal speeds give equal energies | 0.13 s, refused | 0.11 s, shown |
| the square of a sum of three lengths is not below zero | 0.27 s, refused | 0.10 s, shown |
| a change of heat and one of temperature, both below zero | 0.10 s, refused | 0.10 s, shown |
| one constant of equilibrium, in two vessels | 0.15 s, shown | 0.12 s, shown |
| a weak acid is never all split | 0.11 s, shown | 0.11 s, shown |
| a claim that is false far from what is given | 0.37 s, fails in a case | 0.10 s, the same case |

The tests of the prover that were there before, 263 of them, took 16.6 seconds on one core and now take 2.9. The
whole library and all examples, with each proof written down and checked again, took 723 seconds before and 721
after, at `36a768ae` and with other work on the machine: nearly all of that is not the search. Of their 24
statements about every case, 20 have the same proof, step for step. Two have a proof of the same length from other
parts, and two have more steps: 26 for 24, and 31 for 27. The checker takes all of them.

The linear programs themselves were recorded: 122 of them, from the tests and these claims. The new solver gave
the same shares for every one, in 1.3 seconds where the old one took 11.7.

## Random claims

[`random_claims.py`](random_claims.py) makes claims about `x`, `y`, and `z` out of what is given, so that many
are true, and then spoils many. What is given is up to three comparisons of sums, of all six kinds. Each claim
that is shown is tried on every point that meets what is given, among the 2,197 with halves from -3 to 3.

| 300 claims, seed 1 | Before | After |
| --- | --- | --- |
| shown | 57 | 84 |
| shown and false | 0 | 0 |
| fails in a case that is named | 179 | 197 |
| refused, with no case | 14 | 10 |
| no case found for what is given | 10 | 6 |
| no answer in 20 seconds | 40 | 3 |
| seconds in all | 917 | 98 |

No claim that was shown before is lost, and 27 are new: 18 that got no answer before, 7 that were refused, and 2
for which no case was found. Of the 40 without an answer, 16 are now refused with a case. The 260 claims that got
an answer both times took 117 seconds before and 11 after. The one that lost most went from 5.3 to 5.9 seconds.

With seeds 2 and 3 as well, 900 claims: 255 shown, on 240,349 cases, and none false. 560 fail in a case that is
named, 37 are refused, 18 have no case, and 30 get no answer in 20 seconds.

**Broken on purpose.** Two versions were made, each wrong in one new place that a proof rests on. One took what is
given as not zero to be above zero. Six of the new tests caught it, and so did one of 150 random claims, which was
shown and false. The other did not ask whether a case that it worked out keeps each unknown above its bound. One
test caught it.

**What this found.** The first run showed 81 claims and left 6 without an answer. Three of those were squares with
a number beside them, such as `(3 x + z - 1)**2 + 2 > 0`: the number went into a square first, and nothing above
zero was left. Now the number goes last, and into fewer squares at each try.

## Open questions

- **Three given things at once.** `(x + y) * (3 x - z)**2 >= 0` from `x + y >= 0` and `3 x - z >= 0` is refused, in
  about a second. So is every product of three things that are given and are not single names. With
  `using=[(3 * x - z)**2 >= 0]` it is shown at once.
- **Squares that need a choice.** `(y - 2 z)**2 + 2 y + 3 + 3 (x - y - z - 2)**2 > 0`, given `2 y + 3 > 0`, gets no
  answer in 20 seconds. Completing the square takes `2 y` into a square, where it belongs to what is given. With
  `using=[y - 2 * z, x - y - z - 2]` it is shown at once.
- **The 30 without an answer.** 23 are true on every case tried, and most are of these two kinds. 6 are false,
  with a failing case that the sizes that are drawn do not reach.
- **Schur's inequality still takes over a second,** all of it in one linear program of 600 columns. Fewer steps
  would need another rule for choosing columns. The one we tried took 9 times as many on another claim.

## Running it

```sh
uv run python docs/research/proof-search/benchmark.py
uv run python docs/research/proof-search/random_claims.py --seed 1 --count 300
```

To time another checkout, put its `src` first, as in `PYTHONPATH=/path/to/main/src uv run python ...`.

## Sources

- R. G. Bland, "New finite pivoting rules for the simplex method", Math. Oper. Res. 2(2), 1977: the rule that
  the solver keeps, which never goes in circles.
- P. A. Parrilo, "Semidefinite programming relaxations for semialgebraic problems", Math. Program. 96, 2003: why
  facts times squares are what to look for, and the program that would find all of them, which we do not use.
- The claims are from two notes of work on proofs through `if`, and are in [`benchmark.py`](benchmark.py).
