# 24. Prove what never runs out

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

`lasts` shows that a claim in `always`, such as `a > 0`, stays true by rule 2: where the claims are only just true,
the others make it true with room to spare. That fails for most of chemistry and biology. In A + B -> C by mass
action, `a` changes at `-k a b`. Where `a` is only just zero, its change is zero too, and not above it. So `lasts`
refused `a > 0`, and also `a >= 0` in `never_falls`, as `-k a b` is below zero. Yet `a` never reaches zero: it
shrinks more slowly as there is less of it. The same holds of every amount in a reaction network by mass action,
and of each part of the SIR model of an epidemic. Without a rule for it, a program could show that a reaction
keeps its atoms, and not that it never uses up more than there is.

## Decision

- A claim in `always` that one unknown is above zero, such as `a > 0` or `2 a > 0`, may also last in a second
  way. Its change is written as the unknown times a *share*, plus a *rest*: each term with the unknown in it goes
  to the share, divided by the unknown, and the others to the rest. Squares of roots are written out first.
- It lasts if (2a) the rest is at least zero while every claim in `always` is true, and (2b) the share has a value
  even where they are only just true.
- **Why that is enough.** Until the first time at which a claim in `always` is not true, `a' >= g a`, with `g` the
  share. So `a(t) >= a(0) e^G`, where `G` is the sum of `g` over the time so far. By 2b the share has a value at
  every moment up to and at that time, so it is bounded there and `G` is a number. Then `a` is still above zero at
  that time, and there is no such time. This is the argument of rule 2, with `a(0) e^G > 0` for "room to spare".
- It is tried only when rule 2 cannot show the claim. The evidence of the theorem does not change: what has to
  be true at the start is the same.
- When `lasts` cannot show a claim in `always`, it now names all of those it cannot show, and not only the first.
  One that cannot be shown may be why another cannot, as a share may rest on another claim.

This is the rule for Darboux inequalities of differential dynamic logic. If `p' >= g p` then `p > 0` is kept,
with `g` any term that has a value (A. Platzer and Y. K. Tan, "Differential Equation Invariance Axiomatization",
J. ACM 67(1), 2020, the rule dbx). There `g` has to be a polynomial. Here it may be divided by what is shown not to
be zero, which 2b asks.

## Consequences

- No reactant of A + B -> C runs out, and no part of the SIR model goes below zero, for every rate constant and
  every amount at the start. [`nothing_runs_out.chem.py`](../../examples/nothing_runs_out.chem.py) proves both.
- `lasts([(x, x)], always=[x > 0])` is now shown, as it should be. It was refused before.
- A rest that may be below zero is refused with a case: `x' = -x - 1`, `x' = -sqrt(x)`. So is a share that has no
  value where the unknown is zero: `x' = -x / x^2`, which is `-1 / x`. All of these empty `x` in a finite time.
- One more rule is trusted. It was tried against random motions of two unknowns with rates of degree 2 at most.
  [The spec](../specs/every-case.md#what-you-have-to-trust) has the numbers.

## What we decided against

- **The rule for a claim about more than one unknown.** Darboux works for `p > 0` with any polynomial `p`. But
  `p'` is then not written with `p` in each term, and the share has to be found by dividing polynomials, which is
  a search of its own. One unknown covers amounts, populations, and concentrations, which is what was missing.
- **A word of its own, such as `stays_positive`.** It would repeat all of `lasts`, and a reader would have to know
  which word to use. A claim in `always` is the same claim either way.
- **Taking `a >= 0` in `never_falls` this way.** `a' >= g a` keeps `a >= 0` too, but a claim in `never_falls` says
  that it does not fall, and this one does. Writing `a > 0` in `always` says what is shown.
