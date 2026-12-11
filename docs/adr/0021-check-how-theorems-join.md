# 21. Check how theorems join

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

[ADR 18](0018-prove-every-case-in-python.md) and [ADR 20](0020-prove-that-something-happens.md) left one thing to the
reader: that the theorems of a long proof fit together. In the research on three bodies, "a body is thrown out for
good" is eleven theorems with `and` between them. Each was checked. That the second speaks of the same motion as the
first, and assumes no more than the first showed, was checked by reading. Lean had checked that too, before it was
taken out. A long proof is most likely to be wrong in such a place.

## Decision

- `show`, `lasts`, `happens`, and `joined` keep what they showed, in full: what was given, the rates, what is fixed,
  what is needed at the start and at every moment, and what follows. It is kept only once it is shown.
- `joined` goes through theorems in order. It keeps two lists, of what is true at every moment from here on, and of
  what is true at this moment. Each theorem has to be shown to fit, with the same prover as everything else.
- A theorem can be used with formulas in for its unknowns. For a motion, the chain rule then has to give the same
  rates. So a fact about a distance in general can be used for the distance of two given bodies.
- What a theorem assumes is not passed on by `joined`, as it is shown there. What is left is listed. What is missing,
  a `sorry`, is passed on.
- `a() and b()` still works, and passes on all that both assume, in words.

## Consequences

- One more rule has to be trusted. It adds no new way to show that something is true at a moment: it only says which
  moment a claim is about.
- The eleven theorems above can be turned into joins one by one. Three of them were, as a test. This also wrote down
  an assumption that the old text only had in words.

## What we decided against

- **Making `and` check it.** Python does not let us see `and`, and many theorems are only lists of facts.
- **Finding the order, or the formulas, by itself.** A wrong guess would only be refused, so this can be added later.
- **A term for every proof, as in Lean.** It would be a second language beside the formulas. What has to be checked here
  is which facts hold when, and two lists are enough for that.
- **Joining `repeats`.** A step of one sum can be the whole of another. That needs a way to say "any number that those
  steps can reach", which nothing else has needed so far.
