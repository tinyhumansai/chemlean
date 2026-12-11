# 20. Prove that something happens in the end

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

[ADR 18](0018-prove-every-case-in-python.md) brought `lasts`: what is true at the start stays true. The proofs
about three bodies also need the other half. Two bodies do collide, a body does come back, a program does reach the
time that it was asked about. All of these were argued by hand, at the end of a chain of theorems that were checked.

## Decision

- `happens` takes a goal, a formula that counts down, and a fixed rate. While the goal is not met, the formula is at
  least zero and falls at least at that rate. So the goal cannot stay unmet for longer than a
  known time. It may be met only just after it, if it is a strict one such as `y < 0`.
- The rate has to be fixed. A formula that only falls may come near to zero for ever.
- The claim is about a motion that goes on. If it can end first, that is the other way out, and the docstring and
  the spec say so. This is also how to show that a motion ends.
- The goal is one claim. What is assumed at every moment until then is listed by `--evidence`.

## Consequences

- One more rule has to be trusted. It needs no search and no first moment, only that what falls at a fixed rate
  cannot stay above zero.
- A goal that takes two parts, such as first turning and then falling, takes two claims. Joining them is up to the
  reader, as it is for all theorems.

## What we decided against

- **A count in whole numbers,** as proofs that programs end use. Motion has no steps. For steps, `repeats` with
  `count + n <= first` says the same.
- **Giving back the time as a number.** It is `counts_down / by`, which the reader can write down, and a theorem
  gives back only whether it holds.
