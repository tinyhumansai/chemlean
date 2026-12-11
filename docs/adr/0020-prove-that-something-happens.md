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
- There are two other ways out: the motion ends first, or something that was assumed for every moment stops being
  true. The docstring and the spec say so. This is also how to show that a motion ends.
- An unknown without a rate is taken as fixed if the proof uses it at more than one moment: if it is in what is
  followed over time or in `by`, if something is given about it, or if it is `above` a number. Leaving out a rate by
  mistake then makes a claim about less than it seems to say. So `--evidence` names those, for both rules. Any other
  is only used at one moment at a time, and may change as it likes. Naming these as well would hide the rest: in the
  research on three bodies, nearly every proof about motion has some.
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
