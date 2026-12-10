# 17. Let a proof be unfinished

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

A hard problem has to be split before several people or agents can work on it. Until now a program could only
hold what was finished: a theorem returned `True`, or the program failed. Plans, and the list of what was
missing, were kept as text beside the program, where nothing checked that the pieces fit. Theorems also
could not use each other, so nothing knew which claim needed which.

Lean has `sorry` for this. It closes any goal, the compiler warns, and everything that uses it is marked.

## Decision

- `sorry(why)` counts as true, and the claim it is in rests on it. `why` is required. In Lean the goal is known
  from its type. Here nothing else would say what is missing.
- It is a value and not a kind of theorem, so one claim can hold steps that are checked beside one that is not.
- Calling a theorem inside another uses it, and passes on all that it rests on.
- Both are errors outside a claim. A `True` in a variable would carry no mark.
- A program with a gap is `not finished`, and never `ok`. The command still exits with 0, as an unfinished plan
  is what `sorry` is for. `--no-sorry` makes it an error, and CI uses that for the library and the examples.

We decided against `@conjecture`, which would mark a whole claim and say nothing about which part of it is
missing. We also decided against failing by default, as a plan that counts as broken would be kept elsewhere.

## Consequences

- `chemlean --sorries` is a list of work, with what each piece holds up.
- **This is weaker than in Lean.** Lean checks whatever replaces a `sorry`. Chemlean only computes, so ten cases
  can replace an argument about every case and pass. The page on
  [unfinished proofs](../specs/sorry.md) says so. Checking such arguments would need a proof language, which
  [ADR 2](0002-embed-the-language-in-python.md) decided against.
- A gap can be hidden on purpose, by a theorem that keeps its `True` in a list. The marks are there to
  keep honest work in order, and do not protect against a program that cheats.
