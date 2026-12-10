# 10. Hold formulas against raw physics

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

A formula such as E = m c^2 is a compressed simulation. It gives what a body made of many
interacting parts would do, without following them. This is what makes science affordable: one orbit
of Earth takes about two thousand small steps to follow, and Kepler's law takes one line.

The library had many such formulas, and little to say that they compress anything. The map names a
deeper theory for each program, but the test only asks that one program uses the other, and most
comparisons were between two formulas. Nothing let things interact and looked at what came out.

## Decision

- `@reduction` ties a formula to the raw physics it replaces, with cases to try and the largest
  difference to accept. Checking a program works out each case both ways. A formula that is further
  off cannot be used.
- After that, calling it runs the formula alone. `gap` and `raw` run the raw physics on request.
- The difference to accept is at most a tenth, as for `agrees` in
  [ADR 0008](0008-say-what-a-result-rests-on.md), and includes the error of the raw physics.
- It is not added to the error of an answer. A bound is a guarantee, and a few cases are not. The
  claim is marked as resting on a reduction instead.
- Ranges work as for laws, and [cannot be switched off](0009-never-switch-a-range-off.md).
- Raw physics is written in the language too, in the library. It may not use the formula it is
  there to check.
- Results of the comparisons are not stored between runs. A stored one could outlive a change to
  the code that it vouches for.

## Consequences

- Checking the library takes about 7 s longer on one machine, so raw physics must stay small: a
  few dozen molecules, or a few orbits. What uses a reduction costs nothing extra.
- The raw physics of a chaotic system cannot carry a bound on its path, as any doubt grows at each
  collision. `colliding_molecules` nudges each ball by a tiny amount instead, and says so. A
  reduction of such a system is about averages.
- A wrong deeper law would mislead both sides alike. This shows that the levels of the map fit
  together, and not that nature agrees; measurements are still needed for that.
- `--reductions` prints how much time was saved. It is measured, so it varies between runs, and
  nothing depends on it.
