# 13. Hold quantum amplitudes exactly

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

[ADR 0004](0004-bound-the-error-of-inexact-numbers.md) gives roots and waves a bound on their error.
Quantum mechanics is full of both, such as 1/sqrt(2) in nearly every state of a qubit. So its
plainest facts could not be stated. `probability == 1 / 2` was an error, because the bounds overlap,
and a dark detector or the quantum limit on entangled spins could only be said to `agree`.

These numbers are not really inexact. Every fraction of a whole turn around a circle, and every sum
and product of them, can be written as a short list of fractions. That covers the square root of each
fraction, and everything that the usual gates of a quantum computer can make
([Giles and Selinger 2013](https://doi.org/10.1103/PhysRevA.87.032332)). Our
[research notes](../research/quantum-computing/simulation-and-exactness.md) proposed this, and left
open whether it would be fast enough in Python.

## Decision

- `turn(share)` is the exact amplitude of size one at that share of a whole turn. It is the only new
  word. What is made from turns by arithmetic is an `Algebraic`, and stays exact.
- Two of them are equal exactly when their lists are, so `==` is a fact. To put real ones in order,
  zero is ruled out first, and then digits are added until the sign shows. This always ends.
- With a unit, an error, or a measured number, the result is a `Quantity` or an `Amplitude` with a
  bound, as before. Nothing exact comes out of something that is not.
- A number may need at most 256 fractions. More is refused, and the message says to use `phase`.
- A quantity also has `.re`, `.im`, `.conjugate` and `.probability`, as a real amplitude would. So a
  state can be asked the same questions whether or not its numbers came out real.

## Consequences

- Ten qubits and 80 gates take about 0.2 s in a prototype, so small quantum computers can be followed
  without any rounding.
- Angles in radians still have a bound, since pi is not a fraction of a turn. Programs that want exact
  answers name an angle by its share, as `spin.axis` does.
- `sqrt` is unchanged. Making it exact for fractions would have slowed every program that takes a
  root, and most have no use for it. `matrices.root` is the exact one.
- Evolution in time with measured energies stays inexact, as it must.

Floating point amplitudes, which other quantum tools use, were not considered, because ADR 0004 bans
them. A general algebra system would be a dependency and far more than this needs.
