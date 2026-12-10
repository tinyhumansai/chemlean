# 12. Let a world move through time

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

Laws say what holds. Some physics, such as three bodies or a whirling fluid, has no formula, and
the only way to know what happens is to follow it. Three library programs did so, each with its own
loop and its own idea of time. None could hold different kinds of things at once, stop at a given
moment, or go back.

## Decision

- A `world` holds things, rules, and a clock. It is a value: moving it gives another one.
- **Time is a whole number of ticks.** A tick is 1 ms unless a program states another, since
  molecules need femtoseconds and planets do not need milliseconds. Nothing is worked out between
  two ticks on request, so a time there is an error.
- **Rules return rates, and the rates add up.** So forces combine, and no rule depends on the order.
  A rule that returned the next state could not be combined with another one.
- **One method for all:** that of Runge and Kutta, with four looks at each tick. It works for
  motion, friction, and fluids alike. A method that keeps energy better, such as the leapfrog in
  `interacting_bodies`, only works if forces do not depend on speed.
- **The state at a tick depends only on the start**, and not on the way there. Going back is
  therefore exact. A world keeps every 64th state and works out the rest again.
- **Before the start, a rule must say that it reverses.** Run backwards, friction and heat grow the
  smallest error without limit and give a past that never was. Trying a tick both ways cannot
  find this, since the same error shrinks again on the way back, so the rule has to say it. The trial
  is still made, and catches ticks that are too coarse and rules that are plainly wrong.
- **No bounds.** Bounds on a path grow at each step until they say nothing, as
  [ADR 0010](0010-hold-formulas-against-raw-physics.md) found for colliding molecules. The state is
  an estimate, and claims that look at it are marked, as in
  [ADR 0008](0008-say-what-a-result-rests-on.md).

## Consequences

- Programs check that an answer settles with `finer`, or against a law.
- A quantity does not remember that it came from a world. A number taken out of one outside a claim
  loses the mark, as measured numbers do when they become plain.
- Collisions and other sudden events fall between ticks and have no support yet. A rule whose rate
  jumps loses the accuracy that the method has otherwise.
- The older programs keep their own loops. Their results are tested, and the raw physics of several
  reductions builds on them.
- Pure Python limits the size of what can be followed: one body takes about a tenth of a
  millisecond per tick.
