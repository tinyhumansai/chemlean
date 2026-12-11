"""The motion of three bodies goes on for as long as no two meet, and there is only one.

A part of `general_theorem.chem.py`. It stands for the three steps that were open and the same:
`settled_by_proof.a_motion_goes_on_while_it_stays_apart`,
`for_ever_after.a_motion_goes_on_from_each_state`, and the two facts about limits that this file
named before. Now they are one fact, and it rests on one `sorry`, which says nothing about gravity.

**The statement.** Take any three masses above 0, a strength of gravity G above 0, and a size d
above 0 at which two bodies hit, in one fixed set of units as in `settled_by_proof`. Let V be a
bound on the relative speed of each pair
(`settled_by_proof.speeds_are_bounded_while_the_bodies_are_apart` gives it from the energy, the
masses, G, and d alone). Then there is a time h from d, g = G (m1 + m2 + m3), and V alone, with
this: a motion that is there up to a time t, with every pair at least d apart at t, goes on to
t + h. There is only one motion from a start. So the motion reaches any time T, for
as long as no two bodies come within d.

**The tree.** S: shown. W: in words. T: textbook.

- `the_motion_goes_on_while_it_stays_apart`
  - one step of a span h, for a start that keeps the bodies apart:
    `fact_one_step_exists.one_step_exists`. It is shown (S) but for its one `sorry`,
    `a_uniform_limit_of_paths_is_a_path` (T): completeness of the real numbers and what a uniform
    limit of paths does to an integral, with nothing about
    gravity in it. Its tree is the top of that file.
  - span after span reach any time: S, `spans_reach_any_time` (the one `each` of its `repeats` is
    **assumed**, and its docstring derives it from the line above and the line below).
  - there is only one motion: S, `two_motions_from_one_start_are_one`, which is
    `for_ever_after.a_start_has_one_motion`. It rests on no `sorry`.

**Why this file uses `for_ever_after`.** For the uniqueness. So `for_ever_after` cannot use this
file back: it would go in a circle. Both use `fact_one_step_exists`, which uses neither, and
`for_ever_after.a_motion_goes_on_from_each_state` is `one_step_exists` there.

**Joined by hand:** the span of `spans_reach_any_time` is the h of `fact_one_step_exists`, which
does not depend on the time. Its `each` is that a span goes on from the time reached, which is
`one_step_exists` for the state there, with V from the energy. That the motion of one span and
that of the next are one is part 5 of `a_uniform_limit_of_paths_is_a_path`, and uniqueness.

**Where the existence of a motion is needed, and where it is not.** The bounds of
`settled_by_proof` (the speeds, the errors, the distances) hold for a motion that is assumed to be
there, and need no existence. The step `a_found_a_is_true` is of that kind: if the motion is there
at a time of a sample, its distance is in the bounds, and if it ended before, it ended in a hit,
which is the wanted answer (this is the setting, in which a hit ends the motion). Existence is
needed where a motion is said to reach a time T with no hit: `a_found_c_is_true`, and
`only_a_collision_can_end_the_motion`. A motion that is there up to a time T, with distances above
d and speeds at most V, has a state at T (a limit of numbers that settle, by the same fact as part
1 of the `sorry`), but nothing in the bounds says that the motion goes on from that state. So the
textbook fact is needed there, for the states of a motion that is already there up to T, and not
for an arbitrary state. If the setting is read as defining the motion to go on until a hit, it
is not needed at all, and `one_step_exists` is then the check that this definition does not
contradict the law of gravity.

    uv run chemlean --sorries examples/three_bodies/fact_the_motion_goes_on.chem.py
"""

from chemlean import *

_step = use("fact_one_step_exists")

# --- 4. A span, and then another. ---


@theorem
def spans_reach_any_time():
    """If each span of length h adds h to the time reached, then n spans reach n h, and so any T.

    `more >= reach + h` is `each`, **assumed** here and derived in the docstring below: at the time
    `reach`, the motion is there, and all distances are at least d, as long as the motion has not
    met the hit that ends it. Then its speeds are at most V, by the energy
    (`speeds_are_bounded_while_the_bodies_are_apart`), and the span h of `fact_one_step_exists`,
    which does not
    depend on `reach`, gives a motion on `more = reach + h`. It is the same motion as before on
    the time before, as there is only one (`two_motions_from_one_start_are_one`). If the motion
    reaches a time at which two bodies are within d, this does not apply, and that is the end that
    the theorems above speak of: the motion is there as long as all distances stay at least d.
    """
    reach, more, count = unknown("t reached"), unknown("t reached next"), unknown("n")
    span, goal = unknown("h", above=0), unknown("T")
    goes = repeats(
        [(reach, more), (count, count + 1)],
        start=[(reach, 0), (count, 0)],
        keeps=[reach >= count * span, count >= 0],
        new=[more],
        each=[more >= reach + span],
    )
    with given(count * span >= goal, reach >= count * span):
        late = show(reach >= goal)
    with given(count >= goal / span):
        enough = show(count * span >= goal)
    return goes and late and enough


# --- 5. Only one. ---

_after = use("for_ever_after")


@theorem
def two_motions_from_one_start_are_one():
    """Two motions of the same three bodies from one start are the same, as long as both last.

    This is `for_ever_after.a_start_has_one_motion`: a gap that starts at 0 stays 0 (Gronwall, by
    `lasts`). It rests on assumptions and not on a `sorry`: it does not use the one of
    `fact_one_step_exists`. It needs no more than that no two bodies meet.
    """
    return _after.a_start_has_one_motion()


# --- The theorem. ---


@theorem
def the_motion_goes_on_while_it_stays_apart():
    """There is one motion from each start, and it goes on while no two bodies are within d.

    It replaces `settled_by_proof.a_motion_goes_on_while_it_stays_apart`. The parts join as the top
    of this file says. Every part is shown, but for the one `sorry` of `fact_one_step_exists`.
    """
    return (
        _step.one_step_exists() and spans_reach_any_time() and two_motions_from_one_start_are_one()
    )
