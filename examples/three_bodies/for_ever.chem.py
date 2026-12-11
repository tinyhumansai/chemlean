"""Three bodies, for ever: one theorem, split into lemmas.

**The theorem.** Take any exact start. Follow it with `three_body_ellipsoid`. Then:

1. `for_ever_step`: if the bounds hold the true motion before a step, they hold it after.
2. So they hold it after any number of steps. That is induction, with `repeats`.
3. `for_ever_time`: the steps reach every time, up to a collision if there is one.
4. `for_ever_after`: an answer that is given at some step is true at every later time.
5. `for_ever_cases`: every start gets an answer. **As far as we know, nobody knows whether a method
   can do this.** The starts are split by a tree of yes-or-no questions, and some are settled.

Parts 1 to 4 say that an answer is never wrong, and that the run never gets stuck. Part 5 would
make it a method for every start. To see what is left:

    chemlean --sorries examples/three_bodies/for_ever.chem.py
"""

from chemlean import *

_step = use("for_ever_step")
_time = use("for_ever_time")
_after = use("for_ever_after")
_cases = use("for_ever_cases")
_escapes = use("for_ever_escapes")
_staying = use("for_ever_staying")


@theorem
def the_bounds_hold_after_any_number_of_steps():
    """`outside` is how far the true motion is outside of the bounds. It starts at 0, and stays.

    A step turns it into `share` times itself, with `share` at least 0. This is what part 1 says.
    """
    outside, share = unknown("outside"), unknown("share")
    return _step.one_step_keeps_the_bounds() and repeats(
        [(outside, share * outside)],
        start=[(outside, 0)],
        keeps=[outside == 0],
        new=[share],
        each=[share >= 0],
    )


@theorem
def an_answer_is_never_wrong():
    """Whatever the start, if the run gives an answer, that is what happens, for ever."""
    return the_bounds_hold_after_any_number_of_steps() and _after.an_answer_holds_for_ever()


@theorem
def the_run_never_gets_stuck():
    """Whatever time is asked for, some number of steps passes it, if nothing collides before."""
    return the_bounds_hold_after_any_number_of_steps() and _time.steps_reach_every_time()


# --- Part 5: every start. The questions are those of the tree in `for_ever_cases`. ---


@theorem
def questions_1_to_4_are_always_answered():
    """E above 0, E at 0, all on one line, and a mirror with too little energy to part."""
    return (
        _cases.with_energy_to_spare_they_part()
        and _cases.with_no_energy_they_do_not_stay_together()
        and _cases.on_a_line_with_energy_below_zero_they_collide()
        and _after.stays_together_is_right()
    )


@theorem
def question_5_is_answered():
    """Do two of them ever collide? Bounds only show that they come near."""
    return sorry(
        "open: a finite calculation that shows that two bodies of a given start do collide"
    )


@theorem
def a_yes_to_question_6_is_found():
    """One body leaves with speed to spare.

    `every_clean_escape_is_found` is about the older solver, `three_body_fates`. The same for
    `three_body_ellipsoid` is not shown yet.
    """
    return the_run_never_gets_stuck() and _escapes.every_clean_escape_is_found()


@theorem
def a_yes_to_question_7_is_found():
    """There is a size that they never get past. That is shown for a few kinds of motion.

    Those are in `for_ever_staying`: one lively swing with a mirror, one row that comes back, and
    one that turns. Each took a calculation of its own. `some_livelier_motions_stay_too` would add all
    starts near a swing.
    """
    return (
        _staying.one_lively_swing_stays()
        and _staying.some_motions_without_a_mirror_stay()
        and _staying.one_start_in_fractions_stays()
        and _staying.some_livelier_motions_stay_too()
        and sorry("open: whenever three stay together for ever, a finite calculation shows it")
    )


@theorem
def question_8_is_answered():
    """With a no to questions 5 to 7: one leaves with no speed to spare, or swings out for ever."""
    return (
        sorry("open: whenever one leaves with no speed to spare, a finite calculation shows it")
    ) and sorry("open: whenever one swings out farther for ever, a finite calculation shows it")


@theorem
def every_exact_start_has_an_answer():
    """The goal. Each start ends at one leaf of the tree, as each question is yes or no."""
    return (
        an_answer_is_never_wrong()
        and questions_1_to_4_are_always_answered()
        and question_5_is_answered()
        and a_yes_to_question_6_is_found()
        and a_yes_to_question_7_is_found()
        and question_8_is_answered()
    )
