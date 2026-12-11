"""Three bodies, for ever: one theorem, split into lemmas.

**The theorem.** Take any exact start. Follow it with `three_body_ellipsoid`. Then:

1. `for_ever_step`: if the bounds hold the true motion before a step, they hold it after.
2. So they hold it after any number of steps. That is induction, with `repeats`.
3. `for_ever_time`: the steps reach every time, up to a collision if there is one.
4. `for_ever_after`: an answer that is given at some step is true at every later time.
5. `for_ever_cases`: every start gets an answer. **Nobody knows whether a method can do this.** The
   starts are split into kinds, and some kinds are settled.

Parts 1 to 4 say that an answer is never wrong, and that the run never gets stuck. Part 5 would
make it a method for every start. To see what is left:

    chemlean --sorries examples/three_bodies/for_ever.chem.py
"""

from chemlean import *

_step = use("for_ever_step")
_time = use("for_ever_time")
_after = use("for_ever_after")
_cases = use("for_ever_cases")
_stopping = use("proof_stopping")
_together = use("proof_together")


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


# --- Part 5: every start. `for_ever_cases` has the table of kinds, and says why it is complete. ---


@theorem
def starts_that_their_energy_or_their_line_settles():
    """Kinds 1 to 3: E above 0, E at 0, and all on one line with E below 0."""
    return (
        _cases.with_energy_to_spare_they_part()
        and _cases.with_no_energy_they_do_not_stay_together()
        and _cases.on_a_line_with_energy_below_zero_they_collide()
    )


@theorem
def a_start_from_which_one_leaves_gets_an_answer():
    """Kind 4: one body leaves with speed to spare.

    `every_clean_escape_is_found` is about the older solver, `three_body_fates`. The same for
    `three_body_ellipsoid` is not shown yet.
    """
    return the_run_never_gets_stuck() and _stopping.every_clean_escape_is_found()


@theorem
def a_start_from_which_all_stay_gets_an_answer():
    """Kinds 5 and 6. Those with a mirror, some spin, and little energy are settled."""
    return _together.stays_together_is_right() and sorry(
        "open: whenever three bodies stay together for ever, a finite calculation shows it"
    )


@theorem
def the_starts_in_between_get_an_answer():
    """Kinds 7 and 8: they leave with no speed to spare, or swing out farther for ever."""
    return sorry(
        "open: a finite calculation that tells these from their neighbours, which fare differently"
    )


@theorem
def every_exact_start_has_an_answer():
    """The goal."""
    return (
        an_answer_is_never_wrong()
        and starts_that_their_energy_or_their_line_settles()
        and a_start_from_which_one_leaves_gets_an_answer()
        and a_start_from_which_all_stay_gets_an_answer()
        and the_starts_in_between_get_an_answer()
    )
