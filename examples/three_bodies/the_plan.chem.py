"""A method that decides what becomes of three bodies: what is shown, and what is left.

The goal is a method that takes any exact start and says for certain whether the three stay
together. Nobody knows whether one exists. This program splits the goal into parts, and those into
steps. `chemlean --sorries the_plan.chem.py` lists every step that is still missing, and what waits
for it.

A step is closed in one of two ways only. Chemlean computes it, if it speaks of finitely many cases
or of a range that bounds can cover. Or Lean has checked a proof of it (`proofs_in_lean`). Trying a
few cases does not close a step that speaks of all of them.
"""

from chemlean import *

_leaving = use("proof_leaving")
_together = use("proof_together")
_bounds = use("proof_bounds")
_stopping = use("proof_stopping")


@theorem
def every_answer_is_right():
    """Whenever `fate` gives a verdict other than "undecided", it is true of the start."""
    return (
        _bounds.the_bounds_hold()
        and _leaving.thrown_out_is_right()
        and _leaving.flies_apart_is_right()
        and _together.stays_together_is_right()
    )


@theorem
def every_escape_with_speed_to_spare_gets_an_answer():
    """And it needs no luck: no limit but time stands between such a start and its answer."""
    return _stopping.every_clean_escape_is_found() and _stopping.a_limited_run_ends()


@theorem
def ordinary_motions_that_stay_can_be_certified():
    """The large gap. Most calm systems have no mirror, and no test here can settle them."""
    return (
        _together.some_livelier_motions_stay_too()
        and _together.some_motions_without_a_mirror_stay()
    )


@theorem
def every_exact_start_has_an_answer():
    """The goal. `notes/5-is-there-a-method-for-every-start.md` says why it may be impossible."""
    return (
        every_answer_is_right()
        and every_escape_with_speed_to_spare_gets_an_answer()
        and ordinary_motions_that_stay_can_be_certified()
        and sorry("open: a test for every start that stays, and one for each rare kind of motion")
    )
