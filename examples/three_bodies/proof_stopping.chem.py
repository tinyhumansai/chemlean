"""Which fates are always found, and how long that takes. A part of `the_plan`.

H is the energy of the pair alone, and a *clean escape* is one in which R goes to infinity with speed
left over, r stays bounded, and nothing collides. `notes/2-every-escape-is-found.md` has the proof by
hand that these steps follow.
"""

from chemlean import *

_fates = use("three_body_fates")
_lean = use("proofs_in_lean")


@theorem
def the_pair_ends_up_bound():
    """In a clean escape H has a limit, and the limit is below 0."""
    return sorry("if the limit of H were 0 or more, r would grow without end")


@theorem
def the_test_holds_from_some_time_on():
    """In a clean escape the test with A = R / 8 holds at every late enough time, with room to spare."""
    return the_pair_ends_up_bound() and sorry("each of its inequalities has a strict limit")


@theorem
def more_bits_reach_any_time():
    """If nothing collides before a time, some number of bits takes a run to it, as tight as we like."""
    return sorry("the new error of a step is at most C b 2^-b, with C the same for every b")


@theorem
def every_clean_escape_is_found():
    """With no limit on steps and bits, `fate` says "thrown out" after finitely many steps."""
    return the_test_holds_from_some_time_on() and more_bits_reach_any_time()


@theorem
def a_limited_run_ends():
    """With a limit on the steps, `fate` starts over only finitely often, even without `most_bits`."""
    return sorry("a distance shrinks by at most 1/16 in a step, so closeness has a floor")


@theorem
def a_step_costs_a_third_of_a_bit():
    """Moving on by a step multiplies the error by at most 2^0.307."""
    return sorry("the bound of `notes/3-what-it-costs.md`, over all shares p and r from 0 to 1")


@theorem
def unfinished_fates_are_rare():
    """The starts that are neither clean escapes, nor bounded, nor with E > 0 have no volume."""
    return sorry(
        "open: escapes with no speed left over, motions that swing out for ever, collisions"
    )
