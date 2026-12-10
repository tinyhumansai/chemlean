"""Why the bounds of a run hold the true motion. A part of `the_plan`.

The words are those of `_plan`, `_grow`, and `_series` in `three_body_fates`.
"""

from chemlean import *

_fates = use("three_body_fates")
_lean = use("proofs_in_lean")


@theorem
def an_arrow_over_its_cube_stays_bounded():
    """In complex time, with |change of q| <= d / 4: |q . q| >= 7/16 d^2, and the pull is <= 4.32 / d^2."""
    return sorry("|q . q| >= (1 - 1/2 - 1/16) d^2 for complex changes of at most d / 4")


@theorem
def the_motion_is_a_power_series_within_reach():
    """No arrow changes by more than d / 4 within `reach`, so the motion is analytic there."""
    return an_arrow_over_its_cube_stays_bounded() and sorry(
        "v t + a t^2 / 2 <= d / 4 up to `reach` keeps each arrow within d / 4 of its start"
    )


@theorem
def what_is_cut_off_is_small():
    """Coefficient k is at most (greatest change) / reach^k, so the rest of the series is tiny."""
    return the_motion_is_a_power_series_within_reach() and sorry(
        "the terms after `order` add up to at most change (1/4)^(order + 1) 4/3"
    )


@theorem
def the_pull_changes_slowly():
    """The pull q / |q|^3 changes by at most 2 / r^3 for each unit of q, at distances of r or more."""
    return sorry("the derivative of q / |q|^3 has size 2 / |q|^3, along q")


@theorem
def an_error_grows_no_faster():
    """U' <= V and V' <= s U give U <= U0 cosh(x) + V0 sinh(x) / sqrt(s), with x = sqrt(s) t."""
    return the_pull_changes_slowly() and sorry("compare with the solution of u'' = s u")


@theorem
def cosh_and_sinh_are_below_their_stand_ins():
    """cosh x <= 1 + x^2/2 + x^4/23 and sinh x <= x (1 + x^2/6 + x^4/117) for x from 0 to 1."""
    return sorry(
        "the rest of each series is below the difference between 23 and 24, or 117 and 120"
    )


@theorem
def every_rounding_is_counted():
    """Each whole-number division in a step adds at least what it loses to the error."""
    return sorry("one proof for each of `_dot`, `_first`, `_later`, `_series`, and `_shorten`")


@theorem
def the_bounds_hold():
    """After each step the true bodies are within `off` and `slip` of the numbers."""
    return (
        what_is_cut_off_is_small()
        and an_error_grows_no_faster()
        and cosh_and_sinh_are_below_their_stand_ins()
        and every_rounding_is_counted()
    )
