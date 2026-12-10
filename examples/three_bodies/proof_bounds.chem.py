"""Why the bounds of a run hold the true motion. A part of `the_plan`.

The words are those of `_plan`, `_grow`, and `_series` in `three_body_fates`. Every proof is in
`lean/Bounds.lean`, and each theorem here names its own. Nothing is left open there.

Lean speaks of rules for exact whole numbers, and not of the file of Python. The rules were written
from its lines by hand, one for one. So to trust a run, read `_Factor`, `_dot`, `_first`, `_later`,
`_Pull`, and `_Run` beside the definitions in Lean, such as `dot_error`, `Worked`, and `Step`.
"""

from chemlean import *

_lean = use("proofs_in_lean")


def _shown(*names):
    """Whether Lean has accepted each of these theorems."""
    return all(_lean.holds_in_lean("Bounds.lean", name) for name in names)


# --- The method, in exact numbers. ---


@theorem
def an_arrow_over_its_cube_stays_bounded():
    """In complex time, with |change of q| <= d / 4: |q . q| >= 7/16 d^2, and the pull is <= 4.32 /
    d^2.

    Lean: `the_square_stays_away_from_zero`, where even the real part of q . q is that large, and
    `the_pull_stays_bounded`. They take q to have the length d at the start. For a longer one, use
    its own length as d, which only makes the bound smaller.
    """
    return _shown("the_square_stays_away_from_zero", "the_pull_stays_bounded")


@theorem
def the_motion_is_a_power_series_within_reach():
    """No arrow changes by more than d / 4 within `reach`, so the motion is analytic there.

    Lean: `a_motion_of_three_bodies_in_the_disc` shows that there is a motion in complex time, at
    all times smaller than R, if v r + a r^2 / 2 <= d / 4 for each pair and each r up to R. It has a
    derivative there, and no arrow changes by more than d / 4. `a_motion_has_the_series_of_newton`
    shows that its coefficients follow the rules that `_series` uses.
    """
    return an_arrow_over_its_cube_stays_bounded() and _shown(
        "a_motion_of_three_bodies_in_the_disc", "a_motion_has_the_series_of_newton"
    )


@theorem
def what_is_cut_off_is_small():
    """Coefficient k is at most (greatest change) / reach^k, so the rest of the series is tiny.

    Within a quarter of `reach`, the terms after `order` add up to at most change (1/4)^(order + 1)
    4/3. Lean: `a_rest_of_a_series_is_small`, for any function with a derivative in a disc.
    """
    return the_motion_is_a_power_series_within_reach() and _shown("a_rest_of_a_series_is_small")


@theorem
def the_pull_changes_slowly():
    """The pull q / |q|^3 changes by at most 2 / r^3 per unit of q, at distances from r up.

    Lean: `the_pull_has_a_derivative` and `the_pull_changes_by_at_most`. Every point on the straight
    way between the two arrows has to be at least r from 0, and not only its ends.
    """
    return _shown("the_pull_has_a_derivative", "the_pull_changes_by_at_most")


@theorem
def an_error_grows_no_faster():
    """U' <= V and V' <= s U give U <= U0 cosh(x) + V0 sinh(x) / sqrt(s), with x = sqrt(s) t.

    Lean: `drift_stays_below` is this rule, and `the_weighted_pull_is_bounded` is V' <= s U for
    bodies. `the_true_motion_stays_within` is all that `_grow` says: if the two motions would differ
    by at most 1/256 of each distance at the end of the step, then they never differed by more, so
    239/256 of each distance is left, and the rule holds for the whole step. It speaks of any true
    motion that lasts as long as the step. That there is one is `the_true_bodies_do_not_collide`.
    """
    return the_pull_changes_slowly() and _shown(
        "drift_stays_below", "the_weighted_pull_is_bounded", "the_true_motion_stays_within"
    )


@theorem
def cosh_and_sinh_are_below_their_stand_ins():
    """cosh x <= 1 + x^2/2 + x^4/23 and sinh x <= x (1 + x^2/6 + x^4/117) for x from 0 to 1.

    Lean: `cosh_is_below_its_stand_in` and `sinh_is_below_its_stand_in`.
    """
    return _shown("cosh_is_below_its_stand_in", "sinh_is_below_its_stand_in")


# --- The rounding, one function at a time. ---


@theorem
def floors_and_ceilings_are_counted():
    """`//` loses less than 1, and `_up` never gives less than the exact share.

    Lean: `rounding_down_loses_less_than_one`, `rounding_up_is_enough`, and `a_share_is_counted`:
    if x is within e of the truth, then x * top // bottom is within _up(e * top, bottom) + 1.
    """
    return _shown(
        "rounding_down_loses_less_than_one", "rounding_up_is_enough", "a_share_is_counted"
    )


@theorem
def roots_are_rounded_down():
    """`_root(n)` is the root of n, rounded down, for every whole number n from 0 up.

    Lean: `a_root_is_rounded_down` and `a_root_is_within_one`, about the loop of `_root`.
    """
    return _shown("a_root_is_rounded_down", "a_root_is_within_one")


@theorem
def dot_counts_its_errors():
    """`_dot`: the true sum of products is within twice the error that it gives.

    Each error has to be below 2^drop, which `_Factor.add` checks, and each size kept is more than
    the number over 2^drop, so at least 1. Lean: `a_size_is_enough` and `a_dot_is_counted`.
    """
    return _shown("a_size_is_enough", "a_dot_is_counted")


@theorem
def first_counts_its_errors():
    """`_first`: 1 / length^3 is within its error for every square within its own.

    The least of those squares has to be above 0, which `_first` checks. Lean:
    `the_first_is_counted`.
    """
    return roots_are_rounded_down() and _shown("the_first_is_counted")


@theorem
def later_counts_its_errors():
    """`_later`: the same for each later coefficient of 1 / length^3.

    Lean: `the_rule_of_the_cube` shows 2 k s_0 w_k = sum of (-3 (k - j) - 2 j) s_(k - j) w_j from
    w^2 s^3 = 1, and `the_later_are_counted` bounds the error of the rounded sum.
    """
    return floors_and_ceilings_are_counted() and _shown(
        "the_rule_of_the_cube", "the_later_are_counted"
    )


@theorem
def a_pull_counts_its_errors():
    """`_Pull.next`: if the parts of an arrow are within their errors, so are those of the pull.

    Lean: `one_pull_is_counted`, for every coefficient up to the one that is asked for.
    """
    return (
        dot_counts_its_errors()
        and first_counts_its_errors()
        and later_counts_its_errors()
        and _shown("taking_it_down_is_counted", "one_pull_is_counted")
    )


@theorem
def every_coefficient_counts_its_error():
    """`_series`: each coefficient of each place and speed is within its error, up to `order`.

    Lean: `every_coefficient_is_counted`. Its `Worked` has the lines of `_series` as equations, with
    the checks that stop the run.
    """
    return a_pull_counts_its_errors() and _shown("every_coefficient_is_counted")


@theorem
def the_plan_rounds_the_safe_way():
    """`_plan`: distances are rounded down, speeds and pulls up, and so `reach` comes out short.

    Lean: `a_distance_is_rounded_down`, `a_pull_is_rounded_up`, and `the_reach_is_short_enough`.
    """
    return roots_are_rounded_down() and _shown(
        "a_distance_is_rounded_down", "a_pull_is_rounded_up", "the_reach_is_short_enough"
    )


@theorem
def the_growth_rounds_the_safe_way():
    """`_grow`: the stiffness, `even`, `odd`, and the new bounds are rounded up, and so is the gap.

    Lean: `a_stiffness_is_rounded_up`, `the_growth_is_rounded_up`, `a_lightness_is_enough`, and
    `the_gap_is_small`.
    """
    return _shown(
        "a_stiffness_is_rounded_up",
        "the_growth_is_rounded_up",
        "a_lightness_is_enough",
        "the_gap_is_small",
    )


@theorem
def the_end_of_a_step_is_counted():
    """`step`: what is cut off and what is rounded are both in `place_errors` and `speed_errors`.

    `_together` then puts the errors of the three bodies together with their weights. Lean:
    `the_end_of_a_step_is_counted`, `a_weight_is_enough`, and `errors_are_put_together`.
    """
    return what_is_cut_off_is_small() and _shown(
        "the_end_of_a_step_is_counted", "a_weight_is_enough", "errors_are_put_together"
    )


@theorem
def dropped_digits_are_counted():
    """The start, rounded down, and `_shorten`: each is off by less than 1 in each direction.

    Lean: `the_start_is_counted` and `shortening_is_counted`.
    """
    return _shown("the_start_is_counted", "shortening_is_counted")


@theorem
def the_bodies_are_given_with_enough_room():
    """`now`: each body is within the error that it is given with, if `off` and `slip` hold.

    Lean: `the_error_of_one_body_is_counted`. It is about the whole numbers. That `Quantity.bounded`
    keeps at least the error that it is given is a matter of Chemlean itself.
    """
    return _shown("the_error_of_one_body_is_counted")


# --- All of it. ---


@theorem
def the_true_bodies_do_not_collide():
    """From every start that the bounds allow, the true motion lasts to the end of the step.

    Lean: `the_true_motion_goes_on`. It assumes only what `_plan` and `_grow` check.
    """
    return the_plan_rounds_the_safe_way() and _shown("the_true_motion_goes_on")


@theorem
def one_step_holds():
    """If the true bodies are within `off` and `slip` before a step, then they are after it.

    Lean: `one_step_holds_the_true_motion`. It also shows that no two are ever in one place.
    """
    return (
        the_end_of_a_step_is_counted()
        and an_error_grows_no_faster()
        and cosh_and_sinh_are_below_their_stand_ins()
        and every_coefficient_counts_its_error()
        and the_plan_rounds_the_safe_way()
        and the_growth_rounds_the_safe_way()
        and _shown("one_step_holds_the_true_motion")
    )


@theorem
def units_do_not_matter():
    """The motion obeys the same law with the lengths and times that `_Run` measures in.

    Lean: `other_units_change_nothing`, with strengths G m time^2 / length^3, as in `pulls`.
    """
    return _shown("other_units_change_nothing")


@theorem
def the_bounds_hold():
    """After each step the true bodies are within `off` and `slip` of the numbers.

    Lean: `the_bounds_of_a_run_hold`. It takes any number of steps that pass the checks, where each
    starts from what the one before ends with, with or without `_shorten`. If the true bodies start
    within the first bounds, they have a motion up to the end of the last step, and every such
    motion is within the bounds after each step and has no collision. It assumes nothing else about
    the motion. That the Python follows `Step` in Lean is for a reader to check.
    """
    return (
        dropped_digits_are_counted()
        and the_bodies_are_given_with_enough_room()
        and units_do_not_matter()
        and one_step_holds()
        and the_true_bodies_do_not_collide()
        and _shown("the_bounds_hold_after_every_step", "the_bounds_of_a_run_hold")
    )
