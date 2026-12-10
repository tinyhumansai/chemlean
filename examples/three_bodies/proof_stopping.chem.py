"""Which fates are always found, and how long that takes. A part of `the_plan`.

H is the energy of the pair alone, r its distance, and R the distance of the third body from its
centre. A *clean escape* is a motion in which R goes to infinity, R' goes to a limit v > 0, r stays
bounded, and no two bodies ever collide. `notes/2-every-escape-is-found.md` has the proof by hand,
and says where Lean has taken its place.

Lean speaks of exact numbers and of rules, and not of the files of Python. Where a claim is about
the program, its docstring says which rules the program has to follow. That it follows them is a
step of its own, `the_program_follows_the_rules`.
"""

from math import isqrt as _isqrt

from chemlean import *

_lean = use("proofs_in_lean")
_bounds = use("proof_bounds")
_fates = use("three_body_fates")


# --- A body that leaves passes the test in the end. ---


@theorem
def the_pair_ends_up_bound():
    """In a clean escape H has a limit, and the limit is below 0.

    Lean: `the_pair_ends_up_bound`. It starts from Newton's law (`Motion`) and the three limits that
    define the escape (`Escape`), in any number of directions. It also says what the limit is:
    E - n v^2 / 2, with E the energy of all three and n = m3 (m1 + m2) / (m1 + m2 + m3).
    """
    return _lean.holds_in_lean("Stopping.lean", "the_pair_ends_up_bound")


@theorem
def the_test_holds_from_some_time_on():
    """In a clean escape the test with A = R / 8 holds at every late enough time, with room to
    spare.

    Lean: `the_test_holds_from_some_time_on`, from the same start. One number above 0 is the room in
    each inequality of `least_speed`, at every time from some T on. `the_leaver_stands_out` adds
    that r is then also less than half of the two other sides, which is what `loner` asks.
    """
    return (
        the_pair_ends_up_bound()
        and _lean.holds_in_lean("Stopping.lean", "the_test_holds_from_some_time_on")
        and _lean.holds_in_lean("Stopping.lean", "the_leaver_stands_out")
    )


@theorem
def tight_bounds_pass_the_test():
    """If a strict inequality holds for the true motion all through a closed stretch of time, it is
    also found from bounds, if they are tight enough and little is rounded.

    Lean: `a_strict_test_passes_on_tight_bounds`. It is about any formula made of sums, products,
    one over a number, and roots, worked out with the bounds of `balls.py`. Each inequality of
    `least_speed` is one, as one can read there. One tightness serves for the whole stretch. It
    needs a rounding as small as we like, and `digits` stops at 3000
    (`three_thousand_digits_can_be_too_few`).
    """
    return _lean.holds_in_lean("StoppingBounds.lean", "a_strict_test_passes_on_tight_bounds")


# --- More bits reach any time. ---


@theorem
def steps_are_neither_short_nor_long():
    """On a closed stretch of time without collisions, `reach` is never below some length above 0.
    While some pair stays within a fixed distance, it is never above another.

    Lean: `steps_have_a_least_length` and `steps_have_a_greatest_length`. The first also holds for
    every followed motion that is close enough to the true one. A step is a quarter of `reach`, less
    what is cut from its digits, which goes to 0 as the bits grow.
    """
    return _lean.holds_in_lean(
        "StoppingDigits.lean", "steps_have_a_least_length"
    ) and _lean.holds_in_lean("StoppingDigits.lean", "steps_have_a_greatest_length")


@theorem
def the_new_error_of_a_step_vanishes():
    """What a step adds to the error goes to 0 as its bits b grow: it is at most C / 2^(b / 2), with
    C the same for every b.

    Lean: `the_new_error_of_a_step_vanishes`. It starts from the rules by which `_dot`, `_later`,
    and `_series` get the error of each coefficient from those before (`ErrorRules`). It takes the
    largest error over the bodies and directions, and lets sizes be rounded up by a fixed share.
    """
    return _lean.holds_in_lean("StoppingDigits.lean", "the_new_error_of_a_step_vanishes")


@theorem
def errors_vanish_over_many_steps():
    """If each step multiplies the error by at most B and adds one that vanishes as the bits grow,
    then the error after any fixed number of steps vanishes too.

    Lean: `errors_vanish`. The rule is needed only as long as the error is small.
    """
    return _lean.holds_in_lean("StoppingDigits.lean", "errors_vanish")


@theorem
def the_program_follows_the_rules():
    """The rules that the three theorems above start from are true of `_Run`, for enough bits.

    From some number of bits on, they have to hold for every larger one. Coefficient k of a place, a
    speed, a squared distance, and a pull has to be at most a constant times 4^-k, which
    `proof_bounds` has to show. The rest is to read the code beside the rules in Lean.
    """
    return _bounds.what_is_cut_off_is_small() and sorry(
        "`_dot`, `_first`, `_later`, `_series`, and `_shorten` add no more than `ErrorRules` says, "
        "and each check that raises `_Lost` passes for enough bits, if distances have a floor"
    )


@theorem
def more_bits_reach_any_time():
    """If nothing collides before a time, some number of bits takes a run to it, as tight as we
    like.

    Lean: `enough_bits_reach_a_late_try` joins the steps above. A run with enough bits gets to a
    step whose number is a multiple of 8, at most 8 steps after any time T. The error is as small as
    we like, there and before. It starts from the least and greatest length of a step and from the
    growth of the error, which is what the steps above show.
    """
    return (
        steps_are_neither_short_nor_long()
        and the_new_error_of_a_step_vanishes()
        and errors_vanish_over_many_steps()
        and the_program_follows_the_rules()
        and _lean.holds_in_lean("StoppingDigits.lean", "enough_bits_reach_a_late_try")
    )


@theorem
def every_run_of_an_escape_ends():
    """While a pair stays within a fixed distance, no run with a fixed number of bits goes on for
    ever. So if it finds nothing, the next one gets more bits.

    Lean: `every_run_ends`. Each step adds at least one last bit to `off`, as `_together` is at
    least 1, and the check in `_grow` gives up the run when `off` is too large for the closest pair.
    """
    return _lean.holds_in_lean("StoppingDigits.lean", "every_run_ends")


# --- What that means for `fate`. ---

_TINY = exact(1) / 10**3100


def _root_below(x):
    """A fraction below the square root of x, by at most 10^-3205."""
    return exact(_isqrt(x.numerator * 10**6410 // x.denominator)) / 10**3205


def _loose_pair():
    """Three bodies of mass 1, with G = 1: a pair that is barely bound, and a slow third far away.

    The two are sqrt(2) m apart and pass each other at sqrt(2) a, at right angles to the line
    between them. So H = a^2 / 2 - 1 / sqrt(2), and a is chosen to make that about -10^-3100. Also
    given are H and the energy of all three, both a little too high.
    """
    m, speed, kg = quantity("1 m"), quantity("1 m/s"), quantity("1 kg")
    half = _root_below(exact(1) / 2)
    a = _root_below(2 * (half - _TINY))
    pair = a**2 / 2 - half
    far, slow = exact(10) ** 3102, exact(8) / 10**1551
    bodies = [
        _fates.body(kg, [side * m / 2, side * m / 2], [-side * a * speed / 2, side * a * speed / 2])
        for side in (-1, 1)
    ]
    bodies.append(_fates.body(kg, [far * m, 0 * m], [slow * speed, 0 * speed]))
    # The energy of all three is less than this by the pull of the third.
    return bodies, pair, (pair + slow**2 / 3) * kg * speed**2


@theorem
def three_thousand_digits_can_be_too_few():
    """`fate` works out the energy and its test with at most 3000 digits, however many bits it has.
    So it cannot see every escape.

    Here H is about -10^-3100, and so is the energy. The test holds for the exact start. The proof
    uses an energy that is a little too high, which makes the test harder to pass. With the energy
    worked out to 3000 digits, as `fate` does, the test fails, and even the sign of the energy stays
    open.
    """
    bodies, pair, above = _loose_pair()
    strength = quantity("1 m^3 kg^-1 s^-2")
    with digits(3000):
        seen = _fates.energy(bodies, strength)
        return (
            -exact("1.01") * _TINY < pair < -exact("0.99") * _TINY
            and above < 0 * above
            and seen.least < 0 < seen.most
            and _fates.least_speed(bodies, strength, 2, above) is not None
            and _fates.least_speed(bodies, strength, 2, seen) is None
        )


@theorem
def every_clean_escape_is_found():
    """With `steps=None` and `most_bits=None`, `fate` answers every clean escape after finitely many
    steps, unless 3000 digits are too few for its test.

    It says "thrown out", or "flies apart" if E is above 0, which is also true. Enough bits bring a
    run to a try at which the test holds with room to spare, and no run before that goes on for
    ever. The test needs more than 3000 digits only if the energy of the pair, or what is left over
    in another inequality, is some 10^3000 times smaller than the numbers it is the difference of
    (`three_thousand_digits_can_be_too_few`). On a line the claim is empty, as the pair collides.
    """
    return (
        the_test_holds_from_some_time_on()
        and tight_bounds_pass_the_test()
        and more_bits_reach_any_time()
        and every_run_of_an_escape_ends()
    )


@theorem
def a_distance_has_a_floor():
    """In n steps no distance falls below (7/8)^n of the least one at the start, or grows past
    (9/8)^n of the greatest, and no speed passes a limit that the start and n set.

    Lean: `distances_have_a_floor` and `speeds_have_a_ceiling`. A step changes a distance by at most
    1/16 of it, and what is rounded after a step has to be at most 1/16 more.
    """
    return _lean.holds_in_lean(
        "StoppingDigits.lean", "distances_have_a_floor"
    ) and _lean.holds_in_lean("StoppingDigits.lean", "speeds_have_a_ceiling")


@theorem
def a_limited_run_ends():
    """With a limit on the steps, `fate` starts over finitely often, even without `most_bits`.

    The floor and the limits hold for every number of bits at once. So one C and one B do for all
    runs of n steps, the errors vanish as the bits grow, and some run gets through its n steps.
    """
    return (
        a_distance_has_a_floor()
        and the_new_error_of_a_step_vanishes()
        and errors_vanish_over_many_steps()
        and the_program_follows_the_rules()
    )


@theorem
def a_step_costs_a_third_of_a_bit():
    """Moving on by a step multiplies the error by at most 2^0.307.

    The error is W = sqrt(s) U + V, with U and V the bounds `off` and `slip`, and s the stiffness
    that `_grow` works out, before and after the step. Lean: `a_step_costs_a_third_of_a_bit`, for
    any masses, distances, and speeds, with the formulas of `_grow` and a step that `_plan` allows.
    It leaves out what `_grow` and `_plan` round, and what the step adds afresh.
    `the_worst_shares_cost_a_third_of_a_bit` is the inequality of `notes/3-what-it-costs.md`, over
    all shares p and r from 0 to 1.
    """
    return _lean.holds_in_lean(
        "StoppingStep.lean", "a_step_costs_a_third_of_a_bit"
    ) and _lean.holds_in_lean("StoppingStep.lean", "the_worst_shares_cost_a_third_of_a_bit")


# --- The starts that are left over, in a plane or in space. ---


@theorem
def every_motion_is_of_a_known_kind():
    """Without a collision and with E below 0, a motion is a clean escape, or bounded, or a slow
    escape (R' goes to 0), or it swings out for ever: further each time, and always back.
    """
    return sorry(
        "known: Chazy (1922), as stated in Guardia, Martin, Paradela, Seara, arXiv:2207.14351"
    )


@theorem
def collisions_are_rare():
    """In a plane or in space, the starts that lead to a collision have no volume."""
    return sorry(
        "known: Saari (1971, 1973); Fleischer and Knauf, arXiv:1802.08564, theorem 2.5, for any "
        "number of bodies in 2 or more directions"
    )


@theorem
def starts_without_energy_are_rare():
    """The starts with E = 0 have no volume."""
    return sorry("known, and short: E = 0 fixes the size of the speeds once all else is chosen")


@theorem
def slow_escapes_are_rare():
    """The starts from which a body leaves a bound pair with R' going to 0 have no volume."""
    return sorry(
        "known in part: they form a smooth surface in three special cases (McGehee, 1973, "
        "doi:10.1016/0022-0396(73)90077-6); we have opened no proof for all masses"
    )


@theorem
def swinging_out_for_ever_is_rare():
    """The starts whose motion swings out for ever have no volume."""
    return sorry(
        "open: a conjecture that Alekseev ascribed to Kolmogorov; see arXiv:2207.14351, question "
        "1.2, and Gorodetski and Kaloshin, arXiv:2610.25750"
    )


@theorem
def unfinished_fates_are_rare():
    """In a plane or in space, the starts that are neither clean escapes, nor bounded, nor with
    E > 0 have no volume.

    On a line this is false: there every start leads to a collision (Saari, 1973). Only
    `swinging_out_for_ever_is_rare` is known to be an open question.
    """
    return (
        every_motion_is_of_a_known_kind()
        and collisions_are_rare()
        and starts_without_energy_are_rare()
        and slow_escapes_are_rare()
        and swinging_out_for_ever_is_rare()
    )
