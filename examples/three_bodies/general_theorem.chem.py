"""The general theorem: what one method can say of any three bodies, from any exact start.

Take any three masses above 0, any places apart from each other, and any velocities, in up to three
directions, as exact fractions. Take any strength of gravity, and any size d at which two bodies
hit. `what_happens_to` of `any_start.chem.py` is the method. Then:

1. **By any time, an answer.** For every start and every time T it ends, and what it says is true:
   two hit, one leaves, all part, they stay, or all are still together at T.
2. **Above zero energy, for ever.** If the energy is above 0 it ends with no T at all. It says which
   one leaves for good, or that all three part, or that two hit. If it is also asked whether two
   hit later, it still ends, unless those two part with exactly no speed to spare.
3. **Whenever it can be seen.** At any energy it ends with no T if two ever hit, or if one leaves
   with speed to spare and leaves two that are bound.
4. **What is left.** With no T, and energy of 0 or below, it goes on for ever only if no two ever
   hit and no one leaves with speed to spare. Then, for energy below 0 and by a theorem of Chazy,
   the three stay within some size, or one leaves with exactly no speed to spare, or one swings out
   farther and farther and comes back each time (a different body may go out on each trip). At an
   energy of exactly 0 it is shown that the size grows without bound and that no one leaves with
   speed to spare. That then all three part, and all speeds tend to 0, is a textbook fact for
   energy 0 (Marchal and Saari 1976, Pollard 1967, Chazy 1922), cited as quoted in arXiv:2310.06360
   and arXiv:2002.06153. The originals were **not read** here. It is a `sorry` of its own in
   `fact_what_is_left` (`what_is_left_at_zero_energy`). `stay` finds some of the first kind.

So the fate of every start is either given, or is one of the kinds in 4. **Whether a method can tell
those apart from a start is open**, and not only here (note 5). That is the one place
where this theorem stops.

    uv run chemlean --sorries examples/three_bodies/general_theorem.chem.py

lists every step that is not shown, each with a `sorry` of its own, also in the programs that this
one builds on. They are of three kinds, and each `sorry` says which:

- **textbook**: a known theorem that the prover has no words for (limits, Chazy, Picard and
  Lindelof, Marchal and Saari).
- **open**: nobody is known to know it. `what_is_left_is_open`, and some of `fact_*`.
- **in words**: an argument that was read and not checked, and is not a textbook fact. Each
  theorem here that has such a step says so, in a `sorry` that starts with "in words".

The theorems of other files that these rest on are called, so that what they rest on shows too.
How the theorems of `for_ever_parting` join to each other is checked by `joined` where its top
says so. The joins in this file are `and`, between theorems about different motions or about
numbers: they say that both are true, and the docstring says what each is used for.
"""

from chemlean import *

_parting = use("for_ever_parting")
_settled = use("settled_by_proof")
_sooner = use("tree_escapes_sooner")
_after = use("for_ever_after")
_escapes = use("for_ever_escapes")
_someone = use("fact_someone_leaves")
_returns = use("fact_the_pair_returns")
_left = use("fact_what_is_left")
_loner = use("the_loner_is_found")
_logic = use("the_method_ends_by_logic")


# --- 1. By any time, an answer. ---


@theorem
def what_is_final_is_true():
    """`part` and `leaves`, with and without `final`, last for ever, in every case.

    - `part`: `distances_that_outrun_gravity_grow_for_ever`. All distances grow, so none is hit.
    - `leaves`, two bound: `the_sooner_tests_last`. The leaver keeps w, and the two stay within A.
    - `leaves`, two loose: `a_leaver_outruns_a_loose_pair_for_ever`. The one fact that it takes as
      true at every moment and that does not come from gravity, r r' <= z u, follows from what it
      keeps, by `the_invariants_give_r_r_prime_at_most_z_u` (three theorems below it).
    - `leaves` and final: `a_pair_with_this_much_spin_is_never_d_apart`.

    The last three hold until the two hit. In the last one they never do. All of them hold only for
    as long as the motion goes on, which is until two hit (`only_a_collision_can_end_the_motion`).
    """
    return (
        _after.only_a_collision_can_end_the_motion()
        and _parting.distances_that_outrun_gravity_grow_for_ever()
        and _sooner.the_sooner_tests_last()
        and _parting.the_energy_that_the_leaver_leaves_the_pair_is_at_most_B()
        and _parting.the_pair_moves_at_most_as_fast_as_the_energy_allows()
        and _parting.the_cover_outgrows_the_pair()
        and _parting.the_invariants_give_r_r_prime_at_most_z_u()
        and _parting.a_leaver_that_outruns_the_cover_gains_on_it()
        and _parting.a_leaver_outruns_a_loose_pair_for_ever()
        and _parting.the_leaver_pulls_the_two_of_the_pair_almost_alike()
        and _parting.the_spin_and_energy_of_the_pair_settle()
        and _parting.the_square_of_r_r_is_what_is_said()
        and _parting.a_pair_with_this_much_spin_is_never_d_apart()
    )


@theorem
def by_any_time_there_is_an_answer():
    """For every exact start and time T the method ends, and what it says is true.

    `settled_by_proof.every_start_is_settled` is this for A, B, and C. `any_start.what_happens_to`
    walks with `_walk`, which takes the same steps as `settled_by._settle` (the function
    `settled_by._advance`, with the same horizon, close, and count), stops at the same hits, and
    asks at the same moments: after every 4th step, and at T. What it asks there besides
    `leaves_sooner` can only end the walk with `part`, or `leaves` that is final, which are true for
    ever (`what_is_final_is_true`), or, with `first`, with who leaves and not final, which says only
    what `leaves_sooner` shows. If it says nothing, the walk goes on. So no step, no moment of
    asking, and no hit differs. After a hit at T0 < T the one answer for T is a hit
    (`after_a_hit_the_answer_for_a_later_time_is_a_hit`), a case split on the five answers.

    What is left is read, and is the `sorry` here: that `_walk` has the loop of `_settle`. They are
    two functions with the same lines, as `settled_by.chem.py` is not edited by the author of
    this step. `any_start.chem.py` has a check on starts (`the_walk_ends_where_settled_by_does`).
    It is not a proof.
    """
    return (
        _settled.every_start_is_settled()
        and what_is_final_is_true()
        and _logic.after_a_hit_the_answer_for_a_later_time_is_a_hit()
        and sorry(
            "in words: `any_start._walk` is the loop of `settled_by._settle` (the same `_advance`,"
            " horizon, and moments of asking), so `any_start.what_happens_to` stops at the same"
            " hits and at the same time as the method of `settled_by_proof`, and what else it asks"
            " can only end it with an answer that is true for ever. Read: the two loops are two"
            " pieces of code with the same lines, and not one function. A check on starts is in"
            " `any_start.the_walk_ends_where_settled_by_does`, which is not a proof"
        )
    )


# --- 2. Above zero energy, for ever. ---


@theorem
def above_zero_energy_someone_leaves():
    """With E > 0 and no hit, the motion is one of three kinds. Each has a body with speed to spare.

    1. All three distances grow as a speed above 0 times the time.
    2. One leaves with a speed above 0, and the other two stay within some size of each other.
    3. One leaves with a speed above 0, and the other two part with a speed that tends to 0.

    The size of the three grows at least as fast as time: I'' is T + E for I, the sum of
    n_ij r_ij^2 / 2 over pairs, and T is at least 0. So I'' is at least E, which is shown here from
    I'' = 2 T - U and E = T - U.

    The facts of the three kinds are what `fact_someone_leaves` shows, in the form that is used
    here: one of the three tests says yes at some time. The one textbook fact that it rests on
    is `each_place_is_a_speed_times_time`, with a `sorry` of its own.
    """
    moving, pull, energy = (unknown(x, "kg m^2 s^-2") for x in ("T", "U", "E"))
    with given(moving >= 0, pull >= 0, energy > 0, energy == moving - pull):
        grows = show(2 * moving - pull >= energy)
    return grows and _someone.a_test_says_yes_some_day()


@theorem
def each_kind_of_leaving_is_found():
    """One test for each kind, and each says yes from some time on, if two do not hit before.

    1. `all_part`, by `three_that_part_are_found_some_day`.
    2. `leaves_sooner`, as it says yes wherever `least_speed` does, and that is found by
       `for_ever_escapes.a_clean_escape_is_found_by_the_faster_solver`. Here the two that stay
       are the nearest by far, so `loner` names the right one.
    3. `leaves_a_loose_pair`, by `a_leaver_of_a_loose_pair_is_found_some_day`. `loner` names it, as
       the two grow apart slower than time.

    They are strict inequalities with something to spare, so bounds that are tight enough show
    them: from the time that each theorem names, the test has room `room`, and bounds that are
    off by less than `room` say yes (`a_test_that_holds_with_room_is_said_by_bounds_that_are_tight_
    enough`). `enough_bits_keep_every_error_below_any_margin` gives bounds as tight as asked, after
    finitely many restarts.

    - `all_part`: `three_that_part_are_found_some_day`. From t = 8 C / b^3 the margin of the test
      is b / 2 - 4 C / (b^2 t), which is at least b / 4 from t = 16 C / b^3: bounds within b / 4.
    - `leaves_a_loose_pair`: `a_leaver_of_a_loose_pair_is_found_some_day`, with its e from the
      speed, and bounds within what its last line leaves: R'^2 - w^2 above e.
    - `loner`, kind 2: `loner_names_the_leaver_of_a_bound_pair`, from t = 3 (A + eps) / w, with
      eps the error of a length. Kind 3: `loner_names_the_leaver_of_a_loose_pair`, from
      t = 6 eps / v. So eps below (w t - 3 A) / 3 for kind 2, and below v t / 6 for kind 3.

    `for_ever_escapes.a_clean_escape_is_found_by_the_faster_solver` is called. It is about the
    solver of `three_body_ellipsoid`, which `any_start` uses by way of `settled_by`, and not the
    `fate` of `three_body_fates`. Its setting is this one: d is given, no two bodies come within
    d, and
    the motion goes on for ever. `any_start._walk` asks the test after every 4th step, which is
    what its part 3 needs (`a_try_comes_within_four_steps`), and has no limit on digits unless
    a `budget` is given. The two joins that it leaves to the caller are by hand, here:
    (1) that the bounds of the solver are the `w` of its part 4, read in the code as in
    `settled_by_proof`; (2) that the motion exists for ever, which is
    `settled_by_proof.a_motion_goes_on_while_it_stays_apart`, from `fact_the_motion_goes_on`.
    That kind 2 says yes for `leaves_sooner` is what it shows. Joined by reading: the facts that
    the `loner` theorems are given (R at least w t, the pair within A, the triangle inequality
    for d, and for kind 3 the pair within v t / 6) are those of the kinds, from
    `fact_someone_leaves`; and `loner` of the code asks what
    the formula says (`the_loner_is_found.chem.py`, at its top).
    """
    return (
        _escapes.a_clean_escape_is_found_by_the_faster_solver()
        and _parting.three_that_part_are_found_some_day()
        and _parting.a_leaver_of_a_loose_pair_is_found_some_day()
        and _sooner.the_old_test_says_yes_only_where_the_new_one_does()
        and _settled.enough_bits_keep_every_error_below_any_margin()
        and _loner.loner_names_the_leaver_of_a_bound_pair()
        and _loner.loner_names_the_leaver_of_a_loose_pair()
        and _loner.a_test_that_holds_with_room_is_said_by_bounds_that_are_tight_enough()
    )


@theorem
def a_later_hit_is_decided_too():
    """Once one has left two that are bound, it is found whether they ever come within d.

    The proof has no limits. The tree and the cases are at the top of `fact_the_pair_returns`,
    which has no `sorry`. From any time t on, h and c (the energy and the spin of the pair for each
    unit of its mass) stay within k_h and k_c of what they are at t, and those shrink as the leaver
    goes, by `the_spin_and_energy_settle_both_ways`. A late moment t is then in one of three cases,
    and there is no tie, as a number is below a bound or it is not:

    - B: the value P_t(d) is below -Delta_t. `never_this_near` says yes some day, and the two never
      come within d. Below is the first of the two parts of this case for the last orbit: with a e
      the distance from q to the middle, and q = a (1 - e), the test at d is h (d - q) (d - Q) 2 < 0
      with Q = a (1 + e), for d below q and h below 0.
    - N: P_t(d) is not below it, and P_t(d1) is small, d1 = 1.001 d. Then r < 1.002 d now.
    - F: P_t(d1) is not small. Then it is not small for any later s, and r is at most d2 = 1.002 d
      within a time that can be worked out.

    In N and F the pair is shown to come within 1.002 d. The steps see a distance of at most
    1.003 d for sure, and so a hit is said (`a_step_that_is_passed_never_came_within_1003_
    thousandths`). Not 1.01 d: a step may pass over 1.009 d in its middle, and be right, and A is
    said only for a distance within 1.01 d at the end of a step.

    Joined by hand, from the top of `fact_the_pair_returns`: that the unknowns of its small theorems
    are the same numbers as in `for_ever_parting`; that `never_this_near` computes the test of
    `the_test_says_yes_when_the_value_at_d_is_below_minus_delta`, with p = c - k_c and
    q' = h + k_h, for the reaches A of `every_hold`, the third of which does not depend on where
    the pair is in its turn (`the_length_from_the_energy_passes_in_the_end`), so A is one number for
    all later moments, at least g / |h| by `the_pair_stays_bound_by_g_over_A`; that h and c are
    those of the pair with the push of `for_ever_parting`, |f| <= 2 G m3 A / L^3; the three cases
    of the moment t, and that the run gets there with errors below d / 2000 (`settled_by_proof`,
    for enough bits).
    """
    level, d = unknown("-h", "m^2 s^-2", above=0), unknown("d", "m", above=0)
    q, far = unknown("q", "m"), unknown("Q", "m")
    hold, square = level * (q + far), 2 * level * q * far  # g and c^2, from the two ends
    with given(q > d, far >= q):
        nearer = show(-2 * level * d**2 + 2 * hold * d < square, using=[(q - d) * (far - d) > 0])
    return (
        nearer
        and _parting.what_a_far_leaver_can_still_do_is_as_small_as_asked()
        and _parting.the_length_from_the_energy_passes_in_the_end()
        and _returns.the_pair_that_stays_is_decided_in_the_end()
    )


@theorem
def above_zero_energy_the_method_ends():
    """E > 0: with `first` it ends for every start. Without, for all but kind 3 of those above.

    The tree of the argument is in `the_method_ends_by_logic.chem.py`. The claims about motion are
    the theorems below, and the rest is a case split that is checked there: a hit, or kind 1, 2,
    or 3 of `above_zero_energy_someone_leaves`. A hit ends it, kind 1 ends it, kind 2 ends it
    (final, or a hit, by `a_later_hit_is_decided_too`), and kind 3 names who leaves. So with
    `first` it ends, and without it ends unless it is kind 3: the two part with exactly no speed
    to spare, and no sample shows that they never turn back.

    Joined by reading, and listed: that "ends" of each premise of the case split is the same
    `D`; that samples come as late as asked (`few_steps_pass_any_time`), and so one is after the
    time that each kind names.
    """
    return (
        above_zero_energy_someone_leaves()
        and each_kind_of_leaving_is_found()
        and a_later_hit_is_decided_too()
        and by_any_time_there_is_an_answer()
        and _settled.few_steps_pass_any_time()
        and _logic.trying_longer_and_longer_passes_any_time()
        and _logic.a_time_that_is_tried_is_above_any_time()
        and _logic.the_answer_for_a_time_after_a_found_kind_is_final_or_a_hit()
        and _logic.a_kind_that_is_found_ends_it()
    )


# --- 3 and 4. Any energy, and what is left. ---


@theorem
def a_hit_or_a_leaver_with_speed_to_spare_is_always_found():
    """At any energy, for a leaver of two that are bound. It is the same as above, with no use of E.

    The logic is `the_method_ends_by_logic.a_hit_or_a_leaver_of_a_bound_pair_ends_it_at_any_energy`,
    with its control. The claims about motion that it takes as premises are: a hit at some time is
    seen (`by_any_time_there_is_an_answer`, whose answer after a hit is a hit), and a leaver of two
    that are bound is found, and whether they hit later is decided
    (`each_kind_of_leaving_is_found` and `a_later_hit_is_decided_too`). That the two cases are
    those that the title says is the statement, and not a claim that they cover every start.
    """
    return (
        by_any_time_there_is_an_answer()
        and each_kind_of_leaving_is_found()
        and a_later_hit_is_decided_too()
        and _settled.few_steps_pass_any_time()
        and _logic.a_hit_or_a_leaver_of_a_bound_pair_ends_it_at_any_energy()
    )


@theorem
def what_goes_on_for_ever_is_one_of_three_kinds():
    """No hit, and no one leaves with speed to spare. Then, for E < 0, it is one of these:

    1. They stay within some size for ever.
    2. One leaves, and its speed tends to 0. It is the same body from some time on.
    3. One goes out farther than any size, and comes back below some size each time. It need not
       be the same body each trip: between two trips any of the three can go out next (this is
       oscillatory motion, in the words of Chazy; the Sitnikov problem is one example of it).

    For E = 0 what is shown is that the size grows without bound and that no one leaves with speed
    to spare. That all three then part, and all speeds tend to 0, is a textbook fact at E = 0
    (Marchal and Saari 1976, Pollard 1967, Chazy 1922), cited as quoted in arXiv:2310.06360 and
    arXiv:2002.06153, and the originals were not read. It is still a `sorry`, in
    `fact_what_is_left.what_is_left_at_zero_energy`. The three kinds below 0 rest on one `sorry`
    there, `a_falling_number_with_a_floor_has_an_infimum` (completeness of the real numbers). The
    step that the far body cannot change is shown, by `a_near_pair_stays_near_after_any_number_of_
    steps`.
    """
    return _left.what_goes_on_for_ever_is_one_of_three_kinds()


@theorem
def what_is_left_is_open():
    """Can a method tell these kinds apart, for each exact start? Nobody is known to know.

    For the first kind, some starts are settled: those that `stay` finds, and those of
    `for_ever_staying`, `for_ever_fence`, and `for_ever_fence_named`.
    """
    return sorry(
        "open: a finite calculation that tells, for every exact start with energy of 0 or below,"
        " whether the three stay within some size, or one leaves with no speed to spare, or one"
        " swings out for ever"
    )


# --- The theorem. ---


@theorem
def the_general_theorem():
    """Parts 1 to 4 of the top of this file. It does not need `what_is_left_is_open`."""
    return (
        by_any_time_there_is_an_answer()
        and above_zero_energy_the_method_ends()
        and a_hit_or_a_leaver_with_speed_to_spare_is_always_found()
        and what_goes_on_for_ever_is_one_of_three_kinds()
    )
