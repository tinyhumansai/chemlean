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
   speed to spare. That then all three part, and all speeds tend to 0, is **not confirmed** as a
   textbook fact for energy 0: it is a `sorry` of its own in `fact_what_is_left`. `stay` finds
   some of the first kind.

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

    `settled_by_proof.every_start_is_settled` is this for A, B, and C. The method here takes the
    same steps, and stops at the same hits and at the same time. More tests are asked, and none of
    them can keep it from going on. Each is true for ever when it says yes, by the theorem before.
    That the two methods take the same steps is an argument in words, and is the `sorry` here.
    """
    return (
        _settled.every_start_is_settled()
        and what_is_final_is_true()
        and sorry(
            "in words: `any_start.what_happens_to` takes the same steps as the method of"
            " `settled_by_proof`, stops at the same hits and at the same time, and the tests that"
            " it asks besides can only say yes, which is true for ever (`what_is_final_is_true`),"
            " or nothing. Read, and not joined: the code of `any_start` is not checked against"
            " the theorems here"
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
       `for_ever_escapes.every_clean_escape_is_found`. Here the two that stay are the nearest by
       far, so `loner` names the right one.
    3. `leaves_a_loose_pair`, by `a_leaver_of_a_loose_pair_is_found_some_day`. `loner` names it, as
       the two grow apart slower than time.

    They are strict inequalities with something to spare, so tight enough bounds show them. And
    the bounds get as tight as asked at any one time, by `enough_bits_keep_every_error_below...`.
    A run with too few bits stops for lack of them, and the next has more.

    `for_ever_escapes.every_clean_escape_is_found` is called, so that what it rests on shows here:
    a `sorry` of its own, and one of `for_ever_rules`. The step "so `loner` names the right one" is
    an argument in words, and is the `sorry` below.
    """
    return (
        _escapes.every_clean_escape_is_found()
        and _parting.three_that_part_are_found_some_day()
        and _parting.a_leaver_of_a_loose_pair_is_found_some_day()
        and _sooner.the_old_test_says_yes_only_where_the_new_one_does()
        and _settled.enough_bits_keep_every_error_below_any_margin()
        and sorry(
            "in words: for kind 2 the two that stay are the nearest pair by far, and for kind 3 the"
            " two grow apart slower than time, so `loner` names the leaver; and the tests are"
            " strict inequalities with something to spare, so bounds that are tight enough show"
            " them. Read, and not joined"
        )
    )


@theorem
def a_later_hit_is_decided_too():
    """Once one has left two that are bound, it is found whether they ever come within d.

    Their energy h and spin c tend to two numbers, by `what_a_far_leaver_can_still_do...`, with
    h < 0 in the end. So their nearest point of each turn tends to a distance q. The checks of
    `never_this_near` can be made with a length A that stays bounded as the leaver goes, wherever
    the pair is in its turn: A = 5 G m1 m2 / (4 S), by
    `the_length_from_the_energy_passes_in_the_end`. So the loss G m3 A^2 / (w L^2) tends to 0.

    - If q > d, then 2 h d^2 + 2 g d < c^2 in the end, as d is nearer than the nearest. That is
      strict, so `never_this_near` says yes some day.
    - If q <= d, then in some turn they come within d (1 + 1/100), and the steps see it.

    So there is no tie: the margin of the hit takes it. Below is the first of the two, for the
    last orbit: with a e the distance from q to the middle, and q = a (1 - e), the test at d is
    h (d - q) (d - Q) 2 < 0 with Q = a (1 + e), for d below q and h below 0.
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

    In kind 3 two part with exactly no speed to spare. Then no moment shows that they never turn
    back. Who leaves is known there too. If two hit, that is seen at once, by 1. That is an
    argument in words, and is the `sorry` here.
    """
    return (
        above_zero_energy_someone_leaves()
        and each_kind_of_leaving_is_found()
        and a_later_hit_is_decided_too()
        and by_any_time_there_is_an_answer()
        and sorry(
            "in words: in kind 3 the test `leaves_a_loose_pair` says who leaves, but no later"
            " moment shows that the two never turn back, as they part with no speed to spare; and"
            " a hit of two is seen by the steps of `by_any_time_there_is_an_answer`. Read, and not"
            " joined"
        )
    )


# --- 3 and 4. Any energy, and what is left. ---


@theorem
def a_hit_or_a_leaver_with_speed_to_spare_is_always_found():
    """At any energy, for a leaver of two that are bound. It is the same as above, with no use of E.

    A hit comes at some time. Take a T after it in `by_any_time_there_is_an_answer`. That
    "a hit comes at some time, or the leaver is found" covers every start is an argument in words,
    and is the `sorry` here.
    """
    return (
        by_any_time_there_is_an_answer()
        and each_kind_of_leaving_is_found()
        and a_later_hit_is_decided_too()
        and sorry(
            "in words: if two ever hit, it is at some time T0, and the answer for a T after it says"
            " so; if one leaves with speed to spare and leaves two that are bound, the tests are"
            " found some day by `each_kind_of_leaving_is_found` and `a_later_hit_is_decided_too`."
            " That these two cases leave no start out is read, and not joined"
        )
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
    to spare. That all three then part, and all speeds tend to 0, is **not confirmed** as a
    textbook fact at E = 0, and is the `sorry` of `fact_what_is_left.what_is_left_at_zero_energy`,
    with its own words. The three kinds below 0 rest on `the_real_line` there, a textbook fact
    about real numbers, and on nothing else that is not shown.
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
