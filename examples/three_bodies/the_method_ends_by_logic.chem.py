"""What is plain logic in "the method ends", apart from what is a claim about motion.

A part of `general_theorem.chem.py`, for `above_zero_energy_the_method_ends` and
`a_hit_or_a_leaver_with_speed_to_spare_is_always_found`.

```text
TREE
the method with no time ends, at E > 0, or on a hit, or with a leaver of two that are bound
|- trying T = 1, 2, 4, ... reaches any time              `trying_longer_and_longer_passes_any_time`  shown
|- samples come as late as asked: `few_steps_pass_any_time` of `settled_by_proof`  shown there, and
|    a sample is every 4th step: in words, `_walk` of `any_start.chem.py` (a line of code, read)
|- a hit at some time is found: what is said of any T after it has one answer:
|    `after_a_hit_the_answer_for_a_later_time_is_a_hit`                    shown, a case split
|- the kinds, with a test that says yes from a time on, end the method:   `a_kind_that_is_found_ends_it`
|    shown, a case split. Its premises are theorems of other files (below).
`- every start is a hit, or a kind of leaving:           `above_zero_energy_someone_leaves`, a sorry
     of `fact_someone_leaves` (not here)
```

**What is logic, and what is motion.** The logic is the case splits below, which are checked by
going through every true-or-false assignment of the facts, and by the prover for the doubling. A
premise of a case split is a claim about motion. For each, the theorem that shows it:

- "an answer of `part` or `leaves` and `final` says that no two ever hit":
  `general_theorem.what_is_final_is_true` and `settled_by_proof.a_found_b_is_true`.
- "an answer `together` at T, or `leaves` that is not final at T, says that no two came within d
  before T": `settled_by_proof.a_found_c_is_true`. For the second it is what `_walk` of `any_start`
  is: it reaches T by steps that `_advance` took, and `_advance` returns a hit if there is one in a
  step. Nothing else ends it before T except an answer that is final.
- "a test that says yes from T_K on, and a sample at a time that is at least T_K": a time from the
  theorems `each_kind_of_leaving_is_found` shows, and a sample from `few_steps_pass_any_time`.

The joins are by reading: that the facts of each line are those of the theorem that is named.
"""

from itertools import product

from chemlean import *


def _everywhere(names, premises, conclusion):
    """Whether `conclusion` is true for every assignment of True and False that meets `premises`.

    A case split. `premises` and `conclusion` are functions of a dict from name to bool. It is
    also checked that some assignment meets the premises, so that nothing is shown from a clash.
    """
    cases = [
        dict(zip(names, values, strict=True))
        for values in product([False, True], repeat=len(names))
    ]
    meets = [case for case in cases if all(p(case) for p in premises)]
    return bool(meets) and all(conclusion(case) for case in meets)


def _implies(a, b):
    return (not a) or b


@theorem
def trying_longer_and_longer_passes_any_time():
    """T = 1, 2, 4, ... : after n tries, T is at least n + 1, so any time is passed.

    By induction on the number of doublings: T' = 2 T >= 2 (n + 1) >= n + 2 as n >= 0.
    So for a time T0, the try number n = T0 has T above T0.
    """
    tries, length = unknown("n"), unknown("T")
    return repeats(
        [(length, 2 * length), (tries, tries + 1)],
        start=[(length, 1), (tries, 0)],
        keeps=[length >= tries + 1, tries >= 0],
    )


@theorem
def a_time_that_is_tried_is_above_any_time():
    """If n >= T0 and T >= n + 1, then T > T0. The step from the doubling to a time that is asked."""
    wanted, tries, length = unknown("T0", "s"), unknown("n", "s"), unknown("T", "s")
    with given(tries >= wanted, length >= tries + quantity("1 s")):
        return show(length > wanted)


@theorem
def after_a_hit_the_answer_for_a_later_time_is_a_hit():
    """If two hit at T0 < T, the one answer that the method gives for T is a hit.

    The answer is one of five: hit, part, leaves and final, leaves and not final (T is over), and
    together. Each of the last four says that no two hit: for ever for the second and third, and
    before T for the fourth and fifth. A hit at T0 < T is a hit before T, and a hit at all.
    `hit` says that two hit. The case split goes through every assignment.
    """
    kinds = ("hit", "part", "leaves_final", "leaves_open", "together")
    names = (*kinds, "hit_before_T", "hit_ever")
    one_of_them = lambda c: sum(c[k] for k in kinds) == 1  # noqa: E731
    return _everywhere(
        names,
        [
            one_of_them,
            lambda c: _implies(c["hit"], c["hit_before_T"]),
            lambda c: _implies(c["part"] or c["leaves_final"], not c["hit_ever"]),
            lambda c: _implies(c["leaves_open"] or c["together"], not c["hit_before_T"]),
            lambda c: _implies(c["hit_before_T"], c["hit_ever"]),
            lambda c: c["hit_before_T"],  # Two hit at T0 < T.
        ],
        lambda c: c["hit"],
    )


@theorem
def the_answer_for_a_time_after_a_found_kind_is_final_or_a_hit():
    """If a test says yes from T_K on and T >= T_K, the answer for T is not `together`.

    The walk to T has a sample at T, and the test says yes there, unless an earlier sample or a hit
    ended it. So the answer is a final one or a hit, which `together` and `leaves_open` are not
    (`leaves_open` is also for `first`: who leaves, with no more asked).
    """
    names = (
        "kind_found",
        "late_enough",
        "asked_at_T",
        "yes_there",
        "hit",
        "final_stop",
        "together",
    )
    return _everywhere(
        names,
        [
            lambda c: _implies(c["kind_found"] and c["late_enough"], c["yes_there"]),
            lambda c: _implies(c["asked_at_T"] and c["yes_there"], c["final_stop"]),
            lambda c: c["asked_at_T"],  # `_walk` samples at the horizon.
            lambda c: c["kind_found"] and c["late_enough"],
            lambda c: _implies(c["hit"] or c["final_stop"], not c["together"]),
        ],
        lambda c: not c["together"],
    )


@theorem
def a_kind_that_is_found_ends_it():
    """With no T: a hit, or a kind that is found from T_K on, ends the method.

    It ends if some sample stops it. Samples come as late as asked (`few_steps_pass_any_time`), so
    there is one at or after T_K, where the test says yes. A hit ends it at the step that has the
    hit. The premises of the split are those two, and that every start of E > 0 is a hit or one of
    three kinds (a sorry of `fact_someone_leaves`). The three kinds are found by:

    1. `three_that_part_are_found_some_day`: it ends, `part`.
    2. `each_kind_of_leaving_is_found`, kind 2 with `a_later_hit_is_decided_too`: it ends, `leaves`
       and final, or it is a hit.
    3. `a_leaver_of_a_loose_pair_is_found_some_day`: it ends with `first`, `leaves` that is not
       final. Without `first` it may go on: the two part with no speed to spare, and no sample
       shows that they never turn back.

    "Ends" is `D`, "names the leaver" is `L`. With `first` the method ends if `D` or `L`.
    """
    names = ("hit", "k1", "k2", "k3", "D", "L")
    split = [
        lambda c: _implies(not c["hit"], c["k1"] or c["k2"] or c["k3"]),
        lambda c: _implies(c["hit"], c["D"]),
        lambda c: _implies(c["k1"], c["D"]),
        lambda c: _implies(c["k2"] and not c["hit"], c["D"]),
        lambda c: _implies(c["k3"] and not c["hit"], c["L"]),
    ]
    with_first = _everywhere(names, split, lambda c: c["D"] or c["L"])
    without = _everywhere(names, split, lambda c: c["D"] or c["k3"])
    # The control: if kind 3 is not in the list, the conclusion for `first` is refused.
    refused = not _everywhere(names, split[:-1], lambda c: c["D"] or c["L"])
    return with_first and without and refused


@theorem
def a_hit_or_a_leaver_of_a_bound_pair_ends_it_at_any_energy():
    """At any energy: a hit, or a leaver of two that are bound, ends the method.

    It is `a_kind_that_is_found_ends_it` with kind 2 as the only kind, and no use of E.
    The premises are the same, so what it needs is `each_kind_of_leaving_is_found` and
    `a_later_hit_is_decided_too`, and nothing about kinds 1 and 3.
    """
    names = ("hit", "k2", "D")
    split = [
        lambda c: _implies(c["hit"], c["D"]),
        lambda c: _implies(c["k2"] and not c["hit"], c["D"]),
    ]
    only = _everywhere(names, split, lambda c: _implies(c["hit"] or c["k2"], c["D"]))
    # The control: with no premise on kind 2 it does not follow.
    refused = not _everywhere(names, split[:1], lambda c: _implies(c["hit"] or c["k2"], c["D"]))
    return only and refused
