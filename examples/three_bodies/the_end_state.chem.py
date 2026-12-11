"""The end state of the open question: do three bodies with E < 0 and no hit stay together for ever?

This file says, as exactly as the rest of the folder lets it, **what a proof would have to show**,
and builds the tree of claims down to it. Every leaf is proved, refuted, or open with a name. It
proves no new start to stay, and it does not answer the question.

**The claim.** A start x0 is exact: masses, places, and velocities in fractions, with the centre at
rest. r12, r13, r23 are the three distances at time t, and E the energy, W = -E.

    STAY(x0):     E < 0,  and there is an S such that for all t >= 0:   r12, r13, r23 <= S
    NOHIT(x0, d): for all t >= 0:   r12, r13, r23 >= d

STAY is Lagrange stability. NOHIT is the side condition, and it is a claim of the same kind: a
"for all t", which no run of finite length can show, and one run can refute. With NOHIT the motion
lasts for all t (`only_a_collision_can_end_the_motion` in `for_ever_after`). The question as the
folder asks it, for the 195 starts that are left (`any_start_map.py`), is STAY and NOHIT with
d = 1/1000 m. Both together say that the start is in a closed, bounded set of states with no hit
that the motion never leaves (`staying_is_to_be_in_a_bounded_set_that_is_never_left` of
`what_staying_needs`). E < 0 is needed (`general_theorem`, `fact_what_is_left`).

**The reduction, already proved.** Beyond the explicit size S1 of `fact_what_is_left` one body is
far, at R from the middle of the other two, and on each trip beyond S1 it turns back (R' = 0) or
goes out for ever (`a_far_body_goes_out_or_turns_back`). Call the n-th such turn "turn n", and
E_pair(n) the energy of the pair that the far body left, there. Given E < 0 and NOHIT:

    STAY  <=>  every trip beyond S1 ends in a turn, and
               there is an e > 0 such that for all n:   E_pair(n) >= E + e

From left to right take e = B / (4 S) (`at_a_turn_the_pair_keeps_back`). From right to left, at each
turn the far body is within B / e of the pair (`a_pair_that_keeps_back_holds_the_third`), and R is
largest at a turn. B = G m_far (m1 + m2), the least of the three. Here it is
`staying_is_the_margin_at_every_turn`, which calls those theorems; they are joined by reading, as
their docstrings say. Which body is far may change from trip to trip.

**The tree.** A proof of the margin for all n is an induction over the turns, with a set J of
states (not the J of `what_staying_needs`, which is a rate of the size):

```text
STAY(x0) and NOHIT(x0, d)                                    the end state
|- E < 0                                                     exact, at the start
|- STAY <=> margin at every turn                             proved, `staying_is_the_margin_...`
`- margin at every turn  <=  A and B and C                   proved, `the_three_leaves_give_...`
   |- A  x0 is in J                                          a finite exact check, once J is named
   |- B  y in J  =>  the motion from y reaches its next      OPEN for every start without a
   |     turn beyond S1 (or never passes S1 again), and      symmetry: `leaf_b_the_step_from_
   |     is in J there                                       turn_to_turn`, the one `sorry` here
   `- C  in J at a turn: E_pair >= E + e, and all three      a condition on J; for a set given by
         distances >= d                                      inequalities, a question about them
```

The second part of C gives NOHIT. If J is a set {j >= e} for a number j of the state, B in the
form "a trip never lowers j" and C in the form "E_pair - E >= j at a turn" give the margin e at
every turn by plain induction. That is `the_three_leaves_give_the_margin_at_every_turn`, and the
prover checks it.

**What J has to be like.** `what_j_has_to_be` collects the reasons, all shown elsewhere:

- *Made of whole motions.* The motion keeps volume (Liouville). So a closed, bounded set with no
  hit, which is the closure of its inside and is never left, is never entered either: its edge is
  made of whole motions (`no_wall_is_crossed_one_way_only`). So no J can be a funnel, with the
  motion going inward across its edge, and no check that boxes are carried inside boxes can show B.
  The same holds for the turns: a j that no trip lowers, on a bounded J, does not change at all for
  almost every motion in J, as the trips keep volume too (joined by reading). So J is made of level
  sets of a number that the motion keeps, or it is a surface of whole motions with no inside.
- *Not energy and spin.* Energy, momentum, and spin are the kept numbers known for every start. In
  two or three directions, with E < 0, they reach states of every size from each start
  (`energy_and_spin_wall_in_no_start`; one step in words). So J needs a number that they are not.
- *What is left.* A number that is kept on a region round x0, such as the action of a KAM torus, or
  a surface of motions that x0 lies on exactly. KAM gives such surfaces on a set of starts of
  positive volume for two light bodies and a heavy one (textbook, not shown here). For an exact x0
  that is on no symmetry, nobody knows how to show A: x0 would have to lie on such a surface
  exactly, and finitely many digits never show that (`a_reading_of_one_start_is_a_reading_of_those_
  near_it` in `tree_what_is_left`, and notes 5 and 7).

**Where the leaves are closed.** `FAMILIES` names the theorem of each leaf:

```text
family                               J                               A           B         C
mirror with spin, E below the floor  the mirror, the pair's spin,    exact test  proved    proved
                                     and E below the floor: kept
mirror with spin, E in the window    inside a closed curve of the    see below   Moser     proved
                                     map from nearest to nearest                 (textbook)
Lagrange triangle or Euler line,     the shape, turned and           exact test  proved    proved
  with spin and e < 0                stretched as one
no symmetry: the 195                 none known                      -           OPEN      -
```

The first and third close all three leaves for each start in them. The second closes them for one
named start, and up to a textbook step for those that `for_ever_fence` fences, with no named
distance. None of the 195 has a symmetry that `kept_by` finds, so none is in a family.

**The 195 starts.** `needs()` reads [`what_staying_needs.csv`](data/what_staying_needs.csv) for
which claim each needs, and [`any_start_longer.csv`](data/any_start_longer.csv) for what the runs of
two hours found. The `settled` column of the first was written before the last runs ended, so it
is not read. The sub-claims:

- *one energy* (Hill keeps a pair, `tree_who_can_leave`): the far body is the same on every trip. C
  is `at_a_turn_the_pair_keeps_back` for that one pair.
- *one energy, of any pair*: no pair is kept. B has to hold across a change of the far body too, and
  C for each of the three pairs.
- *three spins*: A holds now. Each pair has a spin above the bound below which it can let a third
  go far, by `spin_holds` (recorded in the table, not checked again here). C is
  `a_pair_that_lets_the_third_go_far_has_little_spin`. B asks that each pair keep its spin above the
  bound, by a fixed amount, at every turn. A pair's spin is not kept, only the sum of all three.

A start that a run found to *leave* refutes STAY. One that *hit* refutes NOHIT with d = 1/1000 m.
Both rest on the textbook steps that `general_theorem` lists. The rest are open, at B.

**What a reader has to check.** That the theorems named in `FAMILIES` say what the table says: they
are checked to exist, and those of the first and third family are called, but the joins are by
reading. That the tree above is the logic of the three theorems at its nodes.
"""

import ast
import csv
import textwrap
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from chemlean import *

_HERE = Path(__file__).resolve().parent
_rests = use("what_staying_rests_on")
_needs = use("what_staying_needs")
_left = use("fact_what_is_left")
_mirrors = use("tree_mirrors")
_shapes = use("tree_shapes_that_stay")

_joule = "kg m^2 s^-2"


# --- 1. The reduction: staying is one margin at every turn. ---


@theorem
def staying_is_the_margin_at_every_turn():
    """Given E < 0 and no hit: STAY exactly if each trip beyond S1 ends in a turn, with E_pair(n) >=
    E + e at each turn n for one e > 0.

    Joined by reading. `staying_is_to_be_in_a_bounded_set_that_is_never_left` says what staying is.
    `the_far_body_is_pulled_between_two_bounds_beyond_an_explicit_size` and
    `a_far_body_goes_out_or_turns_back` say that beyond S1 a trip turns or goes out, and R is
    largest at the turn. `at_a_turn_the_pair_keeps_back` gives the margin B / (4 S) if they stay,
    and `a_pair_that_keeps_back_holds_the_third` the size B / e from a margin e. Nothing is proved
    again here.
    """
    return (
        _needs.staying_is_to_be_in_a_bounded_set_that_is_never_left()
        and _left.the_far_body_is_pulled_between_two_bounds_beyond_an_explicit_size()
        and _left.a_far_body_goes_out_or_turns_back()
        and _rests.a_far_third_leaves_the_pair_with_nearly_all()
        and _rests.a_pair_that_keeps_back_holds_the_third()
        and _rests.at_a_turn_the_pair_keeps_back()
    )


# --- 2. The three leaves give the margin at every turn. ---

_e = unknown("e", _joule, above=0)
_lost = unknown("W = -E", _joule, above=0)
_j = unknown("j at turn n", _joule)
_j0 = unknown("j at the start", _joule)
_rise = unknown("what a trip adds to j", _joule)
_pair = unknown("E of the pair at turn n", _joule)


@theorem
def a_number_that_no_trip_lowers_holds_at_every_turn():
    """A and B: if j >= e at the start, and no trip lowers j, then j >= e at every turn.

    A is the `given`. B is `each`: what a trip adds is at least 0. That is assumed of every trip,
    and it is exactly what is open for the 195 starts.
    """
    with given(_j0 >= _e):
        return repeats(
            [(_j, _j + _rise)],
            start=[(_j, _j0)],
            keeps=[_j >= _e],
            new=[_rise],
            each=[_rise >= 0 * _rise],
        )


@theorem
def leaf_c_gives_the_margin():
    """C: if j >= e at a turn, and the pair keeps back j (E_pair - E >= j), E_pair >= E + e."""
    with given(_j >= _e, _pair + _lost >= _j):
        return show(_pair >= _e - _lost)


@theorem
def the_three_leaves_give_the_margin_at_every_turn():
    """A, B, and C give E_pair(n) >= E + e at every turn n, by induction over the turns.

    Joined by reading: the j of the first theorem at turn n is the j of the second.
    """
    return a_number_that_no_trip_lowers_holds_at_every_turn() and leaf_c_gives_the_margin()


# --- 3. What J has to be like. ---


@theorem
def what_j_has_to_be():
    """J is made of whole motions, and is not made of energy and spin alone.

    `no_wall_is_crossed_one_way_only`: a bounded set with no hit that is never left is never
    entered, so its edge is whole motions. `energy_and_spin_wall_in_no_start`: in two or three
    directions with E < 0, energy and spin hold no start. `a_bounded_number_cannot_keep_rising`: a
    j that stays bounded cannot rise by a fixed amount on every trip, the same fact seen from j.
    """
    return (
        _rests.no_wall_is_crossed_one_way_only()
        and _rests.energy_and_spin_wall_in_no_start()
        and _needs.a_bounded_number_cannot_keep_rising()
    )


# --- 4. The open leaf. ---


@theorem
def leaf_b_the_step_from_turn_to_turn():
    """B, for an exact start with E < 0 that has no symmetry: a set J, given by finitely many exact
    numbers, with x0 in J, such that from each state of J the motion reaches its next turn beyond
    S1 (or never passes S1 again) and is in J there, and C holds on J.

    What is missing is not a calculation but a kind of object. J has to be made of whole motions,
    so it needs a kept number other than energy, momentum, and spin, on a region round x0, or a
    surface of motions that x0 is exactly on. Neither is known for any start of the 195, and none is
    known for any box of starts in two or three directions (Herman's question, note 7).
    """
    return sorry(
        "open: for an exact start with E < 0 and no symmetry, a set J of states given by finite"
        " exact data, with the start in J, that the motion carries from each turn beyond S1 to the"
        " next, and on which the pair that the far body left keeps back a fixed e > 0 and no two"
        " come within d. Liouville forces its edge to be whole motions"
    )


# --- 5. The end state. ---


@theorem
def the_end_state():
    """STAY and NOHIT for an exact start with E < 0 and no symmetry: the reduction, the induction,
    what J has to be, and the open leaf B."""
    return (
        staying_is_the_margin_at_every_turn()
        and the_three_leaves_give_the_margin_at_every_turn()
        and what_j_has_to_be()
        and leaf_b_the_step_from_turn_to_turn()
    )


# --- 6. The families where all three leaves are closed. ---


@dataclass(frozen=True)
class Leaves:
    """One family: what J is, and the theorems for A, B, and C, as (file, theorem)."""

    family: str
    j: str
    a: tuple[tuple[str, str], ...]
    b: tuple[tuple[str, str], ...]
    c: tuple[tuple[str, str], ...]
    closed: str


FAMILIES = (
    Leaves(
        "mirror with spin, E below the floor",
        "the half turn, the spin L of the pair, and E < e: kept numbers and a kept symmetry",
        (("tree_what_is_left.chem.py", "walk"),),
        (
            ("for_ever_after.chem.py", "the_mirror_stays"),
            ("tree_mirrors.chem.py", "the_spin_of_the_pair_stays_the_same"),
            ("tree_who_can_leave.chem.py", "the_energy_stays_the_same"),
        ),
        (
            ("tree_mirrors.chem.py", "the_pair_stays_between_these"),
            ("tree_mirrors.chem.py", "below_the_floor_the_third_stays_within_this"),
            ("tree_mirrors.chem.py", "below_the_floor_they_stay_together"),
        ),
        "closed for every exact start in it",
    ),
    Leaves(
        "mirror with spin, E in the window",
        "the inside of a closed curve of the map from nearest to nearest",
        (
            ("for_ever_fence_named.chem.py", "the_start_is_inside"),
            ("for_ever_fence.chem.py", "a_third_near_the_middle_never_leaves"),
        ),
        (
            ("for_ever_fence_named.chem.py", "an_almost_closed_curve_has_a_true_one_near"),
            ("for_ever_fence.chem.py", "a_twist_makes_fences"),
        ),
        (("for_ever_fence_named.chem.py", "one_start_never_parts"),),
        "closed for one named start; for four mass ratios only near a point, with no distance;"
        " open for other ratios",
    ),
    Leaves(
        "Lagrange triangle or Euler line, with spin and e < 0",
        "the shape, turned and stretched as one, with its own kept energy e and spin h",
        (
            ("tree_shapes_that_stay.chem.py", "only_these_two_shapes_can_stay"),
            ("tree_shapes_that_stay.chem.py", "an_exact_start_gets_its_answer"),
        ),
        (
            ("tree_shapes_that_stay.chem.py", "the_shape_stays"),
            ("tree_shapes_that_stay.chem.py", "the_spin_stays_and_the_size_obeys_its_law"),
            ("tree_shapes_that_stay.chem.py", "the_energy_of_the_size_stays"),
        ),
        (("tree_shapes_that_stay.chem.py", "the_size_stays_between_the_roots_of_its_energy"),),
        "closed for every exact start in it",
    ),
)


@theorem
def a_mirror_below_its_floor_closes_b_and_c():
    """B and C of the first family, called. A is the exact test S5 of `tree_what_is_left`."""
    return (
        _mirrors.the_spin_of_the_pair_stays_the_same()
        and _mirrors.below_the_floor_they_stay_together()
    )


@theorem
def a_shape_that_stays_closes_b_and_c():
    """B and C of the third family, called, and a start of each shape for which A holds."""
    return (
        _shapes.the_shape_stays()
        and _shapes.the_spin_stays_and_the_size_obeys_its_law()
        and _shapes.the_energy_of_the_size_stays()
        and _shapes.the_size_stays_between_the_roots_of_its_energy()
        and _shapes.the_equilateral_start_with_spin_and_too_little_energy_stays_together()
        and _shapes.eulers_line_with_equal_masses_stays_together_and_has_a_ratio_of_1()
    )


@theorem
def every_leaf_names_a_theorem_that_exists():
    """Each (file, name) of `FAMILIES` is defined at the top of that file."""

    def defined(file, name):
        body = ast.parse((_HERE / file).read_text(encoding="utf-8")).body
        return any(isinstance(n, ast.FunctionDef) and n.name == name for n in body)

    named = [one for f in FAMILIES for leaf in (f.a, f.b, f.c) for one in leaf]
    return len(named) > 0 and all(defined(file, name) for file, name in named)


@theorem
def three_spins_close_leaf_c():
    """C for the starts that need three spins: a pair that keeps its spin holds the third."""
    return _rests.a_pair_that_lets_the_third_go_far_has_little_spin()


# --- 7. The 195 starts that are left. ---

SUB_CLAIMS = {
    "one energy": "J at the turns of the one body that can leave; C for one pair; B open",
    "one energy, of any pair": "J at the turns of whichever body is far; C for all three pairs;"
    " B open, also across a change of the far body",
    "three spins": "A holds now; C shown; B open: each pair keeps its spin above its bound",
}
ANSWERS = {
    "leaves": "refuted: one leaves, so STAY is false",
    "hit": "refuted: two come within 1/1000 m, so NOHIT is false for that d",
    "late": "open at B: two hours were not enough",
    "waiting": "open at B: the run had not ended",
}


@dataclass(frozen=True)
class Need:
    """One start that five minutes did not settle: what it needs, and what longer runs found."""

    number: int
    directions: int
    needs: str
    held: str
    symmetry: str
    answer: str


def needs():
    """The 195 starts, from the two tables in `data/`."""
    with (_HERE / "data" / "any_start_longer.csv").open(newline="") as file:
        answers = {row["number"]: row["answer"] for row in csv.DictReader(file)}
    with (_HERE / "data" / "what_staying_needs.csv").open(newline="") as file:
        return [
            Need(
                int(row["number"]),
                int(row["directions"]),
                row["what is left"],
                row["held by spin now"],
                row["symmetry"],
                answers[row["number"]],
            )
            for row in csv.DictReader(file)
        ]


@theorem
def each_start_that_is_left_needs_one_sub_claim():
    """All 195 starts have E < 0 and no symmetry, so no family holds them. Each needs one sub-claim,
    and those that need three spins have all three held now, which is their leaf A."""
    rows = needs()
    return (
        len(rows) == 195
        and len({one.number for one in rows}) == 195
        and all(one.symmetry == "none" for one in rows)
        and all(one.needs in SUB_CLAIMS and one.answer in ANSWERS for one in rows)
        and all(one.held == "0 1 2" for one in rows if one.needs == "three spins")
    )


def table():
    """For each sub-claim and each answer, how many starts, and which."""
    rows, lines = needs(), []
    for need, words in SUB_CLAIMS.items():
        some = [one for one in rows if one.needs == need]
        lines += textwrap.wrap(f"{need} ({len(some)}): {words}", 92, subsequent_indent="    ")
        for answer, fate in ANSWERS.items():
            numbers = [str(one.number) for one in some if one.answer == answer]
            if numbers:
                lines.append(f"  {fate}: {len(numbers)}")
                lines += textwrap.wrap(
                    " ".join(numbers), 92, initial_indent="    ", subsequent_indent="    "
                )
    counts = Counter(one.answer for one in rows)
    refuted, open_ = counts["leaves"] + counts["hit"], counts["late"] + counts["waiting"]
    lines.append(
        f"in all: {refuted} refuted ({counts['leaves']} leave, {counts['hit']} hit), {open_} open"
    )
    return "\n".join(lines)


# Prints:
#
#     mirror with spin, E below the floor: closed for every exact start in it
#     mirror with spin, E in the window: closed for one named start; for four mass ratios only
#         near a point, with no distance; open for other ratios
#     Lagrange triangle or Euler line, with spin and e < 0: closed for every exact start in it
#
#     one energy (7): J at the turns of the one body that can leave; C for one pair; B open
#       refuted: two come within 1/1000 m, so NOHIT is false for that d: 1
#         314
#       open at B: two hours were not enough: 3
#         341 376 1102
#       open at B: the run had not ended: 3
#         1544 1947 1987
#     one energy, of any pair (165): J at the turns of whichever body is far; C for all three
#         pairs; B open, also across a change of the far body
#       refuted: one leaves, so STAY is false: 63
#         35 61 68 199 263 299 318 403 415 421 431 443 473 479 524 551 626 660 680 689 798 862 909
#         992 1004 1144 1146 1152 1154 1171 1206 1209 1211 1278 1292 1307 1319 1334 1360 1377 1394
#         1400 1425 1426 1455 1460 1479 1489 1569 1619 1649 1664 1694 1710 1721 1725 1746 1777
#         1783 1806 1852 1903 1951
#       refuted: two come within 1/1000 m, so NOHIT is false for that d: 26
#         394 489 497 595 799 805 816 845 858 878 900 906 912 939 979 1086 1372 1481 1500 1558
#         1561 1620 1712 1720 1798 1862
#       open at B: two hours were not enough: 42
#         71 89 98 124 179 192 220 237 262 292 300 306 317 350 379 380 386 422 470 530 554 707 722
#         726 785 829 882 893 1059 1072 1098 1101 1129 1147 1149 1181 1185 1265 1288 1296 1320
#         1329
#       open at B: the run had not ended: 34
#         1390 1484 1502 1522 1532 1557 1564 1609 1614 1625 1639 1641 1652 1665 1739 1743 1749
#         1769 1772 1790 1799 1835 1867 1916 1917 1922 1925 1944 1949 1955 1965 1967 1991 1996
#     three spins (23): A holds now; C shown; B open: each pair keeps its spin above its bound
#       refuted: one leaves, so STAY is false: 8
#         280 599 963 1029 1238 1242 1252 1593
#       refuted: two come within 1/1000 m, so NOHIT is false for that d: 3
#         510 1880 1893
#       open at B: two hours were not enough: 8
#         100 101 460 646 663 837 1126 1306
#       open at B: the run had not ended: 4
#         1452 1492 1505 1680
#     in all: 101 refuted (71 leave, 30 hit), 94 open
@main
def show_the_end_state():
    """The families, and the sub-claim and fate of each start that is left."""
    for one in FAMILIES:
        print(textwrap.fill(f"{one.family}: {one.closed}", 92, subsequent_indent="    "))
    print()
    print(table())
