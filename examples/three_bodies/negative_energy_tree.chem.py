"""Three bodies with E < 0: every final motion, and what a finite certificate can decide, as a tree.

A start x0 is exact: masses, places, and velocities in fractions, with the centre at rest. E is
its energy, W = -E > 0, and d the distance at which two bodies hit. The question for every such
start is: **what happens in the end, and which answers can a finite calculation prove?** The two
claims of `the_end_state` are the yes side of it:

    STAY(x0):     there is an S such that for all t >= 0:   r12, r13, r23 <= S
    NOHIT(x0, d): for all t >= 0:   r12, r13, r23 >= d

This file breaks the question into a tree, down to leaves. Each leaf is **proved** (the prover
checked it, here or in the file named), **refuted** (with a named start), **assumed** (a textbook
theorem, with its source), or a **sorry** with a precise statement. `LEAVES` holds them, and
`--sorries` lists the open ones. New proofs are marked "here".

```text
Q  E < 0, d > 0: what is the final motion, and what does a finite certificate decide?
|- 1  What E < 0 gives at every moment
|  |- 1.1 1/r12 + 1/r13 + 1/r23 >= W / (G mu): some pair is always near     proved here
|  |- 1.2 the nearest pair is within rho0 = G P / W                         proved
|  `- 1.3 if all three are at least D apart, D <= G P / W: they never all
|         part, so no final motion of the kinds H, HP, or P                 proved here
|- 2  The final motions with no hit: HE, PE, OS, or B
|  `- 2.1 with no hit and no one leaving with speed to spare: B, PE, or OS  proved, up to a
|                                                                            textbook step
|- 3  Collisions, and the spin
|  |- 3.1 spin not 0: never a triple collision (Sundman)                   proved, joined by hand
|  |- 3.2 spin 0 rules out a triple collision                             refuted: at rest on a
|  |                                                                         triangle
|  |- 3.3 a mirror with spin 0 has two that meet                           proved
|  `- 3.4 on a line two always meet                                        proved
|- 4  The "no" side: a finite witness that STAY and NOHIT fail
|  |- 4.1 a hit that the bounds show is a hit (within 1.01 d)              proved
|  |- 4.2 a found escape passes every size                                 proved
|  |- 4.3 a found escape keeps a speed above 0, and R >= R0 + u t: it is
|  |       HE, and never PE or OS                                          proved here
|  `- 4.4 every hit and every HE is found after finitely many steps        proved, up to textbook
|                                                                           steps
|- 5  The "yes" side: bounded for ever
|  |- 5.1 STAY <=> the pair keeps back a margin at every turn              proved, joined by
|  |                                                                         reading
|  |- 5.2 A, B, and C hold the far body within B / e at every turn         proved here: one
|  |                                                                         induction on another
|  |- 5.3 B: a set J that the motion carries from turn to turn             SORRY: open without a
|  |                                                                         symmetry
|  |- 5.4 J cannot be a funnel (Liouville)                                 assumed: Liouville
|  |- 5.5 energy and spin alone hold no start                              SORRY: one step in
|  |                                                                         words
|  |- 5.6 a bounded number cannot rise by a fixed amount on every trip     proved
|  |- 5.7 a reading of x0 is a reading of a box round it, and a torus has
|  |       no box                                                          assumed: a thin
|  |                                                                         surface has no volume
|  |- 5.8 families where A, B, and C are closed                            proved
|  `- 5.9 KAM: bounded motions of positive volume exist                    assumed: Arnold 1963
|- 6  PE and OS
|  |- 6.1 they exist with E < 0                                            assumed: Alekseev 1968
|  |- 6.2 no certificate of either side here settles one                   proved here
|  `- 6.3 a finite certificate of another kind for them                    SORRY: open
`- 7  The decision question
   |- 7.1 for a fixed S, "within S and no hit" that fails has a finite
   |       witness: it is co-semi-decidable                                proved, joined by
   |                                                                         reading
   |- 7.2 the certificates here settle exactly HE, hit, and B in a family  proved here
   `- 7.3 a finite yes for any other start                                 SORRY: Herman's
                                                                             question
```

**The final motions.** Chazy (1922) sorted the final motions of three bodies. With E < 0 the kinds
in which all three part (H, HP, P) are out, by 1.3. What is left is HE (one leaves with a speed
above 0, from a bound pair), PE (one leaves, and its speed tends to 0), OS (the size is not bounded,
but comes back below one size again and again), and B (bounded for ever), and a hit, which ends the
motion. 2.1 shows that list without Chazy, up to one fact about the real numbers
(`a_falling_number_with_a_floor_has_an_infimum`). We have not read Chazy.

**Which side has a witness.** STAY and NOHIT both say "for all t". So a "no" can be seen at a
finite time, and a "yes" never by a run alone. Branch 4 shows that a hit and an HE are each seen,
and that the escape test fires on HE only: a body that passes it keeps a speed above some u > 0 for
ever, and R grows at least like u t. A PE body slows to 0, and an OS body comes back, so neither
passes it (4.3). The yes side needs a set J (branch 5), and none is known without a symmetry.

**The decision question.** 7.2 checks the logic of the table below, from 4.1 to 5.8. For each
final motion it says which certificate of this folder can fire:

```text
final motion   hit witness   escape witness   J (yes)              settled
hit            fires (4.4)   -                -                    no
HE             -             fires (4.4)      -                    no
PE             -             never (4.3)      never (sound, 5.2)   never
OS             -             never (4.3)      never (sound, 5.2)   never
B              -             never (4.3)      in a family (5.8)    yes, in a family only
```

So the starts that these certificates settle are exactly the hits, the HE, and the B of the
symmetric families. Every other start is B, PE, or OS, and these three are told apart by nothing
here. 7.3 says why it is not only these certificates. A certificate that reads x0 to finitely many
digits says the same of a whole box round it (5.7). So a yes for a start with no exact fact would
show that a box of starts stays. By Poincare's recurrence each motion of such a box comes back near
where it started, so the set of motions that do (the non-wandering set) would contain a box.
Herman (1998) asked whether that set is nowhere dense, that is, contains no box. So such a yes
would answer his question with a no. Nobody knows the answer.

**The 2,000 starts.** `fates()` reads `data/any_start.csv` (five minutes each) and
`data/any_start_longer.csv` (two hours each for the 195 that were left). Of the 1,337 with E < 0,
none ends in "part", which is 1.3 seen in the data. Each "leaves" is the escape witness of 4.2 and
each "hit" that of 4.1, both final. The rest are open, at 5.3 or 6.3: B, PE, or OS, unknown which.

**What a reader has to check.** That the theorems named in `LEAVES` say what the tree says: those
in this file and in `fact_what_is_left` and `what_staying_needs` are called, the others are checked
to exist. The joins between them are by reading, as in the files they come from.
"""

import ast
import csv
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from chemlean import *

_HERE = Path(__file__).resolve().parent
_left = use("fact_what_is_left")
_needs = use("what_staying_needs")

_joule = "kg m^2 s^-2"


# --- 1. What E < 0 gives at every moment. ---

_g = unknown("G", "m^3 kg^-1 s^-2", above=0)
_lost = unknown("W", _joule, above=0)
_p, _q, _s = (unknown(n, "kg^2", above=0) for n in ("m1 m2", "m1 m3", "m2 m3"))
_mu = unknown("mu", "kg^2", above=0)
_r12, _r13, _r23 = (unknown(n, "m", above=0) for n in ("r12", "r13", "r23"))
_least = unknown("D", "m", above=0)
_pull = _g * (_p / _r12 + _q / _r13 + _s / _r23)


@theorem
def some_pair_is_always_near():
    """1.1. With W <= U, 1/r12 + 1/r13 + 1/r23 >= W / (G mu), mu the largest product of two masses.

    U = G (m1 m2 / r12 + m1 m3 / r13 + m2 m3 / r23) is the pull, and W = U - T <= U as the motion
    T is at least 0 (`a_negative_energy_is_at_most_the_pull` of `fact_what_is_left`). E is kept, so
    this holds at every moment. The sum of the inverse distances has a floor above 0: some distance
    is at most 3 G mu / W, at all times.
    """
    with given(_p <= _mu, _q <= _mu, _s <= _mu, _lost <= _pull):
        return show(
            1 / _r12 + 1 / _r13 + 1 / _r23 >= _lost / (_g * _mu),
            using=[_p / _r12 <= _mu / _r12, _q / _r13 <= _mu / _r13, _s / _r23 <= _mu / _r23],
        )


@theorem
def the_three_never_all_part():
    """1.3. If all three distances are at least D, then D W <= G P, with P = m1 m2 + m1 m3 + m2 m3.

    In H, HP, and P all three distances grow without bound. Then at some moment all three are above
    G P / W, which this rules out. So with E < 0 a final motion has a pair that stays near.
    """
    with given(_r12 >= _least, _r13 >= _least, _r23 >= _least, _lost <= _pull):
        return show(
            _least * _lost <= _g * (_p + _q + _s),
            using=[
                _p / _r12 <= _p / _least,
                _q / _r13 <= _q / _least,
                _s / _r23 <= _s / _least,
                _least * _lost <= _least * (_g * (_p + _q + _s) / _least),
            ],
        )


# --- 4. The "no" side: a found escape is HE, and never PE or OS. ---

_clock = unknown("t", "s")
_k = unknown("G M", "m^3 s^-2", above=0)
_away, _v, _acc = unknown("R", "m"), unknown("R'", "m/s"), unknown("R''", "m s^-2")
_wide = unknown("A", "m", above=0)
_level = unknown("w^2 / 2", "m^2 s^-2", above=0)
_slow = unknown("u", "m/s", above=0)
_out0 = unknown("R0", "m")


@theorem
def a_found_escape_is_neither_slow_nor_swinging():
    """4.3. Past the test of `leaves_sooner`, R' > u and R >= R0 + u t for ever, for each u < w.

    The test of `tree_escapes_sooner.leaves_sooner` asks, for a length A that the pair stays within,
    that w^2 = R'^2 - 2 G M / (R - A) be above 0, with R from the middle of the pair. While the pair
    is within A, each of the two is at least R - A from the far body, so R'' >= -G M / (R - A)^2:
    that is assumed in `throughout`, and the rest of the test gives it (joined by reading). Then
    R'^2 / 2 - G M / (R - A) never falls, so R'^2 >= w^2 > u^2 for ever, and R >= R0 + u t, t from
    the moment of the test.

    So the body leaves with a speed of at least w: the motion is HE. It is not PE, where R' tends
    to 0, and not OS, where R comes back below one size again and again. A run can therefore only
    see HE in this way.
    """
    with given(_away > _wide, _out0 > _wide, _slow**2 < 2 * _level):
        return lasts(
            [(_clock, quantity("1")), (_away, _v), (_v, _acc)],
            always=[_v > _slow, _away > _wide],
            never_falls=[
                _clock >= 0 * _clock,
                _v**2 / 2 - _k / (_away - _wide) >= _level,
                _away - _slow * _clock >= _out0,
            ],
            throughout=[_acc >= -_k / (_away - _wide) ** 2],
            example=[
                _wide == quantity("1 m"),
                _out0 == quantity("2 m"),
                _away == quantity("2 m"),
                _k == quantity("1 m^3 s^-2"),
                _level == quantity("1 m^2 s^-2"),
                _slow == quantity("1 m/s"),
                _v == quantity("2 m/s"),
                _acc == quantity("0 m s^-2"),
                _clock == quantity("0 s"),
            ],
        )


# --- 5. The "yes" side: A, B, and C hold the far body at every turn. ---

_e = unknown("e", _joule, above=0)
_j, _j0 = unknown("j at turn n", _joule), unknown("j at the start", _joule)
_rise = unknown("what a trip adds to j", _joule)
_far, _far0 = unknown("D at turn n", "m"), unknown("D at the start", "m")
_next = unknown("D at the next turn", "m")
_hold = unknown("B", "kg m^3 s^-2", above=0)


@theorem
def no_trip_lowers_the_margin():
    """A and B of `the_end_state`, as there: if j >= e at the start and no trip lowers j, j >= e
    at every turn. What a trip adds is assumed to be at least 0, which is leaf B itself."""
    with given(_j0 >= _e):
        return repeats(
            [(_j, _j + _rise)],
            start=[(_j, _j0)],
            keeps=[_j >= _e],
            new=[_rise],
            each=[_rise >= 0 * _rise],
        )


@theorem
def the_far_body_is_held_at_every_turn():
    """5.2. With A, B, and C, the far body is within B / e of the pair at every turn: D e <= B.

    D is its distance from the nearer of the two. At each turn C has the pair keep back at least j
    (E_pair - E >= j), and `a_pair_that_keeps_back_holds_the_third` of `what_staying_rests_on`
    turns that into D j <= B, with B = G m_far (m1 + m2). That is the `each`. The induction rests
    on the one before by `using` (ADR 25): j >= e at every turn is given here, before and after each
    step. In `the_end_state` the step from the margin to the bound was joined by reading. Here the
    prover checks it as one induction. B (what a trip adds is at least 0) is still assumed.
    """
    with given(_j0 >= _e, _far0 >= 0 * _far0, _far0 * _j0 <= _hold):
        return repeats(
            [(_j, _j + _rise), (_far, _next)],
            start=[(_j, _j0), (_far, _far0)],
            keeps=[_far * _e <= _hold],
            new=[_rise, _next],
            each=[_rise >= 0 * _rise, _next >= 0 * _next, _next * (_j + _rise) <= _hold],
            using=[
                no_trip_lowers_the_margin,
                _next * (_j + _rise - _e) >= 0 * _hold,
                _far0 * (_j0 - _e) >= 0 * _hold,
            ],
        )


# --- 6 and 7. Which certificate settles which final motion. ---

KINDS = ("hit", "HE", "PE", "OS", "B")
# A certificate fires only on these kinds: 4.1, 4.3, and 5.1 with 5.2 (a J that is sound).
FIRES_ONLY_ON = {"hit": {"hit"}, "escape": {"HE"}, "J": {"B"}}
# And it is sure to fire on these: 4.4. A J is known only in the families of 5.8.
SURE_ON = {"hit": {"hit"}, "escape": {"HE"}, "J": set()}


def settled(kind, family):
    """What the certificates of this folder say of a start of this kind: "no", "yes", or `None`."""
    if kind not in KINDS:
        raise ChemError(f"no final motion {kind!r}: use one of {', '.join(KINDS)}")
    fires = {name for name, kinds in SURE_ON.items() if kind in kinds}
    if family and kind == "B":
        fires.add("J")
    if not fires:
        return None
    return "yes" if fires == {"J"} else "no"


@theorem
def neither_side_settles_a_slow_or_swinging_start():
    """6.2. PE and OS: no certificate here fires, with a symmetry or without.

    The escape test fires on HE only (4.3), and a J only on B, as a J is sound (5.1, 5.2). The hit
    test fires only on a hit. So nothing here says yes or no of PE or OS.
    """
    never = all(kind not in kinds for kind in ("PE", "OS") for kinds in FIRES_ONLY_ON.values())
    return never and all(settled(kind, f) is None for kind in ("PE", "OS") for f in (True, False))


@theorem
def the_certificates_settle_exactly_these():
    """7.2. The starts settled are the hits and the HE ("no"), and the B in a family ("yes").

    Each answer is sound: a "no" comes from a certificate that fires only on hit or HE, and a "yes"
    from a J, which fires only on B.
    """
    table = {(kind, f): settled(kind, f) for kind in KINDS for f in (True, False)}
    want = {("hit", f): "no" for f in (True, False)}
    want |= {("HE", f): "no" for f in (True, False)}
    want[("B", True)] = "yes"
    sound = all(
        (answer == "no" and kind in FIRES_ONLY_ON["hit"] | FIRES_ONLY_ON["escape"])
        or (answer == "yes" and kind in FIRES_ONLY_ON["J"])
        for (kind, _), answer in table.items()
        if answer is not None
    )
    return sound and {key: a for key, a in table.items() if a is not None} == want


_true, _seen, _err, _size = unknown("r"), unknown("x"), unknown("err", above=0), unknown("S")


@theorem
def a_bound_above_s_shows_the_size_passed_s():
    """7.1, the one step with numbers: if r >= x - err and x - err > S, then r > S.

    For a fixed S, a start that passes S at a time t is seen: `settled_by` to the time t gives C
    with bounds on each distance, which shrink to 0 with more bits
    (`enough_bits_keep_every_error_below_any_margin` of `settled_by_proof`). A start in which two
    come within d gets A. So "within S and no hit, for ever" is a "for all t" whose failure is
    always found: it is co-semi-decidable. STAY itself says "there is an S", and no S is named, so
    this does not make STAY co-semi-decidable. Joined by reading.
    """
    with given(_true >= _seen - _err, _seen - _err > _size):
        return show(_true > _size)


@theorem
def a_yes_for_any_other_start():
    """7.3. Open: a finite certificate that an exact start with E < 0, in no family of 5.8, stays.

    One that reads x0 only through bounds and strict inequalities says the same of a box round x0
    (5.7). So a yes would show that a box of starts stays with no hit. By Poincare's recurrence
    those motions are non-wandering, so the non-wandering set would have an inside. Herman asked
    whether it is nowhere dense (M. Herman, "Some open problems in dynamical systems", Documenta
    Mathematica, Extra Volume ICM 1998, II, 797-808; cited as quoted, not read). A certificate that
    tests exact equations of x0 would have to find a family other than the symmetries, which
    nobody has.
    """
    return sorry(
        "open: whether any exact start with E < 0 and no symmetry can be shown, by a finite exact"
        " certificate, to stay within some size with no hit. If the certificate reads the start"
        " only through bounds, it would show a box of starts stays, against the conjecture behind"
        " Herman's question (1998) that the non-wandering set is nowhere dense"
    )


@theorem
def a_certificate_of_another_kind_for_pe_or_os():
    """6.3. Open: a finite certificate that a given exact start is PE, or that it is OS."""
    return sorry(
        "open: a finite exact certificate that a given start with E < 0 ends in PE (one body"
        " leaves with a speed that tends to 0), or in OS (the size is not bounded, and comes back"
        " below one size again and again). Such starts exist (Alekseev 1968), and none of the"
        " tests here sees them (6.2)"
    )


# --- The leaves. ---


@dataclass(frozen=True)
class Leaf:
    """One leaf of the tree: its claim, how it ends, and where it is shown, as (file, theorem)."""

    id: str
    claim: str
    status: str
    where: tuple[str, str] | None
    source: str = ""


_ME = "negative_energy_tree.chem.py"

LEAVES = (
    Leaf("1.1", "some pair is always near", "proved", (_ME, "some_pair_is_always_near")),
    Leaf(
        "1.2",
        "the nearest pair is within G P / W",
        "proved",
        ("fact_what_is_left.chem.py", "the_nearest_pair_is_at_most_this_far"),
    ),
    Leaf("1.3", "the three never all part", "proved", (_ME, "the_three_never_all_part")),
    Leaf(
        "2.1",
        "no hit, no leaver with speed to spare: B, PE, or OS",
        "proved",
        ("fact_what_is_left.chem.py", "the_three_kinds_below_zero"),
        "rests on the completeness of the real numbers, a sorry there",
    ),
    Leaf(
        "3.1",
        "spin not 0: no triple collision",
        "proved",
        ("tree_collisions.chem.py", "with_spin_not_zero_the_three_never_meet_at_one_point"),
    ),
    Leaf(
        "3.2",
        "spin 0 rules out a triple collision",
        "refuted",
        (
            "tree_collisions.chem.py",
            "from_rest_at_the_corners_of_an_equilateral_triangle_all_three_meet",
        ),
    ),
    Leaf(
        "3.3",
        "a mirror with spin 0 has two that meet",
        "proved",
        (
            "tree_collisions.chem.py",
            "a_mirror_without_spin_and_with_energy_below_zero_has_two_that_collide",
        ),
    ),
    Leaf(
        "3.4",
        "on a line two always meet",
        "proved",
        ("for_ever_cases.chem.py", "on_a_line_with_energy_below_zero_they_collide"),
    ),
    Leaf(
        "4.1", "a hit that bounds show", "proved", ("settled_by_proof.chem.py", "a_found_a_is_true")
    ),
    Leaf(
        "4.2",
        "a found escape passes every size",
        "proved",
        ("what_staying_needs.chem.py", "a_swing_that_is_too_fast_for_S_passes_S"),
    ),
    Leaf(
        "4.3",
        "a found escape is HE, never PE or OS",
        "proved",
        (_ME, "a_found_escape_is_neither_slow_nor_swinging"),
    ),
    Leaf(
        "4.4",
        "every hit and every HE is found",
        "proved",
        ("general_theorem.chem.py", "a_hit_or_a_leaver_with_speed_to_spare_is_always_found"),
        "rests on textbook steps listed there",
    ),
    Leaf(
        "5.1",
        "STAY <=> a margin at every turn",
        "proved",
        ("the_end_state.chem.py", "staying_is_the_margin_at_every_turn"),
        "joined by reading",
    ),
    Leaf(
        "5.2",
        "A, B, C hold the far body at every turn",
        "proved",
        (_ME, "the_far_body_is_held_at_every_turn"),
    ),
    Leaf(
        "5.3",
        "B: a J carried from turn to turn",
        "sorry",
        ("the_end_state.chem.py", "leaf_b_the_step_from_turn_to_turn"),
    ),
    Leaf(
        "5.4",
        "J cannot be a funnel",
        "assumed",
        ("what_staying_rests_on.chem.py", "no_wall_is_crossed_one_way_only"),
        "Liouville's theorem, as in any text on Hamiltonian mechanics",
    ),
    Leaf(
        "5.5",
        "energy and spin hold no start",
        "sorry",
        ("what_staying_rests_on.chem.py", "energy_and_spin_wall_in_no_start"),
    ),
    Leaf(
        "5.6",
        "a bounded number cannot keep rising",
        "proved",
        ("what_staying_needs.chem.py", "a_bounded_number_cannot_keep_rising"),
    ),
    Leaf(
        "5.7",
        "a reading reads a box, and a torus has none",
        "assumed",
        ("tree_what_is_left.chem.py", "a_reading_of_one_start_is_a_reading_of_those_near_it"),
        "a surface of lower dimension has no volume (any text on measure)",
    ),
    Leaf(
        "5.8",
        "families where A, B, C are closed",
        "proved",
        ("the_end_state.chem.py", "every_leaf_names_a_theorem_that_exists"),
    ),
    Leaf(
        "5.9",
        "bounded motions of positive volume exist",
        "assumed",
        None,
        "Arnold 1963 (Russ. Math. Surveys 18:6), Fejoz 2004 (Ergodic Theory Dynam. Systems 24);"
        " not read",
    ),
    Leaf(
        "6.1",
        "PE and OS exist with E < 0",
        "assumed",
        None,
        "Alekseev 1968 (Math. USSR Sbornik 5), as in Moser, Stable and Random Motions (1973); not"
        " read",
    ),
    Leaf(
        "6.2",
        "no certificate here settles PE or OS",
        "proved",
        (_ME, "neither_side_settles_a_slow_or_swinging_start"),
    ),
    Leaf(
        "6.3",
        "a certificate of another kind for PE or OS",
        "sorry",
        (_ME, "a_certificate_of_another_kind_for_pe_or_os"),
    ),
    Leaf(
        "7.1",
        "within S and no hit is co-semi-decidable",
        "proved",
        (_ME, "a_bound_above_s_shows_the_size_passed_s"),
        "joined by reading to settled_by_proof",
    ),
    Leaf(
        "7.2",
        "settled: hit, HE, and B in a family",
        "proved",
        (_ME, "the_certificates_settle_exactly_these"),
    ),
    Leaf("7.3", "a yes for any other start", "sorry", (_ME, "a_yes_for_any_other_start")),
)


@theorem
def every_leaf_names_a_theorem_that_exists():
    """Each leaf with a place names a function defined at the top of that file."""

    def defined(file, name):
        body = ast.parse((_HERE / file).read_text(encoding="utf-8")).body
        return any(isinstance(n, ast.FunctionDef) and n.name == name for n in body)

    placed = [one.where for one in LEAVES if one.where is not None]
    assumed = [one for one in LEAVES if one.status == "assumed"]
    return (
        len({one.id for one in LEAVES}) == len(LEAVES)
        and all(defined(file, name) for file, name in placed)
        and all(one.source for one in assumed)
        and all(one.status in ("proved", "refuted", "assumed", "sorry") for one in LEAVES)
    )


@theorem
def the_leaves_from_other_files_that_run_quickly_hold():
    """1.2, 2.1, 4.2, and 5.6, called. The others are checked to exist, as they take minutes."""
    return (
        _left.a_negative_energy_is_at_most_the_pull()
        and _left.the_nearest_pair_is_at_most_this_far()
        and _left.the_three_kinds_below_zero()
        and _needs.a_swing_that_is_too_fast_for_S_passes_S()
        and _needs.a_bounded_number_cannot_keep_rising()
    )


@theorem
def the_tree():
    """The tree at the top of this file: the leaves proved here, those called, and the open ones."""
    return (
        some_pair_is_always_near()
        and the_three_never_all_part()
        and a_found_escape_is_neither_slow_nor_swinging()
        and the_far_body_is_held_at_every_turn()
        and neither_side_settles_a_slow_or_swinging_start()
        and the_certificates_settle_exactly_these()
        and a_bound_above_s_shows_the_size_passed_s()
        and the_leaves_from_other_files_that_run_quickly_hold()
        and every_leaf_names_a_theorem_that_exists()
        and a_certificate_of_another_kind_for_pe_or_os()
        and a_yes_for_any_other_start()
    )


# --- The 2,000 starts. ---


@dataclass(frozen=True)
class Fate:
    """One start with E < 0: its number, directions, answer, and if two hours were needed."""

    number: int
    directions: int
    answer: str
    longer: bool


def fates():
    """The starts with E < 0, from the five-minute runs and the two-hour runs."""
    with (_HERE / "data" / "any_start_longer.csv").open(newline="") as file:
        later = {row["number"]: row["answer"] for row in csv.DictReader(file)}
    with (_HERE / "data" / "any_start.csv").open(newline="") as file:
        rows = [row for row in csv.DictReader(file) if row["energy"] == "below 0"]
    for row in rows:
        if row["answer"] != "late" and row["final"] != "True":
            raise ChemError(f"start {row['number']}: an answer that is not final")
    return [
        Fate(
            int(row["number"]),
            int(row["directions"]),
            later[row["number"]] if row["answer"] == "late" else row["answer"],
            row["answer"] == "late",
        )
        for row in rows
    ]


LEAF_OF = {
    "leaves": "4.2 and 4.3: HE, or a hit later, by the escape witness",
    "hit": "4.1: a hit within 1.01 d",
    "late": "5.3 or 6.3: B, PE, or OS, open",
    "waiting": "5.3 or 6.3: B, PE, or OS, open",
}


@theorem
def each_start_below_zero_ends_in_one_leaf():
    """Every start with E < 0 ends at one leaf. None parts (1.3), each on a line hits (3.4), and
    none is in a family of 5.8 (`what_staying_needs.csv` finds no symmetry in the 195)."""
    rows = fates()
    with (_HERE / "data" / "what_staying_needs.csv").open(newline="") as file:
        symmetric = [row for row in csv.DictReader(file) if row["symmetry"] != "none"]
    return (
        len(rows) == 1337
        and all(one.answer in LEAF_OF for one in rows)
        and all(one.answer == "hit" for one in rows if one.directions == 1)
        and not symmetric
    )


def counts():
    """How many starts with E < 0 end at each leaf, and the open ones by what they would need."""
    rows = fates()
    lines = [f"starts with E < 0: {len(rows)} of 2000; none in a family (5.8), none part (1.3)"]
    for answer in ("leaves", "hit"):
        some = [one for one in rows if one.answer == answer]
        late = sum(one.longer for one in some)
        lines.append(f"  {LEAF_OF[answer]}: {len(some)} ({len(some) - late} + {late} later)")
        if answer == "hit":
            line = sum(one.directions == 1 for one in some)
            lines.append(f"    of these on a line (3.4): {line}")
    open_ = [one for one in rows if one.answer in ("late", "waiting")]
    waiting = sum(one.answer == "waiting" for one in open_)
    lines.append(f"  {LEAF_OF['late']}: {len(open_)} ({waiting} runs had not ended)")
    with (_HERE / "data" / "what_staying_needs.csv").open(newline="") as file:
        need = {int(row["number"]): row["what is left"] for row in csv.DictReader(file)}
    for what, many in sorted(Counter(need[one.number] for one in open_).items()):
        lines.append(f"    would need {what}: {many}")
    return "\n".join(lines)


# Prints:
#
#     1.1  some pair is always near: proved
#     1.2  the nearest pair is within G P / W: proved
#     1.3  the three never all part: proved
#     2.1  no hit, no leaver with speed to spare: B, PE, or OS: proved
#     3.1  spin not 0: no triple collision: proved
#     3.2  spin 0 rules out a triple collision: refuted
#     3.3  a mirror with spin 0 has two that meet: proved
#     3.4  on a line two always meet: proved
#     4.1  a hit that bounds show: proved
#     4.2  a found escape passes every size: proved
#     4.3  a found escape is HE, never PE or OS: proved
#     4.4  every hit and every HE is found: proved
#     5.1  STAY <=> a margin at every turn: proved
#     5.2  A, B, C hold the far body at every turn: proved
#     5.3  B: a J carried from turn to turn: sorry
#     5.4  J cannot be a funnel: assumed
#     5.5  energy and spin hold no start: sorry
#     5.6  a bounded number cannot keep rising: proved
#     5.7  a reading reads a box, and a torus has none: assumed
#     5.8  families where A, B, C are closed: proved
#     5.9  bounded motions of positive volume exist: assumed
#     6.1  PE and OS exist with E < 0: assumed
#     6.2  no certificate here settles PE or OS: proved
#     6.3  a certificate of another kind for PE or OS: sorry
#     7.1  within S and no hit is co-semi-decidable: proved
#     7.2  settled: hit, HE, and B in a family: proved
#     7.3  a yes for any other start: sorry
#     18 proved, 1 refuted, 4 assumed, 4 sorry
#
#     starts with E < 0: 1337 of 2000; none in a family (5.8), none part (1.3)
#       4.2 and 4.3: HE, or a hit later, by the escape witness: 855 (780 + 75 later)
#       4.1: a hit within 1.01 d: 393 (362 + 31 later)
#         of these on a line (3.4): 124
#       5.3 or 6.3: B, PE, or OS, open: 89 (19 runs had not ended)
#         would need one energy: 6
#         would need one energy, of any pair: 71
#         would need three spins: 12
@main
def show_the_tree():
    """Each leaf and how it ends, the count of each, and where the starts with E < 0 end."""
    for one in LEAVES:
        print(f"{one.id}  {one.claim}: {one.status}")
    tally = Counter(one.status for one in LEAVES)
    print(", ".join(f"{tally[s]} {s}" for s in ("proved", "refuted", "assumed", "sorry")))
    print()
    print(counts())
