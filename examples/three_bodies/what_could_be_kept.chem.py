"""What could be kept from one turn of the far body to the next: candidates, and which fail.

Leaf B of `what_staying_rests_on.chem.py` (reason 8) asks for a statement J on the state at each
turn of the far body such that

1. J holds at the first turn,
2. J at a turn gives J at the next turn, and that next turn comes, and
3. J gives u >= e for one fixed e > 0, with u = (E of the pair - E) / W and W = -E.

Then u >= e at every turn, which is enough for the three to stay (`at_a_turn_the_pair_keeps_back`).
Liouville rules out a J that the motion carries strictly inside itself
(`no_wall_is_crossed_one_way_only`), so J has to be made of whole motions. **Nothing here shows
that any start stays.** This file lists the J that one would try first, and puts each to the real
motion. A J that fails at one turn of a run is refuted for that start, as 1 and 2 give J at
**every** turn.

```text
Candidate J (at each turn)                Verdict
1. u >= h, for a level h                  never refuted below the least u seen. It is Leaf B
                                          itself, and it is refuted for every h on a start that
                                          leaves (finitely many turns)
2. spin of the pair above its bound,      REFUTED: held at a turn, and lost at a later one.
   v > 0 (reason 7)                       Kept by a mirror, as there the spin is constant
3. u, v, or R never falls, or never       REFUTED: each goes both ways, surely
   rises, from turn to turn
4. a u + b v + c R never falls, for       REFUTED with four turns: their changes fill space, so
   some (a, b, c) other than 0            only a = b = c = 0 is left
5. u stays within a band around its first REFUTED where u at a later turn is twice its first,
   value that keeps it above 0 (averaging) so the band that keeps u > 0 is left
6. a closed curve of a return map, in a   not refuted, and shown (with a theorem on `sorry`) for
   symmetry with two free numbers         mirrors: `for_ever_fence`. No start of the 195 that are
                                          left has a symmetry (`kept_by`), so it does not apply
7. a torus with three or four free        not refuted, and no run can refute or show it. No
   numbers (KAM)                          finite number of digits puts an exact start on one
```

**The refutations are at the turns that the runs reach,** also where the third is far (R >= 8 r):
2 on start 179, 3 on 1505, 4 on 237, 5 on `mirror`, which stays. Leaf B needs J only at turns
beyond S1, where R >= 16 rho0 (rho0 = G P / W). Only 1400 and 1777 had such a turn, and both leave.
So for J beyond S1, these runs refute nothing on a start that is still undecided.

**Where the numbers come from.** `what_could_be_kept_map.py` follows each start with the steps of
`settled_by`, whose bounds hold the true motion, and writes the bounds of u, v, R, and r at each
turn that it can place to `data/what_could_be_kept/<start>.csv`. Its docstring says why the bounds
hold at every turn in each window. Here those rows are read and judged with fractions only. A
start is a number of `any_start_map.draw("litmas", n)`, or `mirror`, a start that `any_start` shows
to stay. Note 8 says what was run and what the failures teach.

A row stands for the turn of its window at which R is greatest: u and v hold at every turn of the
window, and R and r at that one. So each row is one true turn, and the rows are in order of time.

**What a reader has to check.** That the rows are what the map wrote, and its argument for them.
The judging below is exact. A refutation is of J **for that start**: one turn at which J surely
fails. If J held at the first turn and were kept, it would hold there too. Turns that the run could
not place (when the bounds could not tell which two are nearest) are left out. Leaving them out
cannot make a refutation wrong: J has to hold at every turn, and those that are judged are turns.
It does make the refutation of a J that is kept only at far turns (beyond S1) a separate question:
`far_turns` keeps only those turns.
"""

import csv
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from chemlean import *

_HERE = Path(__file__).resolve().parent
_DATA = _HERE / "data" / "what_could_be_kept"


# --- 1. What the candidates have to give. ---

_h, _s2 = unknown("-E of the pair", above=0), unknown("s^2", above=0)
_floor, _w = unknown("n (G m1 m2)^2 / 2", above=0), unknown("W", above=0)
_spare = unknown("d", above=0)


@theorem
def spin_to_spare_is_energy_to_spare():
    """If s^2 >= (1 + d) F / W, then -E of the pair <= W / (1 + d): u >= d / (1 + d).

    F = n (G m1 m2)^2 / 2, and -E of the pair times s^2 is at most F, by
    `a_pair_with_spin_cannot_bind_below_a_floor` in `tree_who_can_leave`. So candidate 2, v >= d,
    is a case of candidate 1, with h = d / (1 + d). It asks for more, and so it is refuted sooner.
    """
    with given(_h * _s2 <= _floor, _s2 * _w >= (1 + _spare) * _floor):
        return show(
            _h * (1 + _spare) <= _w,
            using=[
                _h * (_s2 * _w) >= _h * ((1 + _spare) * _floor),
                _w * (_h * _s2) <= _w * _floor,
            ],
        )


_a = [unknown(f"w.D{i}") for i in (1, 2, 3, 4)]
_l = [unknown(f"l{i}", above=0) for i in (1, 2, 3)]


@theorem
def changes_that_fill_space_leave_no_mix_that_never_falls():
    """If D4 = -(l1 D1 + l2 D2 + l3 D3) with each l > 0, and w . D >= 0 for all four, all are 0.

    D1, D2, D3 are changes of (u, v, R) from one turn to a later one. If they are a basis, w . D = 0
    for the three gives w = 0. So no a u + b v + c R but 0 never falls (candidate 4).
    """
    with given(
        *(x >= 0 for x in _a), _a[3] + sum(k * x for k, x in zip(_l, _a[:3], strict=True)) == 0
    ):
        return all(
            show(x <= 0, using=[k * y >= 0 for k, y in zip(_l, _a[:3], strict=True)]) for x in _a
        )


# --- 2. The turns, as the map wrote them. ---


class _Bounds:
    """Two fractions with the true number between them."""

    def __init__(self, least, most):
        self.least, self.most = Fraction(least), Fraction(most)

    def __sub__(self, other):
        return _Bounds(self.least - other.most, self.most - other.least)

    def __mul__(self, other):
        ends = [x * y for x in (self.least, self.most) for y in (other.least, other.most)]
        return _Bounds(min(ends), max(ends))

    def __add__(self, other):
        return _Bounds(self.least + other.least, self.most + other.most)

    def above(self, x=0):
        return self.least > x

    def below(self, x=0):
        return self.most < x


def turns(name):
    """The turns of the far body that the map placed for this start, in order of time."""
    found = []
    with (_DATA / f"{name}.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            turn = {"after": Fraction(row["after"]), "before": Fraction(row["before"])}
            turn["pair"], turn["far"] = row["pair"], int(row["far"])
            for key in ("R", "r", "u", "v"):
                turn[key] = _Bounds(row[f"{key} least"], row[f"{key} most"])
            found.append(turn)
    return found


def reach(name):
    """rho0 = G P / W of the start, as bounds: the nearest two are never farther apart."""
    with (_DATA / "starts.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            if row["start"] == name:
                return _Bounds(row["rho0 least"], row["rho0 most"])
    raise ChemError(f"start {name} is not in starts.csv: run the map with --scales")


def far_turns(name, times):
    """The turns at which the far body is surely at least `times` rho0 from the middle of the pair.

    S1 of `fact_what_is_left`, beyond which Leaf B speaks, is at least 8 rho = 16 rho0. So with
    `times` = 16 every turn beyond S1 is kept, and maybe some below it too.
    """
    most = reach(name).most
    return [turn for turn in turns(name) if turn["R"].least >= times * most]


def hierarchical_turns(name, times):
    """The turns at which the far body is surely at least `times` as far as the pair is wide."""
    return [turn for turn in turns(name) if turn["R"].least >= times * turn["r"].most]


def leaves(name):
    """Whether `any_start` says, final, that one body of this start leaves (`any_start_longer`)."""
    with (_HERE / "data" / "any_start_longer.csv").open(newline="") as file:
        return any(
            row["number"] == name and row["answer"] == "leaves" for row in csv.DictReader(file)
        )


# --- 3. The judges. Each gives a witness, or None. ---


def any_turn_on_a_start_that_leaves(name, run):
    """Every J that holds at a turn fails, if a body leaves for good: there are finitely many turns.

    J at a turn gives J and a next turn at every later turn, so turns without end. But after the
    time at which `leaves` is sure, the leaver keeps a speed away from the pair (`leaves_sooner`),
    so it turns no more, and the two that are left stay nearer to each other than to it.
    """
    return bool(run) and leaves(name)


def level_left(run):
    """Candidate 1: the least u that this run surely saw below, and at which turn.

    J = "u >= h" fails at a turn whose u is surely below h. So every h above the `most` of the
    least u is refuted, and no h at or below its `least` is.
    """
    low = min(range(len(run)), key=lambda k: run[k]["u"].most)
    return run[low]["u"], low


def spin_lost(run):
    """Candidate 2: (a turn with v > 0 surely, a later one with v < 0 surely), or None.

    One turn with v < 0 refutes J = "v > 0". That one before it had v > 0 says more: the spin was
    there, and was not kept.
    """
    for k, turn in enumerate(run):
        if turn["v"].above():
            for later in range(k + 1, len(run)):
                if run[later]["v"].below():
                    return k, later
            return None
    return None


def both_ways(run, key):
    """Candidate 3: two turns where `key` surely rose, and two where it surely fell; or None."""
    up = down = None
    for i, j in combinations(range(len(run)), 2):
        change = run[j][key] - run[i][key]
        if up is None and change.above():
            up = (i, j)
        if down is None and change.below():
            down = (i, j)
        if up and down:
            return up, down
    return None


def band_left(run):
    """Candidate 5: a turn whose u is surely twice that of the first, or more; or None.

    A band |u - u0| <= b keeps u > 0 only if b < u0. A turn with u >= 2 u0 leaves every such band.
    """
    for k, turn in enumerate(run):
        if turn["u"].least >= 2 * run[0]["u"].most:
            return k
    return None


def _changes(run, pairs):
    return [[run[j][key] - run[i][key] for key in ("u", "v", "R")] for i, j in pairs]


def _det(m):
    a, b, c = m
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def space_filled(run, pairs):
    """Candidate 4: whether the changes over these four pairs of turns fill space, surely.

    With D1, D2, D3 as columns, l = -(D1 D2 D3)^-1 D4 by Cramer's rule. If the determinant is surely
    not 0 and each l is surely above 0, then for every true value of the changes D4 = -sum l D, with
    D1, D2, D3 a basis: `changes_that_fill_space_leave_no_mix_that_never_falls` then applies.
    """
    d = _changes(run, pairs)
    whole = _det(d[:3])
    if not (whole.above() or whole.below()):
        return False
    signs = []
    for k in range(3):
        swapped = [d[3] if n == k else d[n] for n in range(3)]
        part = _det(swapped)
        # l_k = -part / whole; surely above 0 when part and whole surely have opposite signs.
        signs.append((part.below() and whole.above()) or (part.above() and whole.below()))
    return all(signs)


def _middle(x):
    """The middle of the bounds, in whole 2^-32, only to guess which turns to try."""
    whole = round((x.least + x.most) * 2**31)
    return _Bounds(whole, whole)


def four_that_fill_space(run, tries=30):
    """Guess four pairs of turns whose changes fill space, then check them exactly.

    Only pairs of turns one or two apart whose three changes are each surely not 0 are tried. The
    guess uses the middles of the bounds. Only `space_filled`, on the bounds, decides.
    """
    sure = []
    for gap in (1, 2):
        for i in range(len(run) - gap):
            change = _changes(run, [(i, i + gap)])[0]
            if all(x.above() or x.below() for x in change):
                sure.append((i, i + gap))
    sure = sure[:tries]
    rough = [{key: _middle(turn[key]) for key in ("u", "v", "R")} for turn in run]
    for four in combinations(sure, 4):
        if space_filled(rough, four) and space_filled(run, four):
            return four
    return None


# --- 4. What was checked. ---


def _between(turn, after, before):
    """Whether the window of this turn lies within the two times given, in s."""
    return exact(after) <= turn["after"] and turn["before"] <= exact(before)


@theorem
def the_spin_is_not_kept_where_the_third_is_far():
    """Candidate 2 fails on start 179, at turns where R >= 8 r: the spin was there, and went.

    At a turn between 266.78 s and 267.02 s, R is about 37 and r at most 1.24: v is between 0.0193
    and 0.0195. At a turn between 1260.57 s and 1260.84 s, R is about 38 and r at most 1.35: v is
    between -0.0062 and -0.0061. So "v > 0" was true at a turn and false at a later one.
    """
    run = hierarchical_turns("179", 8)
    found = spin_lost(run)
    return (
        found is not None
        and _between(run[found[0]], "266.7", "267.1")
        and _between(run[found[1]], "1260.5", "1260.9")
        and spin_to_spare_is_energy_to_spare()
    )


@theorem
def the_pair_energy_rises_and_falls_where_the_third_is_far():
    """Candidate 3 fails for u on start 1505, whose far body is at least 9.7 r away at every turn.

    u is 0.4100 to 0.4104 at the first turn (7.33 s), 0.4118 to 0.4124 at the second (17.0 s), and
    0.4105 to 0.4112 at the third (26.6 s). Over its 30 turns to 280 s, u stays between 0.4100 and
    0.4265: slow, as averaging says, but it goes both ways.
    """
    run = hierarchical_turns("1505", 8)
    return len(run) == len(turns("1505")) and both_ways(run, "u") == ((0, 1), (1, 2))


@theorem
def no_mix_of_energy_spin_and_reach_never_falls_where_the_third_is_far():
    """Candidate 4 fails on start 237, at its 21 turns with R >= 8 r.

    The changes from turn 1 to 2, 4 to 5, 8 to 9, and 16 to 17 of those fill space, surely.
    """
    run = hierarchical_turns("237", 8)
    return (
        space_filled(run, ((1, 2), (4, 5), (8, 9), (16, 17)))
        and changes_that_fill_space_leave_no_mix_that_never_falls()
    )


@theorem
def the_band_of_averaging_is_left_by_a_start_that_stays():
    """Candidate 5 fails on `mirror`, which `any_start` shows to stay, with no run.

    u is 0.3615 to 0.4120 at the first turn that the run placed (18.8 s to 19.1 s), and 1.3938 to
    1.6052 at a turn between 24.96 s and 25.02 s, more than twice as much. So averaging is not what
    keeps this start together: at turns where R is near r nothing is slow.
    """
    run = turns("mirror")
    k = band_left(run)
    return k is not None and _between(run[k], "24.9", "25.1")


@theorem
def the_spin_of_the_mirror_fits_one_number():
    """The bounds on v at all 45 turns of `mirror` have a number in common: from 0.4869 to 0.5982.

    That agrees with the spin of the pair being kept exactly, as the third, on the axis, pulls the
    two along the line between them. It is no proof of that (note 8 has the step in words).
    """
    run = turns("mirror")
    return max(turn["v"].least for turn in run) <= min(turn["v"].most for turn in run)


@theorem
def no_J_at_all_is_kept_by_a_start_that_leaves():
    """Start 1400 turns at R >= 16 rho0 (from 2374.95 s to 2376.35 s, R about 106), and leaves.

    `any_start` says, final, that one body of 1400 leaves (`data/any_start_longer.csv`). So every J
    that holds at that turn fails, as `any_turn_on_a_start_that_leaves` says. There u is 0.0031.
    """
    run = far_turns("1400", 16)
    return len(run) == 1 and any_turn_on_a_start_that_leaves("1400", run)


def verdicts(name, run):
    """One short word for each candidate on this run: what failed, or "-" if nothing did."""
    if not run:
        return None
    low, _ = level_left(run)
    held = any(turn["v"].above() for turn in run)
    words = {
        "1": f"{float(low.most):.3f}",
        "2": ("lost" if spin_lost(run) is not None else "kept") if held else "never",
        "3": "".join(key for key in ("u", "v", "R") if both_ways(run, key)) or "-",
        "4": "fails" if four_that_fill_space(run) else "-",
        "5": "fails" if band_left(run) is not None else "-",
        "all": "fails" if any_turn_on_a_start_that_leaves(name, run) else "-",
    }
    return words


def _line(name, run):
    words = verdicts(name, run)
    if words is None:
        return f"{name:>6} {0:>5}   no turn placed"
    return f"{name:>6} {len(run):>5}   " + " ".join(f"{words[k]:>5}" for k in words)


# Prints:
#
#     1: the least u seen; 2: the spin; 3: what went both ways; 4, 5, all: fails or -
#     At every turn that the run placed:
#      start turns       1     2     3     4     5   all
#     mirror    45   0.385  kept    uR     - fails     -
#         71     0   no turn placed
#         89     2   0.078 never     -     -     -     -
#         98     0   no turn placed
#        100   328   0.157  lost   uvR     - fails     -
#        101    72   0.395  kept   uvR     -     -     -
#        124    14   0.138  lost   uvR fails fails     -
#        179     5   0.113  lost   uvR     -     -     -
#        192   110   0.429  lost   uvR     -     -     -
#        220   284   0.162  lost   uvR     -     -     -
#        237   162   0.073  lost   uvR     - fails     -
#        341    30   0.066 never   uvR     -     -     -
#        376    22   0.066 never     -     -     -     -
#        460   128   0.634  lost   uvR     -     -     -
#        646   178   0.748  lost   uvR     -     -     -
#       1102     7   0.159 never     u     -     -     -
#       1126   170   0.914  kept    uv     -     -     -
#       1334   100   0.050  lost   uvR fails     - fails
#       1400    89   0.003  lost   uvR fails     - fails
#       1505    30   0.410  kept   uvR     -     -     -
#       1544    16   0.058 never   uvR     -     -     -
#       1777     3   0.032  kept   uvR     - fails fails
#       1947    46   0.086 never     v     -     -     -
#       1987     3   0.031 never     -     -     -     -
#     Only at turns with R >= 8 r, where the third is far from the pair:
#     mirror     0   no turn placed
#         71     0   no turn placed
#         89     2   0.078 never     -     -     -     -
#         98     0   no turn placed
#        100     3   0.489 never     u     -     -     -
#        101    10   0.404  kept   uvR     -     -     -
#        124    10   0.138 never   uvR     -     -     -
#        179     5   0.113  lost   uvR     -     -     -
#        192    57   0.429  kept   uvR     -     -     -
#        220     0   no turn placed
#        237    21   0.073  kept   uvR fails     -     -
#        341    29   0.066 never   uvR     -     -     -
#        376    22   0.066 never     -     -     -     -
#        460     6   0.635  lost   uvR     -     -     -
#        646    17   0.750  lost   uvR     -     -     -
#       1102     7   0.159 never     u     -     -     -
#       1126     0   no turn placed
#       1334     9   0.050  lost   uvR     -     - fails
#       1400     5   0.003  lost   uvR     -     - fails
#       1505    30   0.410  kept   uvR     -     -     -
#       1544    16   0.058 never   uvR     -     -     -
#       1777     3   0.032  kept   uvR     - fails fails
#       1947    46   0.086 never     v     -     -     -
#       1987     3   0.031 never     -     -     -     -
#     Only at turns with R >= 16 rho0, which holds at every turn beyond S1:
#       1400     1   0.003 never     -     -     - fails
#       1777     1   0.032 never     -     -     - fails
@main
def judge_the_candidates():
    names = sorted((p.stem for p in _DATA.glob("*.csv") if p.stem != "starts"), key=_order)
    print("1: the least u seen; 2: the spin; 3: what went both ways; 4, 5, all: fails or -")
    print("At every turn that the run placed:")
    print(
        f"{'start':>6} {'turns':>5}   "
        + " ".join(f"{k:>5}" for k in ("1", "2", "3", "4", "5", "all"))
    )
    for name in names:
        print(_line(name, turns(name)))
    print("Only at turns with R >= 8 r, where the third is far from the pair:")
    for name in names:
        print(_line(name, hierarchical_turns(name, 8)))
    print("Only at turns with R >= 16 rho0, which holds at every turn beyond S1:")
    for name in names:
        run = far_turns(name, 16)
        if run:
            print(_line(name, run))


def _order(name):
    return (0, 0) if name == "mirror" else (1, int(name))
