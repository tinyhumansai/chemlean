# 8. What would a kept quantity be, and which candidates fail?

**The question.** `what_staying_rests_on.chem.py` (reason 8) leaves one leaf open, Leaf B here. For
a start with E < 0 and no hit, find a statement J on the state at each turn of the far body with

1. J at the first turn,
2. J at a turn gives a next turn, and J there, and
3. J gives u >= e for one fixed e > 0, where u = (E of the pair - E) / W and W = -E.

Then u >= e at every turn, and the three stay together. The iff of `at_a_turn_the_pair_keeps_back`
speaks of turns beyond the size S1 of `fact_what_is_left`, so J needs to hold only there. By
Liouville (`no_wall_is_crossed_one_way_only`), a J that is a region with an inside is never carried
strictly into itself: it has to be made of whole motions.

**Verdict.**

- **No candidate J was found that is kept and that a finite calculation could check.** Each J that
  a run can judge failed on some named start, at every turn or at the turns where the third is far
  (R >= 8 r). What is left is Leaf B said again, a symmetry that none of the 195 starts that are
  left has, or a torus that no finite number of digits can put a start on.
- **Leaf B's own turns were almost never reached.** Every turn beyond S1 has R >= 16 rho0, with rho0
  = G P / W. In runs of up to 3000 s of motion, only two starts had such a turn, one each, and both
  leave. So the refutations below are of J at the turns that the runs reach, and not of J beyond S1.
  For J beyond S1, a finite run of an undecided start has, so far, nothing to judge.
- **Nothing here says that a start stays.** The question is not solved, and this note does not make
  it smaller. It says which roads are closed, with a witness for each.

Tags as in note 7: **proved** (by the program, up to what it says it rests on), **mine** (my own
step in words, not checked by anyone else), **textbook** (standard, not re-read here).

## How the runs were made

[`what_could_be_kept_map.py`](../what_could_be_kept_map.py) follows a start with the steps of
`settled_by` (the solver of `three_body_ellipsoid`, with bounds that hold the true motion). After
each step it takes the two nearest bodies as the pair, if the bounds say which two they are, and the
third as the far body. A turn is placed between the end of a step where R R' > 0 surely and the end
of a later one where R R' < 0 surely, with the same pair at the end of each step between (the
window). The moment where R is greatest in the window is such a turn, and a row of the table stands
for it. The values of u and v are those at either end, widened by what their rates allow:
|E_pair'| <= n |v12| G m3 (1 / r13^2 + 1 / r23^2) and |s'| <= n r12 G m3 (the same), with the
distances that `_no_nearer_than` gives for each step and a speed from T = E + U. R is bounded the
same way, by the speed of the far body. The bounds on u and v hold for every turn in the window
(**mine**: the argument is in the map's docstring, and I checked by reading that the step's bounds
are the ones it uses). Floats only print.

[`what_could_be_kept.chem.py`](../what_could_be_kept.chem.py) reads the rows and judges each
candidate with fractions. Two steps are shown by the prover: `spin_to_spare_is_energy_to_spare`
and `changes_that_fill_space_leave_no_mix_that_never_falls`. The rest is exact comparison of the
bounds.

The starts, all drawn by `any_start_map.draw("litmas", n)` and all with E < 0:

- undecided after two hours (`data/any_start_longer.csv`, "late" or "waiting"): 71, 89, 98, 124,
  179, 192, 220, 237 (where "one energy, of any pair" is left); 341, 376, 1102, 1544, 1947, 1987
  (Hill holds a pair: "one energy"); 100, 101, 460, 646, 1126, 1505 (each pair holds its third by
  its spin now: "three spins"). The classes are those of `what_is_left_to_show` in
  `data/what_staying_needs.csv`
- that one body leaves, final, by `any_start` (same table): 1334, 1400, 1777
- `mirror`: masses 1, 1, 1/2; the pair at (+-1/2, 0, 0) moving at +-3/4 along y; the third at
  (0, 0, 4) at rest. `any_start` says *stay* of it with no run, by reason 1a.

Each was followed to 3000 s of motion, or for at most 1800 s on the clock, on 2026-12-11, at a load
of about 95 on 95 cores. How far each got, in s of motion (turns placed in brackets):
mirror 344 (45); 71 1275 (0); 89 73 (2); 98 11 (0); 100 3000 (328); 101 2010 (72); 124 3000 (14);
179 3000 (5); 192 3000 (110); 220 1108 (284); 237 3000 (162); 341 1384 (30); 376 182 (22); 460
1975 (128); 646 3000 (178); 1102 494 (7); 1126 3000 (170); 1505 280 (30); 1544 3000 (16); 1947
1729 (46); 1987 199 (3); and the three that leave to the time at which `leaves` was sure: 1334 to
1472 (100), 1400 to 3612 (89), 1777 to 3705 (3). The bounds of a step started at 160 bits; a run
that needed more started over with half as many again, up to 810 for `mirror`.

## The candidates, one by one

This is what `what_could_be_kept.chem.py` prints. `turns` is how many turns the run placed. Column 1
is the upper bound of the least u at a turn: every level h above it is refuted. Column 2 says
whether v > 0 surely at some turn and then v < 0 surely at a later one (`lost`), or not (`kept`), or
whether v > 0 was never sure (`never`). Column 3 lists the numbers that surely rose between two
turns and surely fell between two others. In 4, 5 and `all` (any J at all), `fails` is a refutation
with a witness, and `-` is none.

```text
1: the least u seen; 2: the spin; 3: what went both ways; 4, 5, all: fails or -
At every turn that the run placed:
 start turns       1     2     3     4     5   all
mirror    45   0.385  kept    uR     - fails     -
    89     2   0.078 never     -     -     -     -
   100   328   0.157  lost   uvR     - fails     -
   101    72   0.395  kept   uvR     -     -     -
   124    14   0.138  lost   uvR fails fails     -
   179     5   0.113  lost   uvR     -     -     -
   192   110   0.429  lost   uvR     -     -     -
   220   284   0.162  lost   uvR     -     -     -
   237   162   0.073  lost   uvR     - fails     -
   341    30   0.066 never   uvR     -     -     -
   376    22   0.066 never     -     -     -     -
   460   128   0.634  lost   uvR     -     -     -
   646   178   0.748  lost   uvR     -     -     -
  1102     7   0.159 never     u     -     -     -
  1126   170   0.914  kept    uv     -     -     -
  1334   100   0.050  lost   uvR fails     - fails
  1400    89   0.003  lost   uvR fails     - fails
  1505    30   0.410  kept   uvR     -     -     -
  1544    16   0.058 never   uvR     -     -     -
  1777     3   0.032  kept   uvR     - fails fails
  1947    46   0.086 never     v     -     -     -
  1987     3   0.031 never     -     -     -     -
```

71 and 98 had no turn placed. The program prints the same table for the turns with R >= 8 r (the
third far from the pair). There the spin is lost on 179, 460, 646, 1334, and 1400; u, v and R all go
both ways on 13 starts; candidate 4 fails on 237; candidate 5 fails only on 1777, which leaves. For
R >= 16 rho0 only 1400 and 1777 have a turn, one each, and both leave.

### 1. The pair's energy above a level: J = "u >= h"

*What Leaf B needs:* h <= u at the first turn, and u >= h at every later turn (beyond S1).

*Result.* A run refutes exactly the levels h above the least u that it saw (its upper bound). It
can never refute a level below the least u seen, as u > 0 at every turn
beyond S1 (`at_a_turn_the_pair_keeps_back`). So this J survives every run of an undecided start,
for a small enough h. That is Leaf B said again, with e = h, and the run says nothing about the
next turn. The least u seen is in column 1. On undecided starts it went down to 0.031 (1987),
0.058 (1544), and 0.066 (341 and 376), at turns where R >= 8 r. The run of 1400 saw u = 0.0031 at
R about 106, before that start left.

**On a start that leaves, every J fails, this one included.** J at a turn gives turns without end,
but once `leaves` is sure the leaver keeps a speed away from the pair (`leaves_sooner`) and turns no
more. The three starts that leave had turns with u up to 0.41 (1777), 1.04 (1400), and 1.50 (1334)
before they left. **Mine:** so at their masses and their E c^2 (the number that does not change when
the start is scaled), the set {u >= h} of all states at a turn is not kept by the motion for any h
up to that, as it holds states from which a body leaves. A J for an undecided start of the same
masses and E c^2 would have to leave those states out, and u alone does not.

### 2. The pair's spin above its bound: J = "v > 0" (reason 7)

*What Leaf B needs:* v = s^2 / s*^2 - 1 > 0 at every turn, with s*^2 = n (G m1 m2)^2 / (2 W).

*Proved:* v >= d gives u >= d / (1 + d) (`spin_to_spare_is_energy_to_spare`, from the floor of
`tree_who_can_leave`). So this is a case of candidate 1 that asks for more, with a reason.

*Result.* Of the 11 undecided starts where v > 0 surely at some turn, it was lost later on 8 (100,
124, 179, 192, 220, 237, 460, 646), and kept so far on 3 (101, 1126, 1505). It was lost on 1334 and
1400 too, and kept on 1777 until it left. The witness where the third is far
(`the_spin_is_not_kept_where_the_third_is_far`): start 179, v from 0.0193 to 0.0195 at the turn at
266.8 s (R about 37, r at most 1.24) to -0.0062 to -0.0061 at the turn at 1260.6 s (R about 38).
Three of the six "three spins" starts (100, 460, 646) lost the spin of the pair that was near at a
turn. So reason 7 cannot be read off the start: the spin that holds the third now is not kept.

*In a mirror it is kept, exactly.* **Mine:** with the pair at x and -x in a plane and the third on
the axis, the third is as far from each of the two, d, and its pulls on them differ by
G m3 (2x) / d^3, which lies along the line of the pair. So it gives the pair no turning, and its
spin never changes. The run of `mirror` agrees: the bounds on v at all 45 turns have the numbers
from 0.487 to 0.598 in common (`the_spin_of_the_mirror_fits_one_number`). This is
reason 1a again, and not new.

### 3. One number that only rises, or only falls, from turn to turn

*What Leaf B needs:* a number L of the state at a turn with L at the next turn >= L now, and L >= L0
giving u >= e. The obvious L are u, v, and R.

*Result.* Refuted on 19 of the 22 starts with turns, for at least one of u, v, R, and for all three
on 15. The witness where the third is far
(`the_pair_energy_rises_and_falls_where_the_third_is_far`): start 1505, every turn at R >= 9.7 r,
u = 0.4100 to 0.4104, then 0.4118 to 0.4124, then 0.4105 to 0.4112 at its first three turns. On the
other three (89, 376, 1987) there were too few turns, or bounds too wide.

### 4. A mix a u + b v + c R that never falls

*What Leaf B needs:* some (a, b, c), not all 0, with a u + b v + c R never lower at a later turn
than at an earlier one. (Never higher is the same with -a, -b, -c.)

*How it is refuted.* If four changes D1 to D4 (each from one turn to a later one) have D4 = -(l1 D1
+ l2 D2 + l3 D3) with every l > 0 and D1, D2, D3 a basis, then only w = 0 has w . D >= 0 for all
four (`changes_that_fill_space_leave_no_mix_that_never_falls`). `space_filled` checks this on the
bounds by Cramer's rule: the determinant surely not 0, and each l surely above 0. The four are
guessed from the middles of the bounds, and only the check on the bounds decides.

*Result.* Refuted on 124, 1334, and 1400 at all turns, and on 237 at its 21 turns with
R >= 8 r (`no_mix_of_energy_spin_and_reach_never_falls_where_the_third_is_far`: the changes from
turn 1 to 2, 4 to 5, 8 to 9, and 16 to 17). Not found on the others. That is a limit of the search
(the first 30 pairs of turns, one or two apart, whose three changes are surely not 0) and of the
width of the bounds, not a sign of a mix that is kept. On `mirror` no mix can be refuted: v is
constant there, so b v never falls.

### 5. A band around the first value, from averaging: J = "|u - u0| <= b"

*What Leaf B needs:* b < u0, so that the band keeps u > 0. This is what averaging promises when the
far body is far: the pair's energy changes little over one trip.

*Result.* A turn with u >= 2 u0 leaves every such band. Refuted on 100, 124, 237, 1777, and on
`mirror`, which stays (`the_band_of_averaging_is_left_by_a_start_that_stays`: u = 0.3615 to 0.4120
at 18.8 s, then 1.3938 to 1.6052 at 25.0 s). So staying does not need the band: at turns where R is
near r the pair's energy changes by more than itself, also for a start that is proved to stay. Where
the third is far, u is slow (on 1505 it stayed between 0.4100 and 0.4265 over 30 turns), and no band
was left.

### 6. A closed curve of a return map, in a family with two free numbers

*What Leaf B needs:* a symmetry that leaves two free numbers, and a curve of the return map around
the start. Then the curve is a wall (note 4, theorem B).

*Result.* Not refuted, and shown for mirrors in `for_ever_fence` and for one named start in
`for_ever_fence_named`, each on a theorem that is a `sorry` there (Moser; Figueras, Haro, and
Luque). **It does not apply to any start that is left:** `kept_by` finds no symmetry in any of the
195 (`data/what_staying_needs.csv`).

### 7. A torus with three or four free numbers (KAM)

*What Leaf B needs:* the start lies on an invariant torus, and u >= e on it.

*Result.* Not refuted, and no run can refute or show it. Such tori fill a set of positive volume
for some masses (**textbook**, note 7, section 1.1). But the set has no inside, so a box of starts
is never within it, and digits only ever give a box. A wall made of tori is impossible here
(**mine**): the level of energy and spin of the planar problem, with the turn divided out, has 5
dimensions, and a torus of 3 cannot cut it in two. In a mirror family the level has 3 dimensions
and a torus of 2 can: that is candidate 6.

## What the failures teach

1. **At the turns that runs reach, nothing is slow.** At turns with R a few times r, u changes by
   more than itself from one turn to the next, also on `mirror`, which stays (u from 0.34 to 3.56
   over its 45 turns). So a J at every turn must allow u near 0 at some turns. Only J at far turns
   can hope to be simple.
2. **Where the third is far, u is slow, but not still.** On 1505 u moved between 0.4100 and 0.4265
   in 30 turns, and v between 0.579 and 0.676. On 179 v crossed 0 at turns with R about 37 r.
   Averaging makes the changes small per trip; it does not make their sum small, and Leaf B is about
   every trip.
3. **Leaf B's turns are rare, and S1 is large.** Every turn beyond S1 has R >= 16 rho0, and rho0 = G
   P / W is from 0.085 to 7.3 for these starts (`data/what_could_be_kept/starts.csv`). No undecided
   start had such a turn in its run. So a run cannot test a J in Leaf B's own scope, and a J that
   holds only there survives every run here, also u >= h.
4. **A level of u does not separate leaving from staying.** The three starts that leave had turns
   with u up to 0.41 (1777), 1.04 (1400), and 1.50 (1334), and their last placed turns had u of
   0.30, 0.0031, and 0.19. A high u at a turn did not keep the third.
5. **A J with an inside needs a wall.** In the planar problem the states at a turn, at the energy
   and spin of the start and with the turn divided out, have 4 dimensions. The edge of J is made of
   whole motions (Liouville), so it is a surface of 3 dimensions that the return to the next turn
   keeps (**mine**, for J with a smooth edge). A torus there has 2 dimensions, and cannot be that
   edge. A kept surface of 3 is a quantity conserved on it. Three bodies are not known to have any
   beyond energy, momentum and spin (Bruns and Poincaré, **textbook**, not read here), and in a
   mirror family the wall is a curve or a fixed spin. So the J that can be checked are walls, and
   walls need a symmetry.

## Ranking what survives

| Rank | Candidate | Could it prove Leaf B? | What is missing |
| --- | --- | --- | --- |
| 1 | 6, a curve in a mirror family | yes, and it does for mirrors | a symmetry: none of the 195 has one |
| 2 | 7, a KAM torus | true on a set of positive volume, for some masses (textbook) | that **this** exact start lies on a torus: no finite calculation shows it |
| 3 | 1 beyond S1, u >= h | it is Leaf B | everything: a reason why u stays above h at every far turn |

**The most promising for a start without symmetry is candidate 7, on a start like 1505**, whose
far body stays far (R >= 9.7 r at all of its turns) and whose u stayed in 0.4100 to 0.4265 over
its run. The exact lemma that is missing:

> *There is an invariant torus T of the planar three-body problem with the masses, E, and c of
> start 1505, such that the start lies on T, and u >= 2/5 at every turn of the far body on T.*

The first part has a proof only for starts that are made to lie on a torus. For a start that is
given by its digits, a proof would need that a whole box of starts stays, which no one knows for
any box in two or three directions (Herman's question, note 7). So for the 195 that are left, Leaf
B is **not** within reach of a kept quantity. Every candidate that a finite calculation could check
failed on a named start, or is Leaf B itself.

**What could still move it.** A smaller S1, made from the pair's own width in place of G P / W,
would put far more turns in Leaf B's scope, so that runs could judge candidates there. That is a
lemma about the far body only (`the_far_body_is_pulled_between_two_bounds_beyond_an_explicit_size`
with a sharper rho), and it would sharpen the tests, not answer the question.

## What was not done

- Nothing was run for more than 3705 s of motion or 1800 s on the clock. A longer run can refute
  more; it can never confirm a J.
- Turns whose pair the bounds could not name were skipped; skipping them cannot make a refutation
  wrong, as each J has to hold at every turn.
- Candidate 4 is linear in u, v, R. A mix that is not linear was not tried. The search for four
  changes tries pairs of turns one or two apart, among the first 30 whose changes are surely not 0.
- Candidates 6 and 7 were not run here. What is said of them comes from `for_ever_fence`,
  `for_ever_fence_named`, `kept_by`, and note 7.
- Leaf B beyond S1 was judged on two turns only, both of starts that leave.
