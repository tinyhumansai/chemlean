# 8. What would a kept quantity be, and which candidates fail?

**The question.** `what_staying_rests_on.chem.py` (reason 8) leaves one leaf open, Leaf B here. For a
start with E < 0 and no hit, find a statement J on the state at each turn of the far body with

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
- **Leaf B's own turns were almost never reached.** Every turn beyond S1 has R >= 16 rho0, with
  rho0 = G P / W. In runs of up to 5000 s, only the two starts that leave had such a turn, one
  each. So the refutations below are of J at the turns that the runs reach, and not of J beyond S1.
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
of a later one where R R' < 0 surely, with the same pair all the way. The values of u and v at the
turn are those at either end, widened by what their rates allow over the window:
|E_pair'| <= n |v12| G m3 (1 / r13^2 + 1 / r23^2) and |s'| <= n r12 G m3 (the same), with the
distances that `_no_nearer_than` gives for each step and a speed from T = E + U. The bounds hold
for every turn in the window (**mine**: the argument is in the map's docstring, and I checked by
reading that the step's bounds are the ones it uses). Floats only print.

[`what_could_be_kept.chem.py`](../what_could_be_kept.chem.py) reads the rows and judges each
candidate with fractions. Two steps are shown by the prover: `spin_to_spare_is_energy_to_spare`
and `changes_that_fill_space_leave_no_mix_that_never_falls`. The rest is exact comparison of the
bounds.

The starts, all drawn by `any_start_map.draw("litmas", n)` and all with E < 0:

- undecided after two hours (`data/any_start_longer.csv`, "late" or "waiting"): RUNLIST
- that one body leaves, final, by `any_start` (same table): 1334, 1400, 1777
- `mirror`: masses 1, 1, 1/2; the pair at (+-1/2, 0, 0) moving at +-3/4 along y; the third at
  (0, 0, 4) at rest. `any_start` says *stay* of it with no run, by reason 1a.

Each was followed to 5000 s, or for at most 3300 s on the clock, on 2026-12-11, at a load of about
95 on 95 cores. RUNTABLE

## The candidates, one by one

`turns` is how many turns the run placed; 1 to 5 are the candidates below; `all` is "any J at all".
`fails` means refuted with a witness; `-` means not refuted by this run; `n/a` (candidate 2) means
that v > 0 did not hold at the first turn, so the candidate does not start. For candidate 3 the
letters are the numbers that surely rose between two turns and surely fell between two others.

VERDICTS

### 1. The pair's energy above a level: J = "u >= h"

*What Leaf B needs:* h <= u at the first turn, and u >= h at every later turn (beyond S1).

*Result.* A run refutes exactly the levels h from the least u that it saw (its upper bound) up to u
at the first turn. It can never refute a level below the least u seen, as u > 0 at every turn
beyond S1 (`at_a_turn_the_pair_keeps_back`). So this J survives every run of an undecided start,
for a small enough h. That is Leaf B said again, with e = h, and the run says nothing about the
next turn. LEVELS

**On a start that leaves, every J fails, this one included.** J at a turn gives turns without end,
but once `leaves` is sure the leaver keeps a speed away from the pair (`leaves_sooner`) and turns no
more. The three starts that leave had turns with u up to LEAVEMAX before they left. **Mine:** so at
their masses and their E c^2 (the number that does not change when the start is scaled), the set
{u >= h} of all states at a turn is not kept by the motion for any h up to that, as it holds states
from which a body leaves. A J for an undecided start of the same masses and E c^2 would have to
leave those states out, and u alone does not.

### 2. The pair's spin above its bound: J = "v > 0" (reason 7)

*What Leaf B needs:* v = s^2 / s*^2 - 1 > 0 at every turn, with s*^2 = n (G m1 m2)^2 / (2 W).

*Proved:* v >= d gives u >= d / (1 + d) (`spin_to_spare_is_energy_to_spare`, from the floor of
`tree_who_can_leave`). So this is a case of candidate 1 that asks for more, with a reason.

*Result.* SPINS

*In a mirror it is kept, exactly.* **Mine:** with the pair at x and -x in a plane and the third on
the axis, the third is as far from each of the two, d, and its pulls on them differ by
G m3 (2x) / d^3, which lies along the line of the pair. So it gives the pair no turning, and its
spin never changes. The run of `mirror` agrees: every bound on v holds the same number. This is
reason 1a again, and not new.

### 3. One number that only rises, or only falls, from turn to turn

*What Leaf B needs:* a number L of the state at a turn with L at the next turn >= L now, and L >= L0
giving u >= e. The obvious L are u, v, and R.

*Result.* MONOTONE

### 4. A mix a u + b v + c R that never falls

*What Leaf B needs:* some (a, b, c), not all 0, with a u + b v + c R never lower at a later turn
than at an earlier one. (Never higher is the same with -a, -b, -c.)

*How it is refuted.* If four changes D1 to D4 (each from one turn to a later one) have D4 = -(l1 D1
+ l2 D2 + l3 D3) with every l > 0 and D1, D2, D3 a basis, then only w = 0 has w . D >= 0 for all
four (`changes_that_fill_space_leave_no_mix_that_never_falls`). `space_filled` checks this on the
bounds by Cramer's rule: the determinant surely not 0, and each l surely above 0. The four are
guessed from the middles of the bounds, and only the check on the bounds decides.

*Result.* MIXES

### 5. A band around the first value, from averaging: J = "|u - u0| <= b"

*What Leaf B needs:* b < u0, so that the band keeps u > 0. This is what averaging promises when the
far body is far: the pair's energy changes little over one trip.

*Result.* A turn with u >= 2 u0 leaves every such band. BANDS

### 6. A closed curve of a return map, in a family with two free numbers

*What Leaf B needs:* a symmetry that leaves two free numbers, and a curve of the return map around
the start. Then the curve is a wall (note 4, theorem B).

*Result.* Not refuted, and shown for mirrors in `for_ever_fence` and for one named start in
`for_ever_fence_named`, each on a theorem that is a `sorry` there (Moser; Figueras, Haro, and Luque).
**It does not apply to any start that is left:** `kept_by` finds no symmetry in any of the 195
(`data/what_staying_needs.csv`).

### 7. A torus with three or four free numbers (KAM)

*What Leaf B needs:* the start lies on an invariant torus, and u >= e on it.

*Result.* Not refuted, and no run can refute or show it. Such tori fill a set of positive volume
for some masses (**textbook**, note 7, section 1.1). But the set has no inside, so a box of starts
is never within it, and digits only ever give a box. A wall made of tori is impossible here
(**mine**): the level of energy and spin of the planar problem, with the turn divided out, has 5
dimensions, and a torus of 3 cannot cut it in two. In a mirror family the level has 3 dimensions
and a torus of 2 can: that is candidate 6.

## What the failures teach

1. **At the turns that runs reach, nothing is slow.** TEACH1
2. **Where the third is far, u is slow, but not still.** TEACH2
3. **Leaf B's turns are rare, and S1 is large.** TEACH3
4. **A level of u does not separate leaving from staying.** On the two starts that leave and reach
   R >= 16 rho0, the last turns had u of LEAVEMAX, well above 0, and the body left anyway.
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
| 2 | 7, a KAM torus | for some starts it is likely true | that **this** exact start lies on a torus: no finite calculation shows it |
| 3 | 1 beyond S1, u >= h | it is Leaf B | everything: a reason why u stays above h at every far turn |

**The most promising for a start without symmetry is candidate 7, on a start like 1505**, whose
far body stays far (R >= 8 r at all of its turns) and whose u stayed in U1505 over its run. The exact
lemma that is missing:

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

- Nothing was run for more than 5000 s of motion or 3300 s on the clock. A longer run can refute
  more; it can never confirm a J.
- Turns whose pair the bounds could not name were skipped; skipping them cannot make a refutation
  wrong, as each J has to hold at every turn.
- Candidate 4 is linear in u, v, R. A mix that is not linear was not tried. The search for four
  changes tries pairs of turns one or two apart, among the first 30 whose changes are surely not 0.
- Candidates 6 and 7 were not run here. What is said of them comes from `for_ever_fence`,
  `for_ever_fence_named`, `kept_by`, and note 7.
- Leaf B beyond S1 was judged on two turns only, both of starts that leave.
