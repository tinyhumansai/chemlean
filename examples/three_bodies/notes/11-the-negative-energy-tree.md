# 11. With E < 0, what happens in the end, and what can be decided?

**The question.** Take any exact start of three bodies with energy E < 0, and a hit distance d.
What is its final motion, and which answers can a finite calculation prove? Notes 4, 5, 7, and 8
each looked at a part of this. [`negative_energy_tree.chem.py`](../negative_energy_tree.chem.py)
puts the whole question in one tree, and ends every leaf in one of four ways:

- **proved**: the prover checked it, in that file or in the file it names;
- **refuted**: a named start shows that it is false;
- **assumed**: a theorem from the literature, with its source;
- **sorry**: open, with a precise statement.

```sh
uv run chemlean examples/three_bodies/negative_energy_tree.chem.py             # about 20 s
uv run chemlean --sorries examples/three_bodies/negative_energy_tree.chem.py
```

**Verdict.**

- Of 27 leaves, 18 are proved, 1 is refuted, 4 are assumed, and 4 are a `sorry`. Seven of the
  proofs are new here.
- Every final motion with E < 0 is in the tree: a hit, HE, PE, OS, or B (the names are below).
- A finite certificate can say **no** to "they stay and never hit": for a hit and for HE, and
  always. It can say **yes** only in the symmetric families. For PE and OS neither side has a
  certificate here. That is now a checked theorem, and not a remark.
- What stays open is one question in two forms: leaf B for a given start, and Herman's question
  for the starts as a whole.

## The names

STAY says that there is a size S with all three distances at most S for all t. NOHIT says that all
three are at least d for all t. W = -E. Chazy (1922) sorted the final motions of three bodies.
With E < 0 these are left:

| Name | What happens |
| --- | --- |
| HE | one body leaves with a speed that tends to a number above 0; the other two are bound |
| PE | one body leaves, and its speed tends to 0 |
| OS | the size is not bounded, but comes back below one size again and again |
| B | all three stay within one size for ever |
| hit | two come within d, which ends the motion here |

The kinds where all three part (H, HP, P) cannot happen with E < 0. That is leaf 1.3.

## The tree

```text
Q  E < 0, d > 0: what is the final motion, and what does a finite certificate decide?
|- 1  What E < 0 gives at every moment
|  |- 1.1 1/r12 + 1/r13 + 1/r23 >= W / (G mu)                 proved here
|  |- 1.2 the nearest pair is within rho0 = G P / W            proved
|  `- 1.3 all three at least D apart => D <= G P / W           proved here
|- 2  The final motions
|  `- 2.1 no hit, no leaver with speed to spare: B, PE, or OS  proved, up to a textbook step
|- 3  Collisions, and the spin
|  |- 3.1 spin not 0: no triple collision (Sundman)            proved, joined by hand
|  |- 3.2 spin 0 rules out a triple collision                  refuted
|  |- 3.3 a mirror with spin 0 has two that meet              proved
|  `- 3.4 on a line two always meet                           proved
|- 4  The "no" side
|  |- 4.1 a hit that the bounds show is a hit                  proved
|  |- 4.2 a found escape passes every size                    proved
|  |- 4.3 a found escape is HE, never PE or OS                proved here
|  `- 4.4 every hit and every HE is found                     proved, up to textbook steps
|- 5  The "yes" side
|  |- 5.1 STAY <=> a margin at every turn                     proved, joined by reading
|  |- 5.2 A, B, C hold the far body at every turn             proved here
|  |- 5.3 B: a J carried from turn to turn                    SORRY
|  |- 5.4 J cannot be a funnel                                assumed: Liouville
|  |- 5.5 energy and spin hold no start                       SORRY: one step in words
|  |- 5.6 a bounded number cannot keep rising                 proved
|  |- 5.7 a reading reads a box, and a torus has none         assumed
|  |- 5.8 families where A, B, C are closed                   proved
|  `- 5.9 bounded motions of positive volume exist (KAM)      assumed
|- 6  PE and OS
|  |- 6.1 they exist with E < 0                               assumed: Alekseev 1968
|  |- 6.2 no certificate here settles them                    proved here
|  `- 6.3 a certificate of another kind for them              SORRY
`- 7  The decision question
   |- 7.1 "within S and no hit" is co-semi-decidable          proved, joined by reading
   |- 7.2 settled: hit, HE, and B in a family                 proved here
   `- 7.3 a yes for any other start                           SORRY: Herman's question
```

## What is new

1. **1.1, some pair is always near.** W <= U, as the motion T is at least 0. Each product of two
   masses is at most mu, the largest of them. So 1/r12 + 1/r13 + 1/r23 >= W / (G mu) at every
   moment: some distance is at most 3 G mu / W. It was known before as the nearest pair within
   G P / W (1.2). This is the same fact as a sum.
2. **1.3, the three never all part.** If all three distances are at least D, then D W <= G P. In H,
   HP, and P all three distances grow without bound, so none of them can happen. In the data, none
   of the 1,337 starts with E < 0 ended in *part*.
3. **4.3, a found escape is HE.** The escape test of `leaves_sooner` asks that
   w^2 = R'^2 - 2 G M / (R - A) be above 0, for a length A that holds the pair. With
   R'' >= -G M / (R - A)^2, `lasts` shows that R'^2 / 2 - G M / (R - A) never falls. So R' > u
   and R >= R0 + u t for ever, for each u < w. A PE body slows to 0, and an OS body comes back, so
   the test never fires on them. The pull bound is assumed in `throughout`, and comes from the rest
   of the test, joined by reading.
4. **5.2, the far body is held at every turn.** One induction resting on another, by
   `repeats(..., using=[earlier])` (ADR 25). The earlier one keeps the margin j >= e at every
   turn. The new one keeps D e <= B, with D the distance of the far body from the nearer of the
   pair. In `the_end_state` this step was joined by reading. Leaf B is still the `each` of the
   earlier induction: that is exactly what is open.
5. **6.2 and 7.2, which certificate settles which motion.** A small table of rules, each from a
   leaf: the hit test fires on hits only, and on all of them (4.1, 4.4). The escape test fires on
   HE only, and on all of it (4.3, 4.4). A J fires on B only (5.1, 5.2), and is known only in the
   families (5.8). The theorem checks that what is settled is then exactly the hits, the HE, and
   the B of a family, and that PE and OS get nothing.
6. **7.1, for a fixed S.** If a distance passes S at some time, `settled_by` to that time gives
   bounds that shrink with more bits, and the lower one passes S. If two come within d, it says A.
   So "within S and no hit" fails only in a way that is always found. The prover shows the one
   step with numbers. STAY names no S, so this does not make STAY co-semi-decidable.

## What was already in the folder, and is tied in

Leaves 1.2, 2.1, 4.2, and 5.6 are called. The others are checked to exist, as they take minutes:

- 3.1 `with_spin_not_zero_the_three_never_meet_at_one_point` (Sundman's theorem, joined by hand),
  3.2 `from_rest_at_the_corners_of_an_equilateral_triangle_all_three_meet`, and 3.3 for a mirror,
  all in `tree_collisions`. 3.4 is `on_a_line_with_energy_below_zero_they_collide` of
  `for_ever_cases`. All 124 starts on a line with E < 0 hit, as it says.
- 4.1 `a_found_a_is_true` of `settled_by_proof`. Note that the test is x + e <= 1.01 d, so a hit
  refutes NOHIT for 1.01 d, and not for d.
- 4.4 `a_hit_or_a_leaver_with_speed_to_spare_is_always_found` of `general_theorem`, which rests on
  the textbook steps listed there.
- 5.1 and 5.3 from `the_end_state`. 5.4 and 5.5 from `what_staying_rests_on`. 5.7 from
  `tree_what_is_left`.

## What is assumed

- **5.4.** A motion of this kind keeps volume (Liouville). With it, a bounded set that the motion
  never leaves is never entered either, so its edge is made of whole motions, and no J is a funnel.
- **5.7.** A surface of lower dimension, such as a KAM torus, has no volume, so it holds no box.
  The step that a reading of x0 reads a whole box is proved.
- **5.9.** KAM: for suitable masses, bounded motions fill a set of positive volume (Arnold 1963,
  Russ. Math. Surveys 18:6; Fejoz 2004, Ergodic Theory Dynam. Systems 24). Not read here.
- **6.1.** PE and OS motions exist with E < 0 (Alekseev 1968, Math. USSR Sbornik 5; also in Moser,
  *Stable and Random Motions in Dynamical Systems*, 1973). Not read here.

## What is open, and why

- **5.3, leaf B.** For an exact start with no symmetry, a set J of states, given by finite exact
  data, that holds x0 and that the motion carries from turn to turn. By 5.4 its edge is made of
  whole motions, and by 5.5 energy and spin do not make it. So J needs a number that the motion
  keeps on a region round x0, or a surface of motions that x0 is exactly on. Neither is known for
  any of the 89 starts that are left. For 9 of them, a separate run (`who_leaves_nearby`, on the
  branch `three-body-leafb-fable`, not merged here) found starts within 1/10^9 that are proved to
  leave or hit. So a J for those 9 would have to be thinner than that box: a surface, and not a
  region.
- **5.5.** The proof is in parts. The step that joins them into one path is in words, as the prover
  has no word for a path.
- **6.3, PE and OS.** A PE body slows to 0 and an OS body comes back, so the escape test, which
  needs a speed above 0 for ever, never sees them, and they are not bounded, so no J does. Nobody
  knows a finite certificate of another kind, for a given exact start.
- **7.3, Herman's question.** A certificate that reads x0 through bounds says the same of a whole
  box round x0 (5.7). So a yes for a start with no exact fact would show that a box of starts stays.
  Those motions come back near where they started (Poincare recurrence), so the set of motions
  that do would contain a box. Herman (ICM 1998) asked whether that set is nowhere dense. Such a
  yes would answer him with a no. A certificate that tests exact equations would need a family of
  starts other than the symmetries, and none is known.

**Why "co-semi-decidable at best".** NOHIT and "within S" are each "for all t": a failure is seen at
a finite time (7.1). STAY is "there is an S such that for all t". A yes for it needs an S and a
proof for all t together, and that is leaf B.

## The 2,000 starts

From [`any_start.csv`](../data/any_start.csv) (five minutes each) and
[`any_start_longer.csv`](../data/any_start_longer.csv) (two hours each, for the 195 left). The
newer copy of the second was taken from the branch where the runs were made, on 2026-12-11.

| Leaf | Starts with E < 0 | In five minutes | In two hours |
| --- | --- | --- | --- |
| 4.2 and 4.3: HE, or a hit later, by the escape witness | 855 | 780 | 75 |
| 4.1: a hit within 1.01 d | 393 | 362 | 31 |
| of those, on a line (3.4) | 124 | 124 | 0 |
| 5.8: in a family | 0 | | |
| 5.3 or 6.3: B, PE, or OS, open | 89 | | 89 |
| all | 1,337 | | |

Of the 89 that are open, 19 runs had not ended. By what `what_is_left_to_show` says they would
need: 6 one energy, 71 one energy of any pair, 12 three spins. A "leaves" of `any_start` says that
one body leaves for good, unless two of them hit later. Both refute "they stay and never hit".

## Where this stops

- The joins between leaves in other files are by reading, as in those files.
- 7.2 is about the certificates of this folder. That no other kind can do better is 6.3 and 7.3,
  and those are open.
- Nothing here says that any of the 89 stays.
