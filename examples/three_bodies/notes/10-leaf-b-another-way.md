# 10. Leaf B another way: how wide could J be?

**The question.** Leaf B of [`the_end_state.chem.py`](../the_end_state.chem.py) is open for the 94
starts that two hours did not settle. It asks for a set J of states, with the start x0 in it, that
the motion never leaves, and in which the three stay within a size and no two come within d =
1/1000 m. That file says what J can be: *a region round x0* on which some number is kept, or *a
surface of motions that x0 lies on exactly*. Notes 8 and 9 looked for J and found none. This note
turns round and asks what a J, if there is one, **cannot** be.

**The direction, and why it was chosen** (decided before any run). Look for an exact start *near*
x0 that provably leaves or hits. Such a start is in no J. If it lies within delta of x0, then no J
for x0 holds the box of half-width delta round x0: the first kind of J is refuted at that width,
with an exact witness. This is not one of the roads that are closed. It builds no wall and no
funnel, it uses no KAM theorem, and it tries no formula for J. It uses the one thing that this
folder can prove about a start with no symmetry: that it leaves, or hits. What it could prove: an
upper bound on how wide any J round a named start is, and with it a bound on every proof that
follows a box of starts (a KAM torus with a box round it, a Taylor model, a fence): such a box
has to be narrower than delta. What a negative result would teach: a start with no such neighbour,
at any delta that was tried, is where a region J is still possible, and so where notes 9 should
look. (After the runs: both came out, for different starts.)

**Verdict.**

- **For 42 of the 94 starts, a neighbour within 1/1000 is proved to leave or to hit; for
  24 of them, a neighbour within 1/10^9.** So for those 24 no J holds the box of
  half-width 1/10^9 round the start, in places and velocities. For 30 starts the neighbour
  *leaves* (14 within 1/10^9), which needs no size of a hit.
- **3 of the 94 starts were proved to end themselves:** 1917 (two hit), 1949 and 1991 (one
  leaves). They are settled, so 94 becomes 91. Float runs had pointed at them, and exact runs
  of 42 to 65 minutes proved it.
- **For 52 starts no neighbour was proved,** and for 43 of them no float run even guessed
  one. 33 of those 43 are two nested ellipses now, in the
  table of note 9. These are the starts for which a J with an inside is not ruled out here.
- **Nothing here says that a start without a symmetry stays.** Leaf B is as open as it was. What
  is new is a bound on J, start by start, and a split of the open starts in two kinds.

Tags as in notes 7 and 8: **proved** (by a program here, up to what it says it rests on),
**mine** (my own step in words, checked by nobody else), **measured** (a float run: a guess, and
no proof).

## 1. The step

A state of J stays, with no hit: that is what leaves B and C give, by the induction of
`the_three_leaves_give_the_margin_at_every_turn` and by `a_pair_that_keeps_back_holds_the_third`.
So:

> If an exact start y leaves, or two of its bodies come within d, then y is in no J. If y is
> within delta of x0, in every number of its places and velocities, then no J for x0 holds the
> box of half-width delta round x0.

This is plain logic (**mine**, and no program checks it; `how_wide_j_could_be` says it in its
docstring). It refutes a family of J for a named start, as note 8 did, but the family is given by
its *shape*, a box round the start, and not by a formula.

What `any_start` proves of y is `leaves` with `first`: the body that is named leaves for good,
unless two of the three hit later (`leaves_sooner`, and what `general_theorem.chem.py` lists). In
both cases y does not stay with no hit. Or it proves `hit`: two came within d, give or take 1%.
A `hit` depends on d = 1/1000 m, and a `leaves` does not, so the tables count them apart.

## 2. How the runs were made

[`who_leaves_nearby_map.py`](../who_leaves_nearby_map.py) does it in two parts.

*Neighbours.* `near(number, delta, k)` takes `any_start_map.draw("litmas", number)`, keeps the
masses, and moves each number of each place and velocity by -delta, 0, or +delta, drawn from the
seed `near/number/delta/k`. All numbers stay fractions. delta is 1/1000, 1/10^6, or 1/10^9. The
places of a drawn start are whole 1/1000, so a neighbour at 1/1000 is a start that `draw` could
have given, as far as its places go.

*A guess, in floats* (**measured**). Each neighbour is followed by a Runge-Kutta rule of Dormand
and Prince with a step that keeps the error of one step below 1e-11, in plain Python floats. The
run notes the first time at which two are within 1.01 d, or at which one body is 30 times the
size of the ellipse of the other two away from their middle, moving out, with energy to spare. It
stops there, at the end of its time, or after 1,500,000 steps (`slow`). Two passes:

- 600 s of motion: the 94 starts and 8 neighbours for each delta, 2350 runs.
- 2400 s: the 59 starts with no neighbour that was guessed to end in the first pass, but for 4
  whose runs were all `slow` (376, 1098, 1101, 1916), with 4 neighbours for each delta, 767 runs.

*The proof* (**proved**). For each start and delta, the neighbours that were guessed to end
soonest (two in the first pass, one in the second) were given to
`any_start.what_happens_to(rows, 1/1000, first=True)`, which follows them with the exact bounds
of `settled_by`. Each had 2400 s on the clock in the first pass and 4800 s in the second. The
guess only chose which neighbours to ask. It is not used in any answer: 20 of the
123 answers were of the other kind than the guess (a hit where a body was guessed to
leave, or the other way), and they count as what was proved.

All of it ran on 2026-12-11, on a machine with 95 cores at a load of 40 to 110, with up to 44
processes.

[`who_leaves_nearby.chem.py`](../who_leaves_nearby.chem.py) reads the two tables. It checks with
fractions that each neighbour has the masses of its start and is within its delta
(`each_neighbour_is_within_its_delta`), and follows the three quickest again itself
(`the_quickest_are_proved_again_here`). The rest are read from the table, as their runs took
48 hours of processor time in all.

## 3. What was proved

160 neighbours were followed with exact bounds: 67 leave, 56 hit, and
37 ran out of time. This is what the program prints:

```text
94 starts not settled; 160 neighbours followed with exact bounds:
    67 leave, 56 hit, 37 ran out of time
delta 1/1000: a neighbour proved for 31 starts; the least delta of 9
    98 100 292 300 306 1149 1769 1799 1965
delta 1/1000000: a neighbour proved for 28 starts; the least delta of 9
    341 379 422 882 1288 1652 1665 1867 1922
delta 1/1000000000: a neighbour proved for 24 starts; the least delta of 24
    101 317 350 470 554 663 722 829 893 1072 1129 1181 1296 1390 1452 1484 1625 1749
    1790 1835 1925 1949 1967 1991
by a neighbour that leaves alone, which needs no size of a hit: 30 starts; at delta 1/10^9: 14
the start itself was proved to end: 1917 (hit), 1949 (leaves), 1991 (leaves)
no neighbour proved: 52
    71 89 124 179 192 220 237 262 376 380 386 460 530 646 707 726 785 837
    1059 1098 1101 1102 1126 1147 1185 1265 1306 1320 1329 1492 1502 1505 1522 1532 1544 1557
    1564 1609 1614 1639 1641 1680 1739 1743 1772 1916 1917 1944 1947 1955 1987 1996
```

Three of the witnesses, with what the exact run said:

```text
 554  delta 1/10^9  k 4  leaves: body 0, sure at 348.8 s of motion, 1644 steps, 152 bits
 341  delta 1/10^6  k 1  leaves: body 1, sure at 688.6 s, 15148 steps, 144 bits
 101  delta 1/10^9  k 3  hit: bodies 0 and 2, at 2053.5 s, 19707 steps, 224 bits
```

554 needs "one energy, of any pair". 341 is one of the 7 starts where Hill keeps a pair, so that
only body 1 can leave, and in its neighbour body 1 does. 101 is one of the "three spins" starts,
where each pair holds its third by its spin now: a neighbour at nine digits has a hit.

The longest proof was sure at 7546 s of motion, and the most bits that one needed were
248.

**What a witness at 1/10^9 means.** x0 and y agree to nine digits in every number. The exact run
of y is a proof that y does not stay with no hit. If x0 stays, then the two motions part at some
time, and every method that cannot tell x0 from y, for example one that follows a box of starts
wider than 1/10^9, or one that reads the start to fewer than nine digits, cannot prove that x0
stays. This is `a_reading_of_one_start_is_a_reading_of_those_near_it` of `tree_what_is_left`, with
a number in it.

**What it does not mean.**

- It does not say that x0 leaves. 9 starts were followed themselves, where a float
  run guessed an end (section 4).
- y has an energy and a spin of its own. A J that lies in the level of energy and spin of x0, and
  is a region only within that level, is not judged: no neighbour here is on that level. To
  judge it one would need neighbours with the same E c^2, which these are not.
- A surface of motions with no inside, such as a torus of note 9, holds no box. It is not judged.

## 4. The starts themselves

The first pass also followed each start itself in floats. It guessed that 9 of them end within
600 s (89, 317, 893, 1484, 1835 hit; 1129, 1917, 1949, 1991 leave), and the second pass 2 more
(1925 leaves, 1944 hits). The 9 of the first pass were given to `any_start` with 5400 s each
(the last column is the time on the clock).
The 2 of the second were not: their guesses are at 1618 s and 2201 s of motion, too far for the
time that was left.

```text
   89  guessed hit    proved late           sure at       - s      - steps    - bits  5400 s
  317  guessed hit    proved late           sure at       - s      - steps    - bits  5400 s
  893  guessed hit    proved late           sure at       - s      - steps    - bits  5400 s
 1129  guessed leaves proved late           sure at       - s      - steps    - bits  5400 s
 1484  guessed hit    proved late           sure at       - s      - steps    - bits  5400 s
 1835  guessed hit    proved late           sure at       - s      - steps    - bits  5400 s
 1917  guessed leaves proved hit    who 1 2 sure at 1434.92 s  34559 steps  216 bits  2970 s
 1949  guessed leaves proved leaves who 0   sure at 3016.34 s  21176 steps  216 bits  2536 s
 1991  guessed leaves proved leaves who 2   sure at 535.786 s  44552 steps  120 bits  3918 s
```

So 1917 (two hit), 1949 (one leaves), and 1991 (one leaves) are refuted, as the 101 before them
were, and 91 starts are open at B. [`any_start_longer.csv`](../data/any_start_longer.csv) lists
them as `waiting`; it is the table of an earlier run and is not changed here. The float guess
of the kind was wrong for 1917, which hits before it leaves. Where the exact run was late,
nothing is known: a float run that has gone on for hundreds of seconds says little about a
motion that magnifies errors.

## 5. What the float runs guess, beyond what was proved

All of this section is **measured**, in floats, and proves nothing.

| Pass | delta | neighbours | guessed to leave | guessed to hit | neither | slow |
| --- | --- | --- | --- | --- | --- | --- |
| 600 s, 94 starts | 1/1000 | 752 | 53 | 42 | 620 | 37 |
| | 1/10^6 | 752 | 51 | 39 | 622 | 40 |
| | 1/10^9 | 752 | 31 | 38 | 643 | 40 |
| 2400 s, 59 starts | 1/1000 | 236 | 10 | 8 | 178 | 40 |
| | 1/10^6 | 236 | 5 | 8 | 181 | 42 |
| | 1/10^9 | 236 | 13 | 7 | 176 | 40 |

- 31 starts had a neighbour that was guessed to end within 600 s, and 20 more within 2400 s. For
  43 none was: for 13 of them every run was `slow` (a close pair that takes too many steps: 376,
  386, 726, 1059, 1098, 1101, 1505, 1564, 1641, 1743, 1916, 1947, 1987), and 30 had runs that
  went to the end with all three together.
- The share that was guessed to end in 600 s falls only from 95 of 752 at 1/1000 to 69 of 752
  at 1/10^9. Where neighbours end at all, the motion magnifies a change of 1/10^9 to the size of
  the whole within the run, so how near the neighbour is matters little.
- **The two kinds.** With the classes of note 9 (`data/kam_for_the_195.csv` on the branch
  `three-body-kam-195`, read from there and not copied): of the 46 that are two nested ellipses
  now, 10 have a proved neighbour and 36 have none; of the 48 whose ellipses cross, 32 have one
  and 16 have none. So the starts with a proved
  neighbour are mostly those whose two ellipses cross, and the starts with none are mostly two
  nested ellipses, with the third far.

## 6. What this says about Leaf B

1. **For the starts of the first kind, a J with an inside is not there to be found at any width
   that a run can use.** For 24 starts no J is as wide as 1/10^9. Nothing was found that
   stops this at 1/10^9: the share of neighbours that a float run guessed to end falls little
   from one delta to the next (section 5). If the
   same holds at every delta, x0 is a limit of starts that do not stay, and a J for it has no
   inside at all. Then only the second kind of J is left, a surface that x0 is exactly on, and
   note 9 says why no finite calculation puts an exact start on one. **Mine**, and a guess past
   1/10^9. Herman's question, as note 7 quotes it, asks whether this is so for every start: a
   yes would make the starts that stay nowhere dense. It was not read again here.
2. **For those starts Leaf B may well be false.** 3 of the 9 that a float run pointed at
   were proved to end. The others of the first kind have neighbours that end, most of them at nine digits, and
   no reason is known why they should not end too. A longer exact run is the one tool that can
   settle them, and only with a no.
3. **The starts of the second kind are where a proof that a start stays would have to begin.**
   43 starts had no neighbour that a float run saw end, at any delta (for 13 of them the runs
   were too slow to reach their time, so they say less). They are
   the candidates of note 9 again (376 and 1505 are among them), found another way. For them
   this note has no bound on J. It has no proof either: that a neighbour did not end in 2400 s
   of a float run says nothing about for ever.
4. **A bound for the Taylor-model work.** A proof that follows a box of starts round x0 has to
   use a box narrower than the delta of this table. For the starts of the second kind the table
   gives no such bound, which is the better news for that work.

## 7. What was not done, and the weakest points

- **Only three widths, and a few neighbours.** At most 8 neighbours for each delta were guessed,
  and at most 2 proved. "No neighbour proved" is a limit of the search, not a finding.
- **No neighbour on the level of x0.** The neighbours change the energy and the spin (section 3).
  A search among starts with the same masses and the same E c^2 would judge a J within the level.
  It needs neighbours that solve an equation of degree 4 exactly, and was not tried.
- **The float rule is a guess and is used as one.** Its guess of the kind was wrong 20
  times of 123, and 37 of its guesses were not proved in the time given.
- **`leaves` with `first`** stops when one body leaves, and does not ask whether the two that
  remain hit later. Either way the neighbour is not in J. It is not the `final` answer of
  `any_start`.
- **The step of section 1 is in words.** It joins the leaves of `the_end_state` with an answer of
  `any_start` by reading.
- **No paper was read for this note.** It rests on the programs of this folder, and cites notes
  7 and 9 for what they read. The classes of note 9 are taken from its table as they are.
- **The witnesses were not run a second time**, but for the three quickest. The table says how
  many steps and bits each took, and `near` gives each one again.
