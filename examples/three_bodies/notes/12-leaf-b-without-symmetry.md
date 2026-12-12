# 12. Leaf B without a symmetry: what a closed motion gives, and what it does not

**The question.** Leaf B of [`the_end_state.chem.py`](../the_end_state.chem.py) asks, for a start
with E < 0 and no symmetry, for a set J of states with the start in it, that the motion carries
from turn to turn, and on which the three stay near and no two hit. It is closed for mirrors, for
the shapes of Lagrange and Euler, and nearly for one mirror start by KAM. **It is open for every
start without a symmetry.** Which road is left, and how far does it go?

**Verdict.**

- **Proved: three motions of three bodies with no symmetry kept by the motion stay together for
  ever and never hit.** Each is a *closed motion*: it comes back to its own start, turned by an
  angle, so it repeats for ever. J is the motion itself. Two of the three have **no symmetry at
  all**, also not a mirror in time, and that is proved too. One of those two has masses 3, 4, 5.
  These are the first motions in this folder that are shown to stay with no symmetry to lean on.
- **Not proved: that any exact start stays.** The start of each closed motion is known to 15 or
  18 digits, in a box, and not as fractions. So leaf A, "the start is in J", holds for a start
  that the proof shows to exist, and for none of the 195. **Leaf B, as the end state asks it,
  for an exact start in fractions, is as open as before.**
- **Nothing is said of the starts next to these.** J is a curve with no inside. For the motion of
  masses 3, 4, 5 without symmetry, floats say that the starts next to it move away.

So this is an advance on *which motions stay*, and none on *which exact starts stay*. The second
is the open problem (Herman's question, note 7), and nothing here makes it smaller.

Tags as in notes 7 to 9: **proved** (by a program here, up to what it says it rests on), **mine**
(my own step in words, checked by nobody else), **textbook**, **float** (a calculation in
floats, with no bound). Sources say how they were read.

## 1. The roads, and why this one

Four roads were on the table. A fifth is in section 5.

**Road 3, walls after reducing: closed, for a reason that can be counted.** The hope was that the
planar problem, on a level of energy and spin and with the turn divided out, has two free numbers,
so that a closed curve of a return map is a wall, as for the mirror starts. It has three (**textbook**;
note 9 counts it, and Voyatzis, Kotsialos and Hadjidemetriou say so of the same frame: "the general
planar three-body problem ... is reduced to three degrees of freedom", abstract read). Three bodies
in a plane have 6 places. The centre at rest takes 2, and the spin with its turn takes 1. The level
of the energy then has 5 dimensions and a section of it 4, and a kept curve, or a kept torus of 2,
cuts a space of 4 into no inside and outside. Two free numbers are left only when a symmetry takes
one more, and that is the mirror family again. 30 of the 195 are planar, 18 of them still open
(`data/what_staying_needs.csv`, `data/any_start_longer.csv`), and none has a symmetry. So the
pipeline for the mirror start B2 cannot be aimed at any of them.

**Road 2, KAM in three or four free numbers, with an exact start: closed by note 9.** A torus
fences nothing there, so the start would have to lie exactly on it, and that is an endless list of
conditions on a number that the start gives only as a limit. I found no way to build a start in
fractions for which they can be shown. (**mine**, as in note 9.)

**Road 1, a closed motion in a box: taken.** A closed motion needs no wall and no torus. It is a
whole motion, so Liouville has nothing against it (`no_wall_is_crossed_one_way_only`). It stays
because it repeats, and that is shown by one finite calculation: four equations with a zero in a
box. The method is known. Kapela and Zgliczynski proved the figure eight and other closed
motions of equal masses this way, and Kapela and Simo did it without using a symmetry
([arXiv:math/0304404](https://arxiv.org/abs/math/0304404), Nonlinearity 16 (2003) 1899, abstract
and section 2 read; Kapela and Simo, Nonlinearity 20 (2007) 1241,
[preprint](https://ww2.ii.uj.edu.pl/~kapela/papers/nosym.pdf), abstract and sections 1, 3, 4 read).
Both are for equal masses, where bodies can be swapped. I found no such proof for three different
masses, but I did not search for long, so do not read this as "new".

What it can and cannot do was clear before the work: it proves that *a* motion stays, in a box, and
never that a start given in fractions does. I took it because it is the only road on which
something about starts without symmetry can be proved at all today, and because the folder had no
such motion.

**Road 4, a start in fractions on a closed motion: closed, most likely.** The start of a closed
motion solves equations made with the motion itself, which is not a polynomial. Nothing known
makes such a zero a fraction, apart from the shapes of Lagrange and Euler, which the folder has
(**mine**; not a proof that none exists).

## 2. What is proved

[`leaf_b_without_symmetry.chem.py`](../leaf_b_without_symmetry.chem.py) (15 s) and
[`leaf_b_three_alike.chem.py`](../leaf_b_three_alike.chem.py) (about 4 minutes). G is 1, and
lengths are in units of the gap of bodies 1 and 2 at the start.

| | near Lagrange's triangle | three alike | three alike, with no symmetry |
| --- | --- | --- | --- |
| masses | 100, 2, 1 | 3, 4, 5 | 3, 4, 5 |
| the start is known to | 3.6e-15 | 3.6e-15 | 2.2e-19 |
| time of a round, at most | 0.7041 | 2.8908 | 11.8005 |
| distances, for all t | 0.82 to 1.17 | 0.69 to 2.9 | 0.075 to 4.74 |
| E < 0 | proved | proved | proved |
| ever in one line | never (proved) | yes (float) | yes (float) |
| no symmetry that the motion keeps | proved | proved | proved |
| not its own mirror in time | proved | it is one (float) | proved |
| a start next to it (float) | stays near, to first order | stays near, to first order | moves away, x 1.5 a round |

**Proved**, for each: there is a start x* in the named box such that the motion from x* is at x*
again, turned, after one round; E < 0; and for all t, before and after, the three distances are
between the two numbers. That is STAY and NOHIT of `the_end_state` for x*, with those numbers as
S and d.

**The first** goes round the triangle of Lagrange, which is steady for these masses (Routh's test,
**textbook**). It is one of the closed motions that Lyapunov's centre theorem gives there
(**textbook**; not used). It is not Lagrange's own motion, whose triangle keeps its shape: two
sides differ at the start (**proved**).

**The second** is two bodies close and a third round them, the first kind that Poincare
described. The search began on a line with the speeds across, so it is its own mirror image in
time (**float**), and the proof does not use that.

**The third** is the one to look at. Bodies 1 and 2 swing on a long, thin path, 12 times a round,
from a gap of 1 to about 1/10. Body 3 goes round once, from 2.6 to 4.3 away. Masses of one size,
strong pulls, no symmetry: it is of the kind that the 195 are.

**No symmetry at all** (**proved**, with the argument in words, **mine**). The symmetries of the
plane problem with three different masses are the turns, the mirror, the run backwards, and both
at once.

1. Mirror alone, and backwards alone: each turns the spin round. The spin is not 0.
2. Both at once, R, keeps the spin. If R took the motion to itself, turned and at another time,
   then R x(t) = x(t0 - t) for all t, so the state at t0 / 2 is its own image. Then some mirror
   line holds all three, and each velocity is across it, so the three are in one line and all
   three distances are at rest. The program shows that on every box of the round the three are
   surely not in one line, or one distance is surely not at rest.

For the first motion the three are never in one line, which is more. So no state of these two has a
symmetry in the sense of `kept_by`, and the motions as wholes have none.

**What the leaves are, for these.** J is the set of states of the closed motion, and all states
turned from them. B: the motion carries J to itself. C: on J no two are nearer than d and none
farther than S; the margin of the pair at a turn follows from STAY by
`at_a_turn_the_pair_keeps_back`. A: holds for x*.

## 3. How it is proved, and what it rests on

1. **Laws without roots.** 1 / r of each pair is followed as a number of its own, with
   (1 / r)' = -(d . d') / r^3. The prover shows that it stays 1 / r
   (`one_over_the_distance_needs_no_root`). So the laws are polynomials, and every bound is made
   with sums and products of whole numbers.
2. **Forms.** A start has four free numbers, each within 2^-48 of a middle. Each number of the
   motion is kept as c + a . s + [-e, e]: a middle, a slope for each free number, and a bound on
   the rest, in units of 2^-256. The slopes carry how the motion hangs on the start, so no second
   calculation for the derivative is needed.
3. **Steps.** A Taylor series in time of order 24. What it leaves out is bounded on a box that the
   motion cannot leave in the step (Picard and Lindelof, and Lagrange's rest: **textbook**, one
   `sorry` that names all three facts).
4. **The equations.** With body 2 at r = (1, 0) seen from body 1 and r' fixed, "back at the start,
   turned" is four equations G(s) = 0 for the four free numbers of body 3. The moment of return is
   where r . r' - lean |r|^2 is 0 again. Its rate is bounded away from 0, so the moment is one and
   changes evenly with s.
5. **The zero.** G lies within c + A s + [-E, E]. If each row of |1 - C A| + |C c| + |C| E is
   below 1, for any matrix C, then s - C G(s) maps the cube into itself, and Brouwer's theorem
   (**textbook**, a `sorry`) gives a fixed point, which is a zero of G. The test is done exactly.
   The first motion uses 0.0023 of the 1, the second 0.04, the third 0.06.
6. **The two numbers that the equations leave out.** Four equations fix r, r', and d at the
   return. Energy and spin, which the motion keeps (`energy_spin_and_push_stay`), then fix d' up to
   one sign, and bounds on that sign at the start and at the return settle it
   (`energy_and_spin_tell_the_third_body`). Kapela and Simo meet the same point and deal with it
   in their Theorem 4.5.
7. **Legs, for the long round.** Followed in one piece, the rest e of a form grew about 10^8 times
   in each swing of the pair (measured), though the true motion spreads by a factor near 1. The
   third motion has 12 swings. So its round is cut into 12 legs, each from a box of its own with 8
   free numbers, and the equations ask that each leg ends in the next box: 92 equations in 92
   numbers, and one test for all.

**What a reader has to trust.** The two textbook facts. That the bounds of the forms are right: they
are argued in the docstrings, and no second program checks them. A second reader (another agent,
told to look for errors and not for praise) went through each helper and the logic, tried 20,000
random cases of each helper against fractions, and found no error; it also followed the first two
motions with mpmath, sharing no code, and came back to the start to 1e-17. A second round, on the legs, found one error: the test of
point 5 allowed a room of exactly 1, where C could be all zeros and prove nothing. It now asks for
less than 1. No result hung on it, as the rooms are 0.0023, 0.04 and 0.06. It also followed the
third motion with mpmath: back at the start to 1e-21, each of the 11 stops met to 1e-21, and
nowhere nearer than 0.63 to being its own mirror image in time. That is a check, not a proof. The algebra of points 1 and 6 is shown by the prover.

**What was not trusted.** The floats that found the motions. The middles of the boxes come from
Newton's rule on the forms themselves, and only the test of point 5 decides.

## 4. What is open, and why this does not close it

**The exact start.** x* is a zero of G, and G is made with the motion. The proof gives it to as
many digits as one pays for, and never as fractions. A start of the 195 is fractions with 3
digits. So no closed motion will be shown to pass through one of them, and none is expected to
(**mine**).

**The starts nearby.** For a start next to x* nothing is proved. To first order (**float**), the
first two motions are steady: a small push stays small for many rounds. That is what KAM would
build on, but with three free numbers a torus fences nothing (note 9), so "stays for ever" would
still need the start to be exactly on a torus. The third is not steady: one direction grows by
1.52 a round and one shrinks by 0.66. So next to it most starts leave its side. It has a surface
of starts that come in to it, and those stay for ever too, bounded. Proving that surface with
bounds is a known kind of work (stable manifolds with computer help), and it would give a
*surface* of staying starts with no symmetry, still with no inside.

**Does any of this bear on the 195?** Only so far: it shows that "no symmetry" by itself does not
stand in the way of a finite proof of STAY and NOHIT. What stands in the way is "given in
fractions" together with "three or more free numbers". The branch `three-body-leafb-fable` shows
the other side: for 9 open starts, a start within 1e-9 leaves or hits. Both say that a J for such
a start has no width.

## 5. What was tried and did not work

- **A motion without symmetry and masses alike, found at random** (**float**). Near returns of
  motions drawn at random, with masses 3, 4, 5, refined by least squares: 32 processes for 40
  minutes gave 5 closed motions. 3 were their own mirror in time. 2 were not, and they are the
  same family; the third motion is one of them. So such motions exist and are not rare, but a
  search finds the mirrored ones first. An earlier run of this search had a wrong sign in the
  pull of the third body. Its finds were thrown away.
- **One piece for the long round.** The rest e grew by 10^8 a swing. Tying 1 / r back to the
  places after each step took less than one power of ten off. Legs solved it (point 7).
- **A kept number, a wall, a torus:** notes 8 and 9. Not tried again.

## 6. The exact next steps

1. **A curve of closed motions, and so a continuum of J.** Make the swing a fifth free number
   with its own range, and run the test of point 5 for the other four at each value of it. That
   gives a closed motion for every swing in an interval. Cost: forms with one more slope. It
   would still be a set with no inside.
2. **The surface of starts that fall onto the third motion.** Bound the map of one round near x*
   and its two directions, by the method of Capinski and Zgliczynski for cones (not read; named
   from memory, so check before use). This would be the first *family* of exact-in-a-box starts
   without symmetry that stay, with two fewer free numbers than the whole.
3. **A closed motion near a start of the 195.** Starts 376 and 1505 are planar and nested (notes 8
   and 9). Search with their masses for a closed motion near their state, and prove it. It would
   show that staying motions exist at their masses and next to them in scale, and nothing about
   the starts themselves.
4. **Curb the growth of e in one piece.** Carry the rest in a frame that turns with the motion
   (Lohner's method; Zgliczynski, Found. Comput. Math. 2 (2002) 429, cited by Kapela and Simo, not
   read). It would make legs unneeded and long rounds cheap.

None of these four closes leaf B for an exact start. I know of no step that would.

## 7. What was not done

- No source was read in full. Each says above what was read.
- I did not check whether closed motions of three *different* masses were proved with bounds
  before. Do not call these results new without that check.
- Stability is **float** only. The proof gives the slopes A of the equations with bounds, and
  from them the map of one round could be bounded; that was not done.
- The second motion's mirror in time is **float** only.
- Only planar motions. 165 of the 195 starts move in three directions.
- Each program was run on one machine. The bounds do not depend on it, as all of it is whole
  numbers.
