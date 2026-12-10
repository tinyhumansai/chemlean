# 5. Is there a method for every start, or can that be ruled out?

A start is three masses, three places, and three velocities. The bodies are points under the gravity
of Newton. We want a method that always stops and says whether the three stay together for ever.

**Short answer.** It depends on how the start is handed over.

| # | The start is given as | Is there a method that always stops and is right? | Status |
| --- | --- | --- | --- |
| 1 | better and better approximations | No, even below zero energy with no collision ever | proved here; the idea is textbook |
| 2a | a program that computes it | No, for the same reason | proved here |
| 2b | exact rationals | Nobody knows. Settled only for energy zero or more, and for special families | **open** |
| 2c | one fixed computable start, with a question about a whole number `n` | No, for a certain start and question | proved here from a published theorem |
| 3 | approximations, and the method may fail on a set of measure zero | No, if a question of Herman has the answer "yes" | conditional, proved here |
| 4 | exact rationals or programs: how hard is it at most? | Two layers of "there is" and "for all" are enough | proved here |

So **a method for every exact rational start has not been ruled out, and has not been found**. The
impossibility in rows 1 and 2a is weak. It comes from how the start is written down, not from the
motion. It would also forbid deciding whether a number is above zero.

The proofs here are written by hand. No expert and no proof assistant has checked them. "Proved here"
does not mean new. It means that the proof is below.

## Words used

G is 1. *Size* is the largest of the three distances. *Global* means that no collision ever happens.
By Chazy, a global motion with energy E below zero is one of four kinds:

- **bounded**: the size stays below some number;
- **escape with speed to spare**: one body leaves, and its speed tends to something above zero;
- **escape with no speed to spare**: one body leaves, and its speed tends to zero;
- **oscillating**: the size has no limit, but it comes back below some fixed number for ever.

*Stays together* means bounded. An oscillating motion does not escape, and is not bounded either.
When we say "escapes" we mean either kind of escape.

## 1. A start given by approximations

The method may ask for each number of the start to any precision. It is a Type-2 Turing machine.

### Theorem 1 (a flip with a formula)

*Put masses 2/5 at (-1, 0), (0, 0), and (1, 0), with velocities (0, -v), (0, 0), and (0, v), where
0 < v <= 1. No method that reads v by approximations always stops and says rightly whether the three
stay together.*

**Proof.** Try the motion where the outer bodies are at -p(t) and p(t) and the middle one rests at 0.
The pulls on the middle one cancel. On the body at p the pull is `(2/5 + (2/5)/4) / p^2 = 1 / (2 p^2)`,
towards 0. So `p'' = -p / (2 |p|^3)`. Solve this, and all three equations of motion hold. Solutions are
unique, so this is the motion.

It is the motion of one planet about a fixed sun, with energy `v^2/2 - 1/2` for each unit of mass. Its
angular momentum is v, which is not 0, so p never reaches 0. If v < 1, it is an ellipse and the three
stay together. If v = 1, it is a parabola and they do not.

Now run the method on v = 1 and answer each request with exactly 1. It stops and says "no". It has
asked for finitely many approximations, to within `2^-k` at best. For v = `1 - 2^-k` the same answers
were allowed too. So it says "no" there as well, and that is wrong. ∎

### Theorem 2 (below zero energy, with no collision)

In Theorem 1 the flip is where the energy reaches zero. That is not what makes the problem hard. So:

*Take three masses of 1. Put two at (-1/2, 0, 0) and (1/2, 0, 0), with velocities (0, -7/10, 0) and
(0, 7/10, 0). Put the third at height 100 s above the middle, with upward speed s relative to the
middle of the pair, where 0 <= s <= 1. Then for each s the energy is below zero and no collision ever
happens. At s = 0 the three stay together. At s = 1 the third escapes with speed to spare. So no
method that reads s by approximations can decide whether they stay together, whether one escapes, or
whether one escapes with speed to spare.*

**Proof.** The motion stays symmetric about the axis. Let u be the arrow between the pair, r its
length, z the height of the third above their middle, and `d^2 = r^2/4 + z^2`. Then

    u'' = -2 u / r^3 - u / d^3        z'' = -3 z / d^3
    E   = |u'|^2 / 4 + z'^2 / 3 - 1/r - 2/d

*Energy.* At the start `E <= 49/100 - 1 + s^2/3 < 0`.

*No collision.* The pull on u points along u, so `c = |u x u'| = 7/5` never changes. Hence the energy
of motion is at least `c^2 / (4 r^2)`. As E < 0 and d >= r/2, it is at most `1/r + 2/d <= 5/r`. So
`r >= c^2/20` always, and d >= r/2. All distances have a fixed lower bound, so the motion goes on for
ever.

*s = 0.* Then z = 0 always, and `u'' = -10 u / r^3`. Its energy `49/50 - 10` is below zero, so it is an
ellipse.

*s = 1.* Use the test in `least_speed`, with A = 50. Here R = 100, and `w^2 = 1 - 6/50 = 0.88`. With
E below -0.196, K is at least `0.88/3 - 2/50 + 0.196 > 0.44`. So the pair stays within
`1/K < 2.3`, which is below A. The third body escapes and keeps a speed of at least `sqrt(0.88)`.

*The flip.* Suppose a method decides one of these questions for every s. As in Theorem 1, its answer
near any s is the same as at s. So the set of s with "yes" is open, and so is the set with "no". They
are disjoint and cover the interval from 0 to 1. An interval is connected, so one of them is empty.
But s = 0 and s = 1 have different answers. ∎

**How much this says.** Little. The last step is textbook: the only sets of real points that can be
decided are the empty set and everything ([Brattka's tutorial][brattka], Corollary 34). It rules out
every question with two answers on a connected set of starts. [Vasiliev and Pavlov][vp] already used
this to say that collisions of two bodies cannot be decided.

**What is left.** "Yes, it escapes with speed to spare" can still be found by a method that may run for
ever. "Yes, it stays together" cannot, and neither can "no, it does not": see Theorem 6.

## 2. A start given exactly

### 2a. A program that computes the start

**Theorem 3.** *No method, given a program that computes s, always stops and answers rightly one of the
questions of Theorem 2. This holds even if it need only be right for programs that really do compute
some s.*

**Proof.** Suppose there is one. Halve the interval from 0 to 1 again and again. Ask the method about
each middle, which is rational, and keep the half whose ends have different answers. This computes a
number c, and rationals `b_n` within `2^-n` of c whose answer differs from that for c. (The ends on one
side have the answer of s = 0, and those on the other side that of s = 1. Take the side that differs
from c.)

Let M be any Turing machine. Write a program for this number: c if M never stops, and `b_n` if M
stops at step n. It is a program, because until step n the number c is within `2^-n` of the right
value. The method, asked about this program, tells whether M stops. Nothing can do that. ∎

With Theorem 1 it is simpler still: take `v = 1 - 2^-n` if M stops at step n, and v = 1 if it never
does. Each such v is *rational*. The program hides which rational it is. So this theorem is about
programs, and says nothing about a rational start written as a fraction.

### 2b. Exact rationals: the real question

**Open.** We found no proof either way. Timothy Chow wrote in 2021 that, as far as he knew, [nobody had
analyzed it][mo]. We found nothing later that does. Both tricks above fail, because two different
fractions can always be told apart.

What is settled:

- **Energy zero or more: they never stay together.** Let I be the sum of m q^2 about the common centre,
  and U the sum of m m' / distance. Then `I'' = 4 E + 2 U > 0`. If the size were bounded, U would stay
  above a fixed number, so I would grow without limit, which is a contradiction. The energy of a rational
  start is a sum of square roots of rationals, so its sign can be decided exactly. (For global motions.)
- **Escape with speed to spare** is always found in the end. This is the test that we have.
- **Families with a formula**, such as Theorem 1 with rational v.

So the question is decidable **exactly if** there is a method that stops for every rational start
below zero energy that does *not* escape with speed to spare. If there is not, then for any fixed
sound system of proof there is a rational start that does not escape in this way, and the system
cannot prove it.

**Why the known undecidable systems do not settle it.**

| System | What the builder may choose | Why it does not carry over |
| --- | --- | --- |
| A particle in a [potential in space][moore] (Moore 1990) | the mirrors, then the potential | Gravity is fixed. Moore calls it "plausible" that three bodies are as complex, and proves nothing about them. |
| [Light among mirrors and lenses][rty] (Reif, Tygar, Yoshida 1994) | the optical parts | The same. But its starts are rational, so it is the kind of result that we would want. |
| [Steady fluid flow][euler] (Cardona, Miranda, Peralta-Salas, Presas 2021) | the geometry of the space | The same. |
| [Billiards in the plane][billiards] (Miranda and Ramos 2025-26) | the walls of the table | The same. The link to three bodies is, in their words, "at the level of analogy". |
| [Polynomial equations][gbc] (Graça, Buescu, Campagnolo 2008) | the polynomials | The same. |
| [N bodies][smith] (Smith 2006) | N bodies that reach a singularity in a second | It counts infinitely many courses in finite time. Its starts are computable reals. |
| [Charged particles that repel][tate] (Reif and Tate) | the number of particles, for a *hard* problem | It shows hardness, not undecidability. |
| N bodies as [balls that collide][svozil] (Svozil) | the number of bodies | It is a sketch, and not about three points. |

With three bodies the builder has three masses and at most 18 numbers, and no walls. Two things are
missing:

1. **A machine, and not only a tape.** Known motions of three bodies follow a *shift*: they read out a
   sequence that is stored in the digits of the start. A machine must also *rewrite* it, as the
   "generalized shifts" of Moore do. Miranda says that her group is [striving to prove][miranda]
   that three bodies can do this. We found no such proof.
2. **Rational points.** Starts that follow a given sequence are found as limits. We know no reason why
   one of them should be rational, or why none should be.

### 2c. One computable start

Guardia, Martín, Paradela, and Seara [proved][gmps] that three bodies in a plane, with masses not all
equal, follow any sequence of whole numbers. A large number is a far excursion. Can this hold a
computation? Yes, and it gives more than Theorem 3 in one respect: the start can be *fixed*.

**Theorem 4.** *(Uses Theorems 1.4 and 6.3 of that paper.) There are rational masses and one computable
start in the plane, with a bounded global motion, and two disjoint finite unions of rational boxes
W0 and W1 in a surface that the motion keeps crossing, such that this cannot be decided: given n, does
the motion ever pass W1 exactly n times running between two passes of W0?*

**Proof.**

1. Fix rational masses that are not all equal, and a large rational angular momentum. The paper gives
   a surface and a return map F on it, once rotation is divided out and the energy is fixed, with a
   hyperbolic set on which F is the shift on sequences of whole numbers. Keep only sequences of two
   symbols, 0 and 1. What is left is a compact hyperbolic set L, with F acting as the full shift. Move
   the surface slightly along the flow, so that rational formulas describe it.
2. L is all that stays near L for ever. A hyperbolic set has this property exactly if it has a [local
   product structure][av]: for near x and y in L, the point that follows x in future and y in the past is
   in L. Here that point is the one whose sequence has the future of x and the past of y.
3. So there are disjoint finite unions W0 and W1 of rational boxes, around the two halves of L, such
   that a point whose whole orbit stays in them is in L. As L is compact, they can be chosen so small
   that no collision happens, and F can be computed on them.
4. Let w be a computable two-sided sequence. The points whose k-th image is in `W_{w(k)}`, for every k,
   are exactly one point. Every other point can be ruled out in finite time. A single point that is
   left over in this way from a compact box can be computed: rule out more and more until what is left
   is small. So the start for w is computable.
5. Let f be a computable list of the machines that stop. Let w be 0 in the past, and from then on
   `0 1^(f(0)+1) 0 1^(f(1)+1) 0 ...`. Then the motion passes W1 exactly n + 1 times running if and only
   if machine n stops. ∎

**What extra strength it has.**

- As a "no" to a method that reads programs, it has *none*. Theorem 3 already says that much, with
  less.
- Theorem 3 needs many starts. Here there is one start, known once and for all. Its place at any one
  time can be computed. What cannot be decided is what it *ever* does.

**Its limits.** The three bodies do not compute. We did the computing, and wrote the result into the
digits of the start. Experts know this trick and do not count it. [Miranda and Ramos][billiards]
(Remark 2) say that the computation is then "hidden in the encoding", and [Cardona and others][euler]
(Remark 4.1) call it a misleading intuition. So Theorem 4 does not show that three bodies are a
computer, and it says nothing about rational starts. We did not find it stated in these sources, but each
step is standard.

## 3. Almost every start

Fix the masses. Ask for a method that is right, and stops, for almost every start. It may run for ever
or be wrong on a set of measure zero. This removes the trick of section 1, because a flip on a thin
surface does no harm.

**What it needs.** Where such a method says "stays together", it has read finitely many digits. So it
says the same on a whole open set. So almost every bounded start would have to be inside an open set
on which *almost all* starts are bounded.

Two facts stand against that:

- For two small planets and a sun, bounded motions have [positive measure][fejoz]. They are found on a
  set full of holes.
- [Herman asked][herman] in 1998 whether, at every energy, the motions that come back near themselves
  (the *non-wandering set*) are nowhere dense. He called it the oldest open question in dynamical
  systems. Clarke, Féjoz, and Guardia call it ["wide open"][cfg].

**Theorem 5.** *Let the masses be a sun and two small enough planets, in space, as in the theorem of
Arnold, Herman, and Féjoz. If the answer to Herman's question is yes, then no method reading
approximations decides, for almost every start, whether the three stay together. The same holds for
whether one escapes.*

**Proof.** Fix the common centre at 0. Let N be the starts that are bounded or oscillating. They all
have energy below zero.

*Almost every start in N is non-wandering.* Work at one energy. Let `A_n` be the starts whose
size, measured as the root of I, is at most n at some time from 0 to 1. Its natural volume is finite:
near a collision of two bodies at distance r, the volume is like the integral of 1 over r^2 times r^2
dr, and the flow through the edge is like that of r^(-5/2) times r^2 dr. Near a triple collision it is
finite too. Each motion in N is in some `A_n` at infinitely many whole times. Let V be a small
open set, and W the starts in V and N that visit `A_n` infinitely often but never come back to V at a
whole time. The images of W at times 0, 1, 2, ... are disjoint, because the flow can be reversed. So
their parts in `A_n` have total volume at most that of `A_n`, which is finite. But that total is the
integral over W of the number of visits, which is infinite unless W has volume zero. So almost every
start in N comes back as near as you like. (Starts that end in a collision have measure zero, by
Saari.)

*The contradiction.* Let O be the open set where the method says "stays together", or says "does not
escape". Almost all of O is in N. N has positive measure, and so do the bounded starts, so O is not
empty. So on some energy level, O holds an open piece in which non-wandering motions are dense. The
non-wandering set is closed, so it contains that piece. Then it is not nowhere dense. ∎

This sharpens a remark of [Parker][parker] (2003). He showed that a set of positive measure that is
full of holes cannot be decided in this sense. He left the case of the solar system open, because it
was not known whether almost all other orbits escape. Theorem 5 needs only Herman's "yes".

**And oscillating motions?** Whether they have measure zero is [open too][gk] (Kolmogorov, Alekseev,
Arnold). Theorem 5 does not need it. It matters elsewhere:

- If they have measure zero, "bounded" and "does not escape" are the same for almost every start.
- If not, a method must also tell those two apart.
- If Herman's answer is no, one still has to *certify* bounded motions on open sets. See note 4.

**A small share of wrong answers.** Take a box of starts below zero energy. Allow wrong answers on a
share e of it.

- For one fixed e there is always a method: run for a fixed long time, then say "does not escape". Its
  one number, the time, exists but is not known. So this says nothing.
- *Given e as input*, there is such a method for "escapes with speed to spare" **exactly if** the
  volume of those starts in the box can be computed. *Proof.* The starts that escape in this way are a
  growing list of small boxes. If the volume is known, go on until all but e/2 is covered, then say "no"
  elsewhere, with a thin edge around the list. The other way: a method that stops on every list of binary
  digits stops within a fixed number of them, so the volume where it says "yes" can be added up. ∎
- Whether that volume can be computed is **open**, as far as we found. If oscillating motions and
  escapes with no speed to spare have measure zero, the same holds for "stays together".

## 4. How far from decidable?

Count the layers. A question is **Σ1** if "yes" means "there is a finite proof". It is **Σ2** if "yes"
means "there is an N such that for all t ...", with a checkable inside. **Π1** and **Π2** are the same for
"no". Here starts are global, and given by rationals or by programs.

**Theorem 6.**

| Question | At most | At least, for programs |
| --- | --- | --- |
| escapes with speed to spare | Σ1 | Σ1-hard, using the paper |
| stays together | Σ2 | Σ1-hard, by Theorem 1. Π1-hard, using the paper |
| escapes, either way | Σ2 | Π1-hard, by Theorem 1. Σ1-hard, using the paper |
| escapes with no speed to spare | Σ2 | not settled here |
| oscillates | Π2 | not settled here |

*So for programs, neither "stays together" nor "does not stay together" can always be confirmed in
finite time. For rational starts we know no lower bound at all: every row might be decidable.*

**Proof of the upper bounds.** "Stays together" says: there is an N such that at all rational times the
size is at most N. The size at a time can be computed, so "for all" is one Π1 layer. That gives Σ2.

"Escapes" would seem to need three layers: for all N there is a T such that for all t > T the size is at
least N. Two are enough. Energy zero or more means escape, and that is Π1. Let E < 0. Let `P` be the sum
of the products of two masses, M the sum of all three, and a = P / e with a rational e from 0 to |E|. Some
pair is always within a, because U >= |E|. Let r be the distance in a pair, and R the distance from its
centre to the third body. *Claim: one body escapes if and only if there are a pair and a T such that
r <= a and R >= b for all t >= T*, where b is a number computed from the start.

- *Only if.* As the size grows past 4a, only one pair at a time can be within a. It cannot change
  without a moment when two pairs are, or none. So it is the same pair from then on, and R grows past b.
- *If.* Let b >= 4a. The third body pulls back with at least
  `M (R - a) / (R + a)^3 >= 0.38 M / R^2`. The turning of the outer orbit pushes out with `l^2 / R^3`,
  where l is at most a number h: the total angular momentum is fixed, and the share of the pair is at
  most `sqrt(2 m a P)`, with m its reduced mass. Take b >= 10 h^2 / M as well. Then
  `R'' <= -M / (4 R^2)` for all t >= T. So R bends down for ever and stays positive, so it can never
  fall. If it had a limit, R'' would stay below a fixed number under zero, which is impossible. So R
  grows without limit.

This is Σ2. "Oscillates" is what is left, so it is Π2. "No speed to spare" is "escapes" and not "with
speed to spare", so it is Σ2. ∎

**Proof of the lower bounds.** In Theorem 1, with the v made from M, they stay together if and only if M
stops, and escape if and only if it does not. For the other side, the [paper][gmps] (after its Theorem
6.3) has motions with any bounded past that then escape with speed to spare. Take one whose past has
the sequence ... 1, 1, 1. Going back in time, it tends to a bounded periodic motion p, which is
computable as in Theorem 4. So starts that escape with speed to spare lie as near p as we like. Such
starts form an open set, so some are rational, and our test finds them. Now use p if M never stops, and
one of these within `2^-n` if M stops at step n. ∎

The same p shows the claim at the end of section 1. Near p no finite number of digits shows that the
motion is bounded, and near v = 1 none shows that it is not.

**Likely, but not proved: the bounds are sharp.** Write into the symbols how many numbers a machine has
listed so far. The motion is bounded if the list is finite, and oscillates if it is not. That would make
"stays together" Σ2-complete and "oscillates" Π2-complete, for programs. It needs *infinitely many*
symbols, with boxes that one program can find for all of them. We checked only two symbols.

## What would settle the main question

- *For a method:* a way to prove "does not escape with speed to spare" that works for every rational
  start of that kind.
- *Against one:* three bodies that rewrite a tape, started from rationals.
- *In between:* whether a rational start below zero energy can oscillate, or escape with no speed to spare.

## The weakest points

1. **Theorems 1 and 2** rest on the textbook fact about unique solutions, and on `least_speed`, which note 1
   reviews. They are true, but say little.
2. **Theorem 3** says nothing about fractions.
3. **Theorem 4 and the lower bounds of Theorem 6** trust a long paper whose proofs we did not check. Its
   text on motions that escape after a given past is a sketch. Step 3 of Theorem 4 is brief.
4. **Theorem 5** depends on an open question. The finite volumes near collisions were estimated by
   counting powers, not worked out in full.
5. **Theorem 6** is for global motions. A motion that passes through collisions of two bodies needs a
   rule for going on, which we did not treat.
6. **The search** was one day's work. "Not found" means not found in the sources below.

## Sources

Opened, and read in the parts used:

- [Guardia, Martín, Paradela, Seara: Hyperbolic dynamics and oscillatory motions in the 3 body
  problem][gmps] (2022): sections 1 and 6.
- [Gorodetski, Kaloshin: On the Hausdorff dimension of oscillatory motions][gk] (2026): introduction.
- [Miranda, Ramos: Two-dimensional billiards are Turing complete][billiards], first called "Classical
  billiards can compute": sections 1, 2, and 4.
- [Cardona, Miranda, Peralta-Salas, Presas: Constructing Turing complete Euler flows in dimension
  3][euler]: sections 1 to 4, and Theorem 6.1.
- [MathOverflow 406367: Decidability of 3 body problem][mo], and [the page of Eva Miranda][miranda].

Read only as extracts that a search returned, some of them long:

- [Moore: Unpredictability and undecidability in dynamical systems][moore] (1990).
- [Reif, Tygar, Yoshida: Computability and complexity of ray tracing][rty] (1994).
- [Reif, Tate: The complexity of N-body simulation][tate].
- [Smith: Church's thesis meets the N-body problem][smith] (2006).
- [Vasiliev, Pavlov: The computational complexity of the initial value problem for the three body
  problem][vp] (2017).
- [Parker: Undecidability in R^n][parker] (2003).
- [Graça, Buescu, Campagnolo: Boundedness of the domain of definition is undecidable for polynomial
  ODEs][gbc] (2008).
- [Herman: Some open problems in dynamical systems][herman] (1998), section 7.
- [Clarke, Féjoz, Guardia: Why are inner planets not inclined?][cfg] (2024).
- [Féjoz: Démonstration du théorème d'Arnold][fejoz] (2004), Theorem 63.
- [Brattka: tutorial on computable analysis][brattka]; [Araujo, Viana: Hyperbolic dynamical systems][av];
  [Svozil: Omega and the time evolution of the n-body problem][svozil].

Known from memory or cited by the above, and not opened: Chazy (1922), and Saari on the measure of
collisions.

[av]: https://arxiv.org/abs/0804.3192
[billiards]: https://arxiv.org/abs/2512.19156
[brattka]: http://cca-net.de/vasco/cca/tutorial.pdf
[cfg]: https://doi.org/10.1007/s10240-024-00151-z
[euler]: https://pmc.ncbi.nlm.nih.gov/articles/PMC8126859/
[fejoz]: https://www.ceremade.dauphine.fr/%7Efejoz/Articles/Fejoz_2004_Arnold.pdf
[gbc]: https://sqig.math.ist.utl.pt/pub/GracaDS/07-GBC-bounded.pdf
[gk]: https://arxiv.org/abs/2610.25750
[gmps]: https://arxiv.org/abs/2207.14351
[herman]: https://ems.press/content/book-chapter-files/27206
[miranda]: https://web.mat.upc.edu/eva.miranda/nova/
[mo]: https://mathoverflow.net/questions/406367/decidability-of-3-body-problem
[moore]: https://sites.santafe.edu/~moore/gs-prl.pdf
[parker]: https://doi.org/10.1086/375472
[rty]: https://link.springer.com/content/pdf/10.1007/bf02574009.pdf
[smith]: https://rangevoting.org/WarrenSmithPages/homepage/church.pdf
[svozil]: https://arxiv.org/abs/physics/0703031
[tate]: https://users.cs.duke.edu/~reif/paper/DynamicSelfOrganization/papers/nbodysim.pub.pdf
[vp]: https://arxiv.org/abs/1704.08762
