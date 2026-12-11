# 7. For which starts can a finite calculation show that NO body EVER leaves?

**For a few kinds of start, yes. For a start taken at random from the full problem, nobody knows,
and a general method would answer a question that Herman called the oldest open one.** Three
facts carry the note. First, a finite NO needs a *trap*: a closed surface in phase space that the
motion cannot cross, or an inequality that rules out a region. Second, the traps that are
known come from Hill stability (keeps two bodies), from energy and spin (the compact cases),
and from KAM circles in systems with two degrees of freedom (a two-dimensional return map).
Third, no source that I found shows a trap for the full three-body problem that keeps all three.

How to read it. Each claim has a tag: **proved**, **conjectured**, **numerical**, **textbook** (a
standard fact that I did not re-read), or **mine** (my own step, not in a source). "Read" means I
read the abstract or the page text of the link; "not read" means I only saw a search result or a
second source's description. This note checks nothing with a program. Words: a *degree of
freedom* is one place and one speed. A *KAM torus* is a closed surface that a quasi-periodic
motion fills. A *wandering* point has a neighbourhood that never meets itself again later.
The *non-wandering set* is all other points.

## 1. A whole small box: what stops a finite calculation

A calculation with bounded errors treats every start in a box alike. It can say "no start in
this box ever leaves" only through something that holds for the whole box for ever. Three
things are known, and none is "escaping starts are dense".

**1.1 Escaping starts are not known to be dense anywhere. Collision starts are, in one case.**

- Herman's question (ICM 1998, section 7). Take the n-body problem, n at least 3, in space, with
  the flow made complete (collisions pushed to infinite time). He asks: "Is for every e the non
  wandering set of the Hamiltonian flow ... nowhere dense in H_e^-1(0)?" He adds that this would
  imply that bounded orbits are nowhere dense. He says what is known: wandering sets exist even
  at negative energy (Birkhoff, Chazy, Alexeev), and bounded orbits have positive measure for
  masses in an open set (Arnold, announced; proof for the planar three-body problem only).
  **Open.** Read: the PDF text, page 805-806 of
  [Herman, Documenta Math. Extra Vol. ICM 1998, II, 797-808](https://ems.press/content/book-chapter-files/27206).
  Guardia, Kaloshin and Zhang quote it and call it Herman's "oldest open question in dynamical
  systems" ([arXiv:1805.00800](https://arxiv.org/abs/1805.00800), section 1.2, read).
- Alekseev's question (asked also by Siegel): is there an open set of starts in which the ones
  that end in collision are dense? **Open** for the full problem. Collision starts have
  measure zero (Saari, quoted in the same paper, section 1.3).
- Guardia, Kaloshin and Zhang, Arch. Ration. Mech. Anal. 233 (2019): in the *restricted circular
  planar* problem there is an open set U, independent of the mass ratio mu, in which collision
  starts are O(mu^(1/20)) dense as mu goes to 0. **Proved**, read
  ([arXiv:1805.00800](https://arxiv.org/abs/1805.00800)). This is collision, not escape. It
  says that a box in U that is bigger than about mu^(1/20) holds a start that hits. In this
  project's tree a hit is a yes (leaf A), so it does not break the tree. It shows that the
  size of a box has to be chosen with care.
- What is known about the classes of final motion at negative energy, as the same paper tabulates
  them (section 1.1, read; the table text is garbled by the PDF, so I give my reading): bounded
  motions have positive measure (Arnold 1963); starts where one body leaves for good while the
  other two stay bound (partial dispersal, and exchange) have positive measure in both time
  directions (Birkhoff 1927; Bekker 1920 and Alekseev 1956 for exchange); capture and the oscillatory
  class of Chazy are listed with measure zero, except that the measure of the oscillatory class
  is **open** ("Kolmogorov's conjecture": zero). So both "stays" and "leaves" have positive
  measure. Nothing there says that either is open and dense.

**1.2 What arrived from Arnold diffusion is instability of the orbit elements, not escape.**

| Result | System | What is shown | Status, read? |
| --- | --- | --- | --- |
| [Fejoz, Guardia, Kaloshin, Roldan, JEMS 18 (2016)](https://arxiv.org/abs/1109.2892) | restricted planar, Sun-Jupiter mass ratio 1e-3, small eccentricity of Jupiter | orbits whose eccentricity changes a lot while the semi-major axis stays almost fixed; certain non-degeneracy conditions are checked numerically | proved up to a numerical check; abstract read |
| [Delshams, Kaloshin, de la Rosa, Seara, CMP 366 (2018)](https://arxiv.org/abs/1501.01214) | restricted planar elliptic, one primary much heavier | orbits whose angular momentum makes any chosen excursions | proved; abstract read |
| [Guardia, Paradela, Seara, arXiv:2302.06973](https://arxiv.org/abs/2302.06973) | same, any masses except equal | the same, for small positive eccentricity | proved; abstract read |
| [Capinski, Gidea, arXiv:1812.03665](https://arxiv.org/abs/1812.03665) | planar elliptic restricted, Neptune-Triton | energy drift of a size independent of the perturbation, in time O(1/eps); the set of such starts has positive measure but shrinking to 0 | computer-assisted proof; abstract read |
| [Capinski, Gidea, arXiv:2504.09273](https://arxiv.org/abs/2504.09273) | **full** planar three-body, Neptune-Triton-asteroid masses | energy moves between the Kepler part and the restricted part, by an amount independent of the perturbation; explicit range and time | computer-assisted proof; abstract read |
| [Clarke, Fejoz, Guardia, IHES 141 (2025)](https://arxiv.org/abs/2210.11311) | planetary spatial four-body | the inclination of the inner planets can be driven to near 90 degrees; any finite list of values of the normalised angular momentum of the second planet is approached; "a weak form" of a conjecture of Herman on the non-recurrent set | proved; abstract read |
| [Clarke, Fejoz, Guardia, arXiv:2303.05979](https://arxiv.org/abs/2303.05979) | three planets | the semi-major axis of the outer planet varies a lot, so the Laplace-Lagrange theorem fails; time is a negative power of the masses | proved; abstract read |

None of these says that a body leaves, and none says that leavers are dense near a start. They
say that near a start a drift exists. So the honest status of "escaping starts are dense near
every start" is: **unknown, and not implied by anything above**. A drift of the elements does
mean that no argument that *keeps the elements fixed* (a Laplace-Lagrange style argument) can
give a NO for ever. Only Nekhoroshev theory gives long stability, and that is not for ever:
Niederman (Nonlinearity 9, 1996) gives exponentially long times for the planetary problem
(proved; described in [arXiv:1109.2892](https://arxiv.org/abs/1109.2892), not read in full).
Fejoz, Guardia, Kaloshin and Roldan say that their mechanism makes the use of Nekhoroshev theory
for the three-body problem "questionable".

**1.3 What KAM gives, and what it does not.**

- Arnold 1963 (stated; proof in full only for the planar three-body problem), Robutel 1995 (the
  spatial three-body problem), Fejoz 2004 (the first complete proof for n planets in space,
  after Herman), Chierchia and Pinzari 2011 (a shorter proof by symplectic reduction), Pinzari
  2014 (announced, a positive-measure set of (3n-2)-dimensional tori away from circular coplanar
  motions): **proved**, when the planet masses are small enough against the Sun, and near circular
  coplanar Kepler motions. The result is a set of **positive measure**, a Cantor-like union of
  tori. Read: [Fejoz 2004, abstract and first pages](https://www.ceremade.dauphine.fr/~fejoz/Articles/Fejoz_2004_Arnold.pdf);
  [Pinzari, arXiv:1406.4493, abstract](https://arxiv.org/abs/1406.4493). Not read: Robutel
  ([Celest. Mech. 62 (1995)](https://link.springer.com/doi/10.1007/BF00692089)) and
  [Chierchia-Pinzari](https://link.springer.com/doi/10.1007/s00222-011-0313-z) (abstract only,
  by a search tool); Arnold's paper.
- It holds only for one heavy body and light ones, with a non-degeneracy condition, and for starts
  *on* a torus. For three comparable masses KAM, as stated, gives nothing.
- **No open set.** The tori that exist form a set with empty interior, so there is no box that
  KAM fills. A start on a torus has nearby starts that are not on one (Herman's own remark:
  Arnold's result is "in the sense of measure theory", and the question about topology goes the
  other way). That is the reason that a box cannot be shown to stay by KAM.
- **Tori do not trap in three or more degrees of freedom.** **Mine** (standard geometry, textbook):
  a torus of n dimensions in an energy level of 2n-1 dimensions separates the level only if
  n = 2. The planar full three-body problem has three degrees of freedom after the usual
  reductions, and the spatial one has four. So even a torus that exists does not bound a region.
  That is why Arnold diffusion in 1.2 can go round tori.
- **A consequence for Herman's question (mine).** Say that a finite calculation showed, for an
  open set of starts of the full problem at negative energy, that no body leaves *and* no two
  bodies come closer than some fixed distance. The orbits then stay in a compact part of the
  energy level, and the flow keeps volume. By Poincare's recurrence theorem almost every start of
  that set is recurrent, so the non-wandering set (a closed set) contains the open set. That would
  be a **no** to Herman's question, so no one expects it to be easy. A finite NO for the third body
  on an open set of the full problem, with a bound away from collision, is a counterexample to the
  question that Herman posed. If it were proved impossible, the question would be answered the
  other way. So the status of that kind of start is: **unknown, and as hard as Herman's question**.

## 2. Two degrees of freedom: where an invariant curve is a wall

With two degrees of freedom the energy level has three dimensions, a torus has two, and a
torus bounds a region. A start inside an invariant torus never crosses it. On a section, the
same thing reads: the return map of a disc has an invariant circle, so the disc inside is trapped.
This is the only known source of a NO for ever on an *open set* that also keeps the third body.

**2.1 Restricted, circular, planar.** Celletti and Chierchia, *KAM stability and celestial
mechanics*, Memoirs AMS 187 (2007), no. 878. **Proved by computer** for mass ratios up to
1/1000: two-dimensional KAM tori exist on the three-dimensional energy level with the observed
energy of the Sun-Jupiter-Victoria system. The model is a massless body (Victoria) in the plane,
moved by the Sun and by Jupiter, which circle their centre in **circles**. They say that the
tori confine the orbits that start near the observed data, so Victoria stays close to an
ellipse for ever in that model. The method is a new iso-energetic KAM theorem, a computed
Lindstedt series, and about 12000 lines of programs (that count is from the AMS listing, as
a search tool relayed it). Read:
[mp_arc preprint page](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=04-10). The real Jupiter
and the real Victoria do not follow the model (their orbits are not circles and not in
one plane), so this is a NO for the model and not for the Sun-Jupiter-Victoria system.
Note also that "near the observed data" is a region around one orbit, chosen where tori are
known to exist. The regions between and around those tori are not covered.
Also: in the same problem, collision starts are dense in an open set (1.1), and oscillatory
motions exist (Guardia, Martin, Seara, [arXiv:1207.6531](https://arxiv.org/abs/1207.6531), read
abstract), so the chaotic part is real.

**2.2 Isosceles with spin: the mirror branch of `tree_mirrors.chem.py`.** The spatial isosceles
problem, with two equal masses placed evenly about an axis and the third on the axis, keeps
the symmetry, and with the spin about the axis fixed it is a problem of two degrees of
freedom (r and h, with their speeds). Hu, Liu, Ou, Qiao, Salomao: "collisions do not occur"
when the spin is positive, and the energy level is for a range of the spin and the energy
a compact sphere-like surface with a Reeb flow, with an annulus-like global surface of section
([arXiv:2308.00338](https://arxiv.org/abs/2308.00338), abstract and introduction read, theorems
not). This is the system of `tree_mirrors.chem.py`, with their parameters alpha (mass ratio) and
varpi (spin) in their units; I did not map their window (1.2) to the floor e of that file.
Where the level is compact, the third body cannot leave at all: that is the case "E below the
floor" of `tree_mirrors` and Theorem A of note 4, **already settled** by an inequality. The
interesting part is the window e <= E < 0, where the level is not compact. I found **no source
that shows a KAM wall in that window**. The same group's next paper
([arXiv:2602.24025](https://arxiv.org/abs/2602.24025), abstract read) treats the compact case
and the non-compact one above the critical level, and finds infinitely many periodic and parabolic
orbits there, not a trap.

What would have to be calculated, for fixed exact masses m and M, an exact spin L, and an exact
energy E with e < E < 0 (everything is **mine**, a plan and not a result):

1. The laws are in `tree_mirrors.chem.py`: h'' = -G (2m + M) h / d^3, r'' = 16 L^2 / r^3 -
   2 G m / r^2 - G M r / d^3. The motion has the state (r, r', h, h'), the energy fixes one of
   them, so the level has three dimensions. The theorem `the_pair_stays_between_these` already
   bounds r between f and R for ever. Then d >= f/2, so the laws have no singularity on the
   part of the level that matters, and a rigorous integrator on boxes (as `balls.py` has for
   whole-number bounds) can be used with no regularisation.
2. A section: h = 0 with h' > 0 (the third body crosses the plane of the pair, going up). A start
   there is (r, r'), and the energy gives h'. The return map P is defined where the third comes
   back, and not where it goes away. This is the place where the yes-leaf B ends.
3. A *validated invariant circle* of P: a closed curve g in (r, r') with P(g) = g, with a
   proof, by an a posteriori KAM theorem (de la Llave, Gonzalez, Jorba, Villanueva, Nonlinearity
   18 (2005); Figueras, Haro, Luque, Found. Comput. Math. 17 (2017), "Rigorous computer-assisted
   application of KAM theory"; neither read) from a numerical curve with a small, rigorously
   bounded residual, a Diophantine rotation number (a rational bound, as an integer test), and a
   proved lower bound on the twist. For the energy and the masses chosen, this needs the enclosure of
   P and of its derivative along the curve, with the sizes of the analytic strip.
4. The disc inside g is then mapped into itself by P for ever, so each start in the
   solid region swept out by that disc never leaves, and never has the third body above any bound
   that the disc fixes. That is a NO for ever on an open set of the level. It is not a NO for all starts of the level: every
   start outside the swept region needs its own wall, and in the chaotic sea there may be none.
5. Elliptic periodic orbits with twist (the Euler orbit in the plane h = 0 is one for some
   parameters; Hu et al. say that it is negative hyperbolic on an open set of parameters and
   never positive hyperbolic) give nested circles near them, by Moser's twist theorem.
   Starting there reduces the search.

Cost: this has not been done for this problem, to my knowledge. The only scale I have is the
Celletti-Chierchia work above (a few years of work and 12000 lines in 2007, for one set of
parameters). The method fails near resonances, so only part of the level is covered. So, for
the mirror branch: **a NO for ever on open sets in the window: possible in principle, not proved
for any parameters, and covering only invariant regions, never a whole box taken at random.**

**2.3 The other cases with two degrees of freedom or fewer.**

- *Collinear.* Three bodies on one line have two degrees of freedom and no spin, so double and
  triple collisions occur and need regularisation. I did not research this case. Not known to me.
- *Planar isosceles with the pair mirrored in a line.* The text of Hu et al. says: "In the planar
  isosceles three-body problem, collisions occur for a typical trajectory" (read). So there is no
  smooth wall, and the collision set cuts the level.
- *Sitnikov, circular pair, M = 0.* The pair is Kepler's, the third body has one degree of
  freedom and its energy E3 is kept. E3 < 0 stays, E3 >= 0 leaves: an exact test, both
  answers (`tree_mirrors`, branch M). **Proved**, textbook.
- *Sitnikov, elliptic pair.* It is a problem of one and a half degrees of freedom, and the
  return map of a period is a map of the plane. For small eccentricity, KAM gives invariant
  rotational curves, which trap; I only have this second hand (a search tool quoted it from a
  paper that cites Alfaro and Chiralt, Celest. Mech. 1993; **not read**). Oscillatory motions
  exist (Sitnikov 1960; Moser 1973; for the restricted isosceles problem
  [Paradela and Terracini, arXiv:2212.05684](https://arxiv.org/abs/2212.05684), abstract read),
  and so the leaving and the staying are mixed as in 2.2.

## 3. Is "does a body ever leave" undecidable?

- Moore, Phys. Rev. Lett. 64 (1990): a mechanical system with three degrees of freedom, a
  particle in a three-dimensional potential, can equal a Turing machine, so "virtually any
  question about its long-term dynamics" is undecidable. **Proved**, abstract read
  ([page](https://sites.santafe.edu/~moore/pubs/gs.html)). It is not a gravitational system.
- Smith, "Church's thesis meets the N-body problem" (written 1999, revised 2005): for a
  fixed large N, planar point masses, he **outlines** a proof that the Newtonian system is
  "unsimulatable", using Gerver's noncollision singularity in the plane. He says himself that it
  is an outline. Read: [the paper](https://rangevoting.org/WarrenSmithPages/homepage/church.pdf),
  abstract and the statement of its Theorem 4 only. N is large and not stated as three. It
  is a claim about computing a trajectory, and not a proof that "does a body leave" is undecidable.
- Cardona, Miranda, Peralta-Salas, [arXiv:2405.20999](https://arxiv.org/abs/2405.20999), section 6,
  read: "Open problem 1. Is the n-body problem in celestial mechanics Turing complete for some
  n > 2 (and some values of masses)?" They say they know of no work on the question. So as of
  2024 it is **open** for every n, three included.
- Miranda and Ramos, [arXiv:2512.19156](https://arxiv.org/abs/2512.19156) (abstract read): planar
  billiards simulate Turing machines, with consequences for "billiard-type models" that include
  "collision-chain limits in celestial mechanics". **Proved for billiards**; it is a limit model,
  and I did not read how close it is to the Newtonian problem. Not a result on three bodies.
- For three bodies there are no noncollision singularities (Painlevé, textbook; not re-read), which
  is what the constructions with N >= 5 above rely on. That is a reason to think that the
  three-body problem is not covered by them, and not a proof of decidability.

So: **undecidability of escape is proved for no Newtonian system that I found, and for three
bodies it is not even claimed.** Two cautions. First, undecidability of a question about all
starts would not forbid a NO on an open set, as long as the open set is outside the hard
starts: it would only forbid a method that decides *every* start. Second, the tree here does not
ask for that. Leaf C ("together at T") keeps the tree honest, as the brief says.

## 4. NOs on open sets for the full problem

1. **Hill stability** (Marchal and Bozis, Celest. Mech. 26 (1982), 311; Marchal and Saari 1975-76;
   Szebehely and others). **Proved** (an inequality in the energy c^2 h of the start and the
   masses): close approaches are forbidden for ever, so the ordering of the planets is kept and
   the inner body is never expelled; the outer one may still leave. It is stated, with the
   caveat "if the inequality fails, Hill stability is unknown", by Barnes and Greenberg
   ([arXiv:astro-ph/0607210](https://arxiv.org/abs/astro-ph/0607210), read). My reading of
   the Marchal-Bozis paper and of Marchal-Saari: **not read** (the Springer pages did not
   open). This is `tree_who_can_leave.chem.py`, which proves its own version from Sundman's
   inequality. The set is open, since the inequality is strict. It keeps two bodies. For
   the third, nothing. Numerical: the true boundary for Lagrange stability (all bodies bound,
   order kept) lies close to the Hill boundary in planetary systems (Barnes and Greenberg, 1000
   runs; they suggest, not prove, that it is at least about 21% beyond in semi-major axis ratio
   as the search tool reported it).
2. **Too little energy to part** (`for_ever_after.chem.py`, note 4, Theorem A). If a pair is forced
   to keep a spin and E is below its floor, then no body leaves. **Proved here**, for the
   mirror family and for a whole open set in four directions of space. Not a result about the
   full three-dimensional problem with free spin of the pair.
3. **Restricted problem, Jacobi constant above the value at the first Lagrange point.** The zero-velocity
   curves separate the plane into regions, so the massless body cannot cross from one to
   the other. **Proved**, textbook (Szebehely, *Theory of Orbits*; not read). An open set, with
   a body of zero mass, so not the full problem.
4. **KAM in the restricted problem** (2.1), and **KAM in the full planetary problem** (1.3): a
   positive-measure set, not open, no trap in three or more degrees of freedom.
5. **Nekhoroshev** (1.2): stability for exponentially long times, an open set in the right
   regime, but a NO "up to T" with T large, which is leaf C and not for ever.

I did not find another proved NO for ever on an open set of the full problem.

## 5. Table

| Kind of start | Finite NO for ever (no body leaves) | What it would take |
| --- | --- | --- |
| Full, any masses, E < 0, a box taken at random | **Unknown.** A trap on an open set with a bound away from collision would answer Herman's question (1.3) | A new idea; no source has one |
| Full, planetary masses, on a Diophantine KAM torus | **A NO exists** (proved, positive measure), **no finite calculation can reach a given start** (membership is an infinite list of conditions) and tori do not trap in 3 or more degrees of freedom | Not a finite calculation; Nekhoroshev gives only NO up to T |
| Full, inside a Hill-stable region | **Proved possible, for two bodies.** Not for the third | The inequality, done (`tree_who_can_leave`) |
| Full, third body, same region | **Unknown** | Same as the first row |
| Mirror (isosceles, spin L > 0), E below the floor e | **Proved possible**, by energy and spin; the level is compact | Done in `tree_mirrors` and note 4 |
| Mirror, e <= E < 0 (the window) | **Unknown**; possible in principle for the invariant regions | A validated invariant circle of a return map on h = 0 (2.2, steps 1 to 4). Not done for any parameters I know |
| Mirror, E >= 0, or planar isosceles with L = 0 | Impossible by the sign of E; for L = 0 collisions occur | Nothing; this is a yes |
| Restricted circular planar, Jacobi constant high | **Proved possible**, open set (textbook) | An inequality |
| Restricted circular planar, near Victoria-like data | **Proved possible** by computer for one set of numbers (Celletti-Chierchia) | A computer-assisted KAM proof with a 2-dimensional torus; many lines of code |
| Restricted circular planar, elsewhere | **Unknown**; collision starts are dense in an open set U (GKZ); oscillatory motions exist | Invariant circles for each region |
| Sitnikov, circular pair | **Proved either way**, exactly, by E3 | Done (`tree_mirrors`, branch M) |
| Sitnikov, elliptic pair | **Possible** by invariant rotational curves (second hand, not read); oscillatory motions exist | A validated invariant curve of the period map |
| Collinear | **Not researched** | A regularised section and a walls search |
| Any start: "decide for every start" | **Not shown impossible.** Undecidability is not proved for Newtonian gravity; open for n > 2 (Cardona et al.) | A proof or a disproof, either would be news |

## 6. What this says about the tree

Point by point, on where you may be wrong.

1. **Dense escape.** You are right that a box that holds an escaper cannot be shown to stay. But
   it is not known that escapers are dense near any start of the full problem, only that they
   have positive measure (1.1) and that drifts exist (1.2). What stops the calculation is that
   there is no known trap for a box, in three or more degrees of freedom. Where the dimension
   is two (section 2), there are traps, and they cover invariant regions, not boxes.
2. **Open sets in two degrees of freedom.** Yes, in the restricted circular problem
   (Celletti-Chierchia). The mirror branch is the best next case because the level is regular
   (no collision for L > 0) and the work is a return map on a plane. Not done; step list in 2.2.
3. **Undecidability.** Not proved for three bodies; open as of 2024. Do not claim it, and do not
   claim the opposite.
4. **Other NOs.** Hill stability (two bodies), energy and spin (compact cases), Jacobi (restricted).
   None keeps all three bodies of the full problem on an open set outside the compact cases.

So the tree can have a for-ever NO only in the branches that are marked "proved possible"
above. For all the others its third leaf, "no two came within d up to T and still together at
T", is the strongest true answer, and it must keep saying "nothing after T".
