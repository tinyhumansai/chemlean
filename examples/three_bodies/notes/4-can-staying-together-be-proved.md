# 4. Can a finite proof show that three bodies stay together for ever?

**Yes, for some exact starts. For almost all starts, nobody knows how.** The best finding is that one
family needs no heavy machinery: a comparison of energy and spin is a complete proof.

| Start | Finite proof that they stay together for ever? |
| --- | --- |
| Exactly on a solved motion (Euler, Lagrange) | Yes. Check equalities, then the sign of the energy. |
| Two equal bodies placed evenly about a line, the third on the line, **low energy** | **Yes, by one inequality.** Theorem A below. |
| The same family, higher energy | Believed yes for many starts. Needs KAM theory with explicit numbers. Theorem B. |
| Four directions of space, any masses, low energy | **Yes, by the same inequality**, and for a whole open set. Theorem A again. |
| Any other start in two or three directions | No method is known. Energy and spin alone can never do it. |

Words used here. *Bounded* means that all distances stay below some number for ever. *Spin* is
angular momentum about the common centre, which never changes. `E` is the energy seen from that
centre. A *torus* is a closed surface, like the skin of a ring, that a motion never leaves. A *degree
of freedom* is one place and one speed. *Open* means that small changes of the start are allowed.
Each claim is marked **known** (with a source), **routine** (proved here, or standard work), or
**open**. Nothing here is checked by a proof assistant. The numbers marked "measured" come from
ordinary floating-point runs and prove nothing.

## Theorem A: too little energy to part

### The idea

For a body to leave, it must leave a pair behind. A pair with spin `l` cannot have less energy than a
circular orbit with that spin. So if the pair is forced to keep some spin, and the total energy is
below the least that such a pair can have, no body can leave. The rest of the work is to find starts in
which the pair is forced to keep spin.

### The statement

Let the masses be `m1, m2, m3`, and let `G` be the strength of gravity. For a pair `i, j`, write
`S_ij` for the spin of the pair about its own centre.

**Theorem A.** Let `l > 0`, and suppose that `S_ij >= l` at all times, where `k` is the third body. Put

```text
floor_k = G^2 (m_i m_j)^3 / (2 (m_i + m_j) l^2)        gap_k = -floor_k - E
```

If `gap_k > 0`, then body `k` is always within `D_k = G m_k (m_i + m_j) / gap_k` of one of the others.

**Proof (routine).** Let `q` and `u` be the place and velocity of `j` seen from `i`, and
`n = m_i m_j / (m_i + m_j)`. The pair's own energy is `n u^2 / 2 - G m_i m_j / |q|`. The part of `u`
across `q` is `S_ij / (n |q|)`. So this is at least `l^2 / (2 n q^2) - G m_i m_j / |q|`, whose least
value over all `|q|` is `-floor_k`. The total energy is the pair's own energy, plus the energy of motion
of `k` against the pair, which is not negative, less `G m_k (m_i / r_ik + m_j / r_jk)`. So that last
pull is at least `gap_k` at all times. It is at most `G m_k (m_i + m_j)` over the shorter distance. ∎

Two kinds of start force the spin to stay.

### A1: the spinning isosceles family (three directions)

Two equal masses `m` sit at `(x, y, z)` and `(-x, -y, z)`. The third, `m3`, is on the `z` axis. The
velocities have the same symmetry. Turning everything by half a turn swaps the equal bodies and
changes nothing. So the motion keeps the symmetry for ever (**routine**: a start has only one motion).
The third body is on the axis, so it has no spin about it. The pair has all the spin `c`, always.
So `S_12 = c` exactly, and Theorem A with `l = c` gives:

> **If `c` is not 0 and `4 E c^2 < -G^2 m^5`, the three bodies stay together for ever, and never
> collide.** The third stays within `D = 2 G m m3 / (-E - G^2 m^5 / (4 c^2))` of both the others. The
> equal ones stay within `2 D` of each other, and at least `c^2 / (G m^2 (m + 4 m3))` apart.

The last bound (**routine**): with `r` the distance between the equal bodies, the third is at least
`r/2` from each, so `c^2 / (m r^2) <= E + G m (m + 4 m3) / r`, and `E < 0`. As no distance reaches 0 and
no speed is unbounded, the motion exists for all time, so "for ever" is meant literally.

**An example with whole numbers.** `G = 1`, all masses 1. The pair starts at `(1, 0, 0)` and
`(-1, 0, 0)` with velocities `(0, 1, 0)` and `(0, -1, 0)`. The third is at their middle, and moves up the
axis at 1/2 past them. Then `c = 2`, `E = -17/12`, and `4 E c^2 = -68/3 < -1`. So the third is always
within `96/65`, and the pair always between `4/5` and `192/65` apart. Measured over 2000 units of
time: no distance above 2.000, none below 0.742 (that is to the third body, whose bound is `2/5`).

**Is it new?** The fact is **known**; the use as a certificate is ours as far as we found. That the
motions below this energy fill a closed, bounded surface (a 3-sphere) is in
[Moeckel 1984][moeckel84], in a remark of [Albouy 1993][albouy93], and in
[Hu, Liu, Ou, Salomão, Yu][hu23], whose condition (1.2) is ours in other units. That paper also
says that collisions do not occur. We did not see the explicit `D` written down.

**The threshold cannot be raised by energy alone.** Above it the surface is open at both ends, and there
are infinitely many motions whose third body goes to infinity ([Hu and others 2026][hu26], Theorem 1.3
of the arXiv text). At exact equality, `gap = 0` and the proof says nothing.

### A2: four directions of space, any masses

The program accepts any number of directions. In four, the spin is a table `L_ab` of six numbers, with
two sizes `l1 >= l2 >= 0`. With `S` the sum of the six squares and `Q = L12 L34 - L13 L24 + L14 L23`,
`l2^2 = (S - sqrt(S^2 - 4 Q^2)) / 2`, which is at least `Q^2 / S`. If `Q` is not 0, every pair has spin at
least `l2` at all times. This is Lemma 4 of [Albouy and Dullin 2024][ad24] (**known**): the spin is the
pair's part plus the outer part, each of the simple kind with `Q = 0`, and `L` is at distance `l2` from
the nearest simple one.

> **If `Q` is not 0 and `E < -G^2 (m_i m_j)^3 / (2 (m_i + m_j) l2^2)` for each of the three pairs, the
> three bodies stay together for ever, and never collide.** Each is within `D_k` of another, so no
> distance exceeds the sum of the two largest `D_k`.

**Why (routine).** Each body has a partner nearer than `D_k`, and three bodies cannot have this unless
they are chained. For collisions, let `r` be the shortest distance, between `i` and `j`. All the pulls
together are at most `P / r`, with `P = G (m1 m2 + m1 m3 + m2 m3)`. So `l2^2 / (2 n r^2) <= E + P / r`,
and `r >= l2^2 / (2 n P)`.

This holds for an **open set of starts**, with no symmetry, so it can also be checked for a box
of starts by interval arithmetic. The set is never empty: Proposition 5 of [AD24][ad24] gives states
below the threshold for all masses and all `L` with `Q` not 0. Albouy and Dullin prove that bounded
levels exist a little above the lowest energy. The explicit threshold follows from their lemmas; they
conjecture, and do not state as proved, which values of energy open the level.

**An example.** `G = 1`, masses 1. Start at `(1,0,0,0)`, `(-1,0,0,0)`, `(0,0,4/3,0)`, with velocities
`(0,3/4,0,0)`, `(0,-3/4,0,0)`, `(0,0,0,1)`. Then `l1 = 3/2`, `l2 = 8/9`, `E = -193/240`, and the
threshold is `-81/256`. So no distance exceeds 8.21 or falls below 0.263. Measured over 3000 units of
time: between 1.563 and 2.448. When all 24 numbers were nudged at random by about 1/20, the test
still held, and the distances stayed between 1.22 and 2.58.

Nature has three directions, so A2 is mathematics and not astronomy. It is worth having because it
shows exactly what three directions lack.

## Why energy and spin can never be enough in two or three directions

**Claim.** For every `E < 0` and every spin `L` in two or three directions, there are states with that
`E` and `L` in which one body is as far off as you like.

**Proof (routine).** Put body 3 at a distance `R`, and let it carry the whole spin. That costs
`c^2 / (2 N R^2)` of energy, which goes to 0 (`N` is the reduced mass of body 3 against the pair). The
other two need no spin, so place them at rest, at the distance that makes the energy come out right.
∎ In four directions this fails, because body 3 can only carry a simple spin.

So any test that looks only at energy and spin must fail here. [Albouy and Dullin 2020][ad20] say more:
in three directions the energy has not even a local minimum at fixed spin.

**What Hill stability gives.** If `E c^2` is below a critical value, regions of shape are closed off
(**known**: [Marchal and Bozis 1982][mb82], review by [Georgakarakos][geo]). The closed-off shapes
separate "1 and 2 are close" from "1 and 3 are close". So the close pair can never be *exchanged* or
broken up. But the allowed region around "1 and 2 are close" reaches out to infinity, by the claim
above. The outer body may leave. The program can prove "this pair is for ever the close one". That is a
new kind of answer, and worth adding, but it is not boundedness.

## Starts on solved motions

**Euler and Lagrange (known).** If the three accelerations point to the common centre, each in
proportion to its distance, the shape never changes when the velocities are also the same turn and
stretch of the places ([Moeckel, Scholarpedia][cc]). Then each body follows a Kepler ellipse. It is
bounded, without collision, exactly when `E < 0` and the spin is not 0. For exact numbers this is
a finite list of equalities.

- *Lagrange:* equal sides, any masses. In the plane the places need `sqrt(3)`. In three directions
  `(1,0,0), (0,1,0), (0,0,1)` does it with whole numbers.
- *Euler:* on a line, with a ratio of distances that solves an equation of degree five. With equal outer
  masses the third is in the middle.

**The figure eight and other periodic orbits.** Interval Newton proves that a periodic orbit passes
through a tiny box, once ([Kapela and Zgliczyński 2003][kz]). It does not say which point of the box. So:

- "The start is *the* periodic point in this box" is a perfectly exact start, given by a rule and not by
  decimals. For it, boundedness is proved. The program does not accept starts of that kind today.
- A start given by fractions lies on such an orbit only if an equation between numbers with no known
  formula holds exactly. Computing with error bounds can refute that, and can never confirm it. We
  found no case where it was shown for a rational start, apart from solved motions. **Open.**

## What KAM theory gives, and what it does not

KAM theory shows that near many orderly motions, most starts lie on tori. A start on a torus is bounded.

**Known results for three full bodies**

- Arnold 1963 in the plane, and Robutel, Féjoz and Herman, Chierchia and Pinzari later: if two masses are
  small enough, the starts on tori have positive volume ([history by Celletti and Chierchia][cc06],
  [Chierchia and Pinzari][cp]). "Small enough" is severe. [Castan's thesis][castan] makes an explicit
  proof work near a ratio of `10^-85`. Jupiter is about `10^-3` of the Sun.
- [Kapela and Simó][ks] prove that the figure eight is *KAM stable*. Their certificate has four parts:
  a periodic point by interval Newton; its multipliers on the unit circle; no resonance up to order
  4; and a twist that is not 0. They worked with 200 bits. It shows many tori near the eight, at fixed
  energy and zero spin. It names none of them.

**Can a named start be shown to lie on a torus?** Not by computing alone. The tori form a set full of
gaps, without inner points. [Pöschel][poschel] writes that it is "impossible to tell with finite
precision whether a given initial position falls onto an invariant torus or into a gap". The condition
on the frequencies is also infinite: `|k . w| >= g / |k|^t` for *all* whole `k`. No bounds on a measured
`w` settle that, since every interval holds both good and bad `w`. One chooses a good `w` first (a
quadratic number) and proves that *its* torus exists. Then the torus is known, and not your start.

**Do tori fence in their neighbours?** Only with two degrees of freedom. A torus has dimension `n`, and
a level of energy has `2n - 1`. A fence needs one less, so `n = 2`. The plane problem, after using the
spin, has `n = 3`: tori of dimension 3 in a space of dimension 5 block nothing. That motions really
drift past them has been proved in examples:

- [Capiński and Gidea][cg] prove it, by computer, for the full plane problem with Neptune, Triton and an
  asteroid of up to `10^6` kg. Energy is passed between parts by an amount that does not shrink with
  the asteroid's mass. They show drift, and not that the asteroid leaves.
- [Clarke, Féjoz, Guàrdia][cfg] prove it for four bodies in space.

**What is believed, and what follows.** Herman (1998) asks whether the motions that return near their
start are nowhere dense on each level of energy. He adds that "this would imply that the bounded orbits
are nowhere dense" ([text][herman], section 7). It is wide open ([CFG][cfg]). If the answer is yes, then
in three directions **every box of starts holds an unbounded one**. Then a method that computes with
error bounds, and would accept a small box around the start, can never prove boundedness. A proof would
have to use something exact. Theorem A1 agrees with this: it uses an exact symmetry. In four directions
the answer to Herman's question is no ([AD20][ad20]).

## Which smaller problems have two degrees of freedom?

| Smaller problem | Two degrees? | Verdict |
| --- | --- | --- |
| On a line | yes | Two bodies must collide in finite time, if bounded: the outer distance always curves inwards. |
| Isosceles in a plane, no spin | yes | The same, for the equal pair. |
| Equal pair above and below a plane, third in the plane | yes, after spin | The same, for the equal pair. |
| **Isosceles and spinning** | **yes, after spin** | **No collisions at all, as spin keeps the pair apart.** |

(The first three verdicts are **routine**: `r'' < 0`, and bounded away from 0 if all stay near, so `r`
reaches 0.) The first three make sense only with a rule for what happens after a collision, usually a
perfect bounce. With that rule, there is good numerical evidence for bounded islands on a line,
around Schubart's orbit ([Hietarinta and Mikkola][hm]). The program stops at a collision, so for it these
motions are not "for ever". The fourth problem is the only one that is free of this. The guess that an
isosceles problem is the likeliest place was right, and at low energy it is far easier than KAM.

## Theorem B: above the threshold, fenced in by a torus

Above the threshold the third body has enough energy to leave. Many starts still seem to stay.

**The centre is known exactly.** Euler's motion, with the third body at rest in the middle, is an
ellipse. So step one of Kapela and Simó, finding the periodic orbit, is free. Small motions
along the axis obey `x'' = -(1 + 7b / (1 + e cos t)) x`, with `b = m / (m + 4 m3)`, and `e` the eccentricity
(equation 1.3 of [Hu and others][hu26]). KAM stability is **known** there for small `e` (Shibayama 2009,
[as cited][hu26]; we could not open his text). The threshold is `b^2 + e^2 = 1`.

**Theorem B1 (target, not proved).** *For `G = m = 1`, `m3 = 1/10` and `E c^2 = -0.2`, which is above
the threshold of `-0.25`, every neighbourhood of Euler's motion holds tori that fence it in. So there
is an open set of starts in the family that stay together for ever, with energy enough to part.*
The certificate is four numbers with error bounds: the trace of the return map, that the rotation is
not a multiple of 1/3 or 1/4, and the twist. The rest is the theorem of Moser (in Siegel and Moser).
[Wilczak and Barrio][wb] automated this for other systems, and the [CAPD paper][capd] gives an example
that takes under a second. It names no start, except the centre.

**Theorem B2 (target, open).** *The bodies that start as follows stay together for ever:* `G = 1`; masses
1, 1, 1/10; the pair at `(1/2, 0, 0)` and `(-1/2, 0, 0)` with velocities `(0, 11/10, 0)` and
`(0, -11/10, 0)`; the third at their middle, moving along the axis at 1/2 past them. Here `c = 11/10`,
`E = -187/1050`, and `E c^2 = -0.2155`, so Theorem A does not apply.

**What the certificate for B2 would hold**

1. The exact symmetry, `E`, and `c`. (Equalities and fractions.)
2. A rotation number `w`: a quadratic number, with its constants `g, t`.
3. A closed curve, as a list of about 20 to 40 Fourier coefficients. It lies in the section "the pair is
   nearest", where the two coordinates are the height and the speed of the third body.
4. Bounds for the return map and its first two derivatives on a strip of *complex* points around
   the curve, and a bound on how far the curve is from being carried to itself.
5. The inequality of a KAM theorem with explicit constants.
6. A proof that the start is inside the curve by more than the theorem's error.
7. A cover of the inside by boxes, each of which is proved to return, within a bounded time.

**Algorithm.** Find the curve in floating point. Round it. Check 4 to 7 with intervals. If one fails,
take a curve further out, more coefficients, or more bits. It stops with a proof or with no answer. It
never says "leaves": the program's other tests do that.

| Lemma | Status |
| --- | --- |
| The symmetry is kept, and spin prevents collisions | **routine** (above) |
| The section is crossed cleanly, and the return map keeps area | **known** in general; here an interval check |
| A curve that nearly maps to itself has a true one nearby, with explicit constants | **known** for maps: [Figueras, Haro, Luque][fhl]; for flows: [Figueras and Haro][fh] |
| The curve has exactly our energy | **routine** with the map at fixed energy. The theorem for flows fixes both frequencies, and so does not let us choose the energy |
| Bounds on the map over complex points | **routine** in principle, **not done** here. This is the hard part |
| The inside is carried to itself, so the start is bounded | **routine** (the map is continuous and one-to-one, and returns take bounded time) |
| The whole chain, for a real start of three full bodies | **open**. We found no published case |

**How near the published work is.** In the restricted problem, where one mass is 0,
[Celletti and Chierchia][cc06] fenced in the asteroid Victoria between two tori, at the true mass of
Jupiter, by computer. But their model cuts the pull to a short series, and they call that
"rather unsatisfactory". Proofs of single tori in simplified planet models took
[52 hours](https://link.springer.com/article/10.1007/s10569-023-10132-9) and
[75 days](https://arxiv.org/html/2311.01938) of computing. A [2026 preprint][maeda] records an
attempt to measure tori near an Earth-Moon orbit with the theorem for flows. It missed by over a
hundred orders of magnitude. So B2 could fail through bad constants, even if true.

## A quick look in floating point

Setup: `G = m = 1`, scaled to `E = -1`, so the threshold is `c^2 = 1/4`. Section: the pair is nearest.
The error allowed per step was `10^-12`. The trace agreed with the exact equation above (0.90089 and
0.90090). All of this is measured, and none of it is proved.

| `m3` | `c^2` | `e` | trace | rotation at the centre | twist | stays up to speed |
| --- | --- | --- | --- | --- | --- | --- |
| 1/10 | 0.2 | 0.769 | 0.9009 | 0.17563 | +0.0371 | 4.5 (left at 5) |
| 1/10 | 0.2299 | 0.729 | 0.1761 | 0.23597 | +0.0442 | not searched |
| 1/10 | 0.15 | 0.833 | 1.9060 | 0.0490 | +0.0264 | at least 2 |
| 3/100 | 0.2 | 0.602 | 1.6197 | 0.0998 | +0.0634 | at least 2 |
| 1 | 0.2 | 0.984 | -0.8989 | 0.32419 | -0.00285 | at least 2 |

The twist is the change of rotation, in turns, for each unit of (speed of the third body)^2. It stayed
within 5% of this value up to speed 2. So the map is close to a pure twist, and KAM should work well.

**The start of B2** has scaled speed 1.185. It turns by 0.266136 per return, and stayed for 4000 returns.
The centre at its energy turns by 0.2080, with twist +0.041. The curve through speed 1.4 encloses it,
and turns by 0.28975. Its Fourier coefficients fall by about 25 for each odd order (1, 2e-2, 5e-4,
2e-5, 1e-6, 5e-8, ...), so about 20 of them reach `10^-27`. Curves were still seen at speed 4.5. At 5 the
third body left after 78 returns. So there is much room between the start and the edge.

Over all starts in another section (third body crossing the middle), the share that lasted 1500 returns
was 31% for `m3 = 1/10, c^2 = 0.2`, and 18% for equal masses at `c^2 = 0.2`.

**The catch.** The fence works inside the family only. Off the family, Euler's motion is always unstable
([Moeckel][cc]). We moved the third body of the B2 start off the axis by `10^-9`. By time 300 the
symmetry was gone, and distances had grown from 3.5 to 25. Moved by `10^-3`, it had left by time 3000,
at distance 2158. The same happens to the start of A1: moved by `10^-6`, distances of 82 were seen. So these theorems say nothing about nature, where no
start is exact. They are about the exact problem, and that is what this folder asks.

## Weaker answers that can be certified

- **Up to a time T.** The program already bounds the true motion at each step. It could report "no
  distance exceeded D before T" at no extra cost. This works for every start without a near-collision.
- **For very long times (Nekhoroshev).** Near orderly motions, drift is bounded for times that grow
  exponentially. For Sun, Jupiter and Saturn, [Niederman][nied] gets six billion years if the mass
  ratio is below `10^-13`, and [Barbieri and Niederman][bn] up to about a hundred times that. The true ratio
  is `10^-3`. [Giorgilli, Locatelli, Sansottera][gls] reach the age of the universe at true masses,
  but "with some strong truncations". None of these is a proof for our starts.
- **Positive volume.** Lower bounds on how much is filled by tori have been proved for a simple map of
  the circle ([Figueras, Haro, Luque][fhl2]). "A random start in this box is bounded with chance at
  least p" would be an honest answer for three bodies. Nobody has it at realistic masses.

## What to do next

1. Add Theorem A to the program as a new answer, *stays together*, with `D` and the least distance. Check the
   symmetry with exact equality, and the inequality with bounds. Show a case on each side of the
   threshold. This is small, and the proof above fits in a docstring.
2. Add the Euler and Lagrange test. It is a few equalities.
3. Prove B1. It needs the return map to third order along a known ellipse.
4. Try B2, and expect step 4 of the certificate to decide it.

## What is impossible, and what is only unknown

- **Impossible (proved above):** a proof from energy and spin alone, in two or three directions, for a
  start with no special symmetry.
- **Impossible:** showing by finite precision alone that a start is on a KAM torus or a periodic orbit.
- **Impossible if Herman's question has the answer yes:** any proof that also covers a small box of
  starts in three directions.
- **Unknown:** whether even one rational start outside these special families can be proved bounded. We
  found no example.

## Sources

**Opened and read, at least in the parts used:** [Kapela and Simó][ks], [Capiński and Gidea][cg]
(introduction), [Albouy and Dullin 2024][ad24], [Hu and others 2023][hu23] (introduction),
[Hu and others 2026][hu26] (first sections), [Celletti and Chierchia 2006][cc06] (sections 2 and 3).

**Read only as long excerpts from a search:** [Albouy and Dullin 2020][ad20], [Albouy 1993][albouy93],
[Herman 1998][herman], [Clarke, Féjoz, Guàrdia][cfg], [Castan][castan], [Pöschel][poschel],
[Chierchia and Pinzari][cp], [Figueras and Haro][fh], [Hietarinta and Mikkola][hm], [Georgakarakos][geo],
[Moeckel, Scholarpedia][cc], [Kapela and Zgliczyński][kz], [Niederman][nied], [Barbieri and Niederman][bn],
[CAPD][capd], [Maeda][maeda], [Figueras, Haro, Luque 2018][fhl2], and the two planet models.

**Seen only as an abstract:** [Moeckel 1984][moeckel84], [Marchal and Bozis][mb82], [Wilczak and Barrio][wb],
[Giorgilli and others][gls], [Figueras, Haro, Luque 2017][fhl]. **Not seen:** Shibayama 2009, Siegel and
Moser, Arnold 1963, Robutel 1995, Féjoz 2004. They are named here as others cite them.

[moeckel84]: https://doi.org/10.1137/0515065
[albouy93]: https://perso.imcce.fr/alain-albouy/Albouy_inventiones93.pdf
[hu23]: https://arxiv.org/abs/2308.00338
[hu26]: https://arxiv.org/abs/2602.24025
[ad20]: https://doi.org/10.3934/jgm.2020012
[ad24]: https://arxiv.org/abs/2309.14579
[mb82]: https://doi.org/10.1007/bf01230725
[geo]: https://arxiv.org/abs/1408.5431
[cc]: http://www.scholarpedia.org/article/Central_configurations
[kz]: https://doi.org/10.1088/0951-7715/16/6/302
[cc06]: http://www.mat.uniroma3.it/users/chierchia/REPRINTS/CeM06.pdf
[cp]: http://www.mat.uniroma3.it/users/chierchia/PREPRINTS/ICM-2014-Chierchia-Pinzari.pdf
[castan]: https://www.imcce.fr/content/medias/publications/publications-recherche/theses-habilitations/docs/Castan_These.pdf
[ks]: https://arxiv.org/abs/1105.3235
[poschel]: https://courses.seas.harvard.edu/climate/eli/Courses/APM203/2003fall/Poschel_ClassicalKAM.pdf
[cg]: https://arxiv.org/abs/2504.09273
[cfg]: https://doi.org/10.1007/s10240-024-00151-z
[herman]: https://ems.press/content/book-chapter-files/27206
[hm]: https://arxiv.org/abs/chao-dyn/9304001
[wb]: https://doi.org/10.1137/17m1113254
[capd]: https://ww2.ii.uj.edu.pl/~wilczak/papers/capd-review.pdf
[fhl]: https://doi.org/10.1007/s10208-016-9339-3
[fhl2]: https://arxiv.org/abs/1806.05517
[fh]: https://arxiv.org/abs/2304.10205
[maeda]: https://doi.org/10.5281/zenodo.24106010
[nied]: https://doi.org/10.1088/0951-7715/9/6/017
[bn]: https://doi.org/10.1016/j.jde.2019.10.013
[gls]: https://doi.org/10.1007/s10569-009-9192-7
