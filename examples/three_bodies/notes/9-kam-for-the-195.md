# 9. Can KAM give a finite proof that one of the 195 starts stays?

**The question.** Leaf B of [`the_end_state.chem.py`](../the_end_state.chem.py) is open for each of
the 195 starts that are left (`data/what_staying_needs.csv`): all have E < 0, and none has a
symmetry (`kept_by`). Reason 6 of [`what_staying_rests_on.chem.py`](../what_staying_rests_on.chem.py)
is a KAM torus. Can KAM ever give a *finite* certificate that such an exact rational start stays?

**Verdict.**

- **No start of the 195 has a KAM route whose hypotheses can be checked.** The planetary theorems
  need one heavy body, and the only number any of them gives is a mass ratio near 1e-85 (Castan
  2017). Here mu, the two lighter masses over the heaviest, is at least 3/880 for every start
  (`no_start_has_a_mass_ratio_that_a_known_number_covers`). The theorems for any masses (the
  hierarchical ones: Fejoz 2002, Zhao 2015) need the ratio alpha of the two Kepler ellipses to be
  "small enough", and none of those read gives a number. 130 of the 195 are not even two nested
  Kepler ellipses now; 65 are, and 46 of those are not settled by the two-hour runs.
- **The sharp statement.** For a start with no symmetry the problem has 3 free numbers (plane) or 4
  (space). A torus then fences nothing, so a KAM proof that the start stays for ever must show that
  the start lies **exactly on** an invariant torus. Inside the family of tori that a KAM theorem
  gives, that is the same as a Diophantine inequality |k . w0| >= g / |k|^t for **every** integer
  vector k, where w0 is a frequency vector that the start defines only as a limit. Every bound on
  w0 that a computation gives holds vectors that fail it. So no finite computation on bounds can
  show it, and no other kind of finite proof of it is known (**mine**, section 3). "Near a torus"
  gives a time, which may be enormous, and never for ever. That much `settled_by` already gives for
  any T.
- **The best candidate is start 376,** a planar start (3 free numbers). Hill already holds its
  pair (0, 1), so only body 2 can leave, and its ellipses are nested with q <= 0.150. The missing
  lemma, and why it is not finite, is in section 4. **No start is shown to stay here.**

Tags as in notes 7 and 8: **proved** (by a program here, up to what it says it rests on),
**mine** (my own step in words, checked by nobody else), **textbook**. Each source says how it
was read: *in full*, *in part* (with the parts), or *abstract only*. Every source was fetched in
this session, and every quote is copied from the fetched text, not from memory.

## 1. Free numbers, and the KAM theorems that exist

**Counting.** Three bodies in d directions have 3 d places. The centre at rest takes d. With the
spin c fixed and not 0, the turns about it can be divided out: 1 in the plane, 2 in space. So the
plane problem has **3** degrees of freedom and the space problem **4**
(`free_numbers` in [`kam_for_the_195.chem.py`](../kam_for_the_195.chem.py)). The sources agree:

- Arnold, before the turns are divided out: "If the centre of gravity is regarded as fixed, the
  system has four degrees of freedom" (the plane problem; Russian Math. Surveys 18:6 (1963),
  Ch. III section 1; [mathnet scan](https://www.mathnet.ru/php/getFT.phtml?jrnid=rm&paperid=6441&what=fullteng);
  *in part*: Ch. III section 1 and the statement of Ch. IV section 1).
- Chierchia and Pinzari, for n planets in space: "The partial symplectic reduction (3n - 1
  degrees of freedom)" and "The total symplectic reduction (3n - 2 degrees of freedom)", so 4 for
  n = 2 (Invent. Math. 186 (2011);
  [reprint](http://www.mat.uniroma3.it/users/chierchia/REPRINTS/Invent11.pdf); *in part*: the
  introduction, section 11, the start of section 2).
- Fejoz counts 3 for the plane problem reduced by translations and rotations
  ([J. Differential Equations 183 (2002)](https://www.ceremade.dauphine.fr/~fejoz/Articles/Fejoz_2002_Quasiperiodic-Motions.pdf);
  *in part*: all but the later pages of Appendix A and Appendices B and C).

**Why only two free numbers fence.** With n degrees of freedom a level of energy has 2n - 1
dimensions and a KAM torus has n. It cuts the level in two only if n = 2
(`a_torus_cuts_an_energy_level_in_two_only_with_two_free_numbers`). In the words of Cheng and Xue:
"the cases of n >= 3 is drastically different. The KAM tori are n-dimensional invariant sets of
codimension n - 1 > 1 on each energy level set, so the complement of the union of the KAM tori is
connected" ([MSRI Publ. 72 (2024)](https://library.slmath.org/books/Book72/files/072-04-ChengXue.pdf),
*in part*: the introduction). Clarke, Fejoz, and Guardia, about planets: "starting from
dimension 6, invariant tori do not separate energy levels and thus do not confine neighboring
motions, so, outside invariant tori, nothing prevents action variables from drifting"
([arXiv:2210.11311](https://arxiv.org/abs/2210.11311), *in part*: abstract and section 1.1).

**The theorems.** Each one starts from two Kepler motions and proves that a set of positive
measure of tori survives the coupling. None names a torus through a given start.

| Theorem | Regime | Small number | Is it a number? | Tori |
| --- | --- | --- | --- | --- |
| Arnold 1963 | plane, planetary | planet masses mu, and eps for eccentricities: "if eps < eps0, mu < eps^4" | no: "it is possible to find eps0 > 0" | 4-dimensional, "mes f(eps) < kappa mes F(eps)" |
| Robutel 1995 | space, planetary | ratio of semi-major axes in ]0, 0.8], inclination up to about 1 degree | not said in the abstract | not said in the abstract |
| Fejoz 2004 (Herman) | space, n planets | eps = planet masses over the star's | no: "il existe un reel eps0 > 0" | dimension 3n - 1, density tending to 1 |
| Chierchia, Pinzari 2011 | space, n planets | "0 < eps < eps*, 0 < mu < eps^6 / (log eps^-1)^c*" | no | 3n - 1 and 3n - 2 |
| Castan 2017 | plane, planetary | "m1 ~ m2 ~ 10^-85 m0" | **yes**, with a ratio of distances 1e-12 and e1 <= 1.42e-46 | 3 frequencies, rotating frame |
| Jefferys, Moser 1966 | lunar and planetary | "the ratio of the semimajor axes is very small" | not said in the abstract | 2 or 3 frequencies and the nodal one, fewer than the degrees of freedom |
| Fejoz 2002 | plane, any masses, hierarchical | a1 / a2 and a mix of masses, over powers of the outer centricity and of 1 - Delta | no: "There are integers k >= 1 and n >= 1 and a real number eps > 0" | Lagrangian 3-tori, positive measure |
| Zhao 2015 | space, any masses, hierarchical, near collision of the inner pair | alpha = a1 / a2 | no: "for small enough alpha" | 4-tori of the reduced flow, positive measure on each negative energy surface |
| Celletti, Chierchia 2007 | **restricted** circular plane problem, Sun, Jupiter, Victoria | mass ratio | **yes**: |eps| <= 1e-3, by computer | 2-tori on a 3-dimensional level: a fence |

Sources: Arnold as above. Robutel, Celest. Mech. 62 (1995)
([ADS](https://ui.adsabs.harvard.edu/abs/1995CeMDA..62..219R), *abstract only*). Fejoz 2004,
Ergodic Theory Dynam. Systems 24
([PDF](https://www.ceremade.dauphine.fr/~fejoz/Articles/Fejoz_2004_Arnold.pdf), *in part*: sections
1, 6.1, the end of 7, and 8; Theorem 63 quoted). Chierchia and Pinzari as above, and their ICM
2014 survey ([PDF](http://www.mat.uniroma3.it/users/chierchia/PREPRINTS/ICM-2014-Chierchia-Pinzari.pdf),
*in full*). Castan, thesis, Paris VI 2017
([PDF](https://www.imcce.fr/content/medias/publications/publications-recherche/theses-habilitations/docs/Castan_These.pdf),
*in part*: abstract, introduction, start of chapter 6). Jefferys and Moser, Astron. J. 71 (1966) 568
([doi](https://doi.org/10.1086/109964), *abstract only*). Fejoz 2002 as above. Zhao, Comm. Pure
Appl. Math. 68 (2015) ([arXiv:1308.2484](https://arxiv.org/abs/1308.2484), *in part*: sections 1
to 6, the start of 7). Celletti and Chierchia, Memoirs AMS 187 no. 878
([preprint](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=04-10), *in part*: abstract, Theorem 1.1,
sections 1.3, 3.4, 4, appendices C and D).

What the table says about the regimes:

- **Planetary** (one heavy body, light ones on nearly round, nearly flat, well apart orbits). The
  thresholds are tiny where they are known at all. Fejoz 2004, section 8: "on ne connait pas
  explicitement de valeur du petit parametre eps0 ; Henon a meme remarque que ... les premieres
  demonstrations ne prouvent l'existence de tores invariants que pour des valeurs derisoires de
  eps0, de l'ordre de 10^-300". Celletti and Chierchia report Henon's estimates "M < 10^-333" for
  Arnold's proof and "M < 10^-48" for Moser's
  ([Celest. Mech. Dyn. Astr. 95 (2006)](http://www.mat.uniroma3.it/users/chierchia/REPRINTS/CeM06.pdf),
  *in part*: sections 1 to 4.4).
- **Hierarchical** (the third far from a pair, any masses). Fejoz 2002 defines the lunar region by
  "the masses are in a compact set, and ... the outer body is 1/eps-far away from the other two
  (a1/a2 < Cst eps)", and says of his own inequality that it "is not optimal and the given powers
  are not meaningful". Nothing in it can be checked for a given alpha.
- **Restricted** (one mass 0). Only here, and in truncated models, are tori proved for realistic
  numbers, and only with two free numbers, where they fence. None of the 195 has a mass 0: the
  least mass ratio is 1/983 (column `least over most mass`).

## 2. Where the 195 sit

[`kam_map.py`](../kam_map.py) draws each start again and measures, with exact fractions and
outward-rounded square roots, for each of its three pairings (pair i, j; third k): the Kepler
energies E in and E out of the pair and of the third about the pair's middle; if both are below
0, the sizes a in and a out, the eccentricities, alpha = a in / a out, and
q = a in (1 + e in) / (a out (1 - e out)), the farthest reach of the pair over the nearest reach
of the third. q < 1 says that the two ellipses do not cross, the condition that Fejoz 2002 writes
as Delta < 1. These are *osculating* values: those of the two Kepler motions that touch the true
one at t = 0. The rows are in [`data/kam_for_the_195.csv`](../data/kam_for_the_195.csv);
[`kam_for_the_195.chem.py`](../kam_for_the_195.chem.py) judges them with fractions.

```text
Classes of the 195, and how many the two-hour runs left open:
  no split                  1 (open 0)
  split, ellipses cross   129 (open 48)
  nested                   65 (open 46)
least mu: 3/880; the least for which a KAM proof gives a number: 1e-85
Nested, open, in a plane (3 free numbers), by q (upper bounds):
    376  alpha 0.0555  q 0.150  e in 0.736  e out 0.358  mu 0.909  late
   1101  alpha 0.0142  q 0.152  e in 0.925  e out 0.820  mu 0.303  late
   1098  alpha 0.0230  q 0.157  e in 0.836  e out 0.731  mu 0.291  late
```

"Open" means not `leaves` or `hit` in `data/any_start_longer.csv`. All 30 starts in two directions
lie in a plane, and no start in three does (`plane`, asked in fractions).

**What can be said of each class (proved, by the table and the theorems of section 1):**

| Class | Count (open) | KAM route? |
| --- | --- | --- |
| no split | 1 (0) | None. No theorem of section 1 is about a motion near this one. It leaves anyway. |
| split, ellipses cross | 129 (48) | None. The Kepler ellipses may cross, so the start is not near the nested motions that every theorem perturbs from. |
| nested, mu >= 3/880 | 65 (46) | The *form* of the hierarchical theorems fits: two nested ellipses. Their hypothesis "alpha small enough" has no number, so it can be checked for no start. The planetary ones are out by 80 powers of 10. |

**So the count of starts with a KAM route whose hypotheses can be checked is 0.** "In form" is
not "in the regime". The osculating alpha and q move with time. Section 5 measures how much.

Two smaller points. The masses here are not planetary at all: mu runs from 3/880 to above 1, and
the drawing gives mu >= 1/500 for every start (`a_drawn_start_has_mu_at_least_one_in_500`).
And the planetary theorems need small eccentricities. The nested starts have e in up to 0.98, and
e out from 0.06 to 0.97.

## 3. The hardest question: can an exact start be shown to lie on a torus?

Suppose, against section 2, that a KAM theorem's hypotheses held for the masses and energy of a
start x0. What would Leaf B need, and could a finite computation give it?

**3.1 What Leaf B needs from a torus.** Leaf B needs a set J of states with A (x0 in J), B (J is
carried from one turn of the far body to the next), and C (in J the pair keeps back a margin).
An invariant torus T on which the pair keeps a margin is such a J: B is free on T. A is the
question. For J = "near T", B fails unless something fences the motion in. With 3 or 4 free
numbers nothing does (section 1). So: **on T, or nothing.**

**3.2 What a KAM theorem gives (sourced).** A family of tori T_w, one for each frequency vector w
in a set Omega_g of vectors with |k . w| >= g / |k|^t for all integer k other than 0. Poschel:
the frequency sets "are Cantor sets: they are closed, perfect and nowhere dense", and "we can not
allow alpha to vary, but have to fix it in advance" (his alpha is our g); the tori "depend in a
Lipschitz continuous way on omega", and "due to the Whitney extension theorem - such functions can
be extended to functions on the whole space"
([Proc. Symp. Pure Math. 69 (2001)](https://courses.seas.harvard.edu/climate/eli/Courses/APM203/2003fall/Poschel_ClassicalKAM.pdf),
*in full*; pages 5, 6, 11). And, page 6: "this invariant set, although of large measure, is a Cantor
set and thus has no interior points. It is therefore impossible to tell with finite precision
whether a given initial position falls onto an invariant torus or into a gap between such tori."

**3.3 Poschel's remark, for an exact start (mine).** His remark is about finite precision. Our
start is exact. Does that help? Extend the family to all w, as he says. Then near the tori the
states are (w, theta), a torus coordinate theta and a frequency w, and x0 has its own (w0,
theta0), one point. In that family:

> x0 lies on a torus of the family **if and only if** w0 is in Omega_g, that is,
> |k . w0| >= g / |k|^t **for every** integer vector k other than 0.

- **It can be refuted by a finite computation**, when it is false with room to spare: find one k
  and bounds on w0 tight enough that |k . w0| < g / |k|^t surely. Bounds on w0 come from bounds on
  the extended family, which a computer-assisted KAM proof gives (Figueras, Haro, and Luque below).
  Even so this refutes only "on a torus *of this family*", not "on any torus".
- **It cannot be shown by any finite number of such checks.** Each check is one k. There are
  infinitely many, and every interval around w0, however small, holds vectors that fail for some
  k (Omega_g is nowhere dense). The checks of finitely many k are met by an open set of w. So
  bounds on w0, of any width, never decide it.
- **A proof of another kind would have to know w0 exactly.** It would be a theorem of number
  theory about one vector, defined only as a limit of the KAM steps from a rational x0. Such
  bounds are known for algebraic numbers (Liouville) and for a few special constants; I know of no
  reason why w0 should be algebraic, and of no method for a number given only as such a limit.
  This is **mine**, and it says "no method known", not "impossible".
- **Exactness does not help the measure argument either.** The tori fill a set of positive
  measure; the rational starts are countable, a set of measure 0. Nothing places them on tori or
  off them.

**3.4 What computer-assisted KAM actually certifies (sourced).** Figueras, Haro, and Luque give
"sufficient conditions to guarantee the existence of an F-invariant torus with fixed frequency
close to an approximately F-invariant torus", with the hypothesis "H5: The frequency vector omega
is (gamma, tau)-Diophantine" and a conclusion ||K_inf - K|| < C2 ||E|| / (gamma^2 rho^(2 tau))
([arXiv:1601.00084](https://arxiv.org/abs/1601.00084), *in part*: abstract, introduction, Theorem
2.5, section 4.1). When omega is known only in an interval, "we look for constants (gamma, tau)
such that varpi contains (gamma, tau)-Diophantine vectors": a set of positive measure, not one
vector. Kapela and Simo prove the figure eight "KAM stable" by a fixed point, linear stability, a
Birkhoff normal form, and a twist ([arXiv:1105.3235](https://arxiv.org/abs/1105.3235), *in full*):
tori near the orbit, none named. Every certificate fixes w first and proves *its* torus. Then the
torus is known, and no given start is on it.

**3.5 How the known confinements get round this: a fence, with 2 free numbers.** Locatelli and
Giorgilli, for a truncated secular Sun-Jupiter-Saturn model: "the frequencies are required to
satisfy an irrationality condition that is hardly compatible with the fact that the frequencies
are actually known only within some degree of approximation. Hence we make use of a topological
confinement ... it is enough to check that the initial data belong to the gap between T' and T''
on the surface Sigma in order to assure that the orbit will be trapped there forever"
([Celest. Mech. 78 (2000)](http://www.mat.unimi.it/users/giorgilli/ricerca/papers/sjs.pdf),
*in part*: abstract, introduction, Theorem 1). Celletti and Chierchia do the same for Victoria: "a
phi-t-invariant region J, whose boundary is given by two KAM tori" on a 3-dimensional level. Both
need 2 free numbers. That is candidate 6 of note 8, and `for_ever_fence_named` here; it needs a
symmetry, which none of the 195 has.

**3.6 What "near" gives: a time.** Two kinds of bound, both for a finite time.

- *Nekhoroshev*: the actions move little for a time exponential in a power of 1/eps. Nekhoroshev
  1977: "we establish an exponential estimate for the time of stability"
  ([Russian Math. Surveys 32:6](https://doi.org/10.1070/rm1977v032n06abeh003859), *in part*: sections
  1.1 to 1.8). For planets, Niederman gives explicit constants, a stability "of six billion years
  ... if the ratio of the mass of the heavier planet over the mass of the Sun is lower than
  10^-13", and "lower than 10^-24" for his global theorem
  ([Nonlinearity 9 (1996)](https://doi.org/10.1088/0951-7715/9/6/017), *in part*: abstract,
  introduction, Theorems 3.1, 5.1, 5.2, as a search tool served them).
- *Near a Diophantine torus*: Morbidelli and Giorgilli, a drift speed "of superexponentially small
  size exp(-exp(1/rho)), rho being the distance from the invariant torus"; their Theorem (iii) gives
  |J(t) - J0| small "for |t| <= T, where T ~ exp exp(rho*/rho)^(1/(tau+1))", with constants that are
  not given ([J. Stat. Phys. 78 (1995)](http://www.mat.unimi.it/users/giorgilli/ricerca/papers/expexp.pdf),
  *in part*: abstract, section 1, sections 2.3 and 2.4).

Both are of the form "no body leaves before T". That is leaf C of `settled_by`, which a run gives
for any T, with proof, at a cost that grows with T. A Nekhoroshev bound would give a far larger T
for less work, *if* its hypotheses held, and for these masses they do not (mu >= 3/880 against
1e-13). It would still say nothing after T. And something can happen after T: Arnold diffusion is
proved for the full plane three-body problem with Neptune, Triton, and an asteroid, by computer
(Capinski and Gidea, [arXiv:2504.09273](https://arxiv.org/abs/2504.09273), *abstract only*, cited
in note 7), and for four bodies in space (Clarke, Fejoz, Guardia, above). None of these shows a
body leaving (note 7, 1.2).

**3.7 The sharp statement.** For an exact rational start of the three-body problem with no
symmetry:

1. Leaf B by KAM needs the start **on** a torus, as 3 or 4 free numbers fence nothing (sourced).
2. Within the family of any KAM theorem, "on a torus" is a Diophantine inequality for all integer
   k of a vector w0 that the start defines as a limit. Finitely many digits of w0 never show it
   (Poschel; and mine for the exact case). No other finite proof of it is known for any start
   (mine).
3. "Near a torus" gives "together up to T", for a T that can be superexponential. It never gives
   for ever, and that much is already decided by `settled_by` for each T.
4. For the 195, even the hypotheses of step 2 cannot be checked (section 2).

So KAM gives Leaf B for **none** of the 195, and would not even with checkable hypotheses, unless
there is a new way to show that a number defined as a limit is Diophantine.

## 4. The best candidate, and the missing lemma

**Start 376.** It lies in a plane, so it has 3 free numbers, the fewest of any start without a
symmetry. `what_staying_needs.csv` says that Hill holds its pair (0, 1) for ever
(`tree_who_can_leave`): only body 2 can leave. Its pairing (0, 1 | 2) is nested now with the
least q of the open starts: alpha <= 0.0555, q <= 0.150, e out <= 0.358, the roundest outer orbit
of the three best. Its masses are comparable (mu = 0.909), so only the hierarchical theorems,
Fejoz 2002 in the plane, could ever apply. Note 8 followed it 182 s: 22 turns, least u 0.066.
The two-hour run did not settle it (`late`).

**The missing lemma**, in two parts:

> **(L1)** An explicit alpha0, for the masses of 376 and its bounds on e in, e out, and q, such
> that Fejoz's Theorem 3.3 (J. Differential Equations 183 (2002)) holds for every start with
> alpha < alpha0, with explicit g and t for its Diophantine frequencies, and alpha(376) < alpha0.
>
> **(L2)** The start of 376 lies on one of the tori that (L1) gives, and u >= e > 0 at every turn
> of body 2 on that torus.

- **(L1) is a finite computation in principle:** making the constants of a KAM proof explicit is
  long but finite (Castan did it for the planetary case). **Mine, a guess and not a result:** I
  expect alpha0 to be smaller than 0.0555 by many powers of ten, as every explicit threshold in
  section 1 is far below the physical one (1e-85 against 1e-3).
- **(L2) is not a finite computation**, by section 3.3: it is a Diophantine inequality for every
  k, for a w0 known only through bounds. Its second half is easy once the first holds: on a torus
  the pair's energy is a continuous function on a compact set, so it has a least value, and C
  asks only that it be above E.

## 5. Measured: do the nested shapes last?

`kam_map.py --follow N` follows a start with the steps of `settled_by`, whose bounds hold the true
motion, and writes bounds on the Kepler elements of its best pairing at the end of each step,
joined over blocks of 1000 steps (`data/kam_follow_N.csv`). Each run had 1500 s on the clock, on
2026-12-11. **Measured, and not proved:** these say nothing after the end of the run, nor inside a
step. The periods are those of the two Kepler ellipses at t = 0.

| Start | Steps | Followed to | Outer turns, about | alpha | e in | e out | q |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 376 | 53,321 | 199.9 s | 23 (inner: 1,580) | 0.0551 to 0.0556 | 0.727 to 0.741 | 0.355 to 0.361 | 0.1486 to 0.1505 |
| 1101 | 43,470 | 35.1 s | 1.5 | 0.0140 to 0.0143 | 0.925 to 0.926 | 0.818 to 0.822 | 0.1515 to 0.1519 |
| 1098 | 15,786 | 36.5 s | 2.8 | 0.0229 to 0.0232 | 0.832 to 0.885 | 0.730 to 0.732 | 0.1564 to 0.1619 |

`the_ellipses_of_376_stayed_nested_while_they_were_followed` checks the row of 376 with fractions.
So the three look hierarchical for as long as they were followed: the osculating sizes move by
about 1%, and the ellipses stay well apart. That is what a hierarchical KAM theorem would be about,
and what averaging predicts. It does not meet any hypothesis of section 1, which asks for alpha
below a number nobody has given. It does not bear on (L2): a start on a torus and a start in a gap
next to it look the same in any run of finite length (section 3.3). And 200 s is about 23 turns
of the third, where Leaf B is about every turn.

## 6. What was not done

- No source was found with an explicit threshold for the hierarchical theorems. I did not read
  Lieberman 1971 (metadata only) or Jefferys and Moser beyond the abstract.
- Robutel 1995 was read in its abstract only, and Capinski and Gidea in theirs.
- Near the shapes of Lagrange and Euler other KAM statements may apply. They were not researched
  here, and no test was made of whether any of the 195 is near one of those shapes.
- The classes use osculating elements at t = 0. A start may become nested later, or stop being so.
  Section 5 follows three starts only.
