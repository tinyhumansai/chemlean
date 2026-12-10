# Does the method find every body that is thrown out?

Question 2 of [the list](../README.md): does the method stop for *every* start from which a body is
thrown out with speed to spare?

**Short answer.**

- **Yes for an ideal method** (below), which may take as many steps and digits as it needs. The proof
  is here. It was done by hand and has not been checked by a proof assistant or a second reader.
- **No for the code as it is**, even with no limit on the steps. If two bodies come within 2^-16 of
  the size of the start, more digits make its bounds worse, not better, and `fate` restarts for ever.
  This is proved and was seen in a run. [Section 6](#6-the-code-as-it-is) lists the changes it needs.

## 1. The statement

Bodies 1 and 2 are the pair, and body 3 leaves. G is the strength of gravity.

| Sign | Meaning |
| --- | --- |
| r, R | the distance within the pair, and from its centre of mass to body 3 |
| R', V | how fast R grows, and the whole velocity of body 3 past that centre |
| M, m, μ, n | m1 + m2 + m3, m1 + m2, m1 m2 / m, and m3 m / M |
| E, H | the whole energy, and that of the pair alone, H = μ (r-velocity)^2 / 2 - G m1 m2 / r |

**A hyperbolic-elliptic escape** (Chazy, 1922): R goes to infinity, R' goes to a limit v > 0, and r
stays below some r_max for ever. **Clean** means that no two bodies ever collide.

**The test** (`least_speed`) with a length A holds if all of these do:

    r < A < R,   R' > 0,   w^2 = R'^2 - 2 G M / (R - A) > 0,
    K = n w^2 / 2 - G m3 m / (R - A) - E > 0,   G m1 m2 / K < A.

The code tries A = R/8, R/4, R/2. Every condition is a strict inequality.

**The ideal method** is `fate` with these differences. A run has b bits.

1. There is no limit on the steps.
2. The fixed sizes grow with b. `_FINE` is f(b) and `_COARSE` is c(b), with c <= f and 2 f <= b. They
   go to infinity, and faster than log b: b 2^-c goes to 0.
3. Anything that stops a run because numbers are short or bodies are close starts over with 3b/2
   bits. Nothing gives "undecided".
4. The energy and the test are worked out with a precision that also goes to infinity with b, and
   the test "E is above zero" is made again at each restart.

> **Theorem.** Let the start be exact (rational), with a clean hyperbolic-elliptic escape. Then the
> ideal method stops after finitely many steps and restarts. It answers "thrown out" with the right
> body, or "flies apart" if E > 0, which is also true.

**What is assumed.** *Soundness*, which is question 1: at each step the bounds hold the true motion,
and if the test holds at one time then r < A and R' >= w from then on, until the pair collides. The
proof of the second part is in the docstring of `least_speed`. The proof below needs both.

## 2. (a) On the exact motion the test holds from some time on

**Lemma 1.** For a clean hyperbolic-elliptic escape, H has a limit h < 0, and there is a time T such
that the test with A = R/8 holds at *every* time t >= T.

*Proof.* Step 1: the sideways speed of body 3 dies out. By conservation of energy,

    E = H + n |V|^2 / 2 - G m3 (m1 / d13 + m2 / d23),

and d13, d23 >= R - r go to infinity. So H <= E + o(1), and H is bounded above. The area rate of the
pair, |r x r-velocity|, is at most r |r-velocity|, whose square is 2 r^2 H / μ + 2 G m r. That is
bounded, as r <= r_max. Angular momentum is conserved and is n (R x V) + μ (r x r-velocity). So
|R x V| is at most some C. The part of V across the line to body 3 is then at most C / R, which goes
to 0, and |V|^2 goes to v^2.

Step 2: H goes to h = E - n v^2 / 2. This follows from step 1 and the formula for E.

Step 3: h < 0. Let Q = r^2. The pull of body 3 changes the motion of the pair by at most
16 G m3 r / R^3 once R > 2r. So

    Q'' = 4 H / μ + 2 G m / r + (at most 32 G m3 r^2 / R^3 in size).

If h >= 0, then Q'' is in the end above G m / r_max > 0, so Q has no bound. But r <= r_max.

Step 4: the conditions, as t grows. With A = R/8 we have R - A = 7R/8, which goes to infinity.

| Condition | What happens |
| --- | --- |
| r < A < R | r / A <= 8 r_max / R goes to 0 |
| R' > 0 and w^2 > 0 | R' goes to v, and w^2 goes to v^2 |
| K > 0 | K goes to n v^2 / 2 - E = -h > 0 |
| G m1 m2 / K < A | the left side goes to G m1 m2 / (-h), and the right side to infinity |

Each holds from some time on, with a margin that does not shrink to 0. QED

A = R/8 is enough on its own. R/4 and R/2 can only make the answer come sooner. "Bound" was not an
extra assumption: h < 0 follows from r staying bounded.

**Lemma 2 (the other way).** If E <= 0, the motion is clean, and the exact test holds at some time,
then it is a hyperbolic-elliptic escape.

*Proof.* By soundness r < A and R' >= w > 0 for ever, so R >= w t. Then R'' is at most a constant
over R^2 in size (the pull, and (|R x V|)^2 / R^3). That can be summed over all time, so R' has a
limit, at least w. QED

## 3. (b) It holds on tight bounds too

**Lemma 3.** Let the exact test hold at time t. If the bounds on the places, velocities, and E are
tight enough, and the arithmetic is precise enough, the test on the bounds holds too. One tightness
serves for all t in a closed stretch [T, T1].

*Proof.* The sides of each inequality are continuous near the exact state: the distances are above 0,
R - A > 0, and K > 0 where it is divided by. Arithmetic on bounds gives a range that shrinks to the
exact value as the inputs and the rounding shrink. A strict inequality has a margin, and the range
fits inside it in the end. Over [T, T1] the states form a compact set (closed and bounded), so one
size works for all. QED

So the strict signs matter. Where one of them is an equality, no number of digits would help.

## 4. (c) and (d) Steps and digits

**Lemma 4 (steps).** Let the motion have no collision in [0, T1]. Then there are ε > 0 and η > 0 that
do not depend on b, such that each step begun in [0, T1] is longer than η as long as the followed
motion is within ε of the true one and f(b) is large. So at most N = T1 / η + 1 steps reach T1.

*Proof.* On [0, T1] the distances are at least some d > 0 and the speeds at most some S, because a
continuous motion on a closed stretch has both. Take ε so small that the followed motion has distances
above d/2 and speeds below S + 1. `_plan` takes `reach` as the positive root t of v t + a t^2 / 2 =
d_ij / 4, with v and a bounded on this set. So `reach` is bounded below, and a step is `reach` / 4
with a few last digits dropped. The cut-offs, 2^(-f/2) for distances and 2^(24-f) for steps, and the
rounding of f-bit numbers, all go to 0 as b grows. QED

**Lemma 5 (one step).** On the same set of states, the new error made by one step is at most
C b 2^-b for b large, with C not depending on b.

*Proof.* Write u = 2^-b, and φ = 2^-c for the last bit of the rounded-up sizes. Coefficient k is
multiplied by the step to the power k.

*What is cut off.* By Cauchy's bound, coefficient k is at most a constant times 4^-k. There are
b/2 + 2 of them, so what is cut off is at most a constant times 4^-(b/2) = u. The code's bound on it is
of this size too.

*Rounding.* Each coefficient has an error bound, which is worked out from those before it. The risk is
that these grow like λ^k, as k goes up to b/2. They do not:

- For the inverse cube, with s the square of the distance, the code has
  e_k <= (3 / s_0) (sum over j < k of S_(k-j) e_j) + (terms from the other bounds). Here S_i is the
  rounded-up size of coefficient i of s. An arrow changes by at most 1/4 of its length within `reach`,
  so s changes by at most 9/16 of s_0, and S_i <= (9/16) s_0 4^-i + 2 φ. So the factors add up to at
  most 3 (9/16) (1/4 + 1/16 + ...) + 6 φ (b/2 + 2) / s_0 = 9/16 + 6 φ (b/2 + 2) / s_0. As b φ goes to
  0, this is below 3/4 for b large. So the largest e_k is at most 4 times the largest of the other
  terms, whatever k is.
- For places and speeds, the bound on coefficient k + 1 is at most C1 / (k + 1) times the largest so
  far, plus C1 u. Once k + 1 > 2 C1 this cannot grow beyond a fixed multiple of u. Before that there
  are at most 2 C1 coefficients, and each multiplies the bound by at most a constant.

So every error bound is at most C2 u. This is also below φ for b large, so the check in `_Series.add`
passes. Adding up b/2 + 2 coefficients gives C b u. QED

**Lemma 6 (digits).** For b large enough, a run reaches T1 without being given up, and its bounds
there are as tight as we like.

*Proof.* Let Z be the larger of `off` and `slip`. `_grow` multiplies Z by at most a constant B in a
step, as `stiff` and the step are bounded on this set. Lemma 5 adds C b' 2^-b', where b' is the number
of bits in use. `_shorten` makes b' smaller than b only while 2^-b' is at most 2 φ Z, and never below
2f >= 2c, so Lemma 5 still applies. So this term is at most C b 2^-b + 2 C b φ Z, and b φ goes to 0. So after N steps
Z <= C3 b (B + 1)^N 2^-b. N and B do not depend on b, so this goes to 0. So Z stays below ε, which is
what Lemmas 4 and 5 needed: argue step by step, from the first. The check in `_grow`, that a gap is at
most 1/256 of a distance, passes as well. QED

**Lemma 7 (no run goes on for ever).** For a hyperbolic-elliptic escape, every run with a fixed b ends.

*Proof.* Each step adds at least 2^-b to `off`, as `_together` is at least 1. The nearest pair is never
further apart than r_max, up to 1/256. So after a number of steps of the order of 2^b r_max, the check
in `_grow` gives up the run, if nothing ended it sooner. QED

## 5. (e) Every 8 steps, and the loner; end of the proof

The test is tried when the number of steps is a multiple of 8, and only for the body opposite the
shortest side, if that side is less than half of each other side (`loner`).

*Every 8 steps* is enough, because Lemma 1 gives all times from T on, not just one moment. A step is
never longer than some τ, for all time: v t + a t^2 / 2 = d / 4 for the nearest pair, with d at most
about r_max and a at least a constant over d^2. So a try falls within [T, T + 8 τ].

*The loner* is right from some time on: r <= r_max, and the other sides are at least R - r. It compares
exact whole numbers for the followed places, which are within ε of the true ones. Make T larger, if
needed, so that both hold from T on.

*Proof of the theorem.* Let T1 = T + 9 τ. By Lemma 7 every run ends: with an answer, or by a restart
with 3b/2 bits. If no run answers, b grows beyond any size. But for b large, Lemma 6 takes a run to its
first try after T with bounds as tight as Lemma 3 needs, and the test holds. So some run answers. By
soundness the answer is true. "Thrown out" cannot name another body, as that one would leave for ever
and the pair would not stay together. QED

**A shorter proof of less.** The motion can be computed to any precision up to a collision; that is a
general fact about such equations. With Lemmas 1 and 3 it already shows that *some* program stops on
every clean escape. Lemmas 4 to 7 show that *this* method does.

## 6. The code as it is

**The fixed `_COARSE` = 32 breaks the theorem.** Distances are in units of the start (its largest
difference of coordinates).

**Claim.** If two bodies are at a distance of 2^-16 or less at the start of a step, the step is given
up, for every number of bits. *Proof.* Each S_i is at least φ = 2^-32, and s_0 <= 2^-32. So the bounds
on the inverse cube obey e_k >= 3 (e_0 + ... + e_(k-1)), and their sum grows at least 4 times with each
coefficient. It starts at 1 unit of 2^-b or more. The last coefficient is number b/2 + 1, so its bound
is at least 3 * 4^(b/2) units, which is 3. That is far above 2^-32, so `_Series.add` raises `_Lost`. QED

So "half a bit a step is enough, so this ends", the comment at the restart, is false.

What was measured, one step of a pair beside a third body at distance 1:

| Distance in the pair | What the code does |
| --- | --- |
| 2^-14 | fine: with 2048 bits the error is 2^-1803 |
| 2^-15 | it works, but loses about 0.8 bits per coefficient: 2^-1230 with 2048 bits |
| 2^-16 to 2^-30 | `_Lost` for every number of bits tried; `fate` restarts for ever |
| 2^-31 to 2^-44 | stops with "a step came out too long", which a comment calls impossible |
| 2^-48 and less | stops with "two bodies are too close to follow" |

The fourth row is from `_FINE` = 96: the square of the step is rounded up to a whole number of 2^-96.

**A start that refutes the theorem for the code**: masses 1, 1, 1 and G = 1. The pair is at
(±2^-21, 0) with speeds (0, ±700), and the third is at (1, 0) with speed (10, 0). The energy is below
zero, and the exact test already holds at time 0. `fate` restarted at 192, 288, ..., 7380 bits until it
was stopped after 100 s. With `_FINE` = 256 and `_COARSE` = 80 it answers "thrown out" after 8 steps.

The same happens on the way into a collision: two bodies at rest, 1 apart, with a third 50 away. `fate`
restarted up to 1458 bits in two minutes, and never said "undecided".

**Changes that make the code satisfy the theorem.**

1. `steps`: allow no limit.
2. `_COARSE`: let it grow with the bits of the run, such as max(32, bits // 8). Or round each size up
   relative to the series it belongs to, not to the size of the start.
3. `_FINE`: let it grow too, such as max(96, bits // 4). It is used by `_plan`, `_grow`, `step`,
   `_series`, `_shorten`, and `clock`. It must stay fixed within one run, so set it from `unit`.
4. Raise `_Lost`, not `ChemError`, for "too close to follow" (both places), "too close to tell apart",
   and "a step came out too long". A start on its way into a collision then never stops, so keep a
   limit for practical use, and call it a limit.
5. "One of the bodies is too light" refuses a mass below 2^-64 of the total. Give those weights a
   number of bits that grows, or leave such starts out of the theorem.
6. `least_speed`, `energy`, and `now` use `Quantity`, which keeps 160 bits. The test then fails for
   good if |h| is below about 2^-157 of the sizes that cancel in E. Work out E and the test with a
   precision that grows. No start that needs this was built; it is a gap in the proof, not a seen bug.
7. Test "E is above zero" again with more digits at each restart, or settle the sign of E exactly.
   It is a sum of a fraction and three roots of fractions, so its sign can always be decided.

Not needed: changes to the 8 steps, to `loner`, to the choice of A, or to `_shorten`.

With no limit on the steps but none of the other changes, the code should still stop on a clean escape
if, until the test holds, no distance falls near 2^-16 of the start, no mass is below 2^-64, and |h| is
not tiny as in 6. That weaker statement was not proved in full.

## 7. What the theorem leaves out

**Collisions of two bodies.**

- In a plane or in space the starts that lead to a collision have measure zero (Saari 1971, 1973).
- On a line it is the other way round. If r stays bounded, r'' is in the end below a constant under
  zero, so the pair must collide. So on a line the theorem is empty. The code accepts such starts.
- The motion can be continued through a collision of two bodies, as a bounce (Levi-Civita, Sundman).
  Lemma 1 survives: the pull on body 3 and on the centre of the pair stays bounded, H has no jump, and
  (r^2)' goes through 0 without one. So does the escape proof. So a method that steps in a stretched
  time, with ds = dt / r for the close pair, should find every hyperbolic-elliptic escape with no
  *triple* collision. Triple collisions need zero angular momentum (Sundman). **This is a sketch**:
  the error bounds of such a stepper are not worked out here.

**All three separate, E > 0.** Hyperbolic and hyperbolic-parabolic motion need E > 0. The first test
settles every such start with no step, if E is known well enough (change 7). It does not say which body
leaves. It also answers "flies apart" for a hyperbolic-elliptic escape with E > 0.

**E exactly 0.** These starts have measure zero. A hyperbolic-elliptic escape is found as above. If all
three drift apart with speeds going to 0 (parabolic), the method never stops. It could: with
I = sum of m x^2, and T and -U the energies of motion and of gravity, I'' = 2T + 2E = 2T. As E = 0,
T = U, which is at least a constant over the root of I. If I were
bounded, I'' would stay above a positive constant, which is absurd. So I is convex and has no bound: it
goes to infinity. So for E = 0 "flies apart" is right too, and the sign of E can be decided exactly.

**Parabolic-elliptic escape** (E < 0, R to infinity, R' to 0). The method never stops, for any number of
digits. If the test held, R' would stay above w > 0. The same goes for bounded and oscillating motion.

So for clean starts with E <= 0, **the ideal method stops exactly on the hyperbolic-elliptic escapes**
(the theorem, and Lemma 2).

## 8. The size and shape of the set where it stops

Think of all starts with fixed masses, with places and speeds that are real numbers, given to as many
digits as the method asks for. Let W be the starts whose motion has no collision up to some
time at which the exact test holds.

- **W is open.** The motion up to that time depends continuously on the start, and the test is strict.
- Every clean hyperbolic-elliptic escape is in W, and (for E <= 0) a start in W that is not one leads
  to a later collision of the pair. The starts with E <= 0 on which the method stops lie between the two.
- So in a plane or in space the set where it stops is the open set W together with {E > 0}, up to
  measure zero. It has positive measure for all masses, as W is never empty: take a tight pair.
- Whether the set is *exactly* open depends on starts that collide later. For those, the moment at which
  the test holds can fall between two tries. There is a cure: if the test holds with a length A, it goes
  on holding with the *same* A, since w and K only grow. So also try lengths from a fixed list, such as
  the powers of 2.
- **It is not all starts, even up to measure zero.** Bounded motions have positive measure if two of the
  masses are small enough (Arnold 1963). For other masses that is open (Féjoz 2010).
- Parabolic-elliptic starts are said to form surfaces of one dimension less, so of measure zero (Chazy,
  as told by Colleau). Whether oscillating motions have measure zero is a well-known open question.

## 9. What was already known

**The test is of a known kind.** Sufficient conditions for this escape, from R, R', and the energy, go
back to Khil'mi (1951), Merman (1952 to 1954), Sitnikov (1953), Tevzadze (1962), Standish (1971), Yoshida
(1972, 1974), Griffith and North (1974), and Marchal (1974; with Yoshida and Sun, 1984). The exact form
used here was not compared with theirs, as only abstracts could be read. Running the numbers until such
a test holds is an old idea as well: Yoshida did it for the Pythagorean problem.

**That these escapes form an open set** is due to Chazy, and is in Arnold, Kozlov, and Neishtadt.

**That every such escape passes the test in the end** was not found stated in the sources below. It is a
short step from limits that Chazy knew (Moeckel 2026 restates them), and may well be in Marchal's book,
Chazy's papers, or Alekseev's survey (1981), which could not be opened. The nearest remark found is in
Georgakarakos (2008): at large distances the known tests differ little. **That a program stops on all of them** was not found either. Two
sources say something close:

- Schiff (about 1995) believes, without proof, that the escaping starts of the isosceles problem are
  *not* a halting set, for his kind of machine. His escapes include the parabolic ones, and that problem always
  has collisions. If the sketch in section 7 is right, only the parabolic ones can make his belief true.
- Santos (2026, a preprint) lists as open what kind of problem "escapes hyperbolically" is for a
  computer. For clean starts with one body thrown out, the theorem gives a method that stops on each.

**Opened and read, in full or in part**

- [Schiff, *Hamiltonian Systems as Machines Over the Reals*](https://u.cs.biu.ac.il/~schiff/Papers/prepap9.pdf), whole
- [Colleau, Séminaire Janet 1958/59](https://numdam.org/item/SJ_1958-1959__2__A9_0.pdf), first pages: Chazy's classes, openness, dimensions
- [Guardia, Martín, Paradela, Seara 2022](https://arxiv.org/abs/2207.14351), introduction: Chazy's theorem, the open question on oscillating motion
- [Santos, *The Three-Body Problem in General Lagrangian Dynamics*](https://doi.org/10.2139/ssrn.7070964), sections 7 to 10; not peer reviewed
- [Saari 1973, part II](https://www.ams.org/tran/1973-181-00/S0002-9947-1973-0321386-0/S0002-9947-1973-0321386-0.pdf), abstract and first page
- [Vasiliev and Pavlov 2017](https://arxiv.org/abs/1704.08762), first sections: no polynomial time for the motion itself

**Seen only as an abstract or a search excerpt**

- Arnold, Kozlov, Neishtadt, *Mathematical Aspects of Classical and Celestial Mechanics*, section 2.4
- [Standish 1971](https://doi.org/10.1007/bf01230319), [Griffith and North 1974](https://doi.org/10.1007/bf01227799), [Yoshida 1974](https://doi.org/10.1093/pasj/26.3.367), and [Marchal, Yoshida, Sun 1984](https://doi.org/10.1007/BF01235792)
- [Yoshida's thesis report](http://hdl.handle.net/2433/220336), for earlier tests, and [Georgakarakos 2008](https://arxiv.org/abs/1408.5431)
- [Féjoz 2010](https://hal.science/tel-00702650v1), on bounded motion
- [Moeckel 2026](https://arxiv.org/abs/2602.17506): these escapes are open in the isosceles problem with E > 0

**Not opened**: Chazy 1922, Birkhoff 1927, Khil'mi 1951, Saari 1971 (the page refused), Alekseev 1981,
and Marchal's book *The Three-Body Problem*.

## 10. Where the proof is weakest

1. It rests on soundness, which is question 1.
2. Lemma 5 is the most delicate step. It follows the code's own error bounds line by line, and its
   constants are not worked out. Runs agree with it: with 192, 256, 384, and 576 bits the visitor in
   the examples is settled at the same step, 264. With sizes of 80 bits, the error after one step at 768
   bits is 2^-756 at distance 2^-15, and 2^-738 at 2^-36.
3. The changes in section 6 were tried only by setting the two fixed sizes by hand, on a few starts.
4. Nothing here bounds the number of steps from the start alone. T depends on the escape, and the proof
   gives no way to know it beforehand.
