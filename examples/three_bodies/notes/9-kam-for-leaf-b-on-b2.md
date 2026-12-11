# 9. Can a KAM curve close Leaf B for start B2?

**The inequality holds, as far as these programs can check: the number that has to be below 1 is
0.231. Each input to it is now a rigorous bound, from Taylor models over complex discs (section 6).
What is not checked here is the theorem itself, which is cited from its paper, and the last step
from the curve to Leaf B. So Leaf B for B2 is not closed yet.** Section 4 tells why the old bound
stopped at a tenth of the size that B2 needs.

Start B2 is the one of [note 4](4-can-staying-together-be-proved.md): `G = 1`, masses 1, 1, 1/10, the
pair at `(+-1/2, 0, 0)` moving at `+-11/10` along `y`, and the third at their middle moving along the
axis at 1/2. In this mirror family the return map from "the pair is nearest" to the next such moment
is a map P of a plane that keeps area. There a closed curve that P takes to itself is a wall. If the
start is inside it, P never takes it out. That is Leaf B of
[`the_end_state`](../the_end_state.chem.py) for this start, with J = "inside the curve".

Words used here. *K* is a curve that P takes nearly to itself: `P(K(t)) = K(t + w)` up to the *miss*.
*w* is the share of a turn that K turns by. A *strip* is the set of complex `t` with an imaginary part
up to some width. *Measured* means a floating-point run, which proves nothing. Every number below was
measured or computed on 2026-12-11 with
[`kam_b2_map.py`](../kam_b2_map.py) or [`for_ever_fence_kam`](../for_ever_fence_kam.chem.py).

## 1. What the theorem asks, as read

The theorem is Theorem 2.5 of Figueras, Haro, and Luque ([arXiv:1601.00084][fhl], Found. Comput. Math.
17 (2017)). I fetched the paper and read section 2 (the statement, Lemma 2.8, and the proof with all
constants) and section 5 (the algorithm, and the constants in closed form in section 5.6).

It asks for, with `n = 1` (a curve in a plane) and `tau = 1`:

- **H1.** P, the area form, and its 1-form are analytic on a complex region B, with bounds `c_DF` and
  `c_D2F` on the first and second derivatives of P there, and on the form and its derivatives.
- **H2.** K is analytic on a strip of width `rho`, lies in B there with room `dist > 0`, and its rate
  is bounded.
- **H3, H4.** A frame along K is bounded, and the average of the twist `T` is not 0: `|<T>^-1| < sigma_T`.
- **H5.** `w` is Diophantine: `|k w - l| >= gamma / k` for all whole `k > 0` and `l`.
- **The inequality (23):** `C1 ||E|| / (gamma^4 rho^4) < 1`, with `E(t) = P(K(t)) - K(t + w)` and `C1` the
  polynomial of equations (108) and (109).

Then a true curve with turn `w` lies within `C2 ||E|| / (gamma^2 rho^2)` of K.

**In the program.** `what_the_kam_theorem_asks` in [`for_ever_fence_kam`](../for_ever_fence_kam.chem.py)
is that inequality as arithmetic on fractions: it takes a `KamNumbers` and returns how far K is from
the edge, the number that has to be below 1, how near the true curve is, and the largest miss that
would still do. [`for_ever_fence_named`](../for_ever_fence_named.chem.py) now calls it, and prints the
same numbers as before (below 1: 0.00186; the true curve within `1.26 * 10^-20`). The theorem itself is
`the_kam_theorem_of_figueras_haro_luque`, a `sorry` that names the paper and the equations.

**What was checked against the paper, line by line.** `c_A`, `C3`, `C4`, `C5`, `C6`, `C7`, `C8`, `C9`,
`C10`, hat `C2`, `C15`, hat `C5`, `beta1`, `beta5`, `sigma*`, and the four terms of `C1` in (108). Three
choices are ours, and each is allowed:

- `C1` of the frame (the first of section 5.6) is kept, though Remark 5.4 lets it be 0 for `n = 1`. That
  only makes the bound larger.
- `sigma` is not a factor as in (99). Each bound is raised by 1/50 instead (the twist by 2%). The
  terms `n / (b_DK (sigma - 1))` of (109) then become `n / (1/50)`, which is what (71) has.
- The term with `dist` uses `1 - a1^-2`, as in (108). The proof of the theorem, (60) summed over the
  steps, gives that. Equation (70) has the larger `1 - a1^-1` for all terms; (108) is the sharper form.

In our coordinates, the angle in turns and `J`, area is a fixed multiple of `dJ dt`, so the form counts
1 and its rates 0, and the 1-form `J dt` has a rate of size 1. `N0` is the direction of `J`, so the
twist is `T(t) = (d angle' / d J) / (K'(t) K'(t + w))`, its average is what `_second_number` bounds,
and `c_N0 = 1`. B reaches halfway out to the region where P is bounded, and Cauchy's bound on the
other half turns that into `c_DF` and `c_D2F`.

## 2. What is exact for B2

- `H = -0.8619809524`, above the -1 at which the third could leave (`start_b2_could_part`).
- `w = (5 + sqrt(5)) / 10 = 0.7236...`, which is `[0; 1, 2, 1, 1, 1, ...]`, and
  `|k w - l| >= 1 / (4 k)` for every whole `k > 0` (`the_share_of_b2_is_far_from_fractions`). The proof
  is that `5 (k w - l) (k v - l) = k^2 - 5 k l + 5 l^2` is a whole number that is not 0, with `v` the
  other root, as for the named start.
- The return at a single real point is exact too: the 200-bit integrator of `for_ever_fence_named`
  (`_return`) runs at B2's energy and size. At three points on the curve it took 0.9 s each, and its
  bounds were at most `4 * 10^-32` wide. They agree with the floats to 10 digits.

## 3. What was measured for B2

In units where the linear part at the middle is a plain turn (scale 3.4135), the start is at radius
0.161. The share of a turn per return falls as the size grows (measured over 200 returns):

| radius | 0.05 | 0.10 | 0.15 | 0.163 | 0.18 | 0.20 | 0.25 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| turn | 0.7865 | 0.7704 | 0.7446 | 0.7365 | 0.7250 | 0.7103 | 0.6693 |

So the curve with `w = 0.7236` is near radius 0.18, outside the start. Newton's method on 12 waves of
each part found it, missing itself by `4 * 10^-11`, where the floats (2000 steps a turn) stop. With
`J = 1` its mean size, the start has `J = 0.82`, and the curve has `J >= 0.954`: the start is inside
by 0.13.

Its waves fall by about 22 from one to the next (`J`: 4.2e-2, 3.9e-3, 1.9e-4, 8.3e-6, 3.7e-7, 1.7e-8,
8.0e-10, 3.8e-11, 1.9e-12). So K is analytic on a strip of about 0.25 of a turn, and about 20 waves
reach `10^-25`. For the named start 20 waves reached `10^-33`.

Over complex points the map stays tame. With `far = 1/20` (imaginary part of the angle, in turns) and
`J` within 3/20 of 1, P is within 0.0285 of the plain turn by `w` in the angle and within 0.140 in `J`.
The average twist is -0.067. P is nearly a polynomial of degree 2 near the curve: on complex discs round
`(0.182, 0)` of radius 0.001 to 0.06 it is off its linear part by `6.2 eps^2` to `6.5 eps^2`.

**What the theorem would ask, if these were bounds.** `_MEASURED_FOR_B2` puts them, rounded the wrong
way, into the inequality. Then K is 0.013 from the edge of B, and the miss would have to be below
`1.6 * 10^-22`. The named start reached `2.9 * 10^-33`. So the inequality is within reach for B2. These
numbers are guesses, and no claim rests on them.

## 4. Where it stops: the bound on P over complex points

`for_ever_fence_named` bounds P by `_tube`. It compares the motion with the linear motion at the middle
(the third at rest, the pair on its ellipse), and bounds what the nonlinear pull adds by its size, step
by step (Gronwall). One bound then covers every start, real and complex, up to a size. With exact
numbers, at the named energy, in the named units where the named curve has `J = 1`:

| J | 1 | 2 | 3 | 4 | 6 |
| --- | --- | --- | --- | --- | --- |
| P off the plain turn, over the size | 0.18 | 0.47 | 1.03 | no bound | no bound |
| how much the deviation grows in a turn | 1.18 | 1.45 | 2.0 | over 5.7, then stops | stops at step 1276 of 2000 |

At B2's energy it fails at `J = 4` too. B2's curve is at `J` of about 27 in these units, and the region
of the theorem goes 20% further for complex angles. So the bound reaches about a tenth of what B2 needs.

**Why.** The nonlinear part of the pull is about `48 y^3 / W`. Its main effect is to slow the turn, as
the table in section 3 shows. A bound by size cannot see that: it lets the term only make the deviation
larger. The bound then obeys `g' = (a + b g^2) g`, which runs off to infinity in a finite angle once
`b g^2` is of order 1 per turn. The true map does not: it is off its linear part by `6.2 eps^2` only.
More steps do not help (the steps are already 1/2000 of a turn, and the failure is in the growth, not in
the step), and nor do more digits (the bounds of a single point are `10^-32` wide).

The same bound does one more job. `_follow` uses it to know that the clock has gone between 2/3 and 4/3
of a turn, so that the moment it finds is the *next* nearest. At B2's size that argument is gone too.
For real starts it can be made from the ball of the orbit itself, which is cheap.

**What would fix it.** A bound that follows the nonlinear motion, not the linear one:

1. Pick about 10 to 20 real points on the curve. For each, follow its true orbit with balls.
2. Follow, along it, every start in a complex disc of radius about 0.03 round the point, as a polynomial
   in the two numbers of the start, of degree about 10, with a bound on what the degree leaves out (a
   *Taylor model*). As P is nearly quadratic there, the left-out part is small.
3. The discs cover the region round the curve, out to `far = 1/20`. Their bounds give `rest_angle`,
   `rest_size`, and with them `c_DF` and `c_D2F`, and the aliasing part of the miss as in
   `_farthest_miss`.

A first-order version of step 2 (the orbit, its linear part, and a bound on the square of the rest by
Gronwall) does not do, by my estimate: a bound on the second derivatives of the equations, through
Cauchy, is far above the true `6.2`, and allows discs of radius about 0.001 only. Discs that small
would need a strip of width about 0.001, and then the aliasing part of the miss needs about 10,000
points in place of 301. These are estimates, not runs. The polynomial of step 2 is the
smallest change that works. It is an integrator of its own: about 500 lines in the style of `_follow`,
with complex discs, the energy solved for W as a polynomial, and the next nearest moment found as a
polynomial. In Python, with 150 bits, I estimate a few minutes for each disc, so one to two hours for
the curve. That is too large for this change, and I stopped here. Section 6 is that integrator, built later. It
took about 4 minutes a disc at degree 14, and its discs are 0.075 wide.

## 5. What is left, in order

| Step | Status |
| --- | --- |
| The inequality of the theorem, on fractions | **done**: `what_the_kam_theorem_asks`, used by the named start |
| `w` and `gamma` for B2 | **done**: `(5 + sqrt(5)) / 10`, `gamma = 1/4`, proved |
| K for B2, to `10^-25` | **done**: 24 waves, missing itself by `5.4 * 10^-34` at the samples (section 6) |
| The miss at sample points | **done**: on balls, then bounded on the strip by `1.15 * 10^-23` |
| P over complex points near K | **done**: Taylor models over 20 discs, section 6 |
| The first return, for real starts | **done**: `_next_check` in `kam_b2_taylor.py`, from the models themselves |
| The inequality | **holds**: 0.231 below 1, if the theorem holds as cited |
| The start inside, and Leaf B from it | **open**: as in `the_start_is_inside` and `one_start_never_parts` |
| A program that checks all of it | **open**: the numbers come from scripts, and no `.chem.py` reruns them |

Leaf B for B2 would then follow as for the named start: the true curve has one `J` for each angle, P is
one to one and takes the curve to itself and the middle to itself, so it takes the inside to the inside.
That argument is in words in `one_start_never_parts`; an induction with `repeats(using=...)` would add
nothing that the prover can check, as "inside" is not a polynomial in the state. Nothing in
`the_end_state`'s `FAMILIES` changed: no leaf was closed by this work.

**What this does not say.** It is about the mirror family only. A start off the mirror, however near,
is another start, and nothing here is about it (note 4, "The catch").

## 6. Taylor models: the bound, measured

Three scripts beside this note do what section 4 asked for. They use whole numbers and fractions
for everything they claim. Floats only guess: where the next nearest moment is, a matrix that the
models then check, and the waves of K.

- [`kam_b2_taylor.py`](../kam_b2_taylor.py) is the integrator. A *Taylor model* is a polynomial in
  two complex numbers `xi1`, `xi2` of size up to 1, with whole-number coefficients in units of
  `2^-160`, plus a bound on the rest. The start is `centre + r xi`, so one model holds every start of
  a complex disc of radius `r`. It solves the energy for `W` as a model (Kantorovich), steps the
  motion as series in time with Cauchy's bound on what each series leaves out, and finds the next
  nearest moment as a model, again by Kantorovich. Four more numbers carry the rest with its
  direction (Lohner's method). Without them the rest grew by about `10^9` in one turn; with them,
  at degree 14, the rest of a disc of radius 0.075 is `7 * 10^-5` to `2.2 * 10^-3`.
- [`kam_b2_fence.py`](../kam_b2_fence.py) says which discs, why they cover the region, and what
  bound each gives there.
- [`kam_b2_curve.py`](../kam_b2_curve.py) finds K, bounds its miss, its twist, and its waves, and
  puts all of it into `what_the_kam_theorem_asks`.

**Checks.** At the named start, the return of a single point agrees with `_return` of
`for_ever_fence_named` to `4 * 10^-47`, inside both bounds (mine `3 * 10^-44`). In
[`test_kam_b2_taylor.py`](../test_kam_b2_taylor.py), a disc of radius 1/100 holds the return of
real points that are followed on their own. The same model with its rest dropped misses one of
them, so a rest that is too small is caught. A return that is not the next nearest moment is
refused. The tests take about 40 s.

**The next nearest moment.** For real starts each step is checked: `W'` has no zero there, or
`W < 1` there (so a zero of `W'` is a farthest moment), or `W > 7/5` there and `W' <= 0` at the
start of the step (so `W'` only falls). In the last window `W > 7/5`, so the zero found is the
only one. On complex starts the model is then the analytic continuation of the real map. Two discs
meet in a convex set that is its own mirror image, so a set with real points, and the continuations
agree there.

**The covering.** Disc `j` of 20 has its centre at angle `(2j + 1) / 80` turns and `J = 1`. A point
with `Re t` within `1/80` of it, `|Im t| <= 1/20`, and `|J - 1| <= 3/20` is within

    R0 (BAND / (1 + sqrt(1 - BAND)) + 2 pi sqrt(1/80^2 + FAR^2)) cosh(2 pi FAR) = 0.07506

of the centre in `x` and in `Y`, with `R0 = sqrt(2 unit)`. This uses only `|cos(a + ib)|` and
`|sin(a + ib)|` at most `cosh b`, the rate of cos being sin, and `Re sqrt(J) >= sqrt(1 - BAND)`.
It rests on no Lipschitz bound of P and on no sampling. `P(-z) = -P(z)` covers the other half turn.
The discs have radius 0.0751.

**Each disc, in cells.** A bound on the whole disc is too coarse (the angle off by 2.3). So the
region's part of each disc is cut into 8 by 20 by 5 cells, in the real and imaginary parts of the
angle and in `sqrt(J)`. Each cell lies in a small polydisc round a complex point. There the model's
value, its first and second rates, and a bound on the terms of order 3 and up are exact. The angle
and `J` of P follow as in `_rest` of the named program. Over all 20 discs:

| bound | rest_angle | rest_size | DP (quarter disc) | D2P (quarter disc) |
| --- | --- | --- | --- | --- |
| floats, section 3 | 0.0285 | 0.140 | | |
| Taylor models | 0.0937 | 0.190 | 1.55 | 15.9 |

The bound on the angle is three times what the floats saw, from the cells and from the triangle
inequality; that on `J` is a third more. Each disc took 214 to 257 s, and the cells about 30
minutes on 20 cores.

**K and its miss.** Newton's method, in 24 waves on balls of 200 bits, reached a miss of
`5.4 * 10^-34` at its 54 points, the size of the balls. At 401 points on balls the largest miss
was `6.9 * 10^-33` (the angle part has a cubic term). From those, the waves of K on a strip of
width 0.038, and the bound on P there, the miss on the strip of width `1/125` is at most
`1.15 * 10^-23`. Most of that is the samples' error, raised by `e^(4 pi strip m)`.

**The inequality.** With those bounds (the twist at least 0.0674, from the same models, and
`gamma = 1/4` proved):

| | number |
| --- | --- |
| K from the edge of the region | 0.0134 (has to be above 0) |
| the number that has to be below 1 | **0.231** |
| the largest miss that would do | `4.97 * 10^-23` |
| a true curve within, of K | `3.4 * 10^-14` |

So the inequality holds with room of 4. The term that is nearest to failing is the miss: it has a
factor 4 to spare. `rest_angle` costs the most: with 0.029 the miss could be `1.6 * 10^-22`.

**What rests on what.**

- The theorem of Figueras, Haro, and Luque, as read in section 1. It is cited, not proved here.
  `the_kam_theorem_of_figueras_haro_luque` is still a `sorry`.
- The constants of section 1, checked against the paper by hand.
- Python's whole numbers, and chemlean's bounds on `cos`, `sin`, `exp`, and `pi`.
- The scripts. They are research code with tests, but no `.chem.py` program reruns them, so the
  checker does not see these numbers. The numbers are in `data/kam_b2_rest.json` and
  `data/kam_b2_answer.json`.

**What it does not show.** Leaf B for B2 also needs the start to be inside the true curve, as
`the_start_is_inside` does for the named start. With `J = 0.82` against a curve at `J >= 0.954`
and a true curve within `3.4 * 10^-14` of K, that should be a short step, but it is not done. And
all of this is about the mirror family. A start off the mirror, however near, is another start,
and nothing here says it stays.

**To run it again.** From the root, with many cores:

    uv run python examples/three_bodies/kam_b2_fence.py --run --degree 14 --workers 20
    uv run python examples/three_bodies/kam_b2_curve.py --search 4 --waves 24 --workers 60
    uv run python examples/three_bodies/kam_b2_curve.py --kam 401 --workers 60

The first takes about 40 minutes, the second 3, and the third about 20, of which 8 load
`for_ever_fence_kam`.

[fhl]: https://arxiv.org/abs/1601.00084
