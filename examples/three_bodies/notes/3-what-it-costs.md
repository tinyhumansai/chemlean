# What does the method cost?

[`three_body_fates.chem.py`](../three_body_fates.chem.py), *the program* here, says that moving on by a step
costs at most 0.31 bits, so that `n` steps need a number of bits that grows as `n`. This note proves that, says
what it does not mean, and shows how to do the same with far less work. That is done in
[`three_body_ellipsoid.chem.py`](../three_body_ellipsoid.chem.py), *the ellipsoid program*.

## Short answers

1. **Moving on by a step costs at most 0.307 bits.** This is proved below, for all masses.
2. **The program now keeps to this.** It once lost up to 44 bits in a step near close approaches, and could start
   over for ever. Both faults are mended, and measured again below.
3. **So `n` steps take at most `0.307 n` bits plus logarithms.** The time is of order `n^5` at most
   with schoolbook products, and `n^(4 + o(1))` with fast ones.
4. **The cost is not polynomial in the size of the start.** Below is a family of starts of about `2 k` digits that
   needs over `12 * 10^k` steps. This is proved.
5. **Is there a computable limit on the steps, from the start alone?** We found no answer. It is the same
   question as whether this fate can be decided.
6. **The best cure for the cost is an ellipsoid of errors in place of a ball.** It settles the 3-4-5 problem in
   8 to 14 s of computing with 160 bits. The program takes 806 s with 800 (measured).

## Words and units

The program measures length by the largest coordinate of a starting arrow, and time so that `G M` is just below
1 for the total mass `M`. Below, `d_ij` is a distance in those units, `q` is a lower bound on all distances and
at most 1, and `H` an upper bound and at least 1. `h` is the length of a step, `N` the number of Taylor
coefficients, and `B` the number of bits. One *ulp* is `2^-B`. `U` and `V` bound the errors of places and of
velocities, as in `_grow`.

## Proof: what a step costs

**The step is short.** `_plan` solves `v R + a R^2 / 2 <= d / 4` for each pair, and takes `h = R / 4`. Here
`a >= 4.32 G (m_i + m_j) / d^2`. Let `p`, from 0 to 1, be the part of `d / 4` that `a R^2 / 2` uses up. Then
`a h^2 = p d / 32` and

    G (m_i + m_j) h^2 / d^3  <=  p / 138.24.

**The stiffness.** `_grow` uses `s`, the largest sum over the two others of `2 (256/239)^3 G (m_i + m_j) / d^3`.
Each term times `h^2` is at most `0.01778 p`. So `s h^2 <= 0.03556` and `x = h sqrt(s) <= 0.1886`. The masses
have dropped out. This confirms the estimate of 0.036, and the `1/25` in the code.

**Follow one number.** Let `W = sqrt(s) U + V`. The formulas of `_grow` multiply `W` by exactly `e^x`. Then `s`
changes before the next step. If it falls, `W` falls or stays. If it grows, `W` grows by at most the root of the
ratio.

**The two losses cannot both be large.** In a step a distance changes by at most `v h + a h^2 / 2 <= ((1
- p) / 16 + p / 64) d`. So a term of `s` grows by at most `g(p) = (1 - (1 - 3 p / 4) / 16)^-3`. With `c =
  0.01778` and parts `p`, `r` for the two pairs of the body with the largest new sum, the bits lost are at most

    log2(e) sqrt(c (p + r)) + (1/2) log2((p g(p) + r g(r)) / (p + r)).

Two facts give this form. `e^x / x` falls for `x < 1`, so the old `s` may be taken as small as the two terms
allow. `p g(p)` is concave, so equal parts are the worst. With equal parts it is largest at 1. (We also checked
the formula on a grid of 200 by 200.) So the worst is `p = r = 1`:

> **0.3062 bits a step**: 0.2721 from `e^x`, and 0.0341 from the change of `s`.

Adding the two separate worst cases gives 0.412: the rough estimate, which is safe but not sharp. Rounding in
`_grow` adds under 0.0001 bits while `d > 2^-20`. We use **0.307**.

**A shrinking distance is free.** The program gives up if the gap is over `d / 256`. The closest pair alone
makes `s >= 4 G m_min / d^3`. So `U <= W / sqrt(s) <= W d^(3/2) / (2 sqrt(G m_min))`. A gap is at most
`2 U / sqrt(G m_min)`. So the test holds for every pair as long as

    W <= (m_min / M) / (256 sqrt(H)).

A smaller `d` makes this easier, as `d^(3/2)` falls faster than `d`. Unequal masses cost `log2(M / m_min)` bits
once, and not at each step. For energy below zero, the closest distance is at most `G (sum of m_i m_j) / |E|`,
so in this test `H` need not grow with time.

## Proof: what rounding adds

This part holds as the short `sizes` are kept to 32 bits *of their own value*, which was not so at first.

Let `E` be the sum of the errors of all Taylor coefficients of an arrow, for its worst direction. By Cauchy,
coefficient `k` of an arrow is at most `(d / 4) 4^-k`. Then, in ulps:

- The square: later coefficients add up to at most `0.1736 d^2`. Its error is at most `4.34 sqrt(D) d E + 2 N`,
  in `D` directions.
- The cube: each error feeds the next ones with a factor `3 * 0.175 = 0.526` in all. This is below 1, so the sum
  stays finite: at most `21.9 q^-5 + 6.4 N`, plus `13.7 d^-5` times the error of the square.
- The pull: at most `(129 sqrt(D) + 4.4) d^-3 E + 76 H N q^-5`.
- Back to the arrow: two divisions by `n + 1` and `n + 2`, and `h^2 G m / d^3 <= 1 / 138.24` three times. So `E`
  feeds itself with a factor of at most 0.823 in space, and 0.68 in a plane.

This is below 1 too. What each of the two bodies adds afresh is at most `4 H^4 N q^-5`, if `B >= 192`. So `E` is
at most `8 / (1 - 0.823) H^4 N q^-5`, which is under `46 H^4 N q^-5`. For energy not above zero, a step adds to
`W` at most `2^14.4 H^4 N q^-6.5 (M / m_min)` ulps. (The last `q^-1.5` and the masses come from `h`, below.)
Errors of earlier steps grow by `2^0.307` a step, so their sum is at most 5.2 times the worst. This proves:

> **Cost.** Let `n` steps keep all distances between `q` and `H`. The bounds do not grow too wide if
>
>     B >= 0.307 n + log2 N + 6.5 log2(1/q) + 4.5 log2 H + 2 log2(M / m_min) + 25,   N = B/2 + 3.
>
> The constants in the logarithms are crude. Only 0.307 matters for long runs.

**Time.** A step has `N` orders. Each takes `6 D + 3` long dot products, of `N / 2` terms on average. So it
takes about `(6 D + 3) B^2 / 8` products of `B` bits: `1.9 B^2` in a plane, and `2.6 B^2` in space. There are
twice as many short products, which cost a smaller power of `B`. For `n` steps, with `B` of order `n`, that
makes:

- with schoolbook products, which cost `B^2`: `B^4` a step, and **`n^5`** in all;
- with fast products, which cost `B^(1 + o(1))`: `B^(3 + o(1))` a step, and **`n^(4 + o(1))`** in all. Fast
  power series would save one more factor of `n`.

**Starting over** with `3/2` as many bits ends with at most `3/2` of the bits needed. If a run costs `B^4`, all
the runs together cost at most `(3/2)^4 / (1 - (2/3)^4) = 6.3` times a run with just enough.

## Where the program broke this, and what was changed

[Note 1](1-are-the-answers-right.md) and [note 2](2-every-escape-is-found.md) found the same fault on their own:
closer than about `2^-15`, `fate` started over for ever. Three things were the cause. All three rounded to a
share of the *whole start*, and not of the number at hand.

- **The short sizes** had 32 bits of the unit, even if the true size was near 0. In the recursion for the cube
  this added a factor of up to `3 * 2^-32 / d^2` at each order. That nears 1 as `d` nears `2^-15`. The orders
  grow with the bits, so more bits did not help. *Now* each series keeps 32 bits of its own largest number.
- **`_shorten` kept only 32 bits** below the error, so rounding was *relative* to the bound. *Now* it keeps
  `7 log2(1/d)` more, and some for `H`, the masses, and the number of orders.
- **Sizes of steps had 96 bits**, which end at `d = 2^-29`. *Now* they have a quarter of the bits, if that is
  more.

Two bodies of mass 1 fall on each other from 1 m, with a third 50 m away, for 400 steps. The distance is a share
of those 50 m. Measured again, after the change:

| sideways speed | bits | closest | bits lost a step: mean | largest | before the change |
| --- | --- | --- | --- | --- | --- |
| 0 | 256 | `2^-35.6` | 0.182 | 0.204 | stopped at `2^-15.1` |
| 0 | 576 | `2^-35.6` | 0.179 | 0.204 | the same |
| 1/1000 m/s | 256 | `2^-27.6` | 0.147 | 0.204 | the same |
| 1/1000 m/s | 576 | `2^-27.6` | 0.145 | 0.204 | the same |

No step lost over 0.307 bits, so "`n` bits for `n` steps" now holds in the program as it does for the method.
The 3-4-5 problem was followed for 7300 steps with 800 bits. None of them lost over 0.194 bits. Before, 25 did
lose over 0.307, and one lost 0.98.

## Steps from time and closeness

Let `C = 8 (sqrt(2 z) + sqrt(2 z + 4.32))`, where `z` is the sum of the three products of two masses over the
smallest of them. For equal masses `z = 3` and `C = 45.3`. If the energy is not above zero, no two bodies pass
each other faster than `sqrt(2 z G M / d)`, with `d` the closest distance. Put this in the step of `_plan`:
`h >= d^(3/2) / (C sqrt(G M))`. A distance changes by at most 1/16 in a step. So

> `n <= 1 + 1.1 C sqrt(G M) * (integral of dt / d(t)^(3/2))`.

In time `t` with no distance below `d`, this is at most `1 + 1.1 C t sqrt(G M) / d^(3/2)`. One close pass is
cheap. A pair with mass `m` that comes in from `r` to `d` and leaves adds only about
`1.1 C sqrt(2 M / m) ln(4 r / d)` steps. That is the logarithm of the closeness, not a power. This uses the
two-body orbit that is just not bound. Measured on five starts, with the integral taken over the steps, there
are 21 to 22 steps for each unit of it. Proved is at most 45 to 82, depending on the masses.

## Not polynomial in the size of the start

**Proved, for this method.** Take `G = 1` and `R = 10^k` with `k >= 3`. Two bodies of mass 1 start at
`(0, -1/2)` and `(0, 1/2)` with velocities `(7/10, 0)` and `(-7/10, 0)`. A third, of mass 1, starts at `(-R, R)`
with velocity `(1, 0)`. All of this takes about `2 k` digits.

1. The energy is about `-0.18`, so "flies apart" never applies.
2. The third body is never closer than about `R`, so its velocity changes by at most `26 / R` in a time `2 R`.
   It therefore comes closer until a time of at least `0.9 R`. Until then it cannot be called thrown out.
   Neither can the others: the two left behind would be further apart than the leaver is from their centre, and
   `least_speed` refuses that.
3. The tide of the third body is at most `16 / R^3`. So the pair stays within 1.1 of each other.
4. So `h <= sqrt(1.1^3 / (138.24 * 2)) = 0.0694`. The run takes **over `0.9 R / 0.0694 > 12 * 10^k` steps**.
5. After that the third body leaves at a speed near 1 for ever, and `least_speed` shows it.

So the steps grow at least as `10^k` for `k` digits: exponential. The start is also settled, so this is not a
run that fails to stop. Measured with the ellipsoid program: 64, 232 and 1944 for `R = 10, 100, 1000`. The program
took 928 steps for `R = 10`. A method that does not follow the motion might settle this start at once.

**Is there any computable limit?** Let `T(x)` be the steps until "thrown out" for a start `x`, where it does
come. Suppose the method always stops when a body leaves with speed to spare (question 2 of the
[README](../README.md)). Then these two say the same:
(a) some computable `F` has `T(x) <= F(x)` for all such `x`; (b) it can be decided whether an exact start ends
with such a thrown-out body.
For one way, follow `F(x)` steps and look. For the other, decide, and if the answer is yes, follow until it
stops and count. So "no computable limit" is *exactly* "this fate is undecidable". We can prove neither, and
found no proof by others for three bodies and Newton's gravity. What is near:

- [Vasiliev and Pavlov (2017)](https://arxiv.org/abs/1704.08762) prove that following three bodies, from real
  numbers given by an oracle, takes more than any polynomial. They use motions that swing out ever further. That
  is about real starts, not exact ones. We saw only a summary of the abstract.
- [Miranda and Ramos (2025)](https://arxiv.org/abs/2512.19156) prove that flat billiards can compute anything,
  so some of their paths are undecidable. This is not proved for three bodies.

## Measured: bits and seconds of the program

Bits lost a step, in `W`, after the first 20 steps. 0.307 is proved for moving on. The first row is new. The
others, and the table of seconds, are from before the change, which does not touch such distances.

| start | steps | mean | largest |
| --- | --- | --- | --- |
| masses 3, 4, 5 at rest, 800 bits | 7300 | 0.098 | 0.194 |
| light visitor and a pair | 580 | 0.099 | 0.137 |
| three equal masses | 1480 | 0.100 | 0.185 |
| calm orbit, third mass 1/1000 | 1480 | 0.102 | 0.135 |
| masses 1, 1/1000, 1/1000000 | 980 | 0.117 | 0.145 |
| figure eight; three in space | 980 each | 0.093; 0.101 | 0.131; 0.169 |
| three in a line | 580 | 0.142 | 0.164 |

The calm orbit loses as much as the wild ones. So these bits are mostly not chaos. They are the price of one
number for the error: a ball forgets in which direction the error points.

Seconds a step, with no shortening, the fastest of 4 to 8 steps:

| bits | 192 | 256 | 384 | 512 | 768 | 1024 | 1536 | 2048 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| in a plane | 0.021 | 0.035 | 0.074 | 0.132 | 0.300 | 0.571 | 1.50 | 3.21 |
| in space | 0.032 | 0.042 | 0.110 | 0.207 | 0.549 | 1.11 | 2.94 | 5.41 |

In a plane this grows as `B^1.8` at 200 to 400 bits, and as `B^2.5` at 1000 to 2000, below the proved `B^4`.
The machine was shared and busy, so seconds are good to about 30%.

## Faster, with the same rigour

[`three_body_ellipsoid.chem.py`](../three_body_ellipsoid.chem.py) has the same `fate`, with the same answers.
Everything that counts is a whole number, and every bound is rounded up. The docstring beside each bound has its
proof. This is the idea. Here `G = 1`.

### 1. An ellipsoid in place of a ball

Keep a matrix `P`. The error `e`, of places and of `h` times the velocities, satisfies `e^T P^-1 e <= 1`. Use two
arrows (Jacobi's, scaled by about the roots of their reduced masses), so `e` has `4 D` parts. Then the size of
`e` is the size that `U` and `V` measure. For each step:

1. Find the Taylor polynomials `p` of the motion, and `Y` of its linear part `Y'' = h^2 A(p) Y`. Fewer bits and
   orders do for `Y`. At the end of the step `Y` is the matrix `M` that takes an error there from the start.
2. Bound what is left over: `z = (true motion) - p - Y e`. It starts at the rounding of the start, and
   `z'' = h^2 A z + (defects)`. A *defect* is how far a polynomial is from solving its equation. They are those
   of `p`, those of `Y` times `|e|`, and `h^2 K u^2`, which is what the linear part leaves out. Here `u` bounds the
   error during the step, and `K` is the sum of `3 (m_i + m_j)^(3/2) / (sqrt(m_i m_j) d^4)`.
3. Set `P` to `(1 + t) M P M^T + (1 + 1/t) Z`, where `Z` holds `z`. Any `t > 0` will do, and `2^-13` is used.

**Why it is certain.** Let `a` and `b` be the defects of places and velocities, summed over the step and added to
the errors at its start. Then `U <= a + sum of V` and `V <= b + x^2 (sum of U)`, with `x^2 = h^2 s`. So `U <=
cosh(x) (a + b)` and `V <= cosh(x) (x^2 a + b)`. This bounds `u`, from the size of `e`, and then `z`. For `e` in
the ellipsoid of `P`, `M e` is in that of `M P M^T`, *exactly*. For any `t > 0` and any `v`, `(v.(a + b))^2 <= (1
+ t) (v.a)^2 + (1 + 1/t) (v.b)^2`. So the sum lies in the ellipsoid of step 3. (Lohner's method must wrap a box
in turned axes at each step. A linear map turns an ellipsoid into another one, so nothing is wrapped.)

**What it costs in bits.** Unroll step 3 with `t = 1/n`. The size of `P` is at most
`e (n + 1) * sum of (stretch from step k to n)^2 w_k^2`, with `w_k` the size of what step `k` adds. So the bits
lost are the true stretch of the linear motion, plus about `log2 n`. In the worst case they are still of order
`n`, as chaos really stretches errors.

### 2. Check the polynomial, not each coefficient

The program carries an error for each coefficient, which takes two more dot products each, and takes a quarter
of a cautious `reach`. Instead, bound how far the finished polynomials are from solving the equations. For one
pair, with `S` and `W` the computed polynomials for `|a|^2` and `|a|^-3`:

- `S` and `|a|^2` differ by `N` roundings, plus the products of order `N` and up that were dropped. One pass
  with running sums bounds those: for each `j`, `|a_j|` times the sum of `|a_l|` for `l >= N - j`.
- The recursion makes `2 S W' + 3 S' W` zero up to rounding and dropped products. Let `Q = W S^(3/2)`. Then
  `Q' = sqrt(S) (2 S W' + 3 S' W) / 2`. So `Q` stays near 1, and
  `|W - S^(-3/2)| <= S_min^(-3/2) (|Q(0) - 1| + sqrt(S_max) (2 N S_0 ulp + 3 * dropped) / 2)`.
- The least and greatest of `S` come from 9 points and a bound on `S''`.

This proof needs no Cauchy bound, and works for any step for which the numbers come out small. So the step may
follow how fast the coefficients really fall. The program aims at 2.3 bits an order.

### 3. Give each pair a length of its own

The prototype of all this, with floats, stopped at a pass at `2^-27.6`, with any number of bits. **The cause** was
the range of `S`. It was worked out with every coefficient cut to `2^-60` of the *unit*. At a distance of
`2^-25.4`, where it stopped, `S` is `2^-51`, so 9 bits were left. The bound then said that `S` might reach 0, and no
step was ever short enough. With that line mended, and 160 bits for `Y` in place of 64, it passes. The 64 bits of
`Y` had the same fault, as bits of the unit. Both are the mistake of `_COARSE` again.

So the ellipsoid program measures each pair in a power of 2 near its own distance `d`. `S` and `W` are then
near 1. A rounding in the pull is `2^-B / d^3` large, but the step has `h^2` of order `d^3`. So it moves the bodies
by about `2^-B`, at any `d`, and the cost of closeness is gone from the rounding.

### What was gained

CPU seconds to the same proven fate, on a shared and busy machine, so each is a range, or good to about a third.
The same body leaves in each case. `speed` is one that it keeps for ever. It depends on when the test is made.

| start | program | ellipsoid program | faster |
| --- | --- | --- | --- |
| masses 3, 4, 5 | 7016 steps, 800 bits, 806 s: at 61.31 s, speed over 1.095 | 1652 steps, 160 bits, 8 to 14 s: at 61.44 s, speed over 1.893 | **about 60 to 100 times** |
| the same, 128 bits | | 1568 steps, 6 to 10 s: at 61.41 s, speed over 1.890 | |
| light visitor | 264 steps, 192 bits, 3.1 to 5.4 s: at 4.26 s, speed over 1.260 | 44 steps, 160 bits, 0.3 to 0.4 s: at 4.52 s, speed over 1.320 | 10 to 14 times |

- **More bits cost little.** The 3-4-5 problem took 13 to 21 s with 200 bits, and 19 to 31 s with 240.
- **Per step**, the best of 16, in a plane: 4.4, 6.7, 14 and 27 ms at 192, 256, 384 and 512 bits. The program took
  10, 16, 35 and 61 ms, for steps that are four to six times as short.
- **Bits lost**, with 200 to start with: 65 in 1500 steps of the 3-4-5 problem, 41 in 400 steps of three equal
  masses, and 29 in 400 steps of the calm orbit, which is 200 s of it.
- **Truly unstable motion** gains least. Three in a line lost 192 bits in 60 s, so about 3.2 bits a second.
- **Of 54 starts** with a visitor and a pair, 34 were settled in 3000 steps, in at most 23 s each, and 33 of them
  with 160 bits. The prototype settled 31. Five had been settled by the program, in at most 600 steps, and all
  five agree on the body that leaves.
- **Close bodies.** Two that start `2e-30` apart next to a third are settled with 216 bits. Masses of
  `1e-20` and `1e12` next to 1 are followed too.

**Checks.** The theorems of the file push an error that is known, along an ellipsoid that reaches just that far.
It stays within 1 part in 100 of the edge, and inside, for 60 steps of a fall. So the linear part has next to
nothing to spare there. The bounds within a step are held against the laws of Newton with too few orders and too
few bits, where they matter. Each bound was also broken on purpose. Among those that no theorem notices are small
roundings, and single parts of the error of the tides (`_tides`), which the others cover.

**Limits.** The choice of the step, of the orders, and of the bits for `Y` is by trial, and only costs time.
That more bits always help is argued in the docstring of `fate`, and not proved in detail.

## What to do

1. Done: `_COARSE`, `_shorten`, and the 96 bits are mended, and the docstring says 0.31 bits a step.
2. Done: the defects and the ellipsoid, in whole numbers.
3. Begun: prove the bounds of the ellipsoid program, one docstring at a time. 12 arguments are shown in Python, in
   [`proof_of_the_ellipsoid.chem.py`](../proof_of_the_ellipsoid.chem.py).
4. Coefficients by fast power series would save a factor near `n` for very long runs. Nobody has tried it here.
