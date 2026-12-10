# What does the method cost?

[`three_body_fates.chem.py`](../three_body_fates.chem.py) says that its error bound grows by less
than half a bit a step, so that `n` steps need a number of bits that grows as `n`. This note checks
that claim, says what it does not mean, and shows how to do the same with far less work.

## Short answers

1. **Moving on by a step costs at most 0.307 bits.** This is proved below, for all masses.
2. **The program can lose much more, so its claim is false as written.** Near close approaches it
   lost up to 44 bits in a step (measured). Below `2^-15` of the size of the start it fails with any
   number of bits. `fate` then starts over for ever. The cause and a cure are below.
3. **With the cure, `n` steps take at most `0.307 n` bits, plus terms that grow as logarithms.** The
   time is at most of order `n^5` with schoolbook products, and `n^(4 + o(1))` with fast ones.
4. **The cost is not polynomial in the size of the start.** Below is a family of starts of `k`
   digits that needs over `12 * 10^k` steps. This is proved.
5. **Is there any computable limit on the steps, from the start alone?** Nobody knows. It is the
   same question as whether this fate can be decided.
6. **The best cure for the cost is an ellipsoid of errors in place of a ball.** It settles the
   3-4-5 problem in about 11 s in place of about 700 s, with 160 bits in place of 750 (measured).

## Words and units

The program measures length by the largest coordinate of a starting arrow, and time so that
`G M` is just below 1 for the total mass `M`. Below, `d_ij` is a distance in those units, `q` is a
lower bound on all distances and at most 1, and `H` an upper bound and at least 1. `h` is the length
of a step, `N` the number of Taylor coefficients, and `B` the number of bits. One *ulp* is `2^-B`.
`U` and `V` bound the errors of places and of velocities, as in `_grow`.

## Proof: what a step costs

**The step is short.** `_plan` solves `v R + a R^2 / 2 <= d / 4` for each pair, and takes `h = R / 4`.
Here `a >= 4.32 G (m_i + m_j) / d^2`. Let `p`, from 0 to 1, be the part of `d / 4` that `a R^2 / 2`
uses up. Then `a h^2 = p d / 32` and

    G (m_i + m_j) h^2 / d^3  <=  p / 138.24.

**The stiffness.** `_grow` uses `s`, the largest sum over the two others of
`2 (256/239)^3 G (m_i + m_j) / d^3`. Each term times `h^2` is at most `0.01778 p`. So `s h^2 <= 0.03556`
and `x = h sqrt(s) <= 0.1886`. The masses have dropped out. This confirms the estimate of 0.036, and
the `1/25` in the code.

**Follow one number.** Let `W = sqrt(s) U + V`. The formulas of `_grow` multiply `W` by exactly `e^x`.
Then `s` changes before the next step. If it falls, `W` falls or stays. If it grows, `W` grows by at
most the root of the ratio.

**The two losses cannot both be large.** In a step a distance changes by at most
`v h + a h^2 / 2 <= ((1 - p) / 16 + p / 64) d`. So a term of `s` grows by at most
`g(p) = (1 - (1 - 3 p / 4) / 16)^-3`. With `c = 0.01778` and parts `p`, `r` for the two pairs of the
body with the largest new sum, the bits lost are at most

    log2(e) sqrt(c (p + r)) + (1/2) log2((p g(p) + r g(r)) / (p + r)).

Two facts give this form. `e^x / x` falls for `x < 1`, so the old `s` may be taken as small as the two
terms allow. `p g(p)` is concave, so equal parts are the worst. With equal parts it grows with `p`.
So the worst is `p = r = 1`:

> **0.3062 bits a step**: 0.2721 from `e^x`, and 0.0341 from the change of `s`.

The sum of the two separate worst cases is 0.412. That was the rough estimate, and it is safe but not
sharp. Rounding `_grow` upwards adds a factor `1 + 2^-40` or so, if `d > 2^-20`. We use **0.307**.

**A shrinking distance is free.** The program gives up if the gap is over `d / 256`. The closest pair
alone makes `s >= 4 m_min d^3`-inverse, in units with `G = 1`. So
`U <= W / sqrt(s) <= W d^(3/2) / (2 sqrt(m_min))`. A gap is at most `2 U / sqrt(m_min)`. So the test
holds for every pair as long as

    W <= (m_min / M) / (256 sqrt(H)).

A smaller `d` makes this easier, not harder. (`d^(3/2)` falls faster than `d`.) Unequal masses cost
`log2(M / m_min)` bits once, and not at each step. For energy below zero, the closest distance is at
most `G (sum of m_i m_j) / |E|`, so here `H` need not grow with time.

## Proof: what rounding adds

This part holds if the short `sizes` are kept to 32 bits *of their own value*. They are not, today.

Let `E` be the sum of the errors of all Taylor coefficients of an arrow, for its worst direction.
By Cauchy, coefficient `k` of an arrow is at most `(d / 4) 4^-k`. Then, in ulps:

- The square: later coefficients add up to at most `0.1736 d^2`. Its error is at most
  `4.34 sqrt(D) d E + 2 N`, in `D` directions.
- The cube: each error feeds the next ones with a factor `3 * 0.175 = 0.526` in all. This is below 1,
  so the sum stays finite: at most `21.9 q^-5 + 6.4 N + 13.7 d^-5` times the error of the square.
- The pull: at most `(129 sqrt(D) + 4.4) d^-3 E + 76 H N q^-5`.
- Back to the arrow: two divisions by `n + 1` and `n + 2`, and `h^2 G m / d^3 <= 1 / 138.24` three
  times. So `E` feeds itself with a factor of at most 0.83 in space, and 0.68 in a plane.

This is below 1 too. So `E <= 46 H^4 N q^-5`, and a step adds to `W` at most
`2^14.4 H^4 N q^-6.5 (M / m_min)` ulps. (The last `q^-1.5` and the masses come from `h`, below.) Errors
of earlier steps grow by `2^0.307` a step, so their sum is at most 5.2 times the worst. This proves:

> **Cost.** Let `n` steps keep all distances between `q` and `H`. The bounds do not grow too wide if
>
>     B >= 0.307 n + log2 N + 6.5 log2(1/q) + 4.5 log2 H + 2 log2(M / m_min) + 25,   N = B/2 + 3.
>
> The constants in the logarithms are crude. Only 0.307 matters for long runs.

**Time.** A step has `N` orders. Each takes `6 D + 3` long dot products, of `N / 2` terms on average.
So it takes about `(6 D + 3) B^2 / 8` products of `B` bits: `1.9 B^2` in a plane, and `2.6 B^2` in space.
There are twice as many short products, which cost a smaller power of `B`. For `n` steps, with
`B` of order `n`:

| How numbers are multiplied | one step | `n` steps |
| --- | --- | --- |
| schoolbook, `B^2` | `B^4` | `n^5` |
| Karatsuba, as Python does above about 2100 bits | `B^3.585` | `n^4.585` |
| fast, `B^(1 + o(1))` | `B^(3 + o(1))` | `n^(4 + o(1))` |
| fast, with fast power series too | `B^(2 + o(1))` | `n^(3 + o(1))` |

**Starting over** with `3/2` as many bits ends with at most `3/2` of the bits needed. If a run costs
`B^4`, all the runs together cost at most `(3/2)^4 / (1 - (2/3)^4) = 6.3` times a run with just enough.

## Where the program breaks this

All numbers here are measured. Two bodies of mass 1 fall on each other from 1 m, with a third 50 m
away. Sideways speeds of 0 and of 1/1000 m/s give the same:

| bits | stops after | at a distance of | because |
| --- | --- | --- | --- |
| 256, 384, 576, 864, 1296 | 132 steps, each time | `2.9e-5` = `2^-15.1` | "the numbers are too short" |

- **More bits do not help, so `fate` never returns.** It catches `_Lost` and starts over with more.
  "So this ends" in its comment is false for such starts. They need not collide: with 1/1000 m/s the
  closest approach is `2^-27.6`, and the pair passes it.
- **Cause.** `_Series` keeps sizes to `2^-32` of the *unit*, rounded up. So each size is at least
  `2^-32`, even if the true one is near 0. In the recursion for the cube this adds a factor of
  `3 * 2^-32 / d^2` at each *order*. That is over 1 once `d < 2^-15`. The number of orders grows with
  the bits, so the error grows by `2^(constant * bits)`.
- **It is made worse by `_shorten`.** This keeps only 32 bits below the error. Rounding is then
  *relative* to the bound, and a step adds `log2(1 + rounding / W)` bits that more digits do not
  remove. A fall started with 864 bits was down to 192 when it stopped. It lost 44 bits in one step.
- **The 3-4-5 problem feels it.** 25 of its 7246 steps lost more than 0.307 bits, and one lost 0.98.
- **Cure, tested.** With `_COARSE = 128`, no step of these falls lost more than 0.15 bits, with 384
  bits. Both sideways starts pass, down to `2^-27.6`. With 64 the same two pass, but a straight fall
  lost 16 bits in one step. The lasting cure is to scale sizes by the size of each series, and
  to keep `32 + 6.5 log2(1/d) + log2 N` bits in `_shorten`. The proof above then holds.
- **The 96-bit numbers stop at about `2^-29`.** There `h^2` is near `2^-96` and is rounded up to it.
  The run stopped at `2^-30.3` with "a step came out too long", which the code calls impossible.
  This is safe, as it only ends in "undecided". But for long runs and closer passes, `_FINE` must
  grow too. It needs about `3 log2(1/d) + 20` bits.

So "`n` bits for `n` steps" holds for the *method*. It holds for the program only down to `d` of about
`10^-3`, where the measured loss stays near 0.1 bits.

## Steps from time and closeness

Let `C = 8 (sqrt(2 z) + sqrt(2 z + 4.32))`, where `z` is the sum of the three products of two masses
over the smallest of them. For equal masses `z = 3` and `C = 45.3`. If the energy is not above zero, no
two bodies pass each other faster than `sqrt(2 z G M / d)`, with `d` the closest distance. Put this
in the step of `_plan`: `h >= d^(3/2) / (C sqrt(G M))`. A distance changes by at most 1/16 in a step. So

> `n <= 1 + 1.1 C sqrt(G M) * (integral of dt / d(t)^(3/2))`.

In time `t` with no distance below `d`, this is at most `1 + 1.1 C t sqrt(G M) / d^(3/2)`.

One close pass is cheap. A pair with mass `m` that comes in from `r` to `d` and leaves adds only about
`1.1 C sqrt(2 M / m) ln(4 r / d)` steps. That is the logarithm of the closeness, not a power. This uses the
two-body orbit that is just not bound. Measured, with the integral over the steps:

| start | steps | integral | steps / integral | proved at most |
| --- | --- | --- | --- | --- |
| masses 3, 4, 5 | 7266 | 331 | 21.9 | 50.3 |
| three equal masses | 1500 | 71.5 | 21.0 | 45.3 |
| light visitor (mass 1/10) | 600 | 27.2 | 22.1 | 81.8 |
| figure eight | 1000 | 44.8 | 22.3 | 45.3 |

## Not polynomial in the size of the start

**Proved, for this method.** Take `G = 1` and `R = 10^k` with `k >= 3`. Two bodies of mass 1 start at
`(0, -1/2)` and `(0, 1/2)` with velocities `(7/10, 0)` and `(-7/10, 0)`. A third, of mass 1, starts at
`(-R, R)` with velocity `(1, 0)`. All of this takes about `2 k` digits.

1. The energy is about `-0.18`, so "flies apart" never applies.
2. The third body is never closer than about `R`, so its velocity changes by at most `26 / R` in a
   time `2 R`. It therefore comes closer until a time of at least `0.9 R`. Until then it cannot be called
   thrown out. Neither can the others, as each has the third body as a far partner.
3. The tide of the third body is at most `16 / R^3`. So the pair stays within 1.1 of each other.
4. So `h <= sqrt(1.1^3 / (138.24 * 2)) = 0.0694`. The run takes **over `0.9 R / 0.0694 > 12 * 10^k`
   steps**.
5. After that the third body leaves at a speed near 1 for ever, and `least_speed` shows it.

So the steps grow at least as `10^k` for `k` digits: exponential. The start is also settled, so this
is not a run that fails to stop. Measured with the prototype: 72, 280 and 2324 steps for
`R = 10, 100, 1000`. The program took 928 steps for `R = 10`.

This is about following the motion. Another method could see at once that this visitor passes by.

**Is there any computable limit?** Let `T(x)` be the steps until "thrown out" for a start `x`, where it
does come. Suppose the method always stops when a body leaves with speed to spare (question 2 of the
[README](../README.md)). Then these two say the same:

- some computable `F` has `T(x) <= F(x)` for all such `x`;
- it can be decided whether an exact start ends with such a thrown-out body.

For one way, follow `F(x)` steps and look. For the other, decide, and if the answer is yes, follow
until it stops and count. So "no computable limit" is *exactly* "this fate is undecidable". We can
prove neither, and found no proof by others for three bodies and Newton's gravity. What is near:

- [Vasiliev and Pavlov (2017)](https://arxiv.org/abs/1704.08762) prove that following three bodies, from
  real numbers given by an oracle, takes more than any polynomial. They use motions that swing out
  ever further. That is a statement about real starts, not exact ones. We read only the abstract.
- [Miranda and Ramos (2025)](https://arxiv.org/abs/2512.19156) prove that flat billiards can compute
  anything, so some of their paths are undecidable. This is not proved for three bodies.
- [Guardia, Martín, Paradela and Seara (2022)](https://arxiv.org/abs/2207.14351) find starts that move
  like any sequence of symbols. That is chaos. It does not give such a start in few digits.

## Measured: bits and seconds

Bits lost a step, in `W`, after the first 20 steps. 0.307 is proved for moving on.

| start | steps | mean | largest |
| --- | --- | --- | --- |
| masses 3, 4, 5 at rest, 750 bits | 7246 | 0.100 | 0.98 (see above) |
| light visitor and a pair | 580 | 0.099 | 0.137 |
| three equal masses | 1480 | 0.100 | 0.185 |
| calm orbit, third mass 1/1000 | 1480 | 0.102 | 0.135 |
| masses 1, 1/1000, 1/1000000 | 980 | 0.117 | 0.145 |
| figure eight | 980 | 0.093 | 0.131 |
| three in space | 980 | 0.101 | 0.169 |
| three in a line | 580 | 0.142 | 0.164 |

The calm orbit loses as much as the wild ones. So these bits are not chaos. They are the price of
keeping one number for the error: a ball forgets in which direction the error points.

Seconds a step, with no shortening, the fastest of 4 to 8 steps:

| bits | 192 | 256 | 384 | 512 | 768 | 1024 | 1536 | 2048 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| in a plane | 0.021 | 0.035 | 0.074 | 0.132 | 0.300 | 0.571 | 1.50 | 3.21 |
| in space | 0.032 | 0.042 | 0.110 | 0.207 | 0.549 | 1.11 | 2.94 | 5.41 |

In a plane this grows as `B^1.8` at 200 to 400 bits, and as `B^2.5` at 1000 to 2000. The proved `B^4` is not
in sight, because below a few thousand bits Python spends its time on the loop. The machine was
shared and busy, so seconds are good to about 30%.

## Faster, with the same rigour

The prototype uses whole numbers for the motion and the ellipsoid, and floats, rounded up, for upper
bounds. The repository must not do that last part. It is a test of speed, and not finished code.

### 1. An ellipsoid in place of a ball

Keep a matrix `P`. The error `e`, of places and velocities, satisfies `e^T P^-1 e <= 1`. Use two arrows
(Jacobi's, scaled by the roots of their reduced masses), so `e` has `4 D` parts. Then the size of
`e` is the size that `U` and `V` measure. For each step:

1. Find the Taylor polynomials `p` of the motion, and `Y` of its linear part `Y'' = A(p) Y`. 64 bits
   and about 20 orders do for `Y`. `M` is the matrix that takes an error at the start of the step to
   the end.
2. Bound what is left over, in the measure `sqrt(s) |place| + |velocity|`, by

       w = e^x ( defect of p + (defect of Y) |e| + h K u^2 ),   K = sum of 3 (m_i + m_j)^(3/2) / (sqrt(m_i m_j) d^4).

   `u` bounds the error during the step: `U` from `_grow` with the size of `P`, plus the defect of `p`.
   `K u^2` is all that the linear part leaves out, as the second derivative of `a / |a|^3` is at most
   `6 / |a|^4`. (Here `G = 1`, and `d` is the least distance in the step, less `d / 256`.)
3. Set `P` to `(1 + t) M P M^T + (1 + 1/t) w^2 I`, with `1/s` on the places. Add the rounding to the
   diagonal. Any `t > 0` will do. Use a power of 2 near 1 over the number of steps.

**Why it is certain.** Let `u(t)` be the true motion less `p`, and `z = u - Y e`. Both equations in integral
form give `z'' = A z + (defects) + (at most K u^2)`. So `sqrt(s) |z| + |z'|` is at most `w`, by the same
argument as in `_grow`. The bound `u <= d / 256` holds at the start, and the estimate returns less, so it
holds throughout. The true error is thus `M e + z`. For `e` in the ellipsoid of `P`, `M e` is in that of
`M P M^T`, *exactly*. For any `t > 0` and any `v`, `(v.(a + b))^2 <= (1 + t) (v.a)^2 + (1 + 1/t) (v.b)^2`. So the
sum lies in the ellipsoid of step 3. No inverse, no choice of axes, and no wrapping. (Lohner's method
wraps a box in turned axes at each step. A linear map turns an ellipsoid into an ellipsoid.)

**What it costs in bits.** Unroll step 3 with `t = 1/n`. The size of `P` is at most
`e (n + 1) * sum of (stretch from step k to n)^2 w_k^2`. So the bits lost are the true stretch of the
linear motion, plus about `log2 n`. This holds while `K u^2` and the defect of `Y` stay small, so
leave 30 to 40 bits spare at the end. In theory the worst case is still of order `n`, as chaos can
really stretch errors by a factor a step.

### 2. Check the polynomial, not each coefficient

The program carries an error for each coefficient. That takes two more dot products for each one. It
also needs the Cauchy bound, and so a step of a quarter of a cautious `reach`. Instead, bound how far
the finished polynomials are from solving the equations. For one pair, with `S` and `W` the computed
polynomials for `|a|^2` and `|a|^-3`:

- `S` and `|a|^2` differ by `N` roundings, plus the products of order `N` and up that were dropped. One
  pass with running sums bounds those: for each `j`, `|a_j|` times the sum of `|a_l|` for `l >= N - j`.
- The recursion makes `2 S W' + 3 S' W` zero up to rounding and dropped products. Let
  `Q = W S^(3/2)`. Then `Q' = sqrt(S) (2 S W' + 3 S' W) / 2`. So `Q` stays near 1, and
  `|W - S^(-3/2)| <= S_min^(-3/2) (|Q(0) - 1| + sqrt(S_max) (2 N S_0 ulp + 3 * dropped) / 2)`.
- The least and greatest of `S` come from 9 points and a bound on `S''`.

This proof needs no Cauchy bound, and works for any step for which the numbers come out small. So the
step may follow how fast the coefficients really fall. About 2.6 bits an order is good. In theory a
factor of `e^2` an order is best (2.9 bits), as the cost of a given time goes as `e^y / y^2`.

### What was gained

CPU seconds to the same proven fate. The same body leaves in every case:

| start | program | prototype | faster |
| --- | --- | --- | --- |
| masses 3, 4, 5 | 7266 steps, 750 bits, 700 s | 2100 steps, 160 bits, 11 s | **about 60 times** |
| light visitor | 264 steps, 192 bits, 6.6 s | 52 steps, 120 bits, 0.30 s | 22 times |
| visitor of mass 1/2, from (3, 1) | 424 steps, 192 bits, 10.0 s | 84 steps, 120 bits, 0.48 s | 21 times |
| visitor of mass 1/2, from (2, 2) | 456 steps, 192 bits, 11.9 s | 92 steps, 120 bits, 0.55 s | 22 times |
| slow light visitor, from (3, 2) | 560 steps, 192 bits, 14.3 s | 116 steps, 120 bits, 0.69 s | 21 times |

(The 700 s run followed the 3-4-5 motion without testing for the fate. `fate` itself found it at step
7016, at 61.31 s, with 800 bits in 826 s.)

- **Per step**, at 192 to 384 bits and equal order: 0.023 to 0.055 s for the program, 0.0055 to 0.011 s
  with defects, and 0.0075 to 0.012 s with the ellipsoid too.
- **The ellipsoid is what allows long steps.** With a ball and these steps, the 3-4-5 run lost 400
  bits in 226 steps.
- **Calm motion** now costs almost nothing in bits: 48 bits in 6000 steps, about 0.002 a step at the end.
- **Of 54 starts** with a visitor and a pair, 31 were settled in 3000 steps, most in seconds. None
  disagrees with an answer of the program.
- **Truly unstable motion** gains least. Three in a line lost 5 bits a unit of time, in place of 9.

**Checks.** In the same steps with 320 or 400 bits, the sharper motion stayed inside the ellipsoid at all 40
places looked at, for five starts. `e^T P^-1 e` was at most 2e-5, so the bounds are roomy. With gravity
changed by `1e-32` it was over `1e14`, so the check can fail. In the same steps as the program, the two
sets of bounds overlapped for all of 300 steps and three starts.

### What gave little

- **Halving squares**: 11 to 18% of the program at up to 384 bits. The result is the same to the last digit.
- **A quick unproved pass to choose the bits**: it can save at most the runs that fail. That is a
  factor of 6.3 in theory, and about 2 to 3 for costs that grow as `B^2`. It helps the ball. With the
  ellipsoid, 160 bits do for nearly all of these starts, so there is little left to save.

### Limits of the prototype

- 64 bits for `Y` are too few near collisions. A fall past `5e-7` failed with 400 bits, and passed with
  160 bits for `Y`. Around 100 bits lost 84 bits in the 3-4-5 run in place of 111, but took longer.
- A pass at `2^-27.6` stopped it, for want of a better rule for the step. The program with
  `_COARSE = 64` passes it.
- Its floats underflow above 480 bits, so it refuses them.

## What to do

1. Mend `_COARSE` and `_shorten` first. As it is, `fate` can run for ever.
2. Put the defects (2) in place of the error of each coefficient, and test them alone.
3. Add the ellipsoid (1), with bounds in whole numbers, and keep the ball to bound `u` in a step.
4. Correct the docstring: 0.307 bits a step for moving on, about 0.1 measured, and a time of order
   `n^5` at most, in the number of steps. Say that the steps can grow as `10^k` for `k` digits.
