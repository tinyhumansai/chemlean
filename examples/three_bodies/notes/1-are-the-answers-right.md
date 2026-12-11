# 1. Are the answers right?

This note tries to break [`three_body_fates.chem.py`](../three_body_fates.chem.py). The question is
whether it can give a wrong "thrown out" or "flies apart", or bounds that do not hold the true motion.
Line numbers are those of commit `69ba73b`.

**This describes that commit.** Defects 1 to 4 are mended since, and several of the theorems proposed below are now
in the program. What is said to fail "today" failed then.

**Verdict.**

- For three bodies made with `body`, and gravity in the right unit, no wrong bound and no wrong
  "thrown out" was found, on paper or in numbers.
- For bodies whose places or velocities carry an error, the answers and bounds **can be wrong**. The
  error is ignored without a word. What `follow` gives back is such a start (defect 1).
- "Flies apart" means less than it says. The bodies can all collide instead (defect 2).
- `fate` can run for ever on simple starts. This is not a wrong answer, but it breaks a claim in the
  code (defect 4).

The paper part is a proof by hand, checked by one reader. No proof assistant was used
for this note. Lean has since checked the claims that [the plan](../the_plan.chem.py) lists as shown.

## Defects

### 1. An inexact start is taken as exact (lines 267-291 and 522-536)

`body` refuses inexact sizes, but `fate` and `follow` do not check that `body` made the bodies. `_Run`
takes the middle of each size with `.value`, and starts `off` and `slip` as if only rounding were
lost. `_check` looks at the error of gravity, and not at those of the bodies.

*A wrong speed.* Take the visitor of line 616, with G = 1, but know its y only as 1 ± 1/10 m. Build
it with `thing("body", ...)`. `fate(..., 400, bits=192)` says: thrown out, at 4.255 s, and it keeps
1.260595205 ± 4.6e-10 m/s for ever. A start with y = 0.9 is inside those bounds. Its body 2 leaves at
1.18 m/s by 20 s, and at 1.14 m/s by 50 s.

*Bounds that miss, with no trick at all.* Go on from what `follow` gave:

```python
rough = list(follow(_visitor, _G, 100, bits=192))[-1][1]
end = list(follow(rough, _G, 40, bits=320))[-1][1]
```

The y of body 2 is then 6.2e-49 m from the truth. Its bound claims 1.7e-49 m.

*Fix:* refuse a body with an error in `_check`, or start `off` and `slip` from those errors. The same
check must refuse a mass that is not above zero. A `thing` of mass -1/10 is followed for 8 steps, and
stops only by luck, on an unrelated message.

### 2. "Flies apart" leaves out collisions (lines 7, 553, and the README)

`flies_apart` itself says "unless bodies collide". The start of the file, the `reason` of the answer,
and the table in the README say that the three *cannot* stay together. These starts get "flies apart"
at time 0, and all three bodies meet in the middle:

- on a line, masses 1, at x = -1, 0, 1, with speeds 3, 0, -3;
- masses 1 at (1, 0, 0), (0, 1, 0), (0, 0, 1), with velocities (-2, 1, 1), (1, -2, 1), (1, 1, -2).

Newton's law says nothing after that moment. *Fix:* say "unless they collide" in all three places.

### 3. `follow` drops wrong units (lines 279-282)

`.value` forgets the unit. `fate` is safe, as `energy` adds terms that must match. `follow` never asks
for the energy. With gravity of `1 m^3 kg^-1` it gives places, and a clock with no unit. With
velocities in m/s^2 it gives velocities in m/s. The project rule is to refuse such input. *Fix:*
check in `_check` that G m T^2 / L^3 and v T / L are plain numbers, with T in seconds.

### 4. `fate` never stops when two bodies are closer than about 2^-15 of the start (lines 189-195, 572)

The comment on line 572 says "Half a bit a step is enough, so this ends". It does not. Put two bodies
of mass 1 at rest a distance d apart, and a third of mass 1 at distance 1:

| d | First step, with 192, 288, 432, 648, 972, and 1458 bits |
| --- | --- |
| 2^-10 to 2^-15 | works |
| 2^-16 to 2^-30 | `_Lost` for every number of bits |
| 2^-31 to 2^-35 | "a step came out too long", for every number of bits |

A simple case: the circling pair of line 616, 1 m apart, and a body of mass 1 at (10^6, 0) that leaves
at 1 m/s. `fate` gave no answer in 100 s. It should answer at once.

Ordinary starts hit this too. Of 100 random ones, with all three bodies within a box, two gave no answer
in 100 s. Both have a pair that comes within 2.9e-5. One stops at step 452 with 288 bits and again with
648 bits. The other stops at step 198 with 648 bits.

*Cause.* `_Series.sizes` is rounded up to units of 2^-32 of the start. The square of a distance of
2^-20 is 2^-40, so its size is taken as 2^-32, which is 256 times too large. Its later coefficients
are smaller still, and count as 2^-32 too. In `_later` this is divided by the true 2^-40. So the
claimed error of 1 / length^3 grows by a fixed factor with each coefficient. For d = 2^-20 and 432 bits
it grows 2^9.6 times per coefficient, while the true error stays near 2^100 units. The number of
coefficients grows with the number of bits, so more bits never catch up.

*Second cause.* Line 367 rounds `step * step` up to a whole 2^-96 before it multiplies by `stiff`. For
steps shorter than about 2^-48 that rounding is larger than the number. So line 369, which "`_plan`
makes impossible", does happen. It is raised as `ChemError`, so `fate` says "undecided".

With `_COARSE = 96` and `angle = _up(stiff * step * step, one * one)` in a scratch copy, the first
step works for each d tried from 2^-12 to 2^-44. The far body above is then settled after 8 steps in
0.4 s, and the visitor takes no longer than before. This only moves the limit. Sizes that follow the
scale of each pair would remove it. [Note 2](2-every-escape-is-found.md) found the same two limits on
its own.

## The claims, one by one

"Holds" means that I derived it again. Lengths are in units of L and times in units of T (line 278).
Any T above zero is allowed, so it does not matter that `_short` rounds it.

### `least_speed` (lines 86-128): holds

Let x be the arrow from the centre of the pair to the leaver, R = |x|, and d1, d2 the arrows from each
of the pair to the leaver.

1. Newton gives x'' = -(G M / (m1 + m2)) (m1 d1/|d1|^3 + m2 d2/|d2|^3). The leaver also pulls the pair,
   which is why M holds all three masses. While r < A, each |d| is above R - A. So |x''| is below
   G M / (R - A)^2.
2. R'' = (x/R) . x'' + (the sideways speed)^2 / R. The last term is not negative, so it may be dropped.
   Then (R'^2/2 - G M/(R - A))' is not negative while R' > 0. So R'^2 is at least
   w^2 + 2 G M/(R - A), which is above w^2. So R' cannot reach 0.
3. About the common centre, E = μ r'^2/2 + n |x'|^2/2 - G m1 m2/r - (pull of the leaver). Also
   |x'| >= R' >= w, and the pull is at most G m3 (m1 + m2)/(R - A), with R as at the start, since R grows.
   So G m1 m2/r >= K, and r <= G m1 m2/K.
4. *It is not circular.* Take the longest time from now in which r < A. Steps 1 to 3 hold in it. If it
   ended, r would be A at its end, but also at most G m1 m2/K, which is below A.

`reach` is an interval, and stands for A = R/part with the true R. Each test uses the worst end of it.
The energy may come from the exact start, because the true energy does not change.

Three things to add to the docstring:

- A bounce does no harm. If the pair collides and bounces without loss, E and the motion of its centre
  stay the same, so the proof goes on. A collision of all three cannot follow, as r < A < R.
- On a line, a bound pair always collides. Two bodies at rest at 0 and 1 m, and a third at 20 m with
  1 m/s, all of mass 1, give "thrown out" at 0.379 s. The pair collides at 0.785 s. So without a bounce,
  "for ever" is 0.4 s here.
- The speed is how fast the distance *to the centre of the pair* grows. `fate` does not say so.

### `flies_apart` and `energy` (lines 54-68, 148-155): hold, apart from collisions

I'' = 2 Σ m v^2 + 2 Σ m x . a = 4 T + 2 V = 2 T + 2 E, where V is the energy of gravity. The sum over
pairs of m1 m2 v^2/(2M) is the energy of motion about the common centre, for any drift.

### `_plan`, the step (lines 300-341): holds

- If an arrow q changes by at most d/4 in complex time, then q.q is d^2 + 2 q0.Δ + Δ.Δ. Its size is at
  least d^2 (1 - 1/2 - 1/16), and its real part is above 0. So the root has no jump. The pull is at most
  (5/4)/(7/16)^(3/2) = 4.31961 over d^2, and 4.32 is above that.
- The two bodies of a pair speed up by at most a_i and a_j, so their arrow by at most their sum. On each
  straight line from 0 it changes by at most v t + a t^2/2. So it cannot be the first to reach d/4
  inside `reach`. The motion has a power series in that disc.
- t = (d/2)/(v + sqrt(v^2 + a d/2)) is the root wanted. The code rounds d down, v and a up, and t down.
- Cauchy: coefficient k is at most (greatest change)/reach^k. The step is at most `reach`/4.

### `step`, what is cut off (lines 391-401): holds

The places change by at most (v + a reach) reach, and the speeds by a reach. The series has the terms
0 to `order`. The rest is at most (change) 4^-(order+1) (4/3), and the code takes 2 for 4/3. Adding the
error of each direction gives at least the length of the error.

### `_grow`, the drift (lines 343-381): holds

Write w_i = sqrt(G m_i) (true - followed). The mean change of the pull along the line between the two
motions is a symmetric matrix with size at most 2/r^3. So w'' = -S w with S symmetric, and
|w . S w| is at most Σ over pairs of (2/r^3) |sqrt(p_j) w_i - sqrt(p_i) w_j|^2, with p = G m. Each term
is at most (2/r^3)(p_i + p_j)(|w_i|^2 + |w_j|^2). Summed for each body this is s. For a symmetric
matrix this bounds its size, so V' <= s U.

- *How far apart they stay.* v t + a t^2/2 is at most d/4 at `reach`. A quarter of the time gives at
  most d/16. With 1/256 for the gap, r is at least (1 - 16/256 - 1/256) d. The gap is first assumed. But
  the bound grows with time and passes the test at the end of the step, so it held before.
- *The limit 1/25.* From 4.32 and `reach`, s t^2 is at most 4 (256/239)^3 / (8.64 * 16) = 0.0356. This is
  true before rounding, and fails for short steps (defect 4).
- *cosh and sinh.* 1/23 - 1/24 is above x^2/720 (1 + 1/55), and 1/117 - 1/120 = 2.14e-4 is above
  2.02e-4, for x up to 1.

### Rounding (lines 161-256, 408-445): holds

Each `//` and `>>` was followed with its unit. A number is in 2^-bits, an error in 2^-bits, a size in
2^(drop - bits) = 2^-32, and `sizes * errors >> 32` is in 2^-bits again.

| Place | Why it is enough |
| --- | --- |
| `_dot` and its `2 *` | each error is below 2^drop, and each size is at least 1 |
| `(2 * e >> 32) + 2` | one unit for the rounding of `e`, and one for `middle >> bits` |
| `_first` | the root is rounded down for the upper end, and up for the lower. The middle is off by at most half the width, and 1 |
| `_later`, the rule | 2 k s_0 w_k = Σ (-3 (k-j) - 2 j) s_(k-j) w_j. The factor is 3k - j in size, at most 3k |
| `_later`, the error | the top is off by 2 `error`. 1/s_0 is off by `doubt`/(s_0 (s_0 - `doubt`)) |
| `_series` | each division loses less than 1, and 1 is added each time |
| weights and their inverses | both are rounded up, from `heavy` rounded up and `light` rounded down |
| start and `_shorten` | less than one unit for each direction, and D is at least sqrt(D) |
| `now`, `clock` | the error is U / sqrt(G m), rounded up. Time is exact |

`Quantity` and `balls.py` were read for `+ - * / **`, `sqrt`, and the comparisons that are used here. No
wrong bound was found.

### "Less than half a bit a step" (line 12): half true

In the sum sqrt(s) U + V, a step multiplies the error by at most e^x, with x up to 0.189. That is 0.27
bits. When a pair comes closer by 1/16, sqrt(s) grows by 0.14 bits. Together that is 0.41. But each
step also adds new rounding, which is larger when bodies are close, and U and V are turned into each
other. Over 100 to 120 steps, `off` grew by up to 1.3 bits a step in starts with close passes. So the
claim needs "and a part that depends on the closest pass". "About 150, and one more for every 10
steps" (line 548) is for calm starts only.

## Attacks by numbers

The judge is a separate integrator: the midpoint rule with Richardson extrapolation, in floating point
with 260 to 700 bits. It shares no code and no method with the program. On the turning line of Euler
it agrees with `cos` and `sin` to 2^-341.

| Attack | Size | Result |
| --- | --- | --- |
| True motion against `off` and `slip` after every step | 2,400 starts, 223,790 steps | none outside; the error reached 43% of the bound |
| A known offset is added to the start, and to `off` and `slip` | 400 starts, 3,635 steps | none outside; the first step used 100% of the growth allowed for U, and 90% for V |
| One step with 600 more bits, each error of each coefficient | 683 states | none outside; 57% for 1/length^3 and its square, 100% for places, 55% for speeds |
| Each coefficient against the Cauchy bound | the same | none outside; 100% for places, 23% for speeds |
| The slowest, or the nearest, start that `least_speed` accepts | 175 starts, floating point | R' stayed above w, by as little as 0.02% |
| Whole answers of `fate` in at most 600 steps, each "thrown out" followed well after it | 100 starts: 71 undecided, 20 apart, 7 thrown out, 2 with no answer in 100 s | all 7 right |

The starts of the first row have 1, 2, or 3 directions. The masses differ by up to 10^17 times. The
drift is up to 10^12 times the speeds. The units are between 10^-40 and 10^40. Pairs start as close as
10^-9, though most of those stop at once (defect 4). "100% for places" is real: for a fast pair the
bound on the first coefficient is nearly exact.

## Which bounds matter, and would the theorems notice?

Each row is one change in a scratch copy. "Noticed" means that one of the ten theorems failed. "Broken"
means that the true motion, or a longer calculation, left the bounds in the attacks above.

| Change | Broken by the attack? | Noticed? |
| --- | --- | --- |
| 2/r^3 becomes 1/r^3 in `_grow` | yes, 137 of 400 starts | **no** |
| 239/256 becomes 1 | yes, 65 starts | **no** |
| gap limit 1/256 becomes 1 | yes, once, with large offsets | **no** |
| `_first` claims error 1 | yes, by 10^22 | **no** |
| `_later` claims error 2 | yes, by 10^44 | **no** |
| rounding of speeds not counted | yes, 52 of 60 starts | **no** |
| rounding of places not counted | yes, 53 of 60 starts | yes |
| `slip` left out of `off`, or `off` out of `slip` | yes, 184 and 222 starts | yes |
| step = `reach`/2, or quarter taken as half | yes, the coefficients and the arrows | by luck: a collision time moved |
| step = `reach` | not tried | yes |
| 4.32 becomes 1 | no: there is slack | by luck, as above |
| rounding of the start not counted | yes, 21 of 60 starts | **no** |
| cut-off tail, or `_shorten`, not counted | no, in 60 starts each: there is slack | **no** |
| doubling in `_dot`, 3k in `_later`, its `doubt` part, `+2` on speed | no: there is slack | **no** |
| `least_speed`: 2 G M becomes G M | yes, 26 of 95 starts | yes |
| `least_speed`: pull on the pair left out | no, in 98 starts | yes |
| `least_speed`: r < A not asked | no wrong speed, but r grew far past A, so the proof is gone | yes |
| energy: half the pull, or twice the motion | not tried | yes |

So the theorems guard `least_speed` and the energy well. They barely guard `_grow` and the rounding.
The reason is that `off` is mostly made of rounding that is far above the true error, and no theorem
looks inside a step. "Slack" is not a reason to change a bound: the proof needs it.

`more_digits_land_inside_the_bounds_of_fewer` is also weaker than it looks. Both runs share every
formula and the same steps. Only rounding differs.

## Theorems to add

1. **An inexact start is refused,** by `fate` and by `follow`, also when it came from `follow`. This fails
   today.
2. **Wrong units are refused by `follow`.** This fails today.
3. **A close pair and a far body get an answer.** Use the pair with a body 10^6 m away. This hangs today,
   so fix it first.
4. **An offset start stays inside.** Run two exact starts that differ by a small known arrow along the
   line of the closest pair. Give the first run that size in `off` and `slip`. After each step the second
   must be inside. This catches all three changes in `_grow` that go unnoticed, if some starts are cold,
   some close, and some offsets large.
5. **Each error inside a step holds.** Expand one state with 192 and with 800 bits, and compare every
   coefficient of the square, of 1/length^3, of the places, and of the speeds. This catches `_first` and
   `_later`.
6. **No coefficient is above the Cauchy bound.** This tests `reach` itself, and not by luck.
7. **`least_speed` at its edge.** Find by halving the slowest start that it accepts, and follow that one.

## What was not checked

- The proof was not written for a proof assistant.
- A second integrator of the same kind could share a mistake about Newton's law with this one. Only the
  solution of Euler ties both to an exact answer.
- `least_speed` was tested in numbers only for some time after the answer, never "for ever".
- The attacks on `least_speed` used ordinary floating point.
- No theorem proposed above was written when this was. The fixes for defect 4 were tried on a few starts only.
- Runs of more than 600 steps, and runs with more than one close pass, were not sought out.
- Python, its whole numbers, and `sqrt` from the standard library are trusted.
