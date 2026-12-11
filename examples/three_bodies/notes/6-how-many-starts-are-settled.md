# 6. How many starts are settled in practice?

`fate` in [`three_body_fates.chem.py`](../three_body_fates.chem.py) either proves what becomes of
three bodies or says "undecided". This note counts how often it gets an answer, on 1,600 starts.

**Verdict.**

- With 2,000 steps for each start, 43.6% of the starts are settled. Most of that is cheap: 34.5%
  fly apart, which the energy shows at once. A body is proved to be thrown out in 9.1%.
- Among the starts that the energy does not settle, 2,000 steps settle 13.8%. With up to 6,000 steps
  for the most promising ones, it is at least 19.8%.
- No certified answer was found to be wrong. All 207 "thrown out" answers were checked with a
  separate method.
- `fate`, as it was then, would have run for ever on 104 starts. This is mended since. The run was stopped by the driver, not by `fate`.

## The starts

All masses are 1, and gravity has strength 1. The bodies start in a line, at (-1, 0), (1, 0), and
(0, 0). Bodies 0 and 1 move with velocity (a, b), and body 2 with (-2a, -2b). Šuvakov and Dmitrašinović
([2013](https://doi.org/10.1103/PhysRevLett.110.114301)) and Li and Liao
([2017](https://arxiv.org/abs/1705.00527)) searched this plane for motions that repeat.

The square 0 < a, b < 1 is cut into 40 by 40 cells, and each start is the middle of one. So each stands
for the same area. Mirrors turn (a, b) into (-a, b) and (a, -b), so this square stands for all four.

The energy is 3 (a² + b²) - 5/2. It is above zero outside a circle, which leaves a share of 5π/24, or
65.4%, inside. The grid has 1,048 of 1,600 inside, or 65.5%. These are called *bound* here.

## Settled share against budget

| Steps | Flies apart | Thrown out | Undecided | Thrown out, of the bound | Proposal, of the bound |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 250 | 34.5% | 0.0% | 65.5% | 0.0% (0) | 0.0% (0) |
| 500 | 34.5% | 2.1% | 63.4% | 3.1% (33) | 3.4% (36) |
| 1,000 | 34.5% | 6.7% | 58.8% | 10.2% (107) | 10.2% (107) |
| 1,500 | 34.5% | 8.1% | 57.4% | 12.3% (129) | 12.3% (129) |
| **2,000** | **34.5%** | **9.1%** | **56.4%** | **13.8% (145)** | **13.9% (146)** |
| 4,000 | 34.5% | at least 11.1% | at most 54.4% | at least 16.9% (177) | 17.3% (181) |
| 6,000 | 34.5% | at least 12.9% | at most 52.6% | at least 19.8% (207) | 22.2% (233) |

The *proposal* is an ordinary method with rounded numbers. It proves nothing.

Every start was given 2,000 steps. Only starts that the proposal expected to settle were given more:
34 were run with 4,000 steps, and 48 were due for 6,000. The time ran out for 17 of those, which are
counted as undecided. So the last two rows are limits, not full counts.

With 1,048 bound starts, chance alone moves a share such as 13.8% by about 1 point.

## Which body leaves, when, and at what cost

| Settled after | Starts | Body 0 | Body 1 | Body 2 | Middle time | Digits at the start | Middle cost |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| up to 2,000 steps | 145 | 50 | 10 | 85 | 23.5 | 350 bits | 38 s |
| 2,001 to 4,000 | 32 | 6 | 8 | 18 | 54.2 | 550 bits | 257 s |
| 4,001 to 6,000 | 30 | 7 | 13 | 10 | 73.2 | 750 bits | 1,546 s |

- The middle body of the line leaves most often early on: 85 of 145. Later the three are closer to equal.
- Body 0 beats body 1 early because a > 0. In the mirrored square the two swap.
- Time is in units where two bodies of mass 1 at distance 1 pull with strength 1. Over all 207, the
  fate is certain between 3.97 and 792, and half of them lie between 18.3 and 50.4.
- Steps and time are not the same. Wide, slow motion takes few steps for a long time.
- The speed that is proved to be kept runs from 0.002 to 3.32, with 0.585 in the middle.
- `bits` began at 150 + steps / 10, as `fate` advises. No settled start needed more than it began with.
- Cost is for one process on a busy machine, so it is only a rough guide. The last row was run while
  other work was heavy. The whole table took 39 processor hours.

## Why the rest is undecided

| Reason | With 2,000 steps | In the final table |
| --- | ---: | ---: |
| The steps ran out | 802 | 737 |
| `fate` restarted without end | 101 | 104 |
| "Two bodies are too close to follow" | 0 | 0 |

### `fate` could restart for ever

This describes the program as it was when the map was made. It is mended since.

When its bounds get too wide, `fate` starts over with half as many digits again. In a very close pass
that does not help. The start a = 1/100, b = 59/100 (not on this grid) fails at step 640 with 350, 525,
700, and 1,050 bits alike.

The cause is `_COARSE = 32`. The bound on the error of a product uses sizes rounded up to 2⁻³² of the
start. When two bodies are so close that the square of their distance is not much more than that, the
rounded sizes no longer shrink from one term to the next. The bound then grows with each term. More
digits also mean more terms, so they win nothing. With `_COARSE = 64` the same start gets past step 900
with 350 bits. This was tried in a scratch run only, and the program was not changed.

On this grid it hits starts where two bodies came closer than about 1e-4. The widest such pass was
1.1e-4, and the closest pass in a settled start was 7.8e-5.

The driver stops a start when a second try gets less than 8 steps further than the first, or when more
than 3 times the first number of bits is asked for. It then writes "restarted without end". This only
ever turns an answer into "undecided".

The loss is small so far. The proposal settles 1 of these 104 within 2,000 steps, 9 within 6,000, and 27
within 20,000. It grows with the budget: 115 of the 1,048 pass within 1e-4 in 2,000 steps, and 326 in
8,000 (rounded numbers).

## Is the certified answer ever wrong?

No such case was found. Three checks were made.

**The proposal.** It uses the method of Dormand and Prince, with steps and code of its own. It was
compared with each bound start after the same number of steps, give or take 8, as `fate` only looks
every 8 steps. The fate and the body that leaves agree in all 1,048. The moment differs in one:

- a = 57/80, b = 7/80. Both say body 0. The proposal says so after 4,784 steps, at time 60.13, and
  `fate` after 4,816, at 60.80. The proposal is at fault: with five settings of its error limit, it gives
  times between 60.13 and 60.89.

**A more precise method.** All 207 were followed again with 113-bit numbers and the method of Gragg,
Bulirsch, and Stoer, twice, with different steps. The two runs agree on the place of body 0 to 15 digits.
The energy drifts by less than 1e-22. In all 207 the same body is alone at the certified time. From then
on it gets away at least as fast as promised, followed for twice that time, and for 50 at least.

**Mirrors and turns.** For 12 settled and 4 undecided starts, the plane was mirrored in two ways. It was
also turned by the angle of a 3-4-5 triangle, moved, and the bodies renamed. All 48 runs give the same
verdict and the matching body. In 47 the number of steps is the same too. The other is a start that
restarts without end. It got stuck at step 1,489 instead of 1,481, as a turn changes the length that the
digits are counted from.

**Where rounded numbers do fail.** On the first 692 bound starts of the grid, in order of a, the
proposal was compared with 113-bit numbers (nothing certified here). It is the same for all 692 up to
6,000 steps. It differs for 6 after 8,000 steps, 35 after 12,000, and 105 after 20,000. So the budgets
of this study are too short to catch ordinary methods out. Beyond about 6,000 steps, a proof is worth
much more.

## What more steps would bring

This part proves nothing. A fast program with ordinary numbers used the step rule and the test of
`fate` on a finer grid, 100 by 100, for up to a million steps. On the 40 by 40 grid it agrees with `fate`
to within 2 starts at 2,000 steps: 147 against 145. The 2 are starts where `fate` restarts without end.

| Steps | 2,000 | 8,000 | 32,000 | 125,000 | 500,000 | 1,000,000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Undecided, of the 6,543 bound | 86.3% | 73.2% | 45.0% | 21.2% | 9.5% | 6.3% |

From 64,000 steps on, the share falls roughly as steps to the power -0.58: ten times the steps leave
about a quarter. Half of the bound starts need more than about 26,000 steps. That would take about
2,750 bits, and much more time than the runs here.

Against time instead of steps, the share falls more steeply the longer one waits:

| Time | 100 | 500 | 1,000 | 2,000 | 4,000 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Undecided, of the bound | 66.9% | 35.5% | 24.6% | 15.9% | 10.1% |
| Power since the column before | | -0.39 | -0.53 | -0.63 | -0.66 |

**This fits what is known.** Orlov, Rubinov, and Shevchenko
([2010](https://arxiv.org/abs/1004.2506)) followed 100,000 random starts of three equal masses for each
of six settings. The share still together falls as a power of time, and not as fast as radioactive decay.
Their power is between -0.42 and -0.71. Shevchenko had predicted -2/3 from theory, which is where the
last column is heading. The reason is that a body is often thrown on a very long loop, and comes back
much later. They count the time of breaking up in another way, and their starts are others, so only the
power can be compared.

So no fixed budget settles every start, and each further gain costs far more. The undecided share need not
go to zero either. The "figure eight" of three equal bodies is in this plane, and most motions very close
to it stay together (Simó, [2002](https://doi.org/10.1090/conm/292/04926)). Those can never be settled by
`fate`. Their share was not measured.

## Limits

- This is one flat plane of starts, with equal masses and no turning as a whole. Other starts may differ.
- A grid is a sample. It does not say anything about the starts between its points.
- Starts with a = 0 or b = 0 are left out on purpose, as their bodies are sure to collide.
- Rows above 2,000 steps depend on the proposal to pick what to run. They can miss starts.
- The table of undecided shares up to a million steps rests on rounded numbers that are wrong for single
  starts after some thousands of steps. It is only good for shares, and that is an assumption.
- The 113-bit program, the fast one, and the trial with `_COARSE = 64` were scratch work, and are not in
  this folder. The proposal, the certified runs, and the mirrors are in `map_fates.py`.

## The table, and how it was made

[`data/fates_of_equal_masses.csv`](../data/fates_of_equal_masses.csv) has one row for each start. It was
made with [`map_fates.py`](../map_fates.py) and `three_body_fates.chem.py` as of commit `69ba73b`:

```sh
nice -n 10 uv run python examples/three_bodies/map_fates.py run --grid 40 --steps 2000
nice -n 10 uv run python examples/three_bodies/map_fates.py deepen --steps 4000
nice -n 10 uv run python examples/three_bodies/map_fates.py deepen --steps 6000   # cut short
uv run python examples/three_bodies/map_fates.py control
uv run python examples/three_bodies/map_fates.py report
```

| Column | Meaning |
| --- | --- |
| `a`, `b` | the start, as exact fractions |
| `verdict`, `leaver` | the certified answer, and the number of the body thrown out |
| `steps`, `time` | when the fate became certain, or how far the motion was followed |
| `bits` | the digits of the last run of `fate`; for an endless start, of its first run |
| `speed` | a speed that the body keeps for ever, rounded down |
| `reason` | why there is no answer |
| `budget`, `seconds` | the steps allowed, and what the row cost, with the proposal |
| `guess_leaver`, `guess_steps`, `guess_time` | the proposal, which looks up to 20,000 steps ahead |
| `closest` | the shortest distance that the proposal saw, up to its own end |
