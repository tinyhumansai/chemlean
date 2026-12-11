"""A yes or a no for every exact start of three bodies, for a time T and a size d: the proof.

A part of the tree of yes-or-no questions. Its twin, `settled_by.chem.py`, is the program that
gives the answers. This file proves that they are always given, and are always true. It does
not `use` another program, since those take minutes to check. A small lemma is
restated here, and each docstring names the theorem that it joins to.

**The theorem.** Take any exact start of three bodies, in up to three directions, any strength G of
gravity, any time T > 0, and any distance d > 0 below all the distances at the start. Think of d
as the size of the bodies: nearer than d counts as hitting. A finite calculation, `settle`, gives
exactly one of these, and what it gives is true:

```text
A. Two bodies, named, come within d (1 + 1/100) of each other, at a time up to T.   (they hit)
B. One body, named, leaves for good, and the other two stay within a known size
   until they hit.                                                             (it is thrown out)
C. No two came within d from 0 to T, and at T each distance lies between two reported numbers.
                                                                          (still together at T)
```

**C says nothing after T.** It is not "stays together for ever". Never read it as that.
`c_says_nothing_after_T` is a start that gets C and whose bodies meet later.

**The calculation.** All of it is whole numbers and fractions. It follows the motion with the
faster solver, `three_body_ellipsoid`, and it has `b` bits to work with.

1. `V` is a number that no speed of a pair is above while all distances are at least d / 2. It
   comes from the energy of the start, G, the masses, and d alone (`speeds_are_bounded...`).
2. No step is longer than d / (400 V), or than what is left to T. This cap is what the solver does
   not have as it stands. Shortening a step keeps it safe, so the rest of its proof stands.
3. At each time that a step ends, the solver has a number `x` for each distance, and a bound `e`
   on how far the true distance is from it. If some `e` is above d / 400, the calculation starts
   again with twice the bits.
4. If some pair has x + e <= d (1 + 1/100), it reports A and stops.
5. Else, if the test of `leaves_sooner` says yes for a body on the bounds, it reports B and stops.
6. Else, if the time is T, it reports C, with x - e and x + e for each distance, and stops.
7. Else it takes the next step.

**The proof, in parts.**

1. `speeds_are_bounded_while_the_bodies_are_apart`: V, from the energy.
2. `one_of_the_two_answers_is_always_found`: after 3, one of the tests of 4 and 6 is always true,
   so the calculation never waits. `without_the_margin_a_tie_blocks_both` shows that this needs the
   margin: without it, there are numbers for which neither test can say yes, with any bits.
3. `a_short_step_cannot_reach_a_near_distance`: after a sample that passes 4, the distances stay
   above d until the next one. All three at once, as V holds only while all are above d / 2.
4. `few_steps_pass_any_time`: the steps are at least `h0` long, and `h0` depends on the start, G,
   and d alone, so at most T / h0 + 1 steps are needed.
5. `enough_bits_keep_every_error_below_any_margin`: some number of bits makes `e` as small as asked,
   for that many steps. So the restart in 3 happens finitely often.
6. `a_found_a_is_true`, `a_found_b_is_true`, `a_found_c_is_true`: each answer is right.
7. `every_start_is_settled`: all of it together.

**What waits for a textbook.** Two `sorry` of the theorem, each a fact from a textbook that the
prover has no words for. Neither is research. See `a_short_step_cannot_reach_a_near_distance` and
`a_motion_goes_on_while_it_stays_apart`. A third is in the example of `c_says_nothing_after_T`, and
the theorem does not need it. Run `chemlean --sorries` on this file to see them.

**Joins.** `joined`, `theorem.where`, and `show(..., using=[theorem])` check that theorems fit: the
same unknowns, the same units, what one needs is what another showed. Every join of this file, and
its status. "Checked" means that the prover refuses a wrong name, sign, unit, or order.

Checked, by `joined`, `.where`, or `using`:

1. `one_of_the_two...` (far) into `a_sample_that_says_no...`, by `.where` for x and e. Unit m.
2. That, for the three distances, into what the lasts of the step is given (r at the sample).
3. `the_pair_12_cannot_part_faster_than_this`, for the pairs 12, 13, and 23 (the names changed by
   `.where`), into `throughout` of the step: what it says is what the step assumes, with c and k
   as formulas of the masses. Units kg, m, s.
4. All three distances above d for every moment of a short step: one `lasts` for the three, so
   that V, which holds while all are above d / 2, is not assumed for the others.
5. `speeds_are_bounded...`: V from d / 2, from the lemma of 3. For the pair 12.
6. Part 5: `the_error_is_small...`, `..._sixth`, `the_distance_is_off...` in a row, by `using`.
7. `a_found_b_is_true`: the bounds of the code, the test on K, and the last theorem, in `joined`, in
   `tree_escapes_sooner.a_yes_of_leaves_sooner_lasts`, with the same unknowns.
8. `a_found_a_is_true` and `a_found_c_is_true` call `a_motion_goes_on_while_it_stays_apart`: the
   same theorem, so its `sorry` is passed on.

Left in words, with the reason:

9. The lemmas on arrows (squares of lengths, kinetic energy, r' by the chain rule) into the
   assumptions of 3: S is a sum of squares of velocity differences. Not a join of motions.
10. The energy law T = E + sum of k q into 3: `for_ever_after.the_energy_stays_the_same`, whose
    unknowns are private to that file, in three directions.
11. V is such that V^2 >= c (E + 2 (sum k) / d), and a step is at most d / (400 V). These are what
    `settled_by` does, and are assumed. A program is not a theorem.
12. The answer of 4 into `each` of `kept` in `a_found_c_is_true`: `repeats` takes `each` as given.
13. The steps that `few_steps_pass_any_time` and `grows` count, into `late` and the error:
    `joined` does not take what `repeats` showed.
14. A <= C c p / p^8, L, h >= h0 from `for_ever_time` (`no_step_is_shorter_than_a_floor`,
    `one_length_is_always_safe`, `enough_bits_outlast...`), `for_ever_rules`, and `for_ever_step`:
    another file, whose unknowns are local to a theorem or private, so `.where` cannot name them.
    Here d' = d / 2 and V' = 2 V, by hand.
15. The three facts under `throughout` of `tree_escapes_sooner.the_sooner_tests_last`, from
    `for_ever_after`: the same formulas are written in both files.
16. The parts into `every_start_is_settled`, and A, B, and C into the answers of `settled_by`.

**Open steps that the argument rests on.** In this file: `a_motion_goes_on_while_it_stays_apart`,
and the `sorry` in `c_says_nothing_after_T`, which the theorem does not need. In other files, and
used here only in words: `for_ever_after.a_motion_goes_on_from_each_state`,
`for_ever_time.a_motion_ends_only_in_a_collision`, `for_ever_rules.a_motion_is_a_power_series_...`
(under `the_program_follows_the_rules`), and in `settled_by`:
`the_motion_goes_on_until_two_bodies_meet` and `b_is_for_ever_as_the_test_says`. The first four
say the same fact. The last is item 7, which is now shown, in words.

**The program does one thing in another way.** `settled_by.chem.py` does not work out V. It bounds
each distance during a whole step, and halves the step until it can tell. So it needs no cap to be
right. That it ends is `a_short_step_is_always_told_apart`: once a step moves each distance by at
most d / 1000, it ends in A or is passed, and by 1 and 4 such a step is never shorter than a number
that depends on the start alone. The limit on halves and the bits both grow until that is reached.
It answers for T rounded down by less than 2^-64 of itself, and says so in `time`.
 **B** needs the state in up to three directions, as
`for_ever_after` does. Starts in four directions can get A and C here, and B is not shown for them.
"""

from chemlean import *

_sooner = use("tree_escapes_sooner")

_NEAR = exact("101/100")  # A: within d (1 + 1/100).
_FAR = exact("201/200")  # What is left of that after twice an error of at most d / 400.
_SLACK = exact("1/400")  # An error, and the most that a step may move a distance, in units of d.

# --- What the parts speak of. Every unknown has its unit, so a join that mixes them is refused. ---

_grav = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_total = _m1 + _m2 + _m3
_energy = unknown("E", "kg m^2 s^-2")  # The energy without that of the centre. It never changes.
_kin = unknown("T", "kg m^2 s^-2")  # The energy of motion about the centre.
_sq = [unknown(f"|v{i}|^2", "m^2 s^-2") for i in ("12", "13", "23")]  # Squares of relative speeds.
_p = [unknown(f"r{i}'", "m/s") for i in ("12", "13", "23")]  # How fast each distance changes.
_q = [unknown(f"1/r{i}", "m^-1") for i in ("12", "13", "23")]
_r = [unknown(f"r{i}", "m") for i in ("12", "13", "23")]
_k = [_grav * _m1 * _m2, _grav * _m1 * _m3, _grav * _m2 * _m3]  # What G m_i m_j is for each pair.
_d, _vmax, _h = unknown("d", "m", above=0), unknown("V", "m/s", above=0), unknown("h", "s", above=0)
_t = unknown("t", "s")
_r0 = [unknown(f"r{i} at the sample", "m", above=0) for i in ("12", "13", "23")]


def _pull(q):
    """The sum of G m_i m_j / r_j, for q the values of 1 / r."""
    return sum(k * x for k, x in zip(_k, q, strict=True))


def _gram(x, y, z, sxy, sxz, syz):
    """m_x (m_x + m_y) S_xz + m_y (m_x + m_y) S_yz - m_x m_y S_xy: |m_x (v_x - v_z) + ...|^2."""
    return x * (x + y) * sxz + y * (x + y) * syz - x * y * sxy


# --- 1. Speeds. ---


@theorem
def a_distance_changes_no_faster_than_the_speed():
    """(x.v)^2 <= |x|^2 |v|^2 for arrows with three parts: the gap is a sum of three squares.

    For the arrow x from one body to another and v the difference of their velocities. Then
    `a_rate_is_at_most_the_speed` takes it from there. Which arrows these are is joined by hand: x
    and v are the parts of the two, in the three directions that `for_ever_after` allows.
    """
    x = [unknown(f"x{c}", "m") for c in "xyz"]
    v = [unknown(f"v{c}", "m/s") for c in "xyz"]
    along = sum(a * b for a, b in zip(x, v, strict=True))
    flat = sum(a * a for a in x)
    speed = sum(a * a for a in v)
    cross = [x[i] * v[j] - x[j] * v[i] for i, j in ((0, 1), (0, 2), (1, 2))]
    return show(flat * speed - along**2 == sum(c**2 for c in cross), using=cross) and show(
        along**2 <= flat * speed, using=cross
    )


@theorem
def a_rate_is_at_most_the_speed():
    """If the distance r has r' |x| ... as the chain rule says, then r'^2 <= |v|^2.

    The chain rule for r = |x| gives r'^2 |x|^2 = (x.v)^2. With the lemma before, r'^2 |x|^2 is at
    most |x|^2 |v|^2, and |x|^2 is above 0. Here `along` is x.v, `flat` is |x|^2, and `speed` is
    |v|^2 of the lemma before: joined by hand, with the same formulas.
    """
    along, flat, speed = (
        unknown("x.v", "m^2/s"),
        unknown("|x|^2", "m^2", above=0),
        unknown("|v|^2", "m^2 s^-2"),
    )
    rate = unknown("r'", "m/s")
    with given(along**2 <= flat * speed, rate**2 * flat == along**2):
        return show(rate**2 <= speed, using=[flat * rate**2 <= flat * speed])


@theorem
def the_kinetic_energy_about_the_centre_is_a_sum_over_pairs():
    """2 M T = sum of m_i m_j |v_i - v_j|^2, for T = sum m_i |v_i|^2 / 2 - |sum m_i v_i|^2 / (2 M).

    This is what `for_ever_time.energy_bounds_the_speeds` uses ("T is the sum over pairs of
    m_i m_j |v_ij|^2 / (2 M)"), here for the three directions together.
    """
    m = [unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3)]
    w = [[unknown(f"v{i}{c}", "m/s") for c in "xyz"] for i in (1, 2, 3)]
    big = sum(m)
    mom = [sum(m[i] * w[i][c] for i in range(3)) for c in range(3)]
    kin = sum(m[i] * sum(x * x for x in w[i]) for i in range(3)) / 2
    kin = kin - sum(x * x for x in mom) / (2 * big)

    def sq(a, b):
        return sum((x - y) ** 2 for x, y in zip(a, b, strict=True))

    return show(
        2 * big * kin
        == m[0] * m[1] * sq(w[0], w[1])
        + m[0] * m[2] * sq(w[0], w[2])
        + m[1] * m[2] * sq(w[1], w[2])
    )


@theorem
def a_squared_length_is_not_below_zero():
    """m1 (m1 + m2) S13 + m2 (m1 + m2) S23 - m1 m2 S12 is |m1 (v1 - v3) + m2 (v2 - v3)|^2.

    This is `_gram` for the pair 1, 2 and the third body 3. The other two pairs are the same with
    the bodies renamed, as `a_short_step_cannot_reach_a_near_distance` does by `.where`.
    """
    m1, m2 = unknown("m1", "kg", above=0), unknown("m2", "kg", above=0)
    w = [[unknown(f"v{i}{c}", "m/s") for c in "xyz"] for i in (1, 2, 3)]

    def sq(a, b):
        return sum((x - y) ** 2 for x, y in zip(a, b, strict=True))

    arrow = [m1 * (a - c) + m2 * (b - c) for a, b, c in zip(w[0], w[1], w[2], strict=True)]
    gram = _gram(m1, m2, None, sq(w[0], w[1]), sq(w[0], w[2]), sq(w[1], w[2]))
    return show(gram == sum(a**2 for a in arrow)) and show(gram >= 0, using=arrow)


@theorem
def the_pair_12_cannot_part_faster_than_this():
    """r12'^2 <= 2 (m1 + m2) (E + sum of G m_i m_j / r_ij) / (m1 m2), whatever the distances are.

    Given at each moment, and joined to the lemmas before by the same formulas (by hand):

    - `T = E + sum of k / r`: the energy stays, as `for_ever_after.the_energy_stays_the_same`,
    - `2 M T = sum of m_i m_j S_ij` and the `_gram` fact: the two lemmas before, with S_ij the
      square of the difference of the velocities,
    - `r'^2 <= S`: `a_rate_is_at_most_the_speed`.

    Then (m1 + m2) 2 M T minus m1 m2 M S12 is m3 times the `_gram` fact, so m1 m2 S12 is at most
    2 (m1 + m2) T. Pairs 13 and 23 are this with the names changed, in `.where`.
    """
    pair = _m1 + _m2
    with given(
        _kin == _energy + _pull(_q),
        2 * _total * _kin == _m1 * _m2 * _sq[0] + _m1 * _m3 * _sq[1] + _m2 * _m3 * _sq[2],
        _gram(_m1, _m2, _m3, _sq[0], _sq[1], _sq[2]) >= 0,
        _p[0] ** 2 <= _sq[0],
    ):
        return show(
            _p[0] ** 2 <= 2 * pair / (_m1 * _m2) * (_energy + _pull(_q)),
            using=[
                _m1 * _m2 * _sq[0] <= 2 * pair * _kin,
                _m1 * _m2 * _p[0] ** 2 <= _m1 * _m2 * _sq[0],
            ],
        )


# The same theorem for the pairs 1, 3 and 2, 3: the bodies are renamed, and nothing else.
_AS_13 = [
    (_m2, _m3), (_m3, _m2), (_sq[0], _sq[1]), (_sq[1], _sq[0]),
    (_p[0], _p[1]), (_q[0], _q[1]), (_q[1], _q[0]),
]  # fmt: skip
_AS_23 = [
    (_m1, _m2), (_m2, _m3), (_m3, _m1), (_sq[0], _sq[2]), (_sq[1], _sq[0]), (_sq[2], _sq[1]),
    (_p[0], _p[2]), (_q[0], _q[2]), (_q[1], _q[0]), (_q[2], _q[1]),
]  # fmt: skip


_SPEEDS_EXAMPLE = [
    _grav == quantity("1 m^3 kg^-1 s^-2"),
    *(m == quantity("1 kg") for m in (_m1, _m2, _m3)),
    _energy == quantity("0 kg m^2 s^-2"),
    _kin == exact("3/2") * quantity("1 kg m^2 s^-2"),
    *(x == quantity("3 m^2 s^-2") for x in _sq),
    *(x == quantity("0 m/s") for x in _p),
    *(x == exact("1/2") * quantity("1 m^-1") for x in _q),
    *(x == quantity("2 m") for x in _r),
    _d == quantity("1 m"),
    _vmax == quantity("10 m/s"),
]


@theorem
def speeds_are_bounded_while_the_bodies_are_apart():
    """If all distances are at least d / 2, no pair has a speed above V, from the energy alone.

    V is any number with V^2 at least 2 (m1 + m2) (E + 2 (sum of k) / d) / (m1 m2), for each pair,
    which is its meaning. Each k / r is at most 2 k / d, as 1 / r is at most 2 / d. This is for
    the pair 1, 2: `a_short_step_cannot_reach_a_near_distance` has the other two, and puts it to
    use. The speed with which a distance changes is at most the speed of its pair.

    Joins to `for_ever_time.energy_bounds_the_speeds`, which has d for d / 2 and the same steps.
    """
    pair = _m1 + _m2
    with given(
        *(x >= _d / 2 for x in _r),
        *(x > 0 for x in _q),
        *(qi * ri == 1 for qi, ri in zip(_q, _r, strict=True)),
        _kin == _energy + _pull(_q),
        2 * _total * _kin == _m1 * _m2 * _sq[0] + _m1 * _m3 * _sq[1] + _m2 * _m3 * _sq[2],
        _gram(_m1, _m2, _m3, _sq[0], _sq[1], _sq[2]) >= 0,
        _p[0] ** 2 <= _sq[0],
        _vmax**2 >= 2 * pair / (_m1 * _m2) * (_energy + 2 * sum(_k) / _d),
        example=_SPEEDS_EXAMPLE,
    ):
        return show(
            _p[0] ** 2 <= _vmax**2,
            using=[
                the_pair_12_cannot_part_faster_than_this,
                *(k * qi <= 2 * k / _d for k, qi in zip(_k, _q, strict=True)),
            ],
        )


# --- 2. The margin, and the tie that it prevents. ---

_x, _e = unknown("x", "m"), unknown("e", "m", above=0)
_xa, _ea, _ra = unknown("x", "m"), unknown("e", "m", above=0), unknown("r", "m")


@theorem
def one_of_the_two_answers_is_always_found():
    """For every number x and every e up to d / 400, A is said, or the distance is far from d.

    `x` is the number that the solver has for a distance, and `e` its bound: the true distance r is
    in x - e <= r <= x + e. The test of A is x + e <= d (1 + 1/100). If it is no, then
    x + e > 1.01 d, so x - e > 1.01 d - 2 e >= 1.005 d. So *some* test has said yes at each sample,
    and the calculation never waits. The rest of the proof uses the second, "far", as it is: by
    `a_sample_that_says_no_has_every_distance_far`, which uses it by `.where`.
    """
    with given(_e <= _SLACK * _d, _x + _e > _NEAR * _d):
        far = show(_x - _e > _FAR * _d)
    with given(_e <= _SLACK * _d, _x - _e <= _FAR * _d):
        near = show(_x + _e <= _NEAR * _d)
    return far and near


@theorem
def a_sample_that_says_no_has_every_distance_far():
    """If A is not said at a sample, the true distance there is above d (1 + 1/200).

    The true distance r is at least x - e, and `one_of_the_two_answers_is_always_found` gives
    x - e > 1.005 d. Here it is used with the x and e of this distance, which is checked.
    """
    case = [
        _xa == quantity("2 m"),
        _ea == exact("1/1000") * quantity("1 m"),
        _ra == quantity("2 m"),
        _d == quantity("1 m"),
    ]
    with given(_ea <= _SLACK * _d, _xa + _ea > _NEAR * _d, _ra >= _xa - _ea, example=case):
        return show(
            _ra > _FAR * _d,
            using=[one_of_the_two_answers_is_always_found.where([(_x, _xa), (_e, _ea)])],
        )


@theorem
def without_the_margin_a_tie_blocks_both():
    """Without it, x = d is a number for which neither test can say yes, for any e above 0.

    The tests would be "x + e <= d" and "x - e > d". The claim that one of them always holds is
    refused by the prover. Here are numbers that make both fail, for e = d / 10^k, whatever k is:
    x - e is below d, and x + e is above it. A start whose nearest approach is exactly d, with
    no nearer one, has such a distance at the samples around it, for any number of bits. A margin
    of 1/100 is more than twice the largest error, so each x has an answer.
    """
    x, e, gap = unknown("x"), unknown("e", above=0), unknown("d", above=0)
    refused = False
    try:
        with given(e <= _SLACK * gap, x + e > gap):
            show(x - e > gap)
    except ChemError as error:
        refused = "does not hold in every case" in str(error)
    k = unknown("10^k", above=1)
    with given(k >= 1):
        witness = show(gap - gap / k < gap) and show(gap + gap / k > gap)
    return refused and witness


@theorem
def a_short_step_is_always_told_apart():
    """The rule of the program: after a short step it says A, or that no distance was within d.

    At the end of the step a distance is known to be from `low` to `high`, with high - low at most
    d / 200, or more bits are asked for. If high <= 1.01 d, that is A. If not, low is above 1.005 d.
    In the step the true distance is at least low less what it moved. The program knows it up to a
    factor of 255/256, less what it cut. If the move and the cut are d / 1000 together, its bound
    is at least d, so the step is passed.
    """
    size, low, high = unknown("d", above=0), unknown("low"), unknown("high")
    lost = unknown("moved and cut")
    with given(high - low <= size / 200, high > _NEAR * size, lost <= size / 1000):
        return show(exact("255/256") * (low - lost) >= size)


# --- 3. A short step does not reach d. ---

_cc = [unknown(f"c{i}", "kg^-1", above=0) for i in range(3)]  # 2 (m_i + m_j) / (m_i m_j).
_aa = [unknown(f"k{i}", "kg m^3 s^-2", above=0) for i in range(3)]  # G m_i m_j.
_u = [unknown(f"(1/r{i})'", "m^-1 s^-1") for i in ("12", "13", "23")]
_kd = unknown("T'", "kg m^2 s^-3")
_sd = [unknown(f"|v{i}|^2'", "m^2 s^-3") for i in ("12", "13", "23")]
_xs = [unknown(f"x{i}", "m") for i in ("12", "13", "23")]
_es = [unknown(f"e{i}", "m", above=0) for i in ("12", "13", "23")]
_start = [
    _d == quantity("1 m"),
    _vmax == quantity("10 m/s"),
    _h == exact("1/4000") * quantity("1 s"),
    _energy == quantity("0 kg m^2 s^-2"),
    _t == quantity("0 s"),
    *(x == quantity("1 kg m^3 s^-2") for x in _aa),
    *(x == quantity("1 kg^-1") for x in _cc),
    *(x == quantity("2 m") for x in _r0),
    *(x == quantity("2 m") for x in _r),
    *(x == quantity("0 m/s") for x in _p),
    *(x == exact("1/2") * quantity("1 m^-1") for x in _q),
    *(x == quantity("0 m^-1 s^-1") for x in _u),
]


@theorem
def no_distance_reaches_d_in_a_short_step():
    """While a step is short, all three distances stay above d, if they were above 1.005 d.

    The three distances r, with the rates p. `q` is 1 / r, and t the time in the step, up to h.
    For each pair, p^2 is at most c (E + sum of k q), with c = 2 (m_i + m_j) / (m_i m_j) and k the
    G m_i m_j of each pair. That holds at every moment, for every distance, whatever they are:
    `the_pair_12_cannot_part_faster_than_this`. It is what `throughout` says here, and
    `a_short_step_cannot_reach_a_near_distance` shows it from there.

    *Why the three at once.* The speed V that bounds p is for distances of at least d / 2. It is
    not so at every moment of every motion. Here `always` says that all three are above d. While
    they are, each q is at most 1 / d, so p^2 is at most V^2, so p >= -V, and no distance falls by
    more than V t. At the moment that one of them would only just be above d, all are above d / 2,
    so there is no first moment at which one fails. A rule for one distance alone, "p >= -V at
    every moment", would take for true what holds only while the others stay away.

    At the start r = r at the sample and t = 0. V is a number with V^2 >= c (E + 2 (sum of k) / d),
    for each pair, and the step is short: h V <= d / 400.
    """
    with given(
        *(x > _FAR * _d for x in _r0),
        _h * _vmax <= _SLACK * _d,
        *(_vmax**2 >= cc * (_energy + 2 * sum(_aa) / _d) for cc in _cc),
        example=_start,
    ):
        return lasts(
            [*zip(_r, _p, strict=True), *zip(_q, _u, strict=True), (_t, exact(1))],
            always=[*(x > _d for x in _r)],
            never_falls=[
                _t >= 0,
                *(ri - r0 + _vmax * _t >= 0 for ri, r0 in zip(_r, _r0, strict=True)),
            ],
            throughout=[
                _t <= _h,
                *(x > 0 for x in _r),
                *(x > 0 for x in _q),
                *(qi * ri == 1 for qi, ri in zip(_q, _r, strict=True)),
                *(
                    pi**2 <= cc * (_energy + sum(a * x for a, x in zip(_aa, _q, strict=True)))
                    for cc, pi in zip(_cc, _p, strict=True)
                ),
            ],
            using=[
                _vmax * _t <= _vmax * _h,
                *(_vmax**2 >= pi**2 for pi in _p),
                *(pi + _vmax >= 0 for pi in _p),
                *(qi * _d <= 1 for qi in _q),
            ],
            example=_start,
        )


_BOTH = [
    (_cc[i], 2 * (a + b) / (a * b)) for i, (a, b) in enumerate(((_m1, _m2), (_m1, _m3), (_m2, _m3)))
]
_BOTH += [(_aa[i], _k[i]) for i in range(3)]
_EXAMPLE = [
    _grav == quantity("1 m^3 kg^-1 s^-2"),
    *(m == quantity("1 kg") for m in (_m1, _m2, _m3)),
    _energy == quantity("0 kg m^2 s^-2"),
    _kin == exact("3/2") * quantity("1 kg m^2 s^-2"),
    *(x == quantity("3 m^2 s^-2") for x in _sq),
    *(x == quantity("0 m/s") for x in _p),
    *(x == exact("1/2") * quantity("1 m^-1") for x in _q),
    *(x == quantity("2 m") for x in _r),
    *(x == quantity("0 m^-1 s^-1") for x in _u),
    _t == quantity("0 s"),
    _d == quantity("1 m"),
    _vmax == quantity("10 m/s"),
    _h == exact("1/4000") * quantity("1 s"),
    *(x == quantity("2 m") for x in _r0),
    *(x == quantity("2 m") for x in _xs),
    *(x == exact("1/1000") * quantity("1 m") for x in _es),
    _kd == quantity("0 kg m^2 s^-3"),
    *(x == quantity("0 m^2 s^-3") for x in _sd),
]


@theorem
def a_short_step_cannot_reach_a_near_distance():
    """If A is not said at a sample, no distance gets to d before the next one, in a short step.

    Let r be a true distance a time t after the sample, up to h. At the sample all three are above
    1.005 d, by `a_sample_that_says_no_has_every_distance_far`, and V h is at most d / 400. So each
    is at least r0 - V t > 1.0025 d, and above d.

    **The join is checked.** `joined` goes through, in order:

    1. the lemma for the pair 1, 2, and the same with the bodies renamed for 1, 3 and 2, 3. What
       they say, r'^2 <= c (E + sum of k q), is what `no_distance_reaches_d_in_a_short_step` takes
       for every moment, with c and k put in as formulas of the masses. A mistake in a name, a
       sign, or the renaming is refused.
    2. the same for what a sample gives: r at the sample above 1.005 d, from x, e, and r >= x - e.
    3. `no_distance_reaches_d_in_a_short_step`, whose answer is that all three stay above d.

    **What is assumed, and listed by `--evidence`:** at the start, that r is r at the sample and
    t = 0. At every moment of the step: `t <= h`, the distances are above 0 and `q r = 1`, the
    energy law `T = E + sum of k q`, the kinetic one `2 M T = sum of m_i m_j S_ij`, that each
    `_gram` is not below 0, and that `r'^2 <= S`. The lemmas of part 1 prove the last three for
    arrows with three parts. The energy law is `for_ever_after.the_energy_stays_the_same`.
    About numbers that do not change: what the sample says (x, e, and A not said), `V^2 >= c (E +
    2 (sum of k) / d)` for each pair, which is what V means, and `h V <= d / 400`, the cap.
    """
    return joined(
        [
            the_pair_12_cannot_part_faster_than_this,
            the_pair_12_cannot_part_faster_than_this.where(_AS_13),
            the_pair_12_cannot_part_faster_than_this.where(_AS_23),
            *(
                a_sample_that_says_no_has_every_distance_far.where([(_ra, r0), (_xa, x), (_ea, e)])
                for r0, x, e in zip(_r0, _xs, _es, strict=True)
            ),
            no_distance_reaches_d_in_a_short_step.where(_BOTH),
        ],
        [
            *zip(_r, _p, strict=True),
            *zip(_q, _u, strict=True),
            (_t, exact(1)),
            (_kin, _kd),
            *zip(_sq, _sd, strict=True),
        ],
        always=[x > _d for x in _r],
        start=[
            *(x > _d for x in _r),
            _t >= 0,
            *(ri - r0 + _vmax * _t >= 0 for ri, r0 in zip(_r, _r0, strict=True)),
        ],
        throughout=[
            _t <= _h,
            *(x > 0 for x in _r),
            *(x > 0 for x in _q),
            *(qi * ri == 1 for qi, ri in zip(_q, _r, strict=True)),
            _kin == _energy + _pull(_q),
            2 * _total * _kin == _m1 * _m2 * _sq[0] + _m1 * _m3 * _sq[1] + _m2 * _m3 * _sq[2],
            _gram(_m1, _m2, _m3, _sq[0], _sq[1], _sq[2]) >= 0,
            _gram(_m1, _m3, _m2, _sq[1], _sq[0], _sq[2]) >= 0,
            _gram(_m2, _m3, _m1, _sq[2], _sq[0], _sq[1]) >= 0,
            *(pi**2 <= si for pi, si in zip(_p, _sq, strict=True)),
            *(e <= _SLACK * _d for e in _es),
            *(x + e > _NEAR * _d for x, e in zip(_xs, _es, strict=True)),
            *(r0 >= x - e for r0, x, e in zip(_r0, _xs, _es, strict=True)),
            _h * _vmax <= _SLACK * _d,
            *(_vmax**2 >= x[1] * (_energy + 2 * sum(_k) / _d) for x in _BOTH[:3]),
        ],
        example=_EXAMPLE,
    )


# --- 4. Few steps. ---


@theorem
def few_steps_pass_any_time():
    """Steps of at least h0 pass T in at most T / h0 + 1 of them. h0 needs the start, G, and d only.

    Joins to `for_ever_time.one_length_is_always_safe`, `no_step_is_shorter_than_a_floor`, and
    `enough_steps_pass_any_time`. A length s is safe if s V' <= d' / 256 and s^2 M <= d'^3 / 4096.
    Here d' = d / 2 and V' = 2 V, the floor and the ceiling that the solver is given, as its run is
    off from the true motion by at most d / 2 and V. By `no_step_is_shorter_than_a_floor`, no step
    is below s / 4 unless it is the first guess, which is a number of the start, or the last,
    which stops at T. A cap of c0 = d / (400 V) can only make a step of c0. So `h0` is the least of
    s / 4, the first guess, and c0. Each is above 0, as d, V, and M are.

    **In words.** `covered` is `repeats`, and `joined` does not take it: that the steps of one
    sum are the steps of the next. Its `each=[h >= least]` is the lower bound of a step, which is
    what the sentence about `no_step_is_shorter_than_a_floor` says, and `late` takes the result of
    `covered` as given. Both are the joins of the table at the top.
    """
    safe, cap, first = unknown("s", above=0), unknown("c0", above=0), unknown("first", above=0)
    least = unknown("h0", above=0)
    passed, steps, h = unknown("passed"), unknown("n"), unknown("h now")
    goal = unknown("T")
    strength, gap, fast = unknown("M", above=0), unknown("d", above=0), unknown("V", above=0)
    with given(cap * fast == _SLACK * gap):
        capped = show(cap > 0)
    with given(
        least <= safe / 4, least <= cap, least <= first, h >= safe / 4, safe * strength > 0, gap > 0
    ):
        first_case = show(h >= least)
    covered = repeats(
        [(passed, passed + h), (steps, steps + 1)],
        start=[(passed, 0), (steps, 0)],
        keeps=[passed >= steps * least],
        new=[h],
        each=[h >= least],
    )
    with given(passed >= steps * least, steps >= goal / least):
        late = show(passed >= goal, using=[steps * least >= goal])
    return capped and first_case and covered and late


# --- 5. Enough bits. ---

_c, _part = unknown("c", above=0), unknown("p", above=0)
_size, _run, _margin, _scale = (unknown(n, above=0) for n in ("C", "G", "m", "L"))
_error, _off = unknown("error"), unknown("how far a distance is off")


@theorem
def the_error_is_small_for_c_times_p():
    """C G c p <= p^2, if p >= c^2, C G <= c, and c >= 1."""
    with given(_part >= _c**2, _size * _run <= _c, _c >= 1):
        return show(
            _size * _run * _c * _part <= _part**2,
            using=[_size * _run * _c <= _c**2, _size * _run * _c <= _part],
        )


@theorem
def the_error_is_at_most_one_over_p_to_the_sixth():
    """C c p / p^8 G <= 1 / p^6, with the same givens, which `the_error_is_small...` needs."""
    with given(_part >= _c**2, _size * _run <= _c, _c >= 1):
        return show(
            _size * _c * _part / _part**8 * _run <= 1 / _part**6,
            using=[the_error_is_small_for_c_times_p, _part >= 1],
        )


@theorem
def the_distance_is_off_by_at_most_m():
    """If the error is at most C c p G / p^8 and a distance is off by at most L times it, then m.

    From c >= C G the error is at most 1 / p^6 (the theorem before, used here). Then
    L / p^6 <= L / c <= m for c >= L / m.
    """
    with given(
        _part >= _c**2,
        _size * _run <= _c,
        _c >= 1,
        _c * _margin >= _scale,
        _error <= _size * _c * _part / _part**8 * _run,
        _off <= _scale * _error,
    ):
        return show(
            _off <= _margin,
            using=[
                the_error_is_at_most_one_over_p_to_the_sixth,
                _part >= 1,
                _part**6 >= _part,
                _margin * _part >= _margin * _c,
                _margin * _part**6 >= _margin * _part,
                _margin * _part**6 >= _scale,
                _scale / _part**6 <= _margin,
                _scale * _error <= _scale / _part**6,
            ],
        )


@theorem
def enough_bits_keep_every_error_below_any_margin():
    """With b bits, n steps, and any margin m above 0, `e` is at most m, if b is great enough.

    Joins to `for_ever_time.enough_bits_outlast_any_number_of_steps` (C, G, c, p are the same),
    `an_error_grows_by_a_factor_a_step`, and `for_ever_rules.errors_vanish_over_many_steps`. A step
    makes at most B (error + A) of the error, with B = 2^26 whatever the step. So n steps make at
    most A (2 B)^n = A G, as `an_error_grows...` shows below. And A, what a step adds, is at most
    C c p / p^8 for c = b / 8 and p = 2^c. Then G depends on n, so on T, d, and the start, and not
    on the bits. The distance is off by at most L times the error, with L from the masses alone
    (`for_ever_step.the_plain_length_is_close_to_the_mass_norm`).

    **Checked:** from c >= C G, with p >= c^2, the error is at most 1 / p^6, and a distance is off
    by at most m for c >= L / m: `the_distance_is_off_by_at_most_m` uses the theorems before it, so
    its givens are what the first one needs, and no more.

    **In words:** that `grows` and `outgrows`, which are `repeats`, give the givens of those. The
    first gives error <= A G, which is the given about `_error` there. The second gives p >= c^2.
    That the A of `grows` is at most C c p / p^8 is a fact of `for_ever_time` and `for_ever_rules`.
    """
    error, growth, more = unknown("error"), unknown("(2 B)^n"), unknown("error next")
    factor, added = unknown("B"), unknown("A", above=0)
    with given(factor >= 1):
        grows = repeats(
            [(error, more), (growth, growth * 2 * factor)],
            start=[(error, added), (growth, 1)],
            keeps=[growth >= 1, error <= added * growth],
            new=[more],
            each=[more <= factor * (error + added)],
            using=[
                added * growth >= added,
                factor * (error + added) <= factor * 2 * added * growth,
                factor * growth >= growth,
            ],
        )
    b, power = unknown("c"), unknown("2^c")
    outgrows = repeats(
        [(b, b + 1), (power, 2 * power)],
        start=[(b, 4), (power, 16)],
        keeps=[b >= 4, power >= b**2],
        using=[b**2 >= 4 * b],
    )
    return grows and outgrows and the_distance_is_off_by_at_most_m()


# --- 6. Each answer is true. ---


@theorem
def a_motion_goes_on_while_it_stays_apart():
    """The true motion exists as long as no two bodies meet, so each time below is one of a motion.

    Joins to `for_ever_after.a_motion_goes_on_from_each_state` and
    `only_a_collision_can_end_the_motion`, which are the same fact. It is also the sorry of
    `settled_by.the_motion_goes_on_until_two_bodies_meet` and the first of
    `for_ever_time.a_motion_ends_only_in_a_collision`. Four copies, one fact.
    """
    return sorry(
        "textbook, the extension theorem for equations x' = f(x) with f smooth on an open set: a "
        "solution that stays inside a closed and bounded part of that set goes on past its end. "
        "Here the set is that of three places no two the same, and the part is that of distances "
        "of at least d / 2, with speeds at most V by `speeds_are_bounded...`"
    )


@theorem
def a_found_a_is_true():
    """If the calculation reports A for a pair, those two came within d (1 + 1/100) before T.

    The true distance r is at most x + e, and the test says that x + e <= d (1 + 1/100). The time
    is that of a sample, which is at most T, as the last step stops at T. Before it all distances
    were above d, by `a_found_c_is_true`, so the motion went on until then.
    """
    tru, hat, err, gap = unknown("r"), unknown("x"), unknown("e", above=0), unknown("d", above=0)
    with given(tru <= hat + err, hat + err <= _NEAR * gap):
        return show(tru <= _NEAR * gap) and a_motion_goes_on_while_it_stays_apart()


_LOW, _LOW_STEP, _LOW_NEXT = unknown("least so far"), unknown("least in the step"), unknown("next")
_SIZE = unknown("d", above=0)


@theorem
def a_found_c_is_true():
    """If the calculation reports C, no two came within d from 0 to T, and each r is in its bounds.

    The first part is by induction on the steps. The least distance up to the time of a sample is
    above d, and a step that follows a sample that did not say A has its least above d, by
    `a_short_step_cannot_reach_a_near_distance`. The least up to its end is the smaller of the
    two, which is one of them: so the two cases of `kept` are all that there are. The second part
    is `x - e <= r <= x + e` at T, as the last step ends at T. It says nothing at any time after T.

    **In words:** `each` of `kept` takes `least in the step > d` for every step, which is the
    answer of the theorem named above. `repeats` cannot be joined to a `joined` one.
    """
    cases = (
        [_LOW_NEXT == _LOW, _LOW_STEP > _SIZE],
        [_LOW_NEXT == _LOW_STEP, _LOW_STEP > _SIZE],
    )
    kept = all(
        repeats(
            [(_LOW, _LOW_NEXT)],
            start=[(_LOW, _SIZE + 1)],
            keeps=[_LOW > _SIZE],
            new=[_LOW_NEXT, _LOW_STEP],
            each=case,
        )
        for case in cases
    )
    tru, hat, err = unknown("r"), unknown("x"), unknown("e", above=0)
    with given(tru >= hat - err, tru <= hat + err):
        inside = show(tru - (hat - err) >= 0) and show(hat + err - tru >= 0)
    return (
        kept
        and inside
        and a_short_step_cannot_reach_a_near_distance()
        and a_motion_goes_on_while_it_stays_apart()
    )


@theorem
def a_found_b_is_true():
    """If the calculation reports B for a body, then it leaves for good, until the other two hit.

    This is `tree_escapes_sooner.a_yes_of_leaves_sooner_lasts`, which is called here and not
    copied, so the same R', R - A, w, A, n, and E are meant in both. In it, `joined` checks that
    the bounds of the code give, for the truth, 6a, 6b, and 6c at the moment of the sample, and that
    `the_sooner_tests_last` then holds. So r < A < R and R' > 0 at every later moment, and
    R'^2 - 2 G M / (R - A) stays at least w^2. So R' > w > 0 for ever, and the other two stay
    inside A, while they do not collide.

    **In words** (see the list at the top): that the three facts under `throughout` hold at every
    moment, which `for_ever_after` shows for three bodies in space, and that `leaves_sooner`, as it
    is called, gets bounds that hold the true state, which is `for_ever_step.follow`. For
    `leaves_sooner`, which needs a speed of the leaver, B has to mean: it leaves faster than w.
    """
    return _sooner.a_yes_of_leaves_sooner_lasts()


# --- 7. All of it. ---


@theorem
def exactly_one_answer_is_given():
    """Each sample ends in one report, or in a step. After n samples a report has been made.

    At a sample, the calculation checks A, then B, then whether the time is T. It stops at the first
    that is yes, so at most one report is made. Part 2 says that it is never stuck at A, and a
    sample that is not A has all distances far. Part 4 says that the time is T after n steps, with
    n = T / h0 + 1 at the most, and the last step stops at T, so C is reported then if neither
    A nor B was. Part 5 says that no restart goes on for ever.
    """
    return (
        one_of_the_two_answers_is_always_found()
        and few_steps_pass_any_time()
        and enough_bits_keep_every_error_below_any_margin()
    )


@theorem
def every_start_is_settled():
    """For every exact start, T > 0, and d below the distances at the start: A, B, or C, and true.

    All the parts, in the order of the calculation. What is not shown is in the `sorry` of
    `a_motion_goes_on_while_it_stays_apart`, and of those that it names.

    **This is `and`, and it joins nothing by itself.** Each part is checked to be true, and the
    parts are checked to fit where the table at the top says that they are. What it leaves in
    words is there as well: above all that the calculation of `settled_by` does what the steps 1
    to 7 say, and that A, B, and C are reported for the T, d, and start that the parts speak of.
    """
    return (
        speeds_are_bounded_while_the_bodies_are_apart()
        and exactly_one_answer_is_given()
        and without_the_margin_a_tie_blocks_both()
        and a_short_step_is_always_told_apart()
        and a_found_a_is_true()
        and a_found_b_is_true()
        and a_found_c_is_true()
    )


# --- 8. What is not claimed. ---


@theorem
def c_says_nothing_after_T():
    """A start that gets C at a time T, and has two bodies meet later. So C is not "stays together".

    Three bodies of mass 1, G = 1, at rest on a line at -10, 0, and 10. Take d = 5 and T = 1. The
    energy is E = -(1/10 + 1/10 + 1/20) = -1/4. By `speeds_are_bounded...`, no speed of a pair is
    above V while all distances are at least d / 2, where V^2 = 2 (m1 + m2) (E + 2 (sum of k) / d)
    / (m1 m2) = 4 (-1/4 + 2 x 3 / 5) = 19/5, which is below 7, so V is below 3. So by
    part 3 no distance changes by over 3 in a time 1, and all stay above d from 0 to 1, as the
    nearest is 10. The calculation gives C at T = 1. And three on a line at rest, with
    E below 0, have two collide, by `for_ever_cases.on_a_line_with_energy_below_zero_they_collide`.
    """
    mass, strength = exact(1), exact(1)
    ks = [strength * mass * mass] * 3
    energy = -(ks[0] / 10 + ks[1] / 10 + ks[2] / 20)
    floor, time = exact(5), exact(1)
    top = 2 * (mass + mass) * (energy + 2 * sum(ks) / floor) / (mass * mass)
    return (
        energy == exact("-1/4")
        and top < 7
        and 3 * time < 10 - floor
        and speeds_are_bounded_while_the_bodies_are_apart()
        and sorry(
            "textbook, as `for_ever_cases.on_a_line_with_energy_below_zero_they_collide`: "
            "three bodies at rest on a line, with E below 0, have two of them collide"
        )
    )
