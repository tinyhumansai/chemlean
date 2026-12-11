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
   above d until the next one.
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

**Joined by hand,** because the prover cannot read programs: that the formulas here are what the
solver computes, as in `for_ever_time` and `for_ever_step`; that `x`, `e`, V, and the steps are in
the units of those files; and that the names of one theorem stand for the same numbers in the next.
That `three_body_ellipsoid` with a cap on its steps and a stop at T is the run that those files
speak of was checked by reading.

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

_NEAR = exact("101/100")  # A: within d (1 + 1/100).
_FAR = exact("201/200")  # What is left of that after twice an error of at most d / 400.
_SLACK = exact("1/400")  # An error, and the most that a step may move a distance, in units of d.

# --- 1. Speeds. ---


@theorem
def speeds_are_bounded_while_the_bodies_are_apart():
    """If all distances are at least d / 2, no pair has a speed above V, from the energy alone.

    Joins to `for_ever_time.energy_bounds_the_speeds`, which has the same steps with d for d / 2.
    The kinetic energy T, about the centre, is E plus the sum of k / r, for k = G m_i m_j. Each
    k / r is at most 2 k / d. And 2 M T is the sum of m_i m_j |v_ij|^2, from which
    m1 m2 |v12|^2 <= 2 (m1 + m2) T. So |v12|^2 <= V^2,
    for V^2 = 2 (m1 + m2) (E + 2 (sum of k) / d) / (m1 m2).
    The other pairs are the same, with the bodies renamed. The speed with which a distance changes
    is at most the speed of its pair, as (x.v)^2 <= |x|^2 |v|^2.
    """
    pull, far = unknown("k", above=0), unknown("r")
    least = unknown("d", above=0)
    with given(far >= least / 2):
        near = show(pull / far <= 2 * pull / least)
    motion, total = unknown("T"), unknown("E")
    now = [unknown(f"k{i} / r{i}") for i in (12, 13, 23)]
    most = [unknown(f"2 k{i} / d") for i in (12, 13, 23)]
    with given(*(x <= y for x, y in zip(now, most, strict=True)), motion == total + sum(now)):
        stored = show(motion <= total + sum(most))
    m1, m2, m3 = (unknown(f"m{i}", above=0) for i in (1, 2, 3))
    u, w = unknown("v12"), unknown("v13")
    double = m1 * m2 * u**2 + m1 * m3 * w**2 + m2 * m3 * (w - u) ** 2  # This is 2 M T.
    side = unknown("(m1 + m2) v13 - m2 v12")
    room = (m1 + m2) * double - m1 * m2 * (m1 + m2 + m3) * u**2
    fast = show(room == m3 * ((m1 + m2) * w - m2 * u) ** 2) and show(m3 * side**2 >= 0)
    big, kin, bound = unknown("M", above=0), unknown("T"), unknown("Tmax")
    sq, cap = unknown("|v12|^2"), unknown("V^2")
    with given(m1 * m2 * big * sq <= (m1 + m2) * 2 * big * kin):
        one = show(
            m1 * m2 * sq <= 2 * (m1 + m2) * kin,
            using=[big * (m1 * m2 * sq) <= big * (2 * (m1 + m2) * kin)],
        )
    with given(
        m1 * m2 * sq <= 2 * (m1 + m2) * kin, kin <= bound, cap * m1 * m2 >= 2 * (m1 + m2) * bound
    ):
        lid = show(sq * (m1 * m2) <= cap * (m1 * m2), using=[(m1 + m2) * kin <= (m1 + m2) * bound])
    with given(sq * (m1 * m2) <= cap * (m1 * m2)):
        under = show(sq <= cap)
    along, flat, speed = unknown("x.v"), unknown("|x|^2", above=0), unknown("|v|^2")
    rate = unknown("r'")
    with given(along**2 <= flat * speed, rate**2 * flat == along**2):
        turn = show(rate**2 <= speed, using=[flat * rate**2 <= flat * speed])
    return near and stored and fast and one and lid and under and turn


# --- 2. The margin, and the tie that it prevents. ---

_x, _e, _d = unknown("x"), unknown("e", above=0), unknown("d", above=0)


@theorem
def one_of_the_two_answers_is_always_found():
    """For every number x and every e up to d / 400, A is said, or the distance is far from d.

    `x` is the number that the solver has for a distance, and `e` its bound: the true distance r is
    in x - e <= r <= x + e. The test of A is x + e <= d (1 + 1/100). If it is no, then
    x + e > 1.01 d, so x - e > 1.01 d - 2 e >= 1.005 d. So *some* test has said yes at each sample,
    and the calculation never waits. The rest of the proof uses the second, "far", as it is.
    """
    with given(_e <= _SLACK * _d, _x + _e > _NEAR * _d):
        far = show(_x - _e > _FAR * _d)
    with given(_e <= _SLACK * _d, _x - _e <= _FAR * _d):
        near = show(_x + _e <= _NEAR * _d)
    return far and near


@theorem
def without_the_margin_a_tie_blocks_both():
    """Without it, x = d is a number for which neither test can say yes, for any e above 0.

    The tests would be "x + e <= d" and "x - e > d". The claim that one of them always holds is
    refused by the prover. Here are numbers that make both fail, for e = d / 10^k, whatever k is:
    x - e is below d, and x + e is above it. A start whose nearest approach is exactly d, with
    no nearer one, has such a distance at the samples around it, for any number of bits. A margin
    of 1/100 is more than twice the largest error, so each x has an answer.
    """
    refused = False
    try:
        with given(_e <= _SLACK * _d, _x + _e > _d):
            show(_x - _e > _d)
    except ChemError as error:
        refused = "does not hold in every case" in str(error)
    k = unknown("10^k", above=1)
    with given(k >= 1):
        witness = show(_d - _d / k < _d) and show(_d + _d / k > _d)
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


@theorem
def a_short_step_cannot_reach_a_near_distance():
    """If A is not said at a sample, no distance gets to d before the next one, in a short step.

    Let r0 be the true distance at the sample and r its true value a time s later, up to h.
    All three distances are above 1.005 d at the sample, by `one_of_the_two...`, and V h is at most
    d / 400. So the distance is at least r0 - V s > 1.0025 d, and above d.

    Why it is that. Let s* be the first time in the step when some distance is d / 2, if there is
    one. Until then all distances are at least d / 2, so by part 1 each changes at most
    V a time, and r >= r0 - V s. At s* that is above d, not d / 2, so there is no such time.
    """
    tru, hat, err = unknown("r0"), unknown("x"), unknown("e", above=0)
    gap, speed, step, now = unknown("d", above=0), unknown("V", above=0), unknown("h"), unknown("s")
    moved, later = unknown("r0 - V s"), unknown("r")
    with given(err <= _SLACK * gap, hat + err > _NEAR * gap, tru >= hat - err):
        far = show(tru > _FAR * gap)
    with given(
        tru > _FAR * gap,
        moved == tru - speed * now,
        now <= step,
        now >= 0,
        step * speed <= _SLACK * gap,
        later >= moved,
    ):
        clear = show(later > gap, using=[speed * now <= speed * step])
    start, clock = unknown("r at the sample"), unknown("t")
    window, pace = unknown("h", above=0), unknown("r'")
    with given(start > _FAR * gap, window * speed <= _SLACK * gap):
        never = lasts(
            [(clock, 1), (later, pace)],
            always=[later > gap],
            never_falls=[clock >= 0, later - start + speed * clock >= 0],
            throughout=[pace >= -speed, clock <= window],
            using=[speed * clock <= speed * window],
        )
    return far and clear and never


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

    From c >= C G, the error is at most 1 / p^6. Then e <= L / p^6 <= L / c <= m for c >= L / m.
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
    c, part = unknown("c", above=0), unknown("p", above=0)
    size, run, margin, scale = (unknown(n, above=0) for n in ("C", "G", "m", "L"))
    with given(part >= c**2, size * run <= c, c >= 1):
        small = show(
            size * run * c * part <= part**2,
            using=[size * run * c <= c**2, size * run * c <= part],
        )
    with given(part >= 1, size * run * c * part <= part**2):
        error_bound = show(size * c * part / part**8 * run <= 1 / part**6)
    with given(part >= c, c >= 1, c * margin >= scale):
        distance = show(
            margin * part**6 >= scale, using=[part**6 >= part, margin * part >= margin * c]
        )
    return grows and outgrows and small and error_bound and distance


# --- 6. Each answer is true. ---


@theorem
def a_motion_goes_on_while_it_stays_apart():
    """The true motion exists as long as no two bodies meet, so each time below is one of a motion.

    Joins to `for_ever_after.a_motion_goes_on_from_each_state` and
    `only_a_collision_can_end_the_motion`, which are the same fact.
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


# What `tree_escapes_sooner.the_sooner_tests_last` says, for B. The names are the ones there.

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_pull = unknown("G M", "m^3 s^-2", above=0)
_inner = unknown("G m1 m2", "kg m^3 s^-2", above=0)
_share = unknown("n", "kg", above=0)
_energy = unknown("E", "kg m^2 s^-2")
_speed, _gain = unknown("v", "m/s"), unknown("a", "m/s^2")
_gain_rate = unknown("a'", "m/s^3")
_within, _within_rate = unknown("r", "m"), unknown("r'", "m/s")
_gap, _gap_rate = unknown("e", "m"), unknown("e'", "m/s")
_reach = unknown("A", "m", above=0)
_room, _room_first = unknown("R - A", "m"), unknown("R - A at the start", "m", above=0)
_out = _reach + _room
_outer = _share * _pull  # What the pair can give back, at most, over e.
_least = unknown("w", "m/s", above=0)


def _triangle(far, near, nearer):
    """e >= R - r. Shown in `for_ever_after.the_nearer_one_is_at_least_so_far`."""
    return nearer + near - far


def _slowing(gain, nearer, pull):
    """R'' >= -G M / e^2. Shown in `for_ever_after.the_pull_on_the_leaver_is_bounded`."""
    return gain + pull / nearer**2


def _binding(near, speed, nearer, total, inner, outer, share):
    """G m1 m2 / r >= n R'^2 / 2 - G m3 (m1 + m2) / e - E.

    Shown in `for_ever_after.the_pair_is_bound_by_at_least_this`.
    """
    return inner / near + outer / nearer + total - share * speed**2 / 2


_case = [
    _pull == quantity("1 m^3 s^-2"),
    _inner == quantity("20 kg m^3 s^-2"),
    _share == quantity("1 kg"),
    _energy == quantity("-15 kg m^2 s^-2"),
    _room == quantity("18 m"),
    _speed == quantity("3 m/s"),
    _gain == quantity("0 m/s^2"),
    _gain_rate == quantity("0 m/s^3"),
    _within == quantity("1 m"),
    _within_rate == quantity("0 m/s"),
    _gap == quantity("19 m"),
    _gap_rate == quantity("0 m/s"),
    _reach == quantity("2 m"),
    _room_first == quantity("18 m"),
    _least == quantity("1 m/s"),
]


@theorem
def the_test_on_the_bounds_is_the_test_on_the_truth():
    """`leaves_sooner` asks each test for the worst ends of the bounds, so it holds for the truth.

    Joins to `tree_escapes_sooner.the_code_asks_what_the_last_theorem_is_given`. The true R' is at
    least `low` and the true R - A at least `near`, and each test is for the worst case of these.
    """
    fast, low, pull = unknown("R'", above=0), unknown("low", above=0), unknown("G M", above=0)
    room, near = unknown("R - A", above=0), unknown("R - A, least", above=0)
    with given(fast >= low, room >= near):
        kept = show(
            fast**2 - 2 * pull / room >= low**2 - 2 * pull / near,
            using=[fast**2 >= low**2, pull / room <= pull / near],
        )
    spare, bound, top = unknown("K"), unknown("K, least"), unknown("G m1 m2 / A, most")
    with given(spare >= bound, bound > top):
        return kept and show(spare > top)
    return kept


@theorem
def a_found_b_is_true():
    """If the calculation reports B for a body, then it leaves for good, until the other two hit.

    Joins to `tree_escapes_sooner.the_sooner_tests_last` (restated, with its steps) and to
    `for_ever_after.thrown_out_lasts`, which is the older test. At the moment of the sample the
    state satisfies 6a, 6b, 6c of that file, by `the_test_on_the_bounds_is_the_test_on_the_truth`.
    Then r < A < R and R' > 0 at every later moment, and R'^2 - 2 G M / (R - A) stays at least w^2.
    So R' > w > 0 for ever, and the other two stay inside A, while they do not collide. The three
    facts under `throughout` hold at every moment of every motion of three bodies. For
    `leaves_sooner`, which needs a speed of the leaver, B has to mean: it leaves faster than w.
    """
    with given(
        _room > 0,
        _gap > 0,
        _within > 0,
        _share * _least**2 / 2 - _energy > _inner / _reach,
        example=_case,
    ):
        sooner = lasts(
            [
                *[(_room, _speed), (_speed, _gain), (_gain, _gain_rate)],
                *[(_within, _within_rate), (_gap, _gap_rate)],
            ],
            always=[_room > 0, _speed > 0, _within < _reach],
            never_falls=[
                _room >= _room_first,
                _speed**2 - 2 * _pull / _room >= _least**2,
            ],
            throughout=[
                _within > 0,
                _triangle(_out, _within, _gap) >= 0,
                _slowing(_gain, _gap, _pull) >= 0,
                _binding(_within, _speed, _gap, _energy, _inner, _outer, _share) >= 0,
            ],
            using=[
                _gap >= _room,
                _pull / _room**2 >= _pull / _gap**2,
                _gain + _pull / _room**2 >= 0,
                _speed**2 >= _least**2,
                _share * _speed**2 >= _share * _least**2,
                _outer / _room >= _outer / _gap,
                _inner / _within > _inner / _reach,
            ],
            example=_case,
        )
    return sooner and the_test_on_the_bounds_is_the_test_on_the_truth()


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
    `a_short_step_cannot_reach_a_near_distance` and `a_motion_goes_on_while_it_stays_apart`.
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
