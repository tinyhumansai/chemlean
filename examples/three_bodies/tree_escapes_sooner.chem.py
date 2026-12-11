"""Question 6, sooner: one body leaves with speed to spare. A test that says yes earlier.

A part of `for_ever_cases.chem.py`, the tree of yes-or-no questions. Question 6 is only-yes:
following the motion finds a yes some day, if there is one. So what counts is how soon.
`least_speed` in `three_body_fates` is the test now. `leaves_sooner` below says yes at the same
moments or earlier, and every yes is shown for every case, from the gravity of the library.

```text
6.  Does one ever leave with speed to spare?                            yes: thrown out
    |
    6a. Is the leaver going out, with the pair smaller than some A,      (a state: places, speeds)
        and A smaller than R, its distance from the pair's centre?
        no: nothing is said, try another A, or a later step.
    6b. Is w^2 = R'^2 - 2 G M / (R - A) above 0?                          (a state)
        no: the pull of the pair, as bad as it can be, may stop the leaver.
    6c. Is n w^2 / 2 - E above G m1 m2 / A?                               (a state, and the energy)
        no: the pair may still take back enough energy to grow to A.
    yes to 6a, 6b and 6c: R' > w and r < A for ever, until two of the pair collide.
```

**What `least_speed` does differently.** It asks 6c about
`n w^2 / 2 - G m3 (m1 + m2) / (R - A) - E`. The middle term is the energy that the pair can take
back from the leaver, as the leaver is now. But the leaver is faster later, and the speed that it
gains pays for exactly that, so the term cancels. The proof is in `the_sooner_tests_last`. With it
gone, 6c holds sooner. Each step is weaker, and so the test says yes at the same states and at
earlier ones.

**Measured, not shown.** On all 207 starts of `data/fates_of_equal_masses.csv` that `fate` called
"thrown out", followed with rounded numbers (Dormand and Prince, as `map_fates.py` does, with the
steps of `fate` counted by its own step length), both tests were tried at every accepted step on the
loner. The new test never said yes later, and it named the same body in all 207. It said yes after
0.66 of the steps in the middle (0.36 to 0.97): 263 steps sooner in the middle, 153 to 1,716. Within
500 steps it settles 97 starts and `least_speed` 36; within 1,000, 127 and 107; within 2,000, 149
and 145. After its yes, 42 of the starts were followed for 1,500 more steps: R' stayed above w and
r below A every time. That is rounded arithmetic, so it proves nothing. This program shows none
of it.

**Not shown here.** Two more ideas, each a `sorry` with its statement: the pull of each of the pair
on its own, and the spin of the pair.
"""

from chemlean import *

_fates = use("three_body_fates")

# --- The test, as code. ---


def _length(parts):
    return sqrt(sum(x**2 for x in parts))


def _pair_and_leaver(bodies, leaver):
    """The distance r within the pair, then R to the leaver from its centre, and R'.

    The same as in `three_body_fates`, which keeps it to itself.
    """
    one, other = (b for i, b in enumerate(bodies) if i != leaver)
    third, pair = bodies[leaver], one.mass + other.mass

    def from_centre(a, b, c):
        return [z - (one.mass * x + other.mass * y) / pair for x, y, z in zip(a, b, c, strict=True)]

    away = from_centre(one.place, other.place, third.place)
    pace = from_centre(one.velocity, other.velocity, third.velocity)
    far = _length(away)
    leaving = sum(x * v for x, v in zip(away, pace, strict=True)) / far
    apart = [b - a for a, b in zip(one.place, other.place, strict=True)]
    return _length(apart), far, leaving


def leaves_sooner(bodies, strength, leaver, total=None):
    """A speed that the body numbered `leaver` keeps for ever as it leaves, or `None`.

    The same as `least_speed`, with its energy step weakened as in the docstring above. `None` says
    that this test does not show that it leaves. `total` is the energy, if it is known better.

    For a length A with r < A < R, let w^2 = R'^2 - 2 G M / (R - A), and n = m3 (m1 + m2) / M. If
    w^2 > 0 and K = n w^2 / 2 - E is above G m1 m2 / A, the answer is w. Any A is safe, so several
    are tried: shares of R, and some multiples of r. All arithmetic is on bounds, and each
    comparison is made for the worst ends of them.
    """
    for _, speed in every_hold(bodies, strength, leaver, total):
        return speed
    return None


def every_hold(bodies, strength, leaver, total=None):
    """Each length A that passes the test of `leaves_sooner`, with its speed w, in turn."""
    near, far, leaving = _pair_and_leaver(bodies, leaver)
    if not near.most < far.least or not leaving.least > 0:
        return
    total = _fates.energy(bodies, strength) if total is None else total
    third = bodies[leaver].mass
    pair = [b.mass for i, b in enumerate(bodies) if i != leaver]
    inner, every = pair[0] + pair[1], pair[0] + pair[1] + third
    share = third * inner / every
    reaches = [far * j / 32 for j in range(1, 32)]
    reaches += [near * k / 8 for k in (9, 10, 12, 16, 24, 32)]
    # The size that the energy allows the pair, with some room. It tends to one number as the leaver
    # goes, wherever the pair is on its way round. The others depend on that, or grow with R.
    bound = share * leaving**2 / 2 - total
    if bound.least > 0:
        reaches += [strength * pair[0] * pair[1] / bound * k / 4 for k in (5, 8)]
    for reach in reaches:
        if not (near.most < reach.least and reach.most < far.least):
            continue
        kept = leaving**2 - 2 * strength * every / (far - reach)
        if not kept.least > 0:
            continue
        spare = share * kept / 2 - total
        if spare.least > 0 and (strength * pair[0] * pair[1] / spare).most < reach.least:
            yield reach, sqrt(kept)


# --- The step that was left out: what the pair takes back is paid for by the leaver's speed. ---

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))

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
_least = unknown("w", "m/s", above=0)
# What the pair can give back, at most, is G m3 (m1 + m2) / e. As n G M = G m3 (m1 + m2), it is
# n times G M / e. That is the form that the facts below use.
_outer = _share * _pull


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


@theorem
def what_the_pair_takes_back_is_what_the_leaver_gains():
    """n G M = G m3 (m1 + m2), for n = m3 (m1 + m2) / M and M = m1 + m2 + m3.

    So `_outer`, which is n times G M, is the G m3 (m1 + m2) of the facts of `for_ever_after`.
    """
    pair = _m1 + _m2
    share = _m3 * pair / (pair + _m3)
    return show(share * _strength * (pair + _m3) == _strength * _m3 * pair)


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
def the_sooner_tests_last():
    """If 6a, 6b and 6c hold at some moment, then r < A < R and R' > 0 at every later one.

    And R'^2 - 2 G M / (R - A) never falls below w^2. Compare `for_ever_after.thrown_out_lasts`,
    which has the same steps. It differs in the last: the pair has G m1 m2 / r at least
    n R'^2 / 2 - n G M / e - E, as above. R'^2 is at least w^2 + 2 G M / (R - A), and e is at least
    R - A. So G m1 m2 / r is at least n w^2 / 2 - E, which is above G m1 m2 / A, and so r < A.

    At the start, as `--evidence` lists: R > A > r, R' > 0, R'^2 - 2 G M / (R - A) >= w^2, and 6c.
    What holds at every moment is the three facts of `for_ever_after`, and r > 0.
    """
    with given(
        _room > 0,
        _gap > 0,
        _within > 0,
        _share * _least**2 / 2 - _energy > _inner / _reach,
        example=_case,
    ):
        return lasts(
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


@theorem
def the_old_test_says_yes_only_where_the_new_one_does():
    """With the same A and w, what `least_speed` asks for gives what `leaves_sooner` asks for.

    `least_speed` asks for n w^2 / 2 - G m3 (m1 + m2) / (R - A) - E > G m1 m2 / A. The middle term
    is above 0, so n w^2 / 2 - E is above G m1 m2 / A too. The rest of the tests are the same.
    So every yes of `least_speed` is a yes of `leaves_sooner`. It may say it with another A, as it
    tries more of them, and so with another w. That `w` is shown to last by `the_sooner_tests_last`.
    """
    with given(_room > 0, _outer > 0, _reach > 0):  # noqa: SIM117 (the next one divides by R - A)
        with given(_share * _least**2 / 2 - _outer / _room - _energy > _inner / _reach):
            return show(
                _share * _least**2 / 2 - _energy > _inner / _reach, using=[_outer / _room > 0]
            )


@theorem
def the_code_asks_what_the_last_theorem_is_given():
    """`leaves_sooner` tests G m1 m2 / K < A, for the worst ends of K and A, with K above 0.

    That is K > G m1 m2 / A, which is what `the_sooner_tests_last` is given, with K = n w^2 / 2 - E.
    """
    spare, reach = unknown("K", "kg m^2 s^-2", above=0), unknown("A", "m", above=0)
    with given(_inner / spare < reach):
        return show(spare > _inner / reach)


# What the code has of the state at the moment of its yes: ends of bounds on R', R - A, and K.
_low = unknown("R' at least", "m/s", above=0)
_near = unknown("R - A at least", "m", above=0)
_spare = unknown("K at least", "kg m^2 s^-2", above=0)


@theorem
def the_bounds_give_what_the_last_theorem_starts_from():
    """The bounds of `leaves_sooner` give, for the truth, what `the_sooner_tests_last` needs.

    The code has `low` for R', `near` for R - A, and w with w^2 = low^2 - 2 G M / near, which is its
    `kept` at the worst ends. The true R' is at least `low` and the true R - A at least `near`.
    So R'^2 - 2 G M / (R - A) >= w^2 and R' > 0, which `the_sooner_tests_last` needs at the start.
    These are in the unknowns of that theorem, so it is the same R', R - A, w, and G M, and not a
    copy of them. The test about K is `the_test_on_the_energy_is_what_the_last_theorem_is_given`.

    **Rounding of the root.** The w here is a true number, the root of the least that `kept` can be.
    The program never compares with w: the test about K is made on `kept` itself. It only gives w
    back, as a bound that holds each root of `kept`, so this w as well. See `sqrt`, which says why.
    """
    with given(_room >= _near):  # noqa: SIM117 (the next one divides by `_near`)
        with given(
            _speed >= _low,
            _least**2 == _low**2 - 2 * _pull / _near,
            example=[
                _room == quantity("1 m"),
                _near == exact("2/9") * quantity("1 m"),
                _speed == quantity("5 m/s"),
                _low == quantity("5 m/s"),
                _pull == quantity("1 m^3 s^-2"),
                _least == quantity("4 m/s"),
            ],
        ):
            return show(
                _speed**2 - 2 * _pull / _room >= _least**2, using=[_pull / _room <= _pull / _near]
            ) and show(_speed > 0)


@theorem
def the_test_on_the_energy_is_what_the_last_theorem_is_given():
    """K = n w^2 / 2 - E at least `spare`, with G m1 m2 / spare below A, gives K > G m1 m2 / A.

    This is the test of `leaves_sooner` on the energy, in the unknowns of `the_sooner_tests_last`,
    which is given K > G m1 m2 / A. It says nothing of what moves, so it holds at every moment.
    """
    with given(_share * _least**2 / 2 - _energy >= _spare, _inner / _spare < _reach):
        return show(_share * _least**2 / 2 - _energy > _inner / _reach)


@theorem
def a_yes_of_leaves_sooner_lasts():
    """What `leaves_sooner` says yes to at one moment is true of the truth from then on.

    Three theorems are joined, in order, and each is checked to fit:

    1. `the_bounds_give_what_the_last_theorem_starts_from`: from the bounds that the code has, the
       state meets what `the_sooner_tests_last` needs at the start.
    2. `the_test_on_the_energy_is_what_the_last_theorem_is_given`: from the test on K, which is
       about numbers that do not change, K > G m1 m2 / A, which the last theorem is given.
    3. `the_sooner_tests_last`, which then holds from that moment on.

    **Assumed**, and listed by `--evidence`. At the start: R' and R - A are at least what the code
    has, and r < A < R. At every moment, about the numbers that do not change: what the code
    checks of the bounds, K and w. And e > 0, r > 0, and the three facts of `for_ever_after`
    (`_triangle`, `_slowing`, `_binding`), which are the facts that `the_sooner_tests_last` takes.
    That they hold for three bodies is shown in `for_ever_after`, with the same formulas. That is
    joined by hand, as the unknowns there are not reachable from here.
    """
    # The facts divide by r and e, so they are written down where those are not 0.
    with given(_within > 0, _gap > 0, example=_case):
        return joined(
            [
                the_bounds_give_what_the_last_theorem_starts_from,
                the_test_on_the_energy_is_what_the_last_theorem_is_given,
                the_sooner_tests_last,
            ],
            [
                *[(_room, _speed), (_speed, _gain), (_gain, _gain_rate)],
                *[(_within, _within_rate), (_gap, _gap_rate)],
            ],
            always=[_room > 0, _speed > 0, _within < _reach, _room >= _room_first],
            start=[
                _speed >= _low,
                _room >= _near,
                _room > 0,
                _within < _reach,
                _room == _room_first,
            ],
            throughout=[
                _least**2 == _low**2 - 2 * _pull / _near,
                _share * _least**2 / 2 - _energy >= _spare,
                _inner / _spare < _reach,
                _within > 0,
                _gap > 0,
                _triangle(_out, _within, _gap) >= 0,
                _slowing(_gain, _gap, _pull) >= 0,
                _binding(_within, _speed, _gap, _energy, _inner, _outer, _share) >= 0,
            ],
            example=[
                *_case,
                _low == quantity("3 m/s"),
                _near == exact("1/4") * quantity("1 m"),
                _spare == quantity("15 kg m^2 s^-2"),
            ],
        )


_sun = quantity("1 m^3 kg^-1 s^-2")


def _start(speed):
    """A pair of mass 1 at rest, 1 m wide, and a third body 6 m away, moving with this speed."""
    metre, kilo = quantity("1 m"), quantity("1 kg")
    rows = (
        (("-1/2", 0, 0), (0, 0, 0)),
        (("1/2", 0, 0), (0, 0, 0)),
        ((6, 0, 0), (speed, 0, 0)),
    )
    pace = quantity("1 m/s")
    return [
        _fates.body(kilo, [exact(x) * metre for x in p], [exact(v) * pace for v in q])
        for p, q in rows
    ]


@theorem
def a_start_that_least_speed_misses_is_caught_sooner():
    """A leaver of mass 1 at 6 m, 2 m/s outward, from a pair of mass 1 at rest, 1 m wide.

    `least_speed` says no for every speed here, as the leaver's own energy cancels in its test.
    `leaves_sooner` takes A = 9/8 m, so that R - A = 39/8 m and w^2 = 4 - 6 / (39/8) = 36/13.
    Then n w^2 / 2 - E is about 0.925 J, and G m1 m2 / 0.925 is 1.08 m, below A.
    """
    start = _start(2)
    speed = _fates.least_speed(start, _sun, 2)
    sooner = leaves_sooner(start, _sun, 2)
    return (
        speed is None
        and sooner is not None
        and agrees(sooner, sqrt(exact(36) / 13 * quantity("1 m^2 s^-2")))
    )


@theorem
def a_slow_or_inward_leaver_is_not_called_thrown_out():
    """At 1 m/s it is below the speed that its own pull allows (w^2 < 0). At -2 m/s it comes in."""
    return leaves_sooner(_start(1), _sun, 2) is None and leaves_sooner(_start(-2), _sun, 2) is None


@theorem
def a_pair_with_much_motion_may_take_back_enough():
    """The pair now turns, at 3/4 m/s each, so E is higher by 9/16. The leaver is as before.

    Then n w^2 / 2 - E is at most 0.69 J for every A that fits (by hand, from the table of
    the cases). So G m1 m2 / K is not below A, and the test says no. `least_speed` says no too.
    """
    metre, kilo, pace = quantity("1 m"), quantity("1 kg"), quantity("1 m/s")
    rows = (
        (("-1/2", 0, 0), (0, "3/4", 0)),
        (("1/2", 0, 0), (0, "-3/4", 0)),
        ((6, 0, 0), (2, 0, 0)),
    )
    start = [
        _fates.body(kilo, [exact(x) * metre for x in p], [exact(v) * pace for v in q])
        for p, q in rows
    ]
    return leaves_sooner(start, _sun, 2) is None and _fates.least_speed(start, _sun, 2) is None


@theorem
def a_wide_pair_is_not_called_thrown_out():
    """The leaver is as fast as before, but the pair is 5 m wide, so no A fits between r and R."""
    metre, kilo, pace = quantity("1 m"), quantity("1 kg"), quantity("1 m/s")
    rows = (
        ((-3, 0, 0), (0, 0, 0)),
        ((2, 0, 0), (0, 0, 0)),
        ((6, 0, 0), (2, 0, 0)),
    )
    start = [
        _fates.body(kilo, [exact(x) * metre for x in p], [exact(v) * pace for v in q])
        for p, q in rows
    ]
    return leaves_sooner(start, _sun, 2) is None


# --- What is not shown. ---


@theorem
def the_pull_of_each_of_the_pair_on_its_own():
    """Idea: replace e >= R - A by d1 >= R - m2 A / (m1 + m2) and d2 >= R - m1 A / (m1 + m2).

    The leaver is pulled by G (M / (m1 + m2)) (m1 / d1^2 + m2 / d2^2) at most, and the pair takes
    back at most G m3 (m1 / d1 + m2 / d2). With the same cancellation as above, K is n w^2 / 2 - E,
    and w^2 = R'^2 - 2 G (M / (m1 + m2)) (m1 / (R - r1) + m2 / (R - r2)). For equal masses that is
    R - A / 2 in place of R - A. In the rounded runs it saved about 10 percent more steps.
    """
    return sorry(
        "open: d_i >= R - r_i for each of the pair, with r_i the distance from the pair's centre, "
        "and R'' >= -G (M / (m1 + m2)) (m1 / d1^2 + m2 / d2^2), shown from the library's gravity "
        "as `for_ever_after.the_pull_on_the_leaver_is_bounded` does for e"
    )


@theorem
def the_spin_of_the_pair_bounds_its_size_from_above():
    """Idea: with spin L about the pair's centre, T >= L^2 / (2 mu r^2), so r is below a root.

    The leaver turns L, but by at most a torque that falls as 1 / (R - A)^3 while R grows at
    least as fast as w t. So L stays above a number that can be worked out now.
    """
    return sorry(
        "open: a lower bound on L(t) from L(0), w, and the torque of the leaver on the pair, "
        "and the step from it to a bound on r that holds for ever"
    )
