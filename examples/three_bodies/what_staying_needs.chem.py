"""What three bodies must do if they stay together for ever: tests that can say no in finite time.

Step `what_is_left_is_open` of `general_theorem.chem.py` asks whether a finite calculation can tell
that three bodies stay together. This file makes no such claim. It says what "stays" is, and shows
what **every** start that stays has to do. `what_staying_rests_on.chem.py` has the other side: the
reasons to stay that are known, and which of them the starts that are left can have.

**What staying is.** A start stays within d and S if all three distances are between d and S at
every later time. Call K(d, S) the set of all states with the energy E and the spin c of the start,
the centre at rest, and distances from d to S. Then these two say the same:

1. the start stays within d and S for some d > 0 and S,
2. it is in a closed, bounded set of states, with no hit in it, that the motion never leaves.

From 1 to 2: take all states that the motion passes, and those that it comes as near as one likes
to. They are in K(d, S), which is bounded, as the speeds are (`speeds_have_a_bound_in_the_set`),
and the motion does not leave them, as it depends on its start without a jump. From 2 to 1: a
distance has a least and a greatest value on a closed and bounded set, and the least is not 0.

```text
A start stays (within d and S)
|- needs   E < 0                             `fact_what_is_left`, rests on a textbook fact
|- needs   S >= G P / (2 W)                  shown, with the time by which a smaller S is passed
|- needs   S^2 >= M c^2 / (2 P W)            shown, with such a time too
|- needs   d <= G P / (2 W)                  shown, with such a time too
|- needs   mean of T near W, of U near 2 W   shown: off by at most 2 B / t, at every time t
|- needs   mean of 1 / nearest >= 2 W / G P  shown: less 2 B / (G P t)
|- needs   the same for each pair alone      shown: a balance of its own, off by 4 S V / t
|- needs   no swing that is too fast for S   shown, at every moment of the motion
|- needs   to be back within S1 in time      shown: each trip beyond S1 takes at most 4 V S^2 / k
`- these are all that is needed              NOT claimed, and not true: they are averages and bounds
```

Here P = m1 m2 + m1 m3 + m2 m3, M is all the mass, W = -E, T the energy of motion about the centre,
U the stored energy, V a bound on a speed, and B^2 = 2 (P S^2 / M) (G P / d) a bound on J^2, with
J = the sum of m_i m_j / M (r_ij . v_ij), half of how fast the size I = sum of m_i m_j / M r_ij^2
grows.

**One idea is behind all the averages:** a number of the state that stays bounded cannot rise for
ever (`a_bounded_number_cannot_keep_rising`). Each choice of that number gives a test. J gives the
bounds on S and d. The test needs no limit: it names the time.

**What a test refutes.** Not "they stay", but "they stay within this d and S". No finite list of
such answers refutes staying within *some* size. That is the part of the question that stays open.

**What a reader has to check.** In the theorems about time, `clock` runs at 1, and `sum of f` is a
number that grows at the rate f from 0, so it is the mean of f times the time. What is said to hold
`throughout` is either the claim that is put to the test (the three stay within d and S), or
follows from it by the theorem that the docstring names.
"""

from chemlean import *

_raw = use("interacting_bodies")

_joule = "kg m^2 s^-2"
_action = "kg m^2 s^-1"


# --- 1. The set, and that it is bounded. ---

_weights = [unknown(f"n{p}", "kg^2", above=0) for p in ("12", "13", "23")]
_products = sum(_weights)
_mass = unknown("M", "kg", above=0)
_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_d, _most = unknown("d", "m", above=0), unknown("S", "m", above=0)
_lost = unknown("W", _joule, above=0)
_moving, _pull = unknown("T", _joule), unknown("U", _joule)
_r = [unknown(f"r{p}", "m", above=0) for p in ("12", "13", "23")]
_stored = sum(_strength * n / r for n, r in zip(_weights, _r, strict=True))
_size = sum(n * r**2 for n, r in zip(_weights, _r, strict=True)) / _mass


@theorem
def speeds_have_a_bound_in_the_set():
    """In K(d, S): G P / S <= U <= G P / d, I <= P S^2 / M, and T = U - W <= G P / d - W."""
    apart = [r >= _d for r in _r] + [r <= _most for r in _r]
    with given(*apart):
        low = show(
            _stored >= _strength * _products / _most,
            using=[
                _strength * n / r >= _strength * n / _most
                for n, r in zip(_weights, _r, strict=True)
            ],
        )
        high = show(
            _stored <= _strength * _products / _d,
            using=[
                _strength * n / r <= _strength * n / _d for n, r in zip(_weights, _r, strict=True)
            ],
        )
        wide = show(
            _size <= _products * _most**2 / _mass,
            using=[
                n * r**2 / _mass <= n * _most**2 / _mass for n, r in zip(_weights, _r, strict=True)
            ],
        )
    with given(_moving == _pull - _lost, _pull <= _strength * _products / _d):
        motion = show(_moving <= _strength * _products / _d - _lost)
    return low and high and wide and motion


@theorem
def staying_is_to_be_in_a_bounded_set_that_is_never_left():
    """The two sentences at the top of this file say the same. The prover shows that K is bounded.

    The rest is about sets and limits, for which it has no words.
    """
    return speeds_have_a_bound_in_the_set() and sorry(
        "textbook: a motion depends on its start without a jump (Picard and Lindelof), so the"
        " states that it passes, with those that it comes as near as one likes to, are a closed set"
        " that it never leaves; and a distance has a least and a greatest value on a closed and"
        " bounded set"
    )


# --- 2. The push on the size. ---


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


def _less(one, other):
    return [a - b for a, b in zip(one, other, strict=True)]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


_masses = [unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3)]
_places = [_arrow(f"x{i}", "m") for i in (1, 2, 3)]
_speeds = [_arrow(f"v{i}", "m/s") for i in (1, 2, 3)]
_PAIRS = ((0, 1), (0, 2), (1, 2))


def _motion():
    """Newton's law for the three, with the pulls of the library, as rates."""
    three = [_raw.body(m, x, v) for m, x, v in zip(_masses, _places, _speeds, strict=True)]
    pull = _raw.gravity(_strength)
    rates = []
    for one in three:
        pulls = [pull(one, other) for other in three if other is not one]
        gain = [sum(forces) / one.mass for forces in zip(*pulls, strict=True)]
        rates += [*zip(one.place, one.velocity, strict=True), *zip(one.velocity, gain, strict=True)]
    return rates


@theorem
def the_size_is_pushed_by_the_motion_and_held_by_the_pull():
    """I' = 2 J, and J' = 2 T - U, from the gravity of the library (Lagrange and Jacobi)."""
    total = sum(_masses)
    size = lean = twice = 0
    apart = []
    for i, j in _PAIRS:
        way, pace = _less(_places[j], _places[i]), _less(_speeds[j], _speeds[i])
        both = _masses[i] * _masses[j]
        far = sqrt(_dot(way, way))
        apart.append(far)
        size = size + both * _dot(way, way) / total
        lean = lean + both * _dot(way, pace) / total
        twice = twice + both * _dot(pace, pace) / total
    with given(*(far > 0 for far in apart)):
        rates = _motion()
        stored = sum(
            _strength * _masses[i] * _masses[j] / far
            for (i, j), far in zip(_PAIRS, apart, strict=True)
        )
        return show(change(size, rates) == 2 * lean) and show(change(lean, rates) == twice - stored)


_lean, _room = unknown("J", _action), unknown("I", "kg m^2", above=0)
_c2 = unknown("c^2", "kg^2 m^4 s^-2", above=0)
_along = [unknown(f"r.v {p}", "m^2/s") for p in ("12", "13", "23")]
_v2 = [unknown(f"v^2 {p}", "m^2 s^-2") for p in ("12", "13", "23")]


@theorem
def the_push_is_also_this():
    """With T = U - W: 2 T - U is T - W, and it is U - 2 W."""
    with given(_moving == _pull - _lost):
        return show(2 * _moving - _pull == _moving - _lost) and show(
            2 * _moving - _pull == _pull - 2 * _lost
        )


@theorem
def the_lean_is_at_most_this():
    """For any time a > 0: J and -J are at most I / (2 a) + a T, with 2 T = sum of n v^2 / M.

    As (r - a v)^2 and (r + a v)^2 are not below 0, in each pair. With a^2 = I / (2 T) this is
    J^2 <= 2 I T. Below, B is any number that is at least P S^2 / (2 a M) + a G P / d for some a: by
    `speeds_have_a_bound_in_the_set`, J is between -B and B for as long as the three are in K(d, S).
    """
    a = unknown("a", "s", above=0)
    size = sum(n * r**2 for n, r in zip(_weights, _r, strict=True)) / _mass
    motion = sum(n * v for n, v in zip(_weights, _v2, strict=True)) / _mass / 2
    shown = []
    for sign in (1, -1):
        lean = sign * sum(n * x for n, x in zip(_weights, _along, strict=True)) / _mass
        each = [
            2 * a * sign * x <= r**2 + a**2 * v for x, r, v in zip(_along, _r, _v2, strict=True)
        ]
        with given(*each):
            parts = [
                n * (r**2 + a**2 * v - 2 * a * sign * x) / _mass >= 0 * _size
                for n, x, r, v in zip(_weights, _along, _r, _v2, strict=True)
            ]
            twice = show(2 * a * lean <= size + 2 * a**2 * motion, using=parts)
            shown.append(
                twice
                and show(
                    lean <= size / (2 * a) + a * motion,
                    using=[2 * a * lean <= size + 2 * a**2 * motion],
                )
            )
    return all(shown)


# --- 3. One idea: a bounded number cannot keep rising. ---

_clock = unknown("clock", "s")
_number, _rate = unknown("F", _action), unknown("f", _joule)
_sum = unknown("sum of f", _action)
_bound = unknown("B", _action, above=0)
_number0 = unknown("F at the start", _action)
_still = 0 * _number
_course = [(_clock, quantity("1")), (_number, _rate), (_sum, _rate)]


@theorem
def _what_is_added_up_is_what_it_rose():
    """F less the sum of its rate stays what it was."""
    return lasts(
        _course, always=[], never_falls=[_number - _sum >= _number0, _sum - _number >= -_number0]
    )


@theorem
def _so_the_sum_is_small():
    """If F starts and stays between -B and B, it rose by at most 2 B."""
    with given(
        _number - _sum >= _number0,
        _sum - _number >= -_number0,
        _number <= _bound,
        _number >= -_bound,
        _number0 <= _bound,
        _number0 >= -_bound,
    ):
        return show(_sum <= 2 * _bound) and show(_sum >= -2 * _bound)


@theorem
def the_rate_of_a_bounded_number_averages_to_nothing():
    """If F is between -B and B at every time, the sum of its rate f is between -2 B and 2 B.

    So the mean of f over any time t is within 2 B / t of 0. F may be any number of the state.
    """
    with given(_number0 <= _bound, _number0 >= -_bound):
        return joined(
            [_what_is_added_up_is_what_it_rose, _so_the_sum_is_small],
            _course,
            always=[_sum <= 2 * _bound, _sum >= -2 * _bound],
            start=[_number == _number0, _sum == _still],
            throughout=[_number <= _bound, _number >= -_bound],
        )


_least = unknown("g", _joule, above=0)


@theorem
def a_bounded_number_cannot_keep_rising():
    """If f >= g > 0 for as long as F <= B, then F > B after a time of at most (B - F) / g.

    From F >= -B that is 2 B / g at most. The same for a number that falls, with -F for F. This is
    how each test below says no: it names a number that has to rise, and the time by which it is too
    big.
    """
    return happens(
        _number > _bound,
        _course,
        counts_down=_bound - _number,
        by=_least,
        throughout=[_rate >= _least],
    )


# --- 4. The tests that come from J. ---

_heat, _store = unknown("sum of T", _action), unknown("sum of U", _action)
_with_heat = [(_clock, quantity("1")), (_lean, _moving - _lost), (_heat, _moving)]
_with_store = [(_clock, quantity("1")), (_lean, _pull - 2 * _lost), (_store, _pull)]
_lean0 = unknown("J at the start", _action)
_none = 0 * _clock


@theorem
def the_mean_motion_is_near_W():
    """For as long as J stays between -B and B: |sum of T - W t| <= 2 B.

    So the mean of T is within 2 B / t of W.

    J' = T - W is `the_push_is_also_this`, and the bound B is `the_lean_is_at_most_this`.
    """
    with given(_lean0 <= _bound, _lean0 >= -_bound):
        return joined(
            [
                the_rate_of_a_bounded_number_averages_to_nothing.where(
                    [
                        (_number, _lean),
                        (_rate, _moving - _lost),
                        (_sum, _heat - _lost * _clock),
                        (_number0, _lean0),
                    ]
                )
            ],
            _with_heat,
            always=[_heat <= _lost * _clock + 2 * _bound, _heat >= _lost * _clock - 2 * _bound],
            start=[_lean == _lean0, _heat == _still, _clock == _none],
            throughout=[_lean <= _bound, _lean >= -_bound],
        )


@theorem
def the_mean_pull_is_near_two_W():
    """For as long as J stays between -B and B: |sum of U - 2 W t| <= 2 B."""
    with given(_lean0 <= _bound, _lean0 >= -_bound):
        return joined(
            [
                the_rate_of_a_bounded_number_averages_to_nothing.where(
                    [
                        (_number, _lean),
                        (_rate, _pull - 2 * _lost),
                        (_sum, _store - 2 * _lost * _clock),
                        (_number0, _lean0),
                    ]
                )
            ],
            _with_store,
            always=[
                _store <= 2 * _lost * _clock + 2 * _bound,
                _store >= 2 * _lost * _clock - 2 * _bound,
            ],
            start=[_lean == _lean0, _store == _still, _clock == _none],
            throughout=[_lean <= _bound, _lean >= -_bound],
        )


@theorem
def a_size_below_G_P_over_2_W_is_passed():
    """If G P / S >= 2 W + g, the three do not stay within S: J is above B after 2 B / g at most.

    Within S, U >= G P / S, by `speeds_have_a_bound_in_the_set`. Within d and S, J <= B. So one of
    the two is broken by then. **S >= G P / (2 W) for every start that stays within S.**
    """
    with given(_most * (2 * _lost + _least) <= _strength * _products):
        show(_strength * _products / _most >= 2 * _lost + _least)
        return joined(
            [
                a_bounded_number_cannot_keep_rising.where(
                    [(_number, _lean), (_rate, _pull - 2 * _lost), (_sum, _lean)]
                )
            ],
            _with_store,
            once=[_lean > _bound],
            start=[],
            throughout=[_pull >= 2 * _lost + _least],
        )


@theorem
def the_nearest_two_come_within_G_P_over_2_W():
    """If all distances stay above n with G P / n <= 2 W - g, J is below -B after 2 B / g at most.

    So **d <= G P / (2 W) for every start that stays at least d apart**, and in each stretch of
    that length the nearest two come within n.
    """
    return joined(
        [
            a_bounded_number_cannot_keep_rising.where(
                [(_number, -_lean), (_rate, 2 * _lost - _pull), (_sum, -_lean)]
            )
        ],
        _with_store,
        once=[-_lean > _bound],
        start=[],
        throughout=[_pull <= 2 * _lost - _least],
    )


_room_most = unknown("Q", "kg m^2", above=0)


@theorem
def a_spin_needs_room():
    """If c^2 >= 2 Q (W + g) with Q = P S^2 / M, the three do not stay within S, as before.

    c^2 <= 2 I T at every time (`the_spin_squared_is_at_most_twice_the_size_times_the_motion` in
    `tree_who_can_leave`), and I <= Q within S. So T >= W + g at every time.
    **S^2 >= M c^2 / (2 P W) for every start that stays within S.**
    """
    with given(
        _c2 <= 2 * _room * _moving,
        _room <= _room_most,
        _moving >= 0 * _moving,
        _c2 >= 2 * _room_most * (_lost + _least),
    ):
        fast = show(
            _moving >= _lost + _least,
            using=[
                (_room_most - _room) * _moving >= 0,
                _room_most * _moving >= _room_most * (_lost + _least),
            ],
        )
    return fast and joined(
        [
            a_bounded_number_cannot_keep_rising.where(
                [(_number, _lean), (_rate, _moving - _lost), (_sum, _lean)]
            )
        ],
        _with_heat,
        once=[_lean > _bound],
        start=[],
        throughout=[_moving >= _lost + _least],
    )


_inverse, _inverses = unknown("1/nearest", "m^-1"), unknown("sum of 1/nearest", "s m^-1")


@theorem
def _the_pull_adds_up_to_at_most_this():
    return lasts(
        [*_with_store, (_inverses, _inverse)],
        always=[],
        never_falls=[_strength * _products * _inverses - _store >= _still],
        throughout=[_pull <= _strength * _products * _inverse],
    )


@theorem
def how_near_the_nearest_two_are_on_average():
    """The mean of 1 / nearest over a time t is at least (2 W - 2 B / t) / (G P).

    U <= G P / nearest at each moment (`the_pull_is_at_most_its_sum_over_the_nearest` in
    `fact_what_is_left`).
    """
    with given(_lean0 <= _bound, _lean0 >= -_bound):
        return joined(
            [_the_pull_adds_up_to_at_most_this, the_mean_pull_is_near_two_W],
            [*_with_store, (_inverses, _inverse)],
            always=[_strength * _products * _inverses >= 2 * _lost * _clock - 2 * _bound],
            start=[_lean == _lean0, _store == _still, _clock == _none, _inverses == 0 * _inverses],
            throughout=[
                _lean <= _bound,
                _lean >= -_bound,
                _pull <= _strength * _products * _inverse,
            ],
        )


# --- 5. Each pair has a balance of its own. ---

_m = unknown("m", "kg", above=0)
_way, _pace, _gain = _arrow("q", "m"), _arrow("q'", "m/s"), _arrow("q''", "m s^-2")
_one_pair = [*zip(_way, _pace, strict=True), *zip(_pace, _gain, strict=True)]
_balance = unknown("sum of |q'|^2 + q.q''", "m^2/s")
_along0 = unknown("q.q' at the start", "m^2/s")


@theorem
def each_pair_has_a_balance_of_its_own():
    """For any arrow q of the motion with |q . q'| <= B / m: |q'|^2 + q . q'' averages to nothing.

    q may be the arrow from one body to another, or from the middle of a pair to the third body. So
    there are three such tests, and not one: for each pair |v|^2 has the same mean as the share of
    the pull along q. Within K(d, S) |q . q'| <= S V, with V a bound on the speed. A pair that gains
    in the mean is not balanced, also if the whole is.
    """
    push = _dot(_pace, _pace) + _dot(_way, _gain)
    with given(_m * _along0 <= _bound, _m * _along0 >= -_bound):
        return joined(
            [
                the_rate_of_a_bounded_number_averages_to_nothing.where(
                    [
                        (_number, _m * _dot(_way, _pace)),
                        (_rate, _m * push),
                        (_sum, _m * _balance),
                        (_number0, _m * _along0),
                    ]
                )
            ],
            [(_clock, quantity("1")), *_one_pair, (_balance, push)],
            always=[_m * _balance <= 2 * _bound, _m * _balance >= -2 * _bound],
            start=[_dot(_way, _pace) == _along0, _balance == 0 * _balance],
            throughout=[_m * _dot(_way, _pace) <= _bound, _m * _dot(_way, _pace) >= -_bound],
        )


# --- 6. What each swing of a far body needs. ---

_k = unknown("k", "m^3 s^-2", above=0)
_away, _v = unknown("R", "m"), unknown("R'", "m/s")
_a = unknown("R''", "m s^-2")
_wide = unknown("a", "m", above=0)
_level = unknown("q at the start", "m^2 s^-2")
_slowest = unknown("w", "m/s", above=0)
_out0 = unknown("R at the start", "m")
_out = [(_clock, quantity("1")), (_away, _v), (_v, _a)]


@theorem
def _a_swing_that_is_too_fast_goes_on():
    with (
        given(_away > _wide, _out0 > _wide, _most > _wide),
        given(_slowest**2 < 2 * (_level + _k / (_most - _wide))),
    ):
        return lasts(
            _out,
            always=[_v > _slowest, _away > _wide],
            never_falls=[_v**2 / 2 - _k / (_away - _wide) >= _level, _away >= _out0],
            throughout=[_a >= -_k / (_away - _wide) ** 2, _away <= _most],
            example=[
                _wide == quantity("1 m"),
                _out0 == quantity("2 m"),
                _away == quantity("2 m"),
                _most == quantity("4 m"),
                _k == quantity("1 m^3 s^-2"),
                _level == quantity("1 m^2 s^-2"),
                _slowest == quantity("1 m/s"),
                _v == quantity("2 m/s"),
                _a == quantity("0 m s^-2"),
            ],
        )


@theorem
def _and_passes_the_size():
    return happens(
        _away > _most,
        _out,
        counts_down=_most - _away,
        by=_slowest,
        throughout=[_v >= _slowest, _away <= _most],
    )


@theorem
def a_swing_that_is_too_fast_for_S_passes_S():
    """Let R' > 0 and R'^2 / 2 - k / (R - a) > -k / (S - a) at one moment. Then R passes S.

    R is how far the far body is from the middle of the near pair, k = G M, and a is a bound on how
    wide the near pair is, such as G P / W (`the_nearest_pair_is_at_most_this_far`). Each of those
    two is at least R - a away, so R'' >= -k / (R - a)^2: the turning only pushes out. It takes at
    most (S - R) / w, for any w with w^2 < R'^2 - 2 k / (R - a) + 2 k / (S - a), and w < R'.

    So a start that stays within S has R'^2 / 2 <= k / (R - a) - k / (S - a) at **every** moment at
    which R > a and R' > 0. This is the test that says no long before the body is at S.
    """
    return _a_swing_that_is_too_fast_goes_on() and _and_passes_the_size()


_core, _pace_most = unknown("S1", "m", above=0), unknown("V", "m/s", above=0)
_bend = unknown("b", "m s^-2", above=0)


@theorem
def each_trip_is_short():
    """From R = S1 with R' <= V, and R'' <= -b beyond S1: R is at most S1 + V t - b t^2 / 2.

    So R is back at S1 after 2 V / b at most. Between S1 and S, b = k / (2 S^2) will do, for the S1
    of `the_far_body_is_pulled_between_two_bounds_beyond_an_explicit_size` in `fact_what_is_left`.
    S1 depends on E, the spin, the masses and d, and not on S. So each start that stays within S is
    back in one and the same bounded set, where no distance is above S1 + G P / W, at least once in
    each stretch of 4 V S^2 / k.
    """
    path = _core + _pace_most * _clock - _bend * _clock**2 / 2
    kept = lasts(
        _out,
        always=[],
        never_falls=[
            _clock >= _none,
            _pace_most - _bend * _clock - _v >= 0 * _v,
            path - _away >= 0 * _away,
        ],
        throughout=[_a <= -_bend],
    )
    with given(_clock * _bend >= 2 * _pace_most, _away <= path):
        back = show(_away <= _core, using=[_clock * (_bend * _clock - 2 * _pace_most) >= 0 * _away])
    return kept and back


@theorem
def what_every_start_that_stays_needs():
    """The list at the top of this file. Each is needed. Together they are not enough.

    That E < 0 is needed is in `fact_what_is_left` (E = 0) and `general_theorem` (E > 0).
    """
    return (
        the_size_is_pushed_by_the_motion_and_held_by_the_pull()
        and the_lean_is_at_most_this()
        and the_mean_motion_is_near_W()
        and the_mean_pull_is_near_two_W()
        and a_size_below_G_P_over_2_W_is_passed()
        and a_spin_needs_room()
        and the_nearest_two_come_within_G_P_over_2_W()
        and how_near_the_nearest_two_are_on_average()
        and each_pair_has_a_balance_of_its_own()
        and a_swing_that_is_too_fast_for_S_passes_S()
        and each_trip_is_short()
    )
