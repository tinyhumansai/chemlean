"""The two that stay come back to their nearest point, and what that says about a later hit.

A part of `general_theorem.chem.py`, for `a_later_hit_is_decided_too`. One body has left for good.
The two that stay, with the distance r and the pull g = G (m1 + m2) on each other, are bound, and
are pushed a little by the leaver, with a push that fades. For each unit of their mass, `h` is
their energy and `c` their spin, so that (r r')^2 = 2 h r^2 + 2 g r - c^2 and
`h = |x'|^2 / 2 - g / r`. What the method needs:

- **A.** If the limit of the nearest distance is at most d, then some time the two are within
  d (1 + 1/100), so that the steps of `settled_by` see a hit.
- **B.** If the limit is above d, then `never_this_near` says yes some day.

The limit q of the nearest distance is the smaller root of 2 H x^2 + 2 g x = C^2, for H and C the
limits of h and c. With `d` the size:

    q <= d  is   2 H d^2 + 2 g d >= C^2,  or  2 (-H) d >= g     (d is not below the smaller root)
    q > d   is   2 H d^2 + 2 g d <  C^2  and  2 (-H) d <  g     (d is below it)

**What is shown here, for every case**

1. `the_spin_and_energy_settle_both_ways`, `a_part_of_the_runge_lenz_vector_settles_too`: after
   a time, c, h, and each part of the vector e of Laplace, Runge, and Lenz can change by at most
   K / L^2, both up and down, for L the distance of the leaver, as `the_spin_and_energy_settle`
   of `for_ever_parting` says it for two of the four directions.
2. `the_pair_stays_bound_by_g_over_A`: **the limit of h cannot be 0**. For a pair that
   `leaves_sooner` calls bound, with r < A for ever, h < -g / A at every moment, and so H is at
   most -g / A.
3. `a_turning_point_is_not_far_above_d`: where r' = 0 and r'' is not below 0, r is within
   epsilon of d if the pair has a nearest point not above d, and h and c are near H and C.
   `the_push_on_a_turning_point_is_small` gives the size of the push there.
4. `a_circle_is_not_far_above_d`: if the limit is a circle, then r is within epsilon of d at
   every moment from some time on. No turning point is needed.
5. `the_test_says_yes_above_d`: if q > d, the test of `never_this_near`, with values that are
   near enough to the limits, says yes. `a_nearest_point_above_d_leaves_a_margin` gives C > 0.
6. Small steps: `the_square_of_c_moves_little`, `the_value_at_d_moves_little`,
   `the_roots_are_real`, `the_value_at_the_middle`, `r_r_double_prime_is_a_pull_and_a_push`.

**What is not shown. Two `sorry` of textbook facts, and nothing else**

- `the_elements_of_the_pair_have_limits`: the Cauchy criterion, a real number that is approached.
  The prover has no limits. It rests on 1.
- `the_turns_of_the_pair_come_again`: if the limit of e is not 0, then r has a nearest and a
  farthest point after every time. That is a fact about a Kepler orbit with a push that fades.
  The text of the `sorry` has the plan: the part of x along e is a wave that has to turn.

**What is joined by hand,** by reading, in `the_pair_comes_within_d_if_its_limit_does` and in
`the_test_says_yes_when_the_limit_is_above_d`, whose docstrings say how:

- That the unknowns of the small theorems are the same numbers, as in `for_ever_parting`.
- That `r'' r^2 = g + 2 h r + r (x.f)` at a nearest point and `r (x.f) >= -E` there. See 3.
- That the code of `never_this_near` computes the test of `the_test_says_yes_above_d`. **It looks
  at reaches A of two kinds, shares of R and multiples of r, from `every_hold`.** A reach has to
  be at least g / |h| = q + Q, since 6c of `tree_escapes_sooner` needs it. The multiples 9/8 to 4 of
  the present r reach that only when r is above (q + Q) / 4. So the test says yes some day only
  when the pair is far enough from its nearest point, such as near its farthest, which comes again
  and again (see the second `sorry`), or when it is a circle. Shares of R do not fade.
- That the two cases of the limit, a circle or not, and the choice of d, are the cases of the text.

    uv run chemlean --sorries examples/three_bodies/fact_the_pair_returns.chem.py

**Checks that proved nothing, and did find nothing.** Each lemma was tried on numbers first, and
each smallness condition was checked to be consistent with the rest by an `example`.
"""

from chemlean import *

# --- The names. Each unknown has the unit that it has in the program that it is taken from. ---

_pull = unknown("g", "m^3 s^-2", above=0)  # G (m1 + m2)
_third = unknown("G m3", "m^3 s^-2", above=0)
_spin, _spin_rate = unknown("c", "m^2/s"), unknown("c'", "m^2 s^-2")
_level, _level_rate = unknown("h", "m^2 s^-2"), unknown("h'", "m^2 s^-3")
_room, _room_rate = unknown("L", "m"), unknown("L'", "m/s")
_slow = unknown("w", "m/s", above=0)
_reach = unknown("A", "m", above=0)
_root = unknown("S", "m^2/s", above=0)  # S^2 = 2 g A
_start = unknown("L at the start", "m", above=0)
_near = unknown("d", "m", above=0)

# --- 1. The limits are approached. ---

_low, _high = unknown("c low", "m^2/s"), unknown("c high", "m^2/s")
_h_low, _h_high = unknown("h low", "m^2 s^-2"), unknown("-h high", "m^2 s^-2", above=0)
_case = [
    _third == quantity("1 m^3 s^-2"),
    _spin == quantity("5 m^2/s"),
    _spin_rate == quantity("0 m^2 s^-2"),
    _level == quantity("-1 m^2 s^-2"),
    _level_rate == quantity("0 m^2 s^-3"),
    _room == quantity("10 m"),
    _room_rate == quantity("1 m/s"),
    _slow == quantity("1 m/s"),
    _reach == quantity("2 m"),
    _root == quantity("3 m^2/s"),
    _start == quantity("10 m"),
    _low == quantity("4 m^2/s"),
    _high == quantity("6 m^2/s"),
    _h_low == quantity("-2 m^2 s^-2"),
    _h_high == quantity("0.5 m^2 s^-2"),
]


@theorem
def the_spin_and_energy_settle_both_ways():
    """After a time, c and h change by at most K / L^2 either way, once L is that far from 0.

    `the_spin_and_energy_of_the_pair_settle` of `for_ever_parting` has the facts for one direction of
    c and of h each. This has the other direction too, and so is a Cauchy bound: from a moment with
    L, for ever after, c is within G m3 A^2 / (w L^2) of what it was, and h within
    G m3 S / (w L^2).

    The facts in `throughout` are those there, and each comes from the pull of the leaver on the
    two of the pair, in `for_ever_parting.the_spin_and_energy_of_the_pair_settle`:

    - |f| <= 2 G m3 r / L^3, as the pulls on the two differ by at most 2 G m3 / y^3 for each unit
      that they are apart, and all places between them are at least L from the leaver.
    - c = |x x x'|, so c' = (x x x').(x x f) / c and |c'| <= r |f| <= 2 G m3 A^2 / L^3.
    - h' = x'.f exactly, and r |x'| is at most S while h < 0, so |h'| <= 2 G m3 S / L^3.
    - L' >= w, for L = R - A, from `the_sooner_tests_last`.

    The quantity c - K / L^2 does not fall, for K = G m3 A^2 / w, as c' is at least -2 K w / L^3 and
    L' >= w. Likewise for -c, and for h and -h with S in place of A^2. The constants named here
    are those of the moment at which one starts, so they are `fixed` in `--evidence`.
    """
    with given(_room > 0, example=_case):
        return lasts(
            [(_spin, _spin_rate), (_level, _level_rate), (_room, _room_rate)],
            always=[_room > 0, _level < 0],
            never_falls=[
                _room >= _start,
                _spin - _third * _reach**2 / (_slow * _room**2) >= _low,
                -_spin - _third * _reach**2 / (_slow * _room**2) >= -_high,
                _level - _third * _root / (_slow * _room**2) >= _h_low,
                -_level - _third * _root / (_slow * _room**2) >= _h_high,
            ],
            throughout=[
                _room_rate >= _slow,
                _spin_rate + 2 * _third * _reach**2 / _room**3 >= 0,
                -_spin_rate + 2 * _third * _reach**2 / _room**3 >= 0,
                _level_rate + 2 * _third * _root / _room**3 >= 0,
                -_level_rate + 2 * _third * _root / _room**3 >= 0,
            ],
            example=_case,
        )


_part, _part_rate = unknown("e1"), unknown("e1'", "s^-1")
_part_low, _part_high = unknown("e1 low"), unknown("e1 high")
_vector_case = [
    _third == quantity("1 m^3 s^-2"),
    _pull == quantity("4 m^3 s^-2"),
    _part == quantity("0.5"),
    _part_rate == quantity("0 s^-1"),
    _room == quantity("10 m"),
    _room_rate == quantity("1 m/s"),
    _slow == quantity("1 m/s"),
    _reach == quantity("2 m"),
    _root == quantity("3 m^2/s"),
    _start == quantity("10 m"),
    _part_low == quantity("0.4"),
    _part_high == quantity("1"),
]


@theorem
def a_part_of_the_runge_lenz_vector_settles_too():
    """Each part e1 of e = x' x (x x x') / g - x / r changes by at most K' / L^2 either way.

    e is the vector of Laplace, Runge, and Lenz, and does not change at all under the pull g alone.
    Its length is the eccentricity: |e|^2 = 1 + 2 h c^2 / g^2 exactly, so e = 0 is a circle. Under
    the push f it changes as

        e' = (f x (x x x') + x' x (x x f)) / g,   |e'| <= 2 |f| r |x'| / g <= 4 G m3 A S / (g L^3)

    from |f| <= 2 G m3 r / L^3, r < A, and r |x'| <= S. So a part of it has |e1'| below that,
    and e1 - K' / L^2 does not fall, for K' = 2 G m3 A S / (g w) and L' >= w. The same for -e1.
    """
    with given(_room > 0, example=_vector_case):
        return lasts(
            [(_part, _part_rate), (_room, _room_rate)],
            always=[_room > 0],
            never_falls=[
                _room >= _start,
                _part - 2 * _third * _reach * _root / (_pull * _slow * _room**2) >= _part_low,
                -_part - 2 * _third * _reach * _root / (_pull * _slow * _room**2) >= -_part_high,
            ],
            throughout=[
                _room_rate >= _slow,
                _part_rate + 4 * _third * _reach * _root / (_pull * _room**3) >= 0,
                -_part_rate + 4 * _third * _reach * _root / (_pull * _room**3) >= 0,
            ],
            example=_vector_case,
        )


@theorem
def the_elements_of_the_pair_have_limits():
    """c, h, and e tend to numbers C, H, and E, with C >= 0, H < 0, and |E| < 1 or more.

    By `the_spin_and_energy_settle_both_ways` and `a_part_of_the_runge_lenz_vector_settles_too`,
    each of them is within K / L(t)^2 of what it was at t, for ever after, with L(t) >= L(0) + w t.
    That K / L(t)^2 tends to 0. Such a quantity is a Cauchy sequence, and so tends to a limit.
    """
    return (
        the_spin_and_energy_settle_both_ways()
        and a_part_of_the_runge_lenz_vector_settles_too()
        and sorry(
            "textbook: the completeness of the real numbers. If F(s) is within K / L(t)^2 of F(t) for"
            " all s >= t, and L(t) >= L(0) + w t with w > 0, then F tends to a number as t grows,"
            " and F(t) is within K / L(t)^2 of that number. It is not an open fact: the prover has no"
            " limits, and no real numbers that are not given"
        )
    )


# --- 2. The limit of h is below 0. ---

_light, _share = unknown("m", "kg", above=0), unknown("n", "kg", above=0)  # m1 m2 / (m1 + m2), n
_energy = unknown("E", "kg m^2 s^-2")
_stuff = unknown("X", "kg m^2 s^-2")  # what the leaver and the pair pull, in energy
_all_pull = unknown("G M", "m^3 s^-2", above=0)
_speed = unknown("R'", "m/s")
_times = unknown("k")
_far, _nearer = unknown("L", "m", above=0), unknown("e", "m", above=0)
_taken = unknown("P", "kg m^2 s^-2", above=0)  # n G M / L


@theorem
def the_leaver_takes_this_much_energy():
    """X <= P and n R'^2 >= n w^2 + 2 k P, for P = n G M / L, as e >= L and R'^2 >= w^2 + 2 k G M / L.

    X is the energy that the leaver and the pair share through their pull, G m3 (m1 / d1 + m2 / d2),
    which is at most n G M / e, the pull of the whole pair from the nearer one. That is what
    `for_ever_after.the_pair_is_bound_by_at_least_this` uses, with `_binding`. The second is the
    speed that `leaves_sooner` keeps, multiplied by n.
    """
    case = [
        _share == quantity("10 kg"),
        _stuff == quantity("1 kg m^2 s^-2"),
        _all_pull == quantity("1 m^3 s^-2"),
        _speed == quantity("2 m/s"),
        _slow == quantity("1 m/s"),
        _times == 1,
        _far == quantity("10 m"),
        _nearer == quantity("10 m"),
        _taken == quantity("1 kg m^2 s^-2"),
    ]
    with given(
        _stuff * _nearer <= _share * _all_pull,
        _nearer >= _far,
        _times >= 1,
        _speed**2 * _far >= _slow**2 * _far + 2 * _times * _all_pull,
        _taken * _far == _share * _all_pull,
        example=case,
    ):
        a = show(
            _stuff <= _taken,
            using=[_taken * _nearer >= _taken * _far, (_stuff - _taken) * _nearer <= 0],
        )
        b = show(
            _share * _speed**2 >= _share * _slow**2 + 2 * _times * _taken,
            using=[_speed**2 * _far >= _slow**2 * _far + 2 * _times * _all_pull],
        )
        return a and b


@theorem
def the_pair_has_at_most_what_the_leaver_leaves():
    """m h <= E - n w^2 / 2, from the energy of the three, with X <= P and k P >= P.

    E = m h + n |R'|^2 / 2 - X, as the energy of all three is that of the pair, that of the leaver
    about it, and the pull between them. And |R'|^2 >= R'^2, the part along the line. So
    m h <= E - n R'^2 / 2 + X <= E - n w^2 / 2 - k P + P.
    """
    with given(
        _light * _level <= _energy - _share * _speed**2 / 2 + _stuff,
        _stuff <= _taken,
        _share * _speed**2 >= _share * _slow**2 + 2 * _times * _taken,
        _times >= 1,
        example=[
            _light == quantity("1 kg"),
            _level == quantity("-20 m^2 s^-2"),
            _energy == quantity("0 kg m^2 s^-2"),
            _share == quantity("10 kg"),
            _speed == quantity("2 m/s"),
            _stuff == quantity("1 kg m^2 s^-2"),
            _slow == quantity("1 m/s"),
            _taken == quantity("1 kg m^2 s^-2"),
            _times == 1,
        ],
    ):
        return show(
            _light * _level <= _energy - _share * _slow**2 / 2,
            using=[_times * _taken >= _taken],
        )


@theorem
def a_bound_pair_has_h_below_minus_g_over_A():
    """If n w^2 / 2 - E > G m1 m2 / A, and m h <= E - n w^2 / 2, then h < -g / A, for G m1 m2 = m g.

    The first is 6c of `tree_escapes_sooner`. So the energy of a pair that `leaves_sooner` calls
    bound is at most that of one that is at A and does not move, at every moment.
    """
    with given(
        _light * _level <= _energy - _share * _slow**2 / 2,
        _share * _slow**2 / 2 - _energy > _light * _pull / _reach,
        example=[
            _light == quantity("1 kg"),
            _level == quantity("-20 m^2 s^-2"),
            _energy == quantity("0 kg m^2 s^-2"),
            _share == quantity("10 kg"),
            _slow == quantity("1 m/s"),
            _pull == quantity("1 m^3 s^-2"),
            _reach == quantity("1 m"),
        ],
    ):
        first = show(_light * _level < -_light * _pull / _reach)
        return first and show(
            _level < -_pull / _reach, using=[_light * _level < -_light * _pull / _reach]
        )


@theorem
def the_pair_stays_bound_by_g_over_A():
    """The limit of h is at most -g / A, so it is below 0, for a pair that `leaves_sooner` calls bound.

    So h < -g / A at every moment while r < A and the leaver goes on as `the_sooner_tests_last`
    says, and then so is the limit, as -g / A is a bound that is not strict only for a limit.
    The three parts join by P = n G M / L, the same in each, and by the same E, w, and A.
    That a pair with its nearest point q and farthest Q has g / |h| = q + Q, so this is
    q + Q < A: the apocenter is below A, as it should be, since r < A.
    """
    return (
        the_leaver_takes_this_much_energy()
        and the_pair_has_at_most_what_the_leaver_leaves()
        and a_bound_pair_has_h_below_minus_g_over_A()
    )


# --- 3. A turning point of r that is not a nearest point is not far above d. ---

_turn, _push = unknown("u", "m"), unknown("k", "m^3 s^-2")
_slack = unknown("E'", "m^3 s^-2", above=0)
_size = unknown("eps", "m", above=0)
_wide = unknown("theta", "m^4 s^-2")
_r, _s2 = unknown("r", "m"), unknown("c^2", "m^4 s^-2")


@theorem
def a_turn_of_this_size_is_below_epsilon():
    """With u = r - d and k = g + 2 h r: 2 u k + 2 (-h) u^2 <= theta and k >= -E' give u < epsilon.

    If u >= epsilon, then 2 u (-h u - E') is at most theta. But -h u >= (g / A) epsilon, which is at
    least 2 E', so that is at least -h u^2, and so at least g epsilon^2 / A, and that is above theta.
    """
    with given(
        _level < 0,
        _level * _reach <= -_pull,
        2 * _turn * _push + 2 * (-_level) * _turn**2 <= _wide,
        _push + _slack >= 0,
        2 * _slack * _reach <= _pull * _size,
        _wide * _reach < _pull * _size**2,
        example=[
            _level == quantity("-1 m^2 s^-2"),
            _reach == quantity("10 m"),
            _pull == quantity("6 m^3 s^-2"),
            _turn == quantity("0.05 m"),
            _push == quantity("3 m^3 s^-2"),
            _size == quantity("1 m"),
            _slack == quantity("0.01 m^3 s^-2"),
            _wide == quantity("0.4 m^4 s^-2"),
        ],
    ):
        return show(_turn < _size)


@theorem
def the_value_at_d_is_a_turn():
    """At a standstill of r, 2 h r^2 + 2 g r = c^2, so the value at d is an exact sum in u = r - d.

    It is 2 h d^2 + 2 g d - c^2 = -2 u (g + 2 h r) - 2 (-h) u^2. If the value is at least
    -theta, then 2 u (g + 2 h r) + 2 (-h) u^2 <= theta.
    """
    with given(
        2 * _level * _r**2 + 2 * _pull * _r == _s2,
        2 * _level * _near**2 + 2 * _pull * _near - _s2 >= -_wide,
    ):
        return show(
            2 * (_r - _near) * (_pull + 2 * _level * _r) + 2 * (-_level) * (_r - _near) ** 2
            <= _wide
        )


@theorem
def a_turning_point_is_not_far_above_d():
    """If r' = 0 and r'' >= 0, and the value at d is at least -theta, then r < d + epsilon.

    The value 2 h x^2 + 2 g x - c^2 at x = d, written in the limit values of its parts, is above
    0 if the nearest point q of the limit is at most d (and d is not above the farthest), and the
    limit moves it by at most theta = 2 eta d^2 + eta2 if h is within eta of H and c^2 within eta2
    of C^2. See `the_value_at_d_moves_little`. At r' = 0, r is a root of the quadratic, and r''
    not below 0 says that the slope there is not below -2 E' / r (see
    `r_r_double_prime_is_a_pull_and_a_push`), so r is not far above the smaller root, and so not
    above d + epsilon. For this E' bounds the push of f there, and it is a part of `throughout`
    that it fades.

    The smallness is 2 E' A <= g epsilon and theta A < g epsilon^2, which holds from some time on
    for any epsilon above 0, since E' and theta are as small as asked after some time.
    """
    with given(
        _level < 0,
        _level * _reach <= -_pull,
        _r > 0,
        2 * _level * _r**2 + 2 * _pull * _r == _s2,
        _pull + 2 * _level * _r + _slack >= 0,
        2 * _level * _near**2 + 2 * _pull * _near - _s2 >= -_wide,
        2 * _slack * _reach <= _pull * _size,
        _wide * _reach < _pull * _size**2,
        example=[
            _level == quantity("-1 m^2 s^-2"),
            _reach == quantity("10 m"),
            _pull == quantity("6 m^3 s^-2"),
            _r == quantity("1.001 m"),
            _near == quantity("1 m"),
            _s2 == quantity("10.007998 m^4 s^-2"),
            _size == quantity("1 m"),
            _slack == quantity("0.01 m^3 s^-2"),
            _wide == quantity("0.4 m^4 s^-2"),
        ],
    ):
        return show(
            _r - _near < _size,
            using=[
                the_value_at_d_is_a_turn,
                a_turn_of_this_size_is_below_epsilon.where(
                    [(_turn, _r - _near), (_push, _pull + 2 * _level * _r)]
                ),
            ],
        )


_v2, _xf = unknown("|x'|^2", "m^2 s^-2"), unknown("x.f", "m^2 s^-2")
_f_size = unknown("|f|", "m s^-2", above=0)


@theorem
def r_r_double_prime_is_a_pull_and_a_push():
    """At r' = 0: r'' r^2 = g + 2 h r + r (x.f), for r'' = |x'|^2 / r - g / r^2 + x.f / r.

    In general r'' = (|x'|^2 - r'^2) / r + x.x'' / r, and x'' = -g x / r^3 + f. At r' = 0 the
    first has no r'^2, and h = |x'|^2 / 2 - g / r gives |x'|^2 r = 2 h r + 2 g. So r'' >= 0
    says g + 2 h r >= -r (x.f), where the right side has the size of the push.
    """
    with given(
        _r > 0,
        example=[
            _r == quantity("1 m"),
            _v2 == quantity("2 m^2 s^-2"),
            _pull == quantity("1 m^3 s^-2"),
            _xf == quantity("0 m^2 s^-2"),
        ],
    ):
        h = _v2 / 2 - _pull / _r
        return show(_r**2 * (_v2 / _r - _pull / _r**2 + _xf / _r) == _pull + 2 * h * _r + _r * _xf)


@theorem
def the_push_on_a_turning_point_is_small():
    """r (x.f) >= -2 G m3 A^3 / L^3, from |x.f| <= r |f| and |f| <= 2 G m3 r / L^3 and r <= A.

    So E' = 2 G m3 A^3 / L^3 does. It tends to 0 as L grows.
    """
    with (
        given(_room > 0),
        given(
            _xf >= -_r * _f_size,
            _f_size <= 2 * _third * _r / _room**3,
            _r <= _reach,
            example=[
                _r == quantity("1 m"),
                _reach == quantity("2 m"),
                _room == quantity("10 m"),
                _third == quantity("1 m^3 s^-2"),
                _xf == quantity("0 m^2 s^-2"),
                _f_size == quantity("0.001 m s^-2"),
            ],
        ),
    ):
        a = show(_r**3 <= _reach**3, using=[_r**2 <= _reach**2])
        b = show(
            _r**2 * _f_size <= 2 * _third * _r**3 / _room**3,
            using=[_r * (_r * _f_size) <= _r * (_r * 2 * _third * _r / _room**3)],
        )
        return (
            a
            and b
            and show(
                _r * _xf >= -2 * _third * _reach**3 / _room**3,
                using=[
                    _r**3 <= _reach**3,
                    _r**2 * _f_size <= 2 * _third * _r**3 / _room**3,
                    _r * (_xf + _r * _f_size) >= 0,
                ],
            )
        )


_limit = unknown("H", "m^2 s^-2")
_spin2, _limit2 = unknown("c^2", "m^4 s^-2"), unknown("C^2", "m^4 s^-2")
_eta, _eta2 = unknown("eta", "m^2 s^-2", above=0), unknown("eta2", "m^4 s^-2", above=0)


@theorem
def the_value_at_d_moves_little():
    """If 2 H d^2 + 2 g d >= C^2, h >= H - eta, and c^2 <= C^2 + eta2, the value is >= -theta.

    So theta = 2 eta d^2 + eta2. Here d is any size at which the limit has the value 0 or above.
    """
    with given(
        2 * _limit * _near**2 + 2 * _pull * _near - _limit2 >= 0,
        _level - _limit >= -_eta,
        _spin2 - _limit2 <= _eta2,
    ):
        return show(
            2 * _level * _near**2 + 2 * _pull * _near - _spin2 >= -(2 * _eta * _near**2 + _eta2),
            using=[(_level - _limit + _eta) * _near**2 >= 0],
        )


_spin_value, _spin_limit = unknown("c", "m^2/s"), unknown("C", "m^2/s", above=0)
_spin_err = unknown("eta_c", "m^2/s", above=0)


@theorem
def the_square_of_c_moves_little():
    """If c is within eta_c of C, then c^2 <= C^2 + eta_c (2 C + eta_c): eta2 for the lemmas above."""
    with given(
        _spin_value - _spin_limit <= _spin_err,
        _spin_value - _spin_limit >= -_spin_err,
        example=[
            _spin_value == quantity("3.1 m^2/s"),
            _spin_limit == quantity("3 m^2/s"),
            _spin_err == quantity("0.2 m^2/s"),
        ],
    ):
        return show(
            _spin_value**2 <= _spin_limit**2 + _spin_err * (2 * _spin_limit + _spin_err),
            using=[
                (_spin_err - (_spin_value - _spin_limit))
                * (_spin_err + (_spin_value - _spin_limit))
                >= 0
            ],
        )


_middle = unknown("g / (2 (-H))", "m", above=0)


@theorem
def the_value_at_the_middle():
    """At d = g / (2 (-H)), the top of the parabola, the value is >= 0 if g^2 + 2 H C^2 >= 0.

    It is g^2 / (2 (-H)) - C^2, so this is for the case in which the size is above the farthest
    point of the limit, or the limit is a circle: use the top as the size d.
    """
    with given(
        _limit < 0,
        (-2 * _limit) * _middle == _pull,
        _pull**2 + 2 * _limit * _limit2 >= 0,
        example=[
            _limit == quantity("-1 m^2 s^-2"),
            _middle == quantity("1 m"),
            _pull == quantity("2 m^3 s^-2"),
            _limit2 == quantity("2 m^4 s^-2"),
        ],
    ):
        return show(
            2 * _limit * _middle**2 + 2 * _pull * _middle - _limit2 >= 0,
            using=[
                _pull * _middle == 2 * (-_limit) * _middle**2,
                (-_limit) * (_pull * _middle - _limit2) >= 0,
            ],
        )


@theorem
def the_roots_are_real():
    """g^2 + 2 h c^2 = (g + 2 h r)^2 + 2 (-h) (2 h r^2 + 2 g r - c^2) >= 0, as (r r')^2 is that.

    So the nearest point and the farthest are real numbers at every moment, and in the limit
    too: a number that is at least -(anything above 0) is not below 0.
    """
    with given(_level < 0, 2 * _level * _r**2 + 2 * _pull * _r - _s2 >= 0):
        return show(
            _pull**2 + 2 * _level * _s2 >= 0,
            using=[
                (_pull + 2 * _level * _r) ** 2 >= 0,
                (-_level) * (2 * _level * _r**2 + 2 * _pull * _r - _s2) >= 0,
            ],
        )


# --- 4. A circle. ---

_center = unknown("p0", "m", above=0)
_gap = unknown("v", "m")


@theorem
def a_gap_that_is_small_is_below_epsilon():
    """2 (-H) v^2 <= theta' < 2 (-H) epsilon^2 gives v < epsilon."""
    with given(
        _limit < 0,
        2 * (-_limit) * _gap**2 <= _wide,
        _wide < 2 * (-_limit) * _size**2,
        example=[
            _limit == quantity("-1 m^2 s^-2"),
            _gap == quantity("0.1 m"),
            _wide == quantity("0.1 m^4 s^-2"),
            _size == quantity("1 m"),
        ],
    ):
        first = show(_gap**2 < _size**2)
        return first and show(_gap < _size, using=[_gap**2 < _size**2])


@theorem
def a_circle_makes_the_value_a_square():
    """If the limit has g = -2 H p0 and C^2 = -2 H p0^2, then 2 (-H) (r - p0)^2 <= 2 eta A^2 + eta2.

    Its value is 2 H x^2 + 2 g x - C^2 = 2 H (x - p0)^2, which is the case of one root. At r the
    value of the moving pair is at least 0, as (r r')^2 is that, and is the value of the limit
    plus 2 (h - H) r^2 - (c^2 - C^2) <= 2 eta A^2 + eta2 for r <= A.
    """
    pull, whole = -2 * _limit * _center, -2 * _limit * _center**2
    with given(
        _limit < 0,
        _r > 0,
        _r <= _reach,
        _level - _limit <= _eta,
        _spin2 - whole >= -_eta2,
        2 * _level * _r**2 + 2 * pull * _r - _spin2 >= 0,
        example=[
            _limit == quantity("-1 m^2 s^-2"),
            _r == quantity("2 m"),
            _reach == quantity("3 m"),
            _center == quantity("2 m"),
            _level == quantity("-1 m^2 s^-2"),
            _spin2 == quantity("8 m^4 s^-2"),
            _eta == quantity("0.1 m^2 s^-2"),
            _eta2 == quantity("0.1 m^4 s^-2"),
        ],
    ):
        return show(2 * (-_limit) * (_r - _center) ** 2 <= 2 * _eta * _reach**2 + _eta2)


@theorem
def a_circle_is_not_far_above_d():
    """If the limit is a circle with p0 <= d, then r < d + epsilon from some time on, with no turn.

    The limit is a circle if g^2 + 2 H C^2 = 0. Then g = -2 H p0 for p0 = g / (2 (-H)), and
    C^2 = -2 H p0^2: the quadratic of the limit is 2 H (x - p0)^2. The nearest point q and the
    farthest Q of the limit are p0, so p0 <= d is q <= d. The pair is at most epsilon above p0 at
    every moment where 2 eta A^2 + eta2 < 2 (-H) epsilon^2, which is from some time on.
    """
    return a_circle_makes_the_value_a_square() and a_gap_that_is_small_is_below_epsilon()


# --- 5. The test says yes if q is above d. ---

_margin = unknown("gamma", "m^4 s^-2", above=0)
_test_spin, _test_level = unknown("p", "m^2/s"), unknown("q'", "m^2 s^-2")
_err_c, _err_h = unknown("s", "m^2/s"), unknown("t", "m^2 s^-2")


@theorem
def a_nearest_point_above_d_leaves_a_margin():
    """If 2 (-H) d < g and 2 H d^2 + 2 g d < C^2, then C^2 > g d, so C > 0.

    `2 (-H) d < g` is that d is below the top of the parabola, so that the point d, where the value
    is below 0, is below the smaller root and not above the larger. Then H d + g > g / 2.
    """
    with given(
        _limit < 0,
        2 * (-_limit) * _near < _pull,
        2 * _limit * _near**2 + 2 * _pull * _near - _spin_limit**2 < 0,
        example=[
            _limit == quantity("-1 m^2 s^-2"),
            _near == quantity("1 m"),
            _pull == quantity("6 m^3 s^-2"),
            _spin_limit == quantity("3.5 m^2/s"),
        ],
    ):
        return show(
            _spin_limit**2 > _pull * _near, using=[_near * (_pull + 2 * _limit * _near) > 0]
        )


@theorem
def the_test_says_yes_above_d():
    """With p = c - u and q' = h + v the tests p > 0, q' < 0, and 2 q' d^2 + 2 g d < p^2 hold.

    `never_this_near` asks for these, with u = G m3 A^2 / (w L^2) and v = G m3 S / (w L^2).
    Here s >= eta_c + u and t >= eta + v: how far p and q' can be from C and H. They hold if
    2 t d^2 + 2 C s < gamma, for gamma = C^2 - 2 H d^2 - 2 g d, which is above 0 if q > d, and
    s < C and t < -H. All three tend to 0 as L grows, and the limit is above 0.
    """
    with given(
        _limit < 0,
        _err_c >= 0,
        _err_h >= 0,
        _err_c < _spin_limit,
        _err_h < -_limit,
        2 * _limit * _near**2 + 2 * _pull * _near - _spin_limit**2 <= -_margin,
        _test_spin >= _spin_limit - _err_c,
        _test_level <= _limit + _err_h,
        2 * _err_h * _near**2 + 2 * _spin_limit * _err_c < _margin,
        example=[
            _limit == quantity("-1 m^2 s^-2"),
            _err_c == quantity("0.01 m^2/s"),
            _err_h == quantity("0.01 m^2 s^-2"),
            _spin_limit == quantity("3 m^2/s"),
            _near == quantity("1 m"),
            _pull == quantity("2 m^3 s^-2"),
            _margin == quantity("0.5 m^4 s^-2"),
            _test_spin == quantity("2.995 m^2/s"),
            _test_level == quantity("-0.995 m^2 s^-2"),
        ],
    ):
        a = show(_test_spin > 0)
        b = show(_test_level < 0)
        c = show(
            _test_spin**2 >= _spin_limit**2 - 2 * _spin_limit * _err_c,
            using=[
                _test_spin > 0,
                (_test_spin - (_spin_limit - _err_c)) * (_test_spin + (_spin_limit - _err_c)) >= 0,
                _err_c**2 >= 0,
            ],
        )
        return (
            a
            and b
            and c
            and show(
                2 * _test_level * _near**2 + 2 * _pull * _near - _test_spin**2 < 0,
                using=[
                    _test_spin**2 >= _spin_limit**2 - 2 * _spin_limit * _err_c,
                    _test_level * _near**2 <= (_limit + _err_h) * _near**2,
                ],
            )
        )


# --- 6. The two facts, joined. ---


@theorem
def the_turns_of_the_pair_come_again():
    """If the limit of e is not 0, r has a nearest point and a farthest after every time.

    A nearest point is a time with r' = 0 and r'' >= 0, a farthest one with r' = 0 and r'' <= 0.
    The plan of a proof, which the prover cannot follow for want of functions of time: for u the
    unit vector of the limit E of e, the part X = x.u has X'' = -g X / r^3 + f.u, and
    r = c^2 / g - x.e, so X is r's mirror up to a part that fades. If X were above m > 0 from some
    time on, then X'' <= -g m / A^3 + (what fades) would send X below 0. So X is below 0 at times
    as late as asked, and likewise above 0. A largest value of X in a stretch where it is above 0
    is a time with X' = 0 and X'' <= 0, which is a nearest point to within what fades, and a
    smallest below 0 is a farthest. The condition r > rho is that no hit comes, which is assumed.
    """
    return sorry(
        "textbook, as an argument that is not yet in this language: x'' = -g x / r^3 + f with"
        " r < A, r > rho > 0, |f| <= 2 G m3 r / L^3, L' >= w > 0 and e tending to a vector E that"
        " is not 0 gives, for every T, times t1 and t2 above T at which r' = 0 and r'' >= 0 at t1,"
        " and r' = 0 and r'' <= 0 at t2. Nearest to Chazy 1922 and to the averaging theorems for"
        " a perturbed Kepler orbit; the sketch is in the docstring"
    )


@theorem
def the_pair_comes_within_d_if_its_limit_does():
    """A: if q <= d, then some time r < d (1 + 1/100), so that the steps of `settled_by` see a hit.

    Take d' = the d of the first case below, and epsilon = d' / 200. Then r < d' + epsilon <= d
    (1 + 1/100), as d' <= d. For every eta, eta2, and E' above 0 there is a time after which
    |h - H| <= eta, |c^2 - C^2| <= eta2, and E' is at most what is asked: by
    `the_elements_of_the_pair_have_limits`, `the_square_of_c_moves_little`, and
    `the_push_on_a_turning_point_is_small`. Take them with 2 E' A <= g epsilon and
    (2 eta d'^2 + eta2) A < g epsilon^2. By `the_pair_stays_bound_by_g_over_A`, h < -g / A, so the
    unknown `h * A <= -g` there holds. By `the_roots_are_real` and the limit, g^2 + 2 H C^2 >= 0.

    The cases, with no gap between them, are the cases of q <= d from the top of this file:

    1. 2 H d^2 + 2 g d >= C^2: d' = d, and `the_value_at_d_moves_little` gives the value.
    2. Not 1, and 2 (-H) d >= g: d' = g / (2 (-H)) <= d, and `the_value_at_the_middle` is the
       value at d'. It is a circle exactly when g^2 + 2 H C^2 = 0.

    For a circle (2 with g^2 + 2 H C^2 = 0), `a_circle_is_not_far_above_d` gives r < d' + epsilon
    at every moment from some time on. Not a circle: by `the_turns_of_the_pair_come_again` there
    is a time, as late as asked, with r' = 0 and r'' >= 0. At it, `r_r_double_prime_is_a_pull_and_a
    _push` and `the_push_on_a_turning_point_is_small` give the unknown `_pull + 2 h r + E' >= 0` of
    `a_turning_point_is_not_far_above_d`, whose value is at least -theta by the cases above, and
    so r < d' + epsilon there. If r were at least d (1 + 1/100) at every time, then r > d' there,
    which does not matter: this says that there is a time with r < d (1 + 1/100), and a hit is
    r <= d (1 + 1/100), which is `settled_by`'s margin. A step of `settled_by` that passes this
    time sees it, as its bounds near the end of a step are within d / 200 of the truth.

    **Joined by hand:** the names and units of this file's unknowns with those of the code, that
    the h and c here are the h and c of the pair, the cases, and the last step to `settled_by`.
    """
    return (
        the_pair_stays_bound_by_g_over_A()
        and the_roots_are_real()
        and the_value_at_d_moves_little()
        and the_value_at_the_middle()
        and the_square_of_c_moves_little()
        and the_push_on_a_turning_point_is_small()
        and r_r_double_prime_is_a_pull_and_a_push()
        and a_turning_point_is_not_far_above_d()
        and a_circle_is_not_far_above_d()
        and the_elements_of_the_pair_have_limits()
        and the_turns_of_the_pair_come_again()
    )


@theorem
def the_test_says_yes_when_the_limit_is_above_d():
    """B: if q > d, then `never_this_near` says yes some day.

    q > d is 2 (-H) d < g and 2 H d^2 + 2 g d < C^2. So gamma = C^2 - 2 H d^2 - 2 g d is above 0,
    and C > 0 by `a_nearest_point_above_d_leaves_a_margin`. Take s and t as in
    `the_test_says_yes_above_d`: they are below any size asked from some time on, as eta_c + u
    and eta + v are, by `the_elements_of_the_pair_have_limits` and `the_spin_and_energy_settle_both
    _ways`. Then the three tests of `never_this_near` hold, with the values of p and q' of its
    code, from `the_spin_and_energy_of_the_pair_settle`, which has the same fading terms.

    **Not at every time.** The code asks for a reach A of `every_hold` at the time at which it
    is asked, and one A of the first yes does not carry on, as the list depends on R and r. A reach
    at least q + Q = g / |h| is needed, and the list has A = k r / 8 up to 4 r, so it has to be
    that r >= (q + Q) / 4, and a share of R does not fade. So the yes comes at the times at which
    the pair is far from its nearest point. By `the_turns_of_the_pair_come_again`, r has a farthest
    point after every time, where r is near Q, and then 4 r >= 4 Q - small is above q + Q. For a
    circle, r is near p0 = (q + Q) / 2 always, and 4 r is above q + Q. So some day it says yes.
    That the code takes the A of a farthest point, and keeps h < 0 and c > 0, was checked by
    reading, with the formulas of `the_pair_stays_bound_by_g_over_A` for what 6c asks.

    **Joined by hand:** `never_this_near` is the test of `the_test_says_yes_above_d`, the choice
    of reach just described, and the unknowns with those of the code.
    """
    return (
        a_nearest_point_above_d_leaves_a_margin()
        and the_test_says_yes_above_d()
        and the_spin_and_energy_settle_both_ways()
        and the_elements_of_the_pair_have_limits()
        and the_turns_of_the_pair_come_again()
        and the_pair_stays_bound_by_g_over_A()
    )


@theorem
def the_pair_that_stays_is_decided_in_the_end():
    """A and B together: there is no tie, as in `general_theorem.a_later_hit_is_decided_too`.

    The cases are `q <= d` and `q > d` of the top of this file, and they cover every d. In the
    first, some time r < d (1 + 1/100). In the second, the test says yes some day.
    """
    return (
        the_pair_comes_within_d_if_its_limit_does()
        and the_test_says_yes_when_the_limit_is_above_d()
    )
