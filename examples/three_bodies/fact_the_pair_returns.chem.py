"""The two that stay come back near their nearest point, and what that says about a later hit.

A part of `general_theorem.chem.py`, for `a_later_hit_is_decided_too`. One body has left for good.
The two that stay, with the distance r and the pull g = G (m1 + m2) on each other, are bound, and
are pushed a little by the leaver, with a push that fades. For each unit of their mass, `h` is
their energy and `c` their spin, so that (r r')^2 = P(r) for P(x) = 2 h x^2 + 2 g x - c^2, and
`h = |x'|^2 / 2 - g / r`. A hit is a moment with r = d, where P(d) = (d r')^2 is not below 0.

**No limits are used any more.** The old version of this file took the limits H and C of h and c
(a `sorry` of completeness), and a limit of the nearest distance. Both are gone. What is used is
the bound that `the_spin_and_energy_settle_both_ways` gives from any time t on: for every later s,
h and c are within k_h and k_c of what they are at t, with k_h = G m3 S / (w L(t)^2) and
k_c = G m3 A^2 / (w L(t)^2). Two sizes of the value of P: at d and at d1 = 1.001 d.

**TREE of `the_pair_that_stays_is_decided_in_the_end`**

    the pair that stays is decided in the end
    |- B: P_t(d) < -Delta_t: the test of `never_this_near` says yes ... shown (3)
    |    Delta_t = 2 k_h d^2 + 2 c' k_c, c' = S / 2, S^2 = 2 g A
    |- N: P_t(d) >= -Delta_t and P_t(d1) < 7 mu / 8: r < 1.002 d now .. shown (4)
    |    mu = g d^2 / (500000 A), d1 = 1.001 d, d2 = 1.002 d
    |- F: P_t(d1) >= 7 mu / 8, so P_s(d1) >= 3 mu / 4 for all s >= t .. shown (3)
    |    and then r <= d2 within a time that can be worked out ........ shown (5)
    |- in N and F the steps see r <= 1.003 d, so a hit is said ........ shown (6)
    |- the time: late, as said below .................................. shown (3, 5)

**No `sorry` is left here.** What is shown, for every case:

1. `the_spin_and_energy_settle_both_ways`: after a time, c and h change by at most K / L^2.
2. `the_pair_stays_bound_by_g_over_A`: h < -g / A at every moment, if r < A for ever.
3. The value P at d and at d1, what the test asks, and the named size of L.
4. `a_pair_with_a_small_value_at_the_first_margin_is_below_the_second`, from a parabola that opens
   down.
5. `the_pair_comes_down_to_d2_in_a_time`: z = r r' / (r - d1) falls at a fixed rate until r <= d2.
6. `a_step_that_is_passed_never_came_within_1003_thousandths`.

**Why there is no tie.** One of two numbers is below a bound, or it is not: B, N, or F. In B the test
holds with room to spare, at least k_c^2. So bounds that are tight enough say yes as well.

**What "late" is.** All is said at one moment t, with its A, w, S, and L = R - A. Late means that L is
at least as great as each of these asks: `from_a_named_size_of_L_every_smallness_holds` (N and B),
`the_push_fades_enough` with e = 3 mu / 4 (F), `for_ever_parting.the_length_from_the_energy_passes_
in_the_end` (that this A may be used), and d, which the code asks. Which of them asks for most
depends on the start: for a slow leaver it is the first, and for a fast one the second. A may be
another number at a later t. It tends to a number above 0, as the leaver's speed does, so what is
asked of L stays below some number, and L grows past it. From then on every moment is late.

**Why d2 is 1.002 d and not 1.01 d.** A is said for a distance within 1.01 d *at the end of a step*.
In the middle of a step a distance of 1.009 d may be passed over, and rightly. Only one below
1.003 d never is. So a proof that stops at 1.01 d would not show that a hit is said.

**What is joined by hand,** by reading:

- That the unknowns of the small theorems are the same numbers, as in `for_ever_parting`.
- That the code of `never_this_near` computes the test of `the_test_says_yes_when_the_value_at_d_
  is_below_minus_delta`, with p = c - k_c, q' = h + k_h. It looks at reaches A of three kinds, from
  `every_hold`. The third, 5/4 and 2 times G m1 m2 / (n R'^2 / 2 - E), does not depend on where the
  pair is in its turn, by `for_ever_parting.the_length_from_the_energy_passes_in_the_end`. It has to be at least g / |h|, which
  `the_pair_stays_bound_by_g_over_A` gives.
- That h and c here are those of the pair, with the push of `for_ever_parting`:
  |f| <= 2 G m3 A / L^3.
- The three cases of the moment t, and that the run gets to that moment with errors below d / 2000
  (`settled_by_proof`, for enough bits).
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

    `the_spin_and_energy_of_the_pair_settle` of `for_ever_parting` has the facts for one way of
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
    """X <= P and n R'^2 >= n w^2 + 2 k P, for P = n G M / L.

    This is from e >= L and R'^2 >= w^2 + 2 k G M / L.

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
    """The limit of h is at most -g / A, so below 0, for a pair that `leaves_sooner` calls bound.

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


# --- 3. No limits: a late moment either says yes, or the pair comes near d. ---
#
# P_s(x) = 2 h x^2 + 2 g x - c^2 is the value at x at the time s. At each moment (r r')^2 = P(r), so
# P(r) >= 0, and a hit is a moment with r = d, where P(d) = (d r')^2 is not below 0.

_r, _s2 = unknown("r", "m"), unknown("c^2", "m^4 s^-2")
_cmax = unknown("c most", "m^2/s", above=0)  # S / 2, so c^2 <= g A / 2, see below
_kc, _kh = unknown("k_c", "m^2/s", above=0), unknown("k_h", "m^2 s^-2", above=0)
_gap_h, _gap_c = unknown("h at s", "m^2 s^-2"), unknown("c at s", "m^2/s")


@theorem
def the_roots_are_real():
    """g^2 + 2 h c^2 = (g + 2 h r)^2 + 2 (-h) (2 h r^2 + 2 g r - c^2) >= 0, as (r r')^2 is that.

    So the nearest point and the farthest are real numbers at every moment.
    """
    with given(_level < 0, 2 * _level * _r**2 + 2 * _pull * _r - _s2 >= 0):
        return show(
            _pull**2 + 2 * _level * _s2 >= 0,
            using=[
                (_pull + 2 * _level * _r) ** 2 >= 0,
                (-_level) * (2 * _level * _r**2 + 2 * _pull * _r - _s2) >= 0,
            ],
        )


@theorem
def the_spin_is_at_most_so_much():
    """c^2 <= g A / 2, if h A <= -g, A > 0 and (r r')^2 >= 0 at some r > 0.

    Here (r r')^2 = 2 h r^2 + 2 g r - c^2 >= 0, so c^2 <= 2 h r^2 + 2 g r, which has the largest
    value g^2 / (2 (-h)) over r, and (-h) >= g / A makes that at most g A / 2. So c <= S / 2 for
    S^2 = 2 g A, which is `c most` here.
    """
    with given(
        _reach > 0,
        _level * _reach <= -_pull,
        _level < 0,
        _s2 >= 0,
        2 * _level * _r**2 + 2 * _pull * _r - _s2 >= 0,
        example=[
            _reach == quantity("2 m"),
            _level == quantity("-1 m^2 s^-2"),
            _pull == quantity("1 m^3 s^-2"),
            _r == quantity("0.5 m"),
            _s2 == quantity("0.25 m^4 s^-2"),
        ],
    ):
        return show(
            2 * _s2 * _reach <= _pull * _reach**2,
            using=[_s2 * (-_level * _reach - _pull) >= 0, the_roots_are_real],
        )


@theorem
def the_value_at_d_is_at_least_minus_c_squared():
    """If r > d > 0, h < 0 and P(r) >= 0, then P(d) >= -c^2.

    Both are the values of the parabola P, which opens down. P(0) = -c^2 and P(r) >= 0, so at d
    between 0 and r it is at least the chord, which is at least -c^2. Exactly:
    r P(d) = d P(r) + 2 (-h) d r (r - d) - c^2 (r - d).
    """
    with given(
        _r > _near,
        _near > 0,
        _level < 0,
        _s2 >= 0,
        2 * _level * _r**2 + 2 * _pull * _r - _s2 >= 0,
        example=[
            _r == quantity("2 m"),
            _near == quantity("1 m"),
            _level == quantity("-1 m^2 s^-2"),
            _pull == quantity("3 m^3 s^-2"),
            _s2 == quantity("1 m^4 s^-2"),
        ],
    ):
        return show(
            2 * _level * _near**2 + 2 * _pull * _near - _s2 >= -_s2,
            using=[
                _near * (2 * _level * _r**2 + 2 * _pull * _r - _s2) >= 0,
                (-_level) * _near * _r * (_r - _near) >= 0,
                _s2 * (_r - _near) >= 0,
            ],
        )


@theorem
def the_test_says_yes_when_the_value_at_d_is_below_minus_delta():
    """If P(d) < -(2 k_h d^2 + 2 c' k_c) for c <= c', then the test of `never_this_near` says yes.

    The test asks p = c - k_c > 0, q' = h + k_h < 0, and 2 q' d^2 + 2 g d < p^2. Here k_c and k_h
    are the fading terms G m3 A^2 / (w L^2) and G m3 S / (w L^2) of the code, and c' = S / 2.

    - p > 0: if c <= k_c then c^2 <= c' k_c, and P(d) >= -c^2 (`the_value_at_d_is_at_least_minus_c_
      squared`) would not be below -2 c' k_c. So c > k_c, and in fact c > 2 k_c.
    - q' < 0 is asked: k_h <= g / A < -h.
    - The last: p^2 >= c^2 - 2 c' k_c, and P(d) < -2 k_h d^2 - 2 c' k_c says 2 (h + k_h) d^2 + 2 g d
      < c^2 - 2 c' k_c.

    It holds with k_c^2 to spare, so bounds on p and q' that are tight enough say it too. This is the
    whole of B, and it needs no limit and no later time.
    """
    with given(
        _level < 0,
        _spin >= 0,
        _spin <= _cmax,
        _kh < -_level,
        2 * _level * _near**2 + 2 * _pull * _near - _spin**2 >= -(_spin**2),
        2 * _level * _near**2 + 2 * _pull * _near - _spin**2
        < -(2 * _kh * _near**2 + 2 * _cmax * _kc),
        example=[
            _level == quantity("-1 m^2 s^-2"),
            _spin == quantity("3 m^2/s"),
            _cmax == quantity("4 m^2/s"),
            _kh == quantity("0.01 m^2 s^-2"),
            _kc == quantity("0.01 m^2/s"),
            _near == quantity("1 m"),
            _pull == quantity("2 m^3 s^-2"),
        ],
    ):
        big = show(_spin > 2 * _kc, using=[(_cmax - _spin) * _kc >= 0])
        return (
            big
            and show(_spin - _kc > 0)
            and show(_level + _kh < 0)
            and show(
                2 * (_level + _kh) * _near**2 + 2 * _pull * _near < (_spin - _kc) ** 2 - _kc**2,
                using=[(_cmax - _spin) * _kc >= 0, _kc**2 >= 0],
            )
        )


@theorem
def the_value_at_x_moves_little_later():
    """If h and c are within k_h and k_c of those at s, P_s(x) >= P(x) - 2 x^2 k_h - 2 c' k_c.

    For c and c at s both in 0 to c'. This is after the time, for each s later: it is the bound
    that `the_spin_and_energy_settle_both_ways` gives, and nothing about a limit. P_s(x) - P(x)
    = 2 (h at s - h) x^2 - (c at s^2 - c^2) and (c at s^2 - c^2) = (c at s - c)(c at s + c).
    """
    x = _near
    with given(
        _near > 0,
        _gap_h - _level >= -_kh,
        _gap_c - _spin <= _kc,
        _gap_c - _spin >= -_kc,
        _spin >= 0,
        _gap_c >= 0,
        _spin <= _cmax,
        _gap_c <= _cmax,
        example=[
            _near == quantity("1 m"),
            _gap_h == quantity("-1 m^2 s^-2"),
            _level == quantity("-1 m^2 s^-2"),
            _kh == quantity("0.1 m^2 s^-2"),
            _gap_c == quantity("3 m^2/s"),
            _spin == quantity("3 m^2/s"),
            _kc == quantity("0.1 m^2/s"),
            _cmax == quantity("4 m^2/s"),
        ],
    ):
        return show(
            2 * _gap_h * x**2 + 2 * _pull * x - _gap_c**2
            >= 2 * _level * x**2 + 2 * _pull * x - _spin**2 - 2 * _kh * x**2 - 2 * _cmax * _kc,
            using=[
                (_gap_h - _level + _kh) * x**2 >= 0,
                (_kc - (_gap_c - _spin)) * (_gap_c + _spin) >= 0,
                (_kc + (_gap_c - _spin)) * (_gap_c + _spin) >= 0,
                _kc * (2 * _cmax - _gap_c - _spin) >= 0,
            ],
        )


# --- 4. A parabola that opens down, about its chord. ---
_ck_, _cg_, _cc2_ = unknown("k", "m^2 s^-2"), unknown("g", "m^3 s^-2"), unknown("c2", "m^4 s^-2")
_ca_, _cb_, _cr_ = unknown("a", "m"), unknown("b", "m"), unknown("r", "m")
_ckk_ = unknown("kappa", "m^2 s^-2", above=0)
_cm1_, _cm2_ = unknown("m1", "m", above=0), unknown("m2", "m", above=0)
_cdelta_ = unknown("Delta", "m^4 s^-2", above=0)
_cw_ = (_cb_ - _ca_) * (_cr_ - _cb_)


def _cP_(x):
    return -_ck_ * x**2 + 2 * _cg_ * x - _cc2_


_cEX_ = [
    _ca_ == quantity("1 m"),
    _cb_ == quantity("2 m"),
    _cr_ == quantity("4 m"),
    _ck_ == quantity("2 m^2 s^-2"),
    _ckk_ == quantity("1 m^2 s^-2"),
    _cg_ == quantity("5 m^3 s^-2"),
    _cc2_ == quantity("1 m^4 s^-2"),
    _cm1_ == quantity("1 m"),
    _cm2_ == quantity("1 m"),
    _cdelta_ == quantity("5 m^4 s^-2"),
]


@theorem
def the_two_gaps_multiply():
    """(b - a) (r - b) >= m1 m2 if b - a >= m1 and r - b >= m2."""
    with given(_cb_ - _ca_ >= _cm1_, _cr_ - _cb_ >= _cm2_, example=_cEX_):
        return show(_cw_ >= _cm1_ * _cm2_, using=[(_cb_ - _ca_ - _cm1_) * (_cr_ - _cb_) >= 0])


@theorem
def the_chord_identity():
    """(r - a) P(b) = (r - b) P(a) + (b - a) P(r) + k (b - a) (r - b) (r - a)."""
    return show(
        (_cr_ - _ca_) * _cP_(_cb_)
        == (_cr_ - _cb_) * _cP_(_ca_) + (_cb_ - _ca_) * _cP_(_cr_) + _ck_ * _cw_ * (_cr_ - _ca_)
    )


@theorem
def the_curve_term_is_at_least():
    """k (b - a) (r - b) >= kappa m1 m2."""
    with given(_ck_ >= _ckk_, _cw_ >= _cm1_ * _cm2_, example=_cEX_):
        return show(
            _ck_ * _cw_ >= _ckk_ * _cm1_ * _cm2_,
            using=[(_ck_ - _ckk_) * _cw_ >= 0, _ckk_ * (_cw_ - _cm1_ * _cm2_) >= 0],
        )


@theorem
def the_chord_terms_are_not_below_minus_delta():
    """(r - b) (P(a) + Delta) + (b - a) P(r) + (b - a) Delta >= 0, for b > a, r > b."""
    with given(_cb_ > _ca_, _cr_ > _cb_, _cP_(_ca_) >= -_cdelta_, _cP_(_cr_) >= 0, example=_cEX_):
        return show(
            (_cr_ - _cb_) * (_cP_(_ca_) + _cdelta_)
            + (_cb_ - _ca_) * _cP_(_cr_)
            + (_cb_ - _ca_) * _cdelta_
            >= 0,
            using=[
                (_cr_ - _cb_) * (_cP_(_ca_) + _cdelta_) >= 0,
                (_cb_ - _ca_) * _cP_(_cr_) >= 0,
                (_cb_ - _ca_) * _cdelta_ >= 0,
            ],
        )


@theorem
def the_curve_term_times_the_span_is_not_below_0():
    """(r - a) (k (b - a) (r - b) - kappa m1 m2) >= 0."""
    with given(_cr_ - _ca_ > 0, _ck_ * _cw_ >= _ckk_ * _cm1_ * _cm2_, example=_cEX_):
        return show(
            (_cr_ - _ca_) * (_ck_ * _cw_ - _ckk_ * _cm1_ * _cm2_) >= 0,
            using=[(_cr_ - _ca_) * (_ck_ * _cw_ - _ckk_ * _cm1_ * _cm2_) >= 0],
        )


@theorem
def the_value_at_b_times_the_span_is_not_below_0():
    """(r - a) (P(b) + Delta - kappa m1 m2) >= 0, by the identity and the two parts."""
    with given(
        _cb_ > _ca_,
        _cr_ > _cb_,
        _cr_ - _ca_ > 0,
        _cP_(_ca_) >= -_cdelta_,
        _cP_(_cr_) >= 0,
        _ck_ * _cw_ >= _ckk_ * _cm1_ * _cm2_,
        example=_cEX_,
    ):
        return show(
            (_cr_ - _ca_) * (_cP_(_cb_) + _cdelta_ - _ckk_ * _cm1_ * _cm2_) >= 0,
            using=[
                the_chord_identity,
                the_chord_terms_are_not_below_minus_delta,
                the_curve_term_times_the_span_is_not_below_0,
            ],
        )


_cp_, _cx_ = unknown("p", "m", above=0), unknown("x", "m^4 s^-2")


@theorem
def a_positive_factor_can_be_taken_off():
    """If p > 0 and p x >= 0 then x >= 0."""
    with given(_cp_ * _cx_ >= 0, example=[_cp_ == quantity("1 m"), _cx_ == quantity("1 m^4 s^-2")]):
        return show(_cx_ >= 0)


@theorem
def a_parabola_that_opens_down_is_above_its_chord_by_k_times_the_gaps():
    """P(b) >= -Delta + kappa m1 m2, for P(x) = -k x^2 + 2 g x - c^2 with k >= kappa > 0."""
    with given(
        _cb_ - _ca_ >= _cm1_,
        _cr_ - _cb_ >= _cm2_,
        _ck_ >= _ckk_,
        _cP_(_ca_) >= -_cdelta_,
        _cP_(_cr_) >= 0,
        example=_cEX_,
    ):
        return show(
            _cP_(_cb_) >= -_cdelta_ + _ckk_ * _cm1_ * _cm2_,
            using=[
                the_two_gaps_multiply,
                the_curve_term_is_at_least,
                the_value_at_b_times_the_span_is_not_below_0,
                a_positive_factor_can_be_taken_off.where(
                    [(_cp_, _cr_ - _ca_), (_cx_, _cP_(_cb_) + _cdelta_ - _ckk_ * _cm1_ * _cm2_)]
                ),
            ],
        )


_d1, _d2 = 1001 * _near / 1000, 1002 * _near / 1000
_delta = unknown("Delta", "m^4 s^-2", above=0)


@theorem
def a_pair_with_a_small_value_at_the_first_margin_is_below_the_second():
    """If P(d) >= -Delta, P(r) >= 0, r >= 1.002 d: P(1.001 d) >= -Delta + g d^2 / (500000 A).

    The contrapositive says: if P(1.001 d) + Delta is below g d^2 / (500000 A), then r is below
    1.002 d. This is the case "N" of the file: the value at d1 = 1.001 d is small, so that the whole
    orbit is nearer than d2 = 1.002 d, and the pair is so near now that a step cannot pass over it.

    P opens down with 2 (-h) >= 2 g / A, so at d1, between d and r by at least d / 1000 on each
    side, it is above the chord by at least (2 g / A) (d / 1000)^2: that is the lemma above.
    """
    with given(
        _near > 0,
        _reach > 0,
        _level * _reach <= -_pull,
        _r >= _d2,
        2 * _level * _near**2 + 2 * _pull * _near - _s2 >= -_delta,
        2 * _level * _r**2 + 2 * _pull * _r - _s2 >= 0,
        example=[
            _near == quantity("1 m"),
            _reach == quantity("4 m"),
            _level == quantity("-1 m^2 s^-2"),
            _pull == quantity("2 m^3 s^-2"),
            _r == quantity("1.5 m"),
            _s2 == quantity("1 m^4 s^-2"),
            _delta == quantity("1 m^4 s^-2"),
        ],
    ):
        return show(
            2 * _level * _d1**2 + 2 * _pull * _d1 - _s2
            >= -_delta + 2 * _pull / _reach * (_near / 1000) * (_near / 1000),
            using=[
                a_parabola_that_opens_down_is_above_its_chord_by_k_times_the_gaps.where(
                    [
                        (_ck_, -2 * _level),
                        (_cg_, _pull),
                        (_cc2_, _s2),
                        (_ca_, _near),
                        (_cb_, _d1),
                        (_cr_, _r),
                        (_ckk_, 2 * _pull / _reach),
                        (_cm1_, _near / 1000),
                        (_cm2_, _near / 1000),
                        (_cdelta_, _delta),
                    ]
                )
            ],
        )


_root, _slow_w = unknown("S", "m^2/s", above=0), unknown("w", "m/s", above=0)
_big = unknown("L", "m", above=0)


@theorem
def from_a_named_size_of_L_every_smallness_holds():
    """From L^2 g d^2 w >= 4000000 A G m3 S (8 d^2 + A^2): Theta <= mu / 8 and k_h < g / A.

    Here k_h = G m3 S / (w L^2), k_c = G m3 A^2 / (w L^2), c' = S / 2, Theta = 8 d^2 k_h + 2 c' k_c,
    and mu = g d^2 / (500000 A). With L(t) >= L(0) + w t it comes by a time that can be
    named: L(0) + w t >= L*, for L*^2 = 4000000 A G m3 S (8 d^2 + A^2) / (g d^2 w). No limit: after
    that, and for every s later than t, `the_value_at_x_moves_little_later` gives
    P_s(x) >= P_t(x) - Theta for x up to 2 d.
    """
    k_h = _third * _root / (_slow_w * _big**2)
    k_c = _third * _reach**2 / (_slow_w * _big**2)
    mu = _pull * _near**2 / (500000 * _reach)
    with given(
        _big > 0,
        _big**2 * _pull * _near**2 * _slow_w
        >= 4000000 * _reach * _third * _root * (8 * _near**2 + _reach**2),
        example=[
            _big == quantity("10000 m"),
            _pull == quantity("1 m^3 s^-2"),
            _slow_w == quantity("1 m/s"),
            _third == quantity("1 m^3 s^-2"),
            _root == quantity("1 m^2/s"),
            _near == quantity("1 m"),
            _reach == quantity("2 m"),
        ],
    ):
        small = show(8 * _near**2 * k_h + 2 * (_root / 2) * k_c <= mu / 8)
        return small and show(k_h < _pull / _reach, using=[8 * _near**2 * k_h <= mu / 8])


# --- 5. The pair comes near: one number that falls all the time. ---
#
# With q = d1 and x = r - q, take z = r r' / x. While r > q it falls, at a rate that is never small,
# whatever the shape of the orbit and wherever the pair is in its turn. And z cannot fall for ever,
# as |r r'| <= S and x is at least a gap. So r comes within that gap of q. There are no stages.

_dist, _in = unknown("r", "m", above=0), unknown("r'", "m/s")
_bend, _jerk = unknown("r''", "m s^-2"), unknown("jerk", "m s^-3")
_side = unknown("f", "m s^-2")  # the push of the leaver along r
_q, _gap = unknown("q", "m", above=0), unknown("gap", "m", above=0)
_over = _dist - _q
_drop = (_in**2 + _dist * _bend) * _over - _dist * _in**2  # z' = drop / x^2
_hh = _in**2 / 2 + _s2 / (2 * _dist**2) - _pull / _dist  # h, from |v|^2 = r'^2 + c^2 / r^2
_at_q = 2 * _hh * _q**2 + 2 * _pull * _q - _s2  # P(q)
_slope = _pull + 2 * _hh * _q  # half the slope of P at q


@theorem
def z_changes_at_the_rate_drop_over_x_squared():
    """z = r r' / x has z' = drop / x^2, for drop = (r'^2 + r r'') x - r r'^2."""
    with given(_over > 0):
        return show(change(_dist * _in / _over, [(_dist, _in), (_in, _bend)]) == _drop / _over**2)


@theorem
def the_drop_is_minus_P_at_q_less_the_slope():
    """drop r = - P(q) - slope x + f r^2 x, with r'' = c^2 / r^3 - g / r^2 + f.

    It is exact, with h and c as they are at that moment. How they change does not come in.
    """
    bend = _s2 / _dist**3 - _pull / _dist**2 + _side
    drop = (_in**2 + _dist * bend) * _over - _dist * _in**2
    return show(drop * _dist == -_at_q - _slope * _over + _side * _dist**2 * _over)


@theorem
def P_at_r_from_P_at_q():
    """(r r')^2 = P(q) + 2 slope x + 2 h x^2: the parabola P, written about q."""
    return show(_dist**2 * _in**2 == _at_q + 2 * _slope * _over + 2 * _hh * _over**2)


_pq, _sl, _y2 = (
    unknown("P(q)", "m^4 s^-2"),
    unknown("slope", "m^3 s^-2"),
    unknown("y^2", "m^4 s^-2"),
)
_ox = unknown("x", "m", above=0)


@theorem
def the_slope_takes_at_most_half():
    """- slope x <= P(q) / 2, for h < 0. This is what a pair near a circle needs.

    There q can be past the middle of the orbit, and the slope below 0. But P(r) is not below 0.
    """
    with given(_y2 >= 0, _level < 0, _y2 == _pq + 2 * _sl * _ox + 2 * _level * _ox**2):
        return show(-_sl * _ox <= _pq / 2, using=[(-_level) * _ox**2 >= 0])


_dr = unknown("drop", "m^3 s^-2")
_least_p = unknown("e", "m^4 s^-2", above=0)
_side_most = unknown("F", "m s^-2", above=0)


@theorem
def the_drop_is_below_0_by_a_fixed_number():
    """drop <= - e / (4 A), if P(q) >= e, the push f is at most F, and 4 F A^3 <= e."""
    with given(
        _dist <= _reach,
        _ox <= _reach,
        _pq >= _least_p,
        -_sl * _ox <= _pq / 2,
        _dr * _dist == -_pq - _sl * _ox + _side * _dist**2 * _ox,
        _side <= _side_most,
        4 * _side_most * _reach**3 <= _least_p,
        example=[
            _dist == quantity("1 m"),
            _reach == quantity("2 m"),
            _ox == quantity("1 m"),
            _pq == quantity("4 m^4 s^-2"),
            _least_p == quantity("4 m^4 s^-2"),
            _sl == quantity("0 m^3 s^-2"),
            _side == quantity("0 m s^-2"),
            _side_most == quantity("0.1 m s^-2"),
            _dr == quantity("-4 m^3 s^-2"),
        ],
    ):
        push = show(
            _side * _dist**2 * _ox <= _side_most * _reach**3,
            using=[
                (_side_most - _side) * _dist**2 * _ox >= 0,
                _side_most * (_reach - _ox) * _dist**2 >= 0,
                _side_most * _reach * (_reach**2 - _dist**2) >= 0,
            ],
        )
        drop = show(
            _dr * _dist <= -_least_p / 4,
            using=[_side * _dist**2 * _ox <= _side_most * _reach**3],
        )
        return (
            push
            and drop
            and show(
                _dr * _reach <= -_least_p / 4,
                using=[_dr * _dist <= -_least_p / 4, _dr <= 0, (_reach - _dist) * _dr <= 0],
            )
        )


@theorem
def z_falls_at_a_fixed_rate():
    """z' = drop / x^2 <= - e / (4 A^3), as x <= A."""
    with given(_ox <= _reach, _dr * _reach <= -_least_p / 4):
        return show(
            _dr / _ox**2 <= -_least_p / (4 * _reach**3),
            using=[
                _dr <= -_least_p / (4 * _reach),
                _dr * _reach**2 <= _dr * _ox**2,
                _dr * _reach**3 <= -_least_p / 4 * _ox**2,
            ],
        )


@theorem
def the_push_fades_enough():
    """F = 2 G m3 A / L^3 has 4 F A^3 <= e, from L^3 e >= 8 G m3 A^4 on: a named size of L."""
    far = unknown("L", "m", above=0)
    with given(far**3 * _least_p >= 8 * _third * _reach**4):
        return show(4 * (2 * _third * _reach / far**3) * _reach**3 <= _least_p)


@theorem
def r_times_its_speed_is_at_most_S():
    """(r r')^2 = 2 h r^2 + 2 g r - c^2 <= 2 g A = S^2, for h < 0 and r <= A."""
    with given(_level < 0, _s2 >= 0, _dist <= _reach):
        return show(
            2 * _level * _dist**2 + 2 * _pull * _dist - _s2 <= 2 * _pull * _reach,
            using=[(-_level) * _dist**2 >= 0, _pull * (_reach - _dist) >= 0],
        )


@theorem
def the_pair_comes_within_the_gap_in_a_time():
    """If z' <= - kappa while r > q + gap, then r <= q + gap within (z + S / gap) / kappa.

    `counts_down` is z + S / gap. While r > q + gap it is above 0, as r r' >= - S and x > gap.
    """
    fast, kappa = unknown("S", "m^2/s", above=0), unknown("kappa", "m s^-2", above=0)
    with given(_over > 0):
        return happens(
            _dist <= _q + _gap,
            [(_dist, _in), (_in, _bend), (_bend, _jerk)],
            counts_down=_dist * _in / _over + fast / _gap,
            by=kappa,
            throughout=[_over > 0, _dist * _in >= -fast, _drop / _over**2 <= -kappa],
            example=[
                _dist == quantity("3 m"),
                _in == quantity("0 m/s"),
                _bend == quantity("-1 m s^-2"),
                _q == quantity("1 m"),
                _gap == quantity("1 m"),
                fast == quantity("1 m^2/s"),
                kappa == quantity("0.1 m s^-2"),
            ],
        )


@theorem
def the_pair_comes_down_to_d2_in_a_time():
    """F: if P_s(d1) >= 3 mu / 4 for every s from t on, then r <= d2 = 1.002 d some time after t.

    With q = d1 = 1.001 d, gap = d / 1000, e = 3 mu / 4 and kappa = e / (4 A^3). The time is at
    most (z + S / gap) / kappa, with z as it is at t. **Joined by hand:** the `drop`, x, slope,
    and P(q) of one theorem are the formulas of that name in the others,
    and h < 0 and r <= A hold for ever.
    That r > q until the goal is met is so, as the goal is r <= q + gap.
    """
    return (
        z_changes_at_the_rate_drop_over_x_squared()
        and the_drop_is_minus_P_at_q_less_the_slope()
        and P_at_r_from_P_at_q()
        and the_slope_takes_at_most_half()
        and the_drop_is_below_0_by_a_fixed_number()
        and z_falls_at_a_fixed_rate()
        and the_push_fades_enough()
        and r_times_its_speed_is_at_most_S()
        and the_pair_comes_within_the_gap_in_a_time()
    )


# --- 6. What the steps see. ---


@theorem
def a_step_that_is_passed_never_came_within_1003_thousandths():
    """If `_advance` passes a step with errors of at most d / 2000, then r > 1.003 d all through it.

    `_no_nearer_than` gives 255/256 of `root`, which is at most |p|, the length of the arrow that
    the solver holds. The step is passed only if that is at least d. The true length r is within
    the error u of |p|, and u is at most d / 2000 for enough bits (`settled_by_proof.enough_bits_
    keep_every_error_below_any_margin`). So |p| >= 256 d / 255 and r >= 1.0039 d - 0.0005 d.

    So a moment with r <= 1.003 d is never stepped over, and as steps pass any time, A is said. A
    moment with r below 1.01 d only may be stepped over, so d2 has to be below 1.003 d.
    """
    root, held = unknown("root", "m", above=0), unknown("|p|", "m", above=0)
    true, off = unknown("r", "m"), unknown("u", "m")
    with given(
        exact("255/256") * root >= _near, root <= held, true >= held - off, off <= _near / 2000
    ):
        return show(true > exact("1003/1000") * _near)


@theorem
def a_late_moment_that_is_not_a_yes_has_a_hit_to_come():
    """A: at a late moment t where the test does not say yes, r <= 1.002 d now or later.

    - The moment is late, as the top of this file says.
    - Not yes: P_t(d) >= -Delta_t. By `the_value_at_d_is_at_least_minus_c_squared`, B above covers
      c <= k_c too.
    - Case N, P_t(d1) < 7 mu / 8: `a_pair_with_a_small_value_at_the_first_margin_is_below_the_
      second` with Delta = Delta_t <= mu / 8 shows r_t < d2, so r_t < 1.002 d now.
    - Case F, P_t(d1) >= 7 mu / 8: for each s >= t, `the_value_at_x_moves_little_later` with x = d1
      gives P_s(d1) >= 7 mu / 8 - Theta >= 3 mu / 4, and `the_pair_comes_down_to_d2_in_a_time`.

    **Joined by hand:** the case split, the values of Delta_t and Theta from k_h and k_c, x = d1 in
    `the_value_at_x_moves_little_later` (that lemma is for x between 0 and 2 d), and that a
    step with such a moment in it is not passed (`a_step_that_is_passed_never_came_within_1003_
    thousandths`), so that `settled_by` says A.
    """
    return (
        the_roots_are_real()
        and the_spin_is_at_most_so_much()
        and the_value_at_d_is_at_least_minus_c_squared()
        and the_value_at_x_moves_little_later()
        and a_pair_with_a_small_value_at_the_first_margin_is_below_the_second()
        and from_a_named_size_of_L_every_smallness_holds()
        and the_pair_comes_down_to_d2_in_a_time()
        and a_step_that_is_passed_never_came_within_1003_thousandths()
    )


@theorem
def the_test_says_yes_when_the_value_at_d_is_low_enough():
    """B: at a late moment with P_t(d) < -Delta_t, `never_this_near` says yes. No later time.

    The three parts: `the_value_at_d_is_at_least_minus_c_squared` (the case c <= k_c),
    `the_test_says_yes_when_the_value_at_d_is_below_minus_delta`, and k_h < g / A from
    `from_a_named_size_of_L_every_smallness_holds`, with `the_pair_stays_bound_by_g_over_A`.
    The reach A is one number, from the third kind of `every_hold` (see the top). **Joined by
    hand:** that the code computes p and q' as here.
    """
    return (
        the_spin_and_energy_settle_both_ways()
        and the_pair_stays_bound_by_g_over_A()
        and the_value_at_d_is_at_least_minus_c_squared()
        and the_test_says_yes_when_the_value_at_d_is_below_minus_delta()
        and from_a_named_size_of_L_every_smallness_holds()
    )


@theorem
def the_pair_that_stays_is_decided_in_the_end():
    """A and B together: no tie, as in `general_theorem.a_later_hit_is_decided_too`.

    At a late moment, P_t(d) < -Delta_t (B: the test says yes, for ever) or not (A: a hit within
    1.002 d, now or later). Two numbers are compared, and there is no case left over. There is no
    limit in either. N and F use that a hit is said from 1.003 d on, and not only from d on.
    """
    return (
        a_late_moment_that_is_not_a_yes_has_a_hit_to_come()
        and the_test_says_yes_when_the_value_at_d_is_low_enough()
    )
