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
k_c = G m3 A^2 / (w L(t)^2). Two sizes of the value of P: at d and at d1 = 1.005 d.

**TREE of `the_pair_that_stays_is_decided_in_the_end`** (shown / textbook / in words / open)

    the pair that stays is decided in the end ........................... from the parts
    |- B: P_t(d) < -Delta_t, the test of `never_this_near` says yes .... shown (3.1 to 3.4)
    |    Delta_t = 2 k_h d^2 + 2 c' k_c, c' = S / 2, S^2 = 2 g A
    |- N: P_t(d) >= -Delta_t and P_t(d1) < 7 mu / 8: r_t < 1.01 d now ... shown (4)
    |    mu = g d^2 / (20000 A)
    |- F: P_t(d1) >= 7 mu / 8: then P_s(d1) >= 3 mu / 4 for all s >= t ... shown (3.3, 3.5)
    |    |- r <= d1 within a time ........................................ the sorry below
    |         |- the regions of (u, y) cover every state ................. shown (5)
    |         |- each stage ends in a time, if its rate bound holds ...... shown (5, `happens`)
    |         |- the rate bounds kappa_a, kappa_b ........................ in words, algebra
    |         |- a region stays until the goal of its stage .............. in words (the sorry)
    |- the three cases leave no gap: Y, N, or F, by the sign of two numbers ... trivial, by reading
    |- the time: L(t) >= L* (3.5), and L(t) >= L(0) + w t, so t >= (L* - L(0)) / w .... shown

**What is shown here, for every case**

1. `the_spin_and_energy_settle_both_ways`: after a time, c and h change by at most K / L^2, both
   up and down, as `the_spin_and_energy_settle` of `for_ever_parting` says it for two directions.
2. `the_pair_stays_bound_by_g_over_A`: for a pair that `leaves_sooner` calls bound, with r < A for
   ever, h < -g / A at every moment. So k = -2 h >= 2 g / A.
3. No limits. `the_spin_is_at_most_so_much` (c <= S / 2), `the_value_at_d_is_at_least_minus_c_
   squared`, `the_test_says_yes_when_the_value_at_d_is_below_minus_delta` (B, whole),
   `the_value_at_x_moves_little_later` (P_s(x) >= P_t(x) - 2 x^2 k_h - 2 c' k_c for every later s)
   and `from_a_named_size_of_L_every_smallness_holds` (the named time).
4. `a_pair_with_a_small_value_at_the_first_margin_is_below_the_second`: the value at d1 is above
   -Delta + mu if r >= 1.01 d, from a parabola that opens down. The chord lemma is proved first,
   by small steps, for any three points.
5. Stages of F: `no_state_has_both_u_and_y_small`, and three `happens` with an explicit time each.

**Why there is no tie.** B asks for P_t(d) < -Delta_t. If that is false, P_t(d) >= -Delta_t, and
then either P_t(d1) < 7 mu / 8, and N shows that r_t < 1.01 d: a hit within the margin of
`settled_by`; or P_t(d1) >= 7 mu / 8, and F. One of two numbers is below or not below a bound.
The old "q <= d or q > d" with its limit is not needed. The margin 1/100 is what N uses: d2 = 1.01 d.

**What is not shown. One `sorry`, in `the_pair_comes_down_to_d1_in_a_time`.** The old
`the_elements_of_the_pair_have_limits` is gone (it was the completeness sorry), and with it the
Runge-Lenz vector. The turning is the sorry. What it lacks is words for "a region stays true until
the goal of its stage" (a `lasts` that ends where a `happens` ends, as the circle u^2 + k y^2 = D
asks), and the algebra of the two rates kappa_a and kappa_b, which is as that of `the_pair_goes_in_
if_y_is_below_minus_b_y` but with k' and x.f in it.

**What is joined by hand,** by reading:

- That the unknowns of the small theorems are the same numbers, as in `for_ever_parting`, and that
  the lemma `a_parabola_that_opens_down_is_above_its_chord...` is put in with `.where` for N.
- That the code of `never_this_near` computes the test of `the_test_says_yes_when_the_value_at_d_
  is_below_minus_delta`, with p = c - k_c, q' = h + k_h. **It looks at reaches A of three kinds,
  from `every_hold`:** shares of R, multiples of r, and 5/4 and 2 times G m1 m2 / (n R'^2 / 2 - E).
  The last does not depend on where the pair is in its turn, by `for_ever_parting.the_length_from_
  the_energy_passes_in_the_end`, so no farthest point of a turn is needed, and A can be taken as
  one number for all later moments. A reach has to be at least g / |h|, which `the_pair_stays_bound_
  by_g_over_A` gives for A.
- That h and c here are the h and c of the pair, and that the h' and x.f of the turn stage are
  those of `for_ever_parting`: |h'| <= 2 G m3 S / L^3 and |x.f| <= 2 G m3 A^2 / L^3.
- That the three cases are cases of the moment t, and that a hit within 1.01 d is seen by a step of
  `settled_by`, whose bounds near the end of a step are within d / 200 of the truth.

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

    This is the whole of B, and it needs no limit and no later time.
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
                2 * (_level + _kh) * _near**2 + 2 * _pull * _near < (_spin - _kc) ** 2,
                using=[(_cmax - _spin) * _kc >= 0, _kc**2 >= 0],
            )
        )


@theorem
def the_value_at_x_moves_little_later():
    """If h and c are within k_h and k_c of h and c at s, then P_s(x) >= P(x) - 2 x^2 k_h - 2 c' k_c.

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


_d1, _d2 = 201 * _near / 200, 101 * _near / 100
_delta = unknown("Delta", "m^4 s^-2", above=0)


@theorem
def a_pair_with_a_small_value_at_the_first_margin_is_below_the_second():
    """If P(d) >= -Delta, P(r) >= 0 and r >= 1.01 d, then P(1.005 d) >= -Delta + g d^2 / (20000 A).

    The contrapositive says: if P(1.005 d) + Delta is below g d^2 / (20000 A), then r is below
    1.01 d. This is the case "N" of the file: the value at d1 = 1.005 d is small, so that the whole
    orbit is nearer than d2 = 1.01 d, and the pair is within the margin of a hit now.

    P opens down with 2 (-h) >= 2 g / A, so at d1, between d and r by at least d / 200 on each
    side, it is above the chord by at least (2 g / A) (d / 200)^2: that is the lemma above.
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
            >= -_delta + 2 * _pull / _reach * (_near / 200) * (_near / 200),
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
                        (_cm1_, _near / 200),
                        (_cm2_, _near / 200),
                        (_cdelta_, _delta),
                    ]
                )
            ],
        )


_root, _slow_w = unknown("S", "m^2/s", above=0), unknown("w", "m/s", above=0)
_big = unknown("L", "m", above=0)


@theorem
def from_a_named_size_of_L_every_smallness_holds():
    """From L^2 g d^2 w >= 160000 A G m3 S (8 d^2 + A^2): Theta <= mu / 8 and k_h < g / A.

    Here k_h = G m3 S / (w L^2), k_c = G m3 A^2 / (w L^2), c' = S / 2, Theta = 8 d^2 k_h + 2 c' k_c,
    and mu = g d^2 / (20000 A). With L(t) >= L(0) + w t this is a named time: every t with
    L(0) + w t >= L*, for L*^2 = 160000 A G m3 S (8 d^2 + A^2) / (g d^2 w). Nothing is a limit: after
    this time, and for every s later than t, `the_value_at_x_moves_little_later` gives
    P_s(x) >= P_t(x) - Theta for x up to 2 d.
    """
    k_h = _third * _root / (_slow_w * _big**2)
    k_c = _third * _reach**2 / (_slow_w * _big**2)
    mu = _pull * _near**2 / (20000 * _reach)
    with given(
        _big > 0,
        _big**2 * _pull * _near**2 * _slow_w
        >= 160000 * _reach * _third * _root * (8 * _near**2 + _reach**2),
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


# --- 5. Where the pair turns: a plan with numbers, and what is left. ---
#
# State of the pair: u = g + 2 h r = g - k r (k = -2 h) and y = r r'. Then, exactly,
#     r' = y / r,   y' = u / r + (x.f),   u' = -k y / r - k' r,   u^2 + k y^2 = g^2 + 2 h c^2 = D,
# and P(x) = (D - (g + 2 h x)^2) / k, so that P(d1) = (D - (g - k d1)^2) / k.
# From P_s(d1) >= eps / 2 at every later s: D >= k eps / 2 + (g - k d1)^2. With b_y^2 <= eps / 4 and
# b_u^2 <= k_lo eps / 4 no state has |u| < b_u and |y| < b_y. And r <= d1 is u >= g - k d1.

_u, _ud = unknown("u", "m^3 s^-2"), unknown("u'", "m^3 s^-3")
_yy, _yd = unknown("y", "m^2/s"), unknown("y'", "m^2 s^-2")
_ku = unknown("k", "m^2 s^-2", above=0)
_by, _bu = unknown("b_y", "m^2/s", above=0), unknown("b_u", "m^3 s^-2", above=0)
_ke, _klo = unknown("eps", "m^4 s^-2", above=0), unknown("k_lo", "m^2 s^-2", above=0)


@theorem
def no_state_has_both_u_and_y_small():
    """If u^2 + k y^2 >= k eps / 2, b_y^2 <= eps / 4, b_u^2 <= k_lo eps / 4, k >= k_lo: |u| >= b_u or
    |y| >= b_y. Said without `or`: u^2 < b_u^2 and y^2 < b_y^2 cannot both hold.
    """
    with given(
        _u**2 + _ku * _yy**2 >= _ku * _ke / 2,
        _by**2 <= _ke / 4,
        _bu**2 <= _klo * _ke / 4,
        _ku >= _klo,
        example=[
            _u == quantity("3 m^3 s^-2"),
            _yy == quantity("0 m^2/s"),
            _ku == quantity("2 m^2 s^-2"),
            _ke == quantity("1 m^4 s^-2"),
            _by == quantity("0.4 m^2/s"),
            _bu == quantity("0.5 m^3 s^-2"),
            _klo == quantity("1 m^2 s^-2"),
        ],
    ):
        return show(
            _u**2 + _ku * _yy**2 >= _bu**2 + _ku * _by**2,
            using=[(_ku - _klo) * _ke >= 0, _ke * _klo >= 0],
        )


_rd = unknown("r'", "m/s")
_kc_by = unknown("kappa_c", "m/s", above=0)


@theorem
def the_pair_goes_in_if_y_is_below_minus_b_y():
    """r' <= -b_y / A, from r' r = y <= -b_y and 0 < r <= A. This is the rate of the last stage."""
    with given(
        _r > 0,
        _r <= _reach,
        _yy <= -_by,
        _rd * _r == _yy,
        example=[
            _r == quantity("1 m"),
            _reach == quantity("2 m"),
            _yy == quantity("-1 m^2/s"),
            _by == quantity("1 m^2/s"),
            _rd == quantity("-1 m/s"),
        ],
    ):
        return show(_rd * _reach <= -_by, using=[(-_rd) * (_reach - _r) >= 0, _rd * _r <= -_by])


_motion_r = [(_r, _rd)]
_motion_u = [(_u, _ud)]
_motion_y = [(_yy, _yd)]


@theorem
def the_last_stage_gets_down_to_d1_in_a_time():
    """From r above d1 = 1.005 d and r' <= -kappa_c at every moment, r <= d1 within (r - d1) / kappa_c.

    `happens` with counts_down = r - d1. The rate bound is `the_pair_goes_in_if_y_is_below_minus_b_y`
    with kappa_c = b_y / A, and holds while y <= -b_y.
    """
    return happens(
        _r <= _d1, _motion_r, counts_down=_r - _d1, by=_kc_by, throughout=[_rd <= -_kc_by]
    )


@theorem
def the_first_stage_turns_u_down_in_a_time():
    """While y >= b_y and u' <= -kappa_a at every moment, u <= -b_u within (u + b_u) / kappa_a."""
    ka = unknown("kappa_a", "m^3 s^-3", above=0)
    return happens(_u <= -_bu, _motion_u, counts_down=_u + _bu, by=ka, throughout=[_ud <= -ka])


@theorem
def the_second_stage_turns_y_down_in_a_time():
    """While u <= -b_u and y' <= -kappa_b at every moment, y <= -b_y within (y + b_y) / kappa_b."""
    kb = unknown("kappa_b", "m^2 s^-2", above=0)
    return happens(_yy <= -_by, _motion_y, counts_down=_yy + _by, by=kb, throughout=[_yd <= -kb])


@theorem
def the_pair_comes_down_to_d1_in_a_time():
    """F: if P_s(d1) >= 3 mu / 4 for every s from t on, then r <= d1 = 1.005 d some time after t.

    The plan, in (u, y) with u = g - k r, y = r r': a circle u^2 + k y^2 = D with D >= k eps / 2 +
    u1^2, for u1 = g - k d1 and eps / 2 = 3 mu / 4, turned at the rate k^(1/2) / r, with the push
    x.f small. By `no_state_has_both_u_and_y_small` each state is in one of y >= b_y, u <= -b_u,
    y <= -b_y, or u >= b_u. From y >= b_y, u falls to -b_u (first stage); then y falls to -b_y
    (second); then r falls to d1 (last). From u >= b_u with r above d1, y is not above -b_y by
    reason of D, so it is in an earlier case. Each stage is a theorem above, with its time.

    The time is at most the sum of (u0 + b_u) / kappa_a, (y0 + b_y) / kappa_b, (r0 - d1) / kappa_c
    where kappa_c = b_y / A, and the others are from the same kind of line as the third.
    """
    return (
        no_state_has_both_u_and_y_small()
        and the_pair_goes_in_if_y_is_below_minus_b_y()
        and the_first_stage_turns_u_down_in_a_time()
        and the_second_stage_turns_y_down_in_a_time()
        and the_last_stage_gets_down_to_d1_in_a_time()
        and sorry(
            "in words, with numbers: for a pair with u^2 + k y^2 = D >= k eps / 2 + (g - k d1)^2 at"
            " every moment, 2 g / A <= k, |k'| and |x.f| at most the sizes of for_ever_parting for"
            " L from the named size on: (1) y >= b_y stays true while u > -b_u, as y = 0 would need"
            " |u| = D^(1/2) >= b_u and u only falls there; (2) u <= -b_u stays true while y >="
            " -b_y, and (3) y <= -b_y stays true while u < g - k d1, by the same circle; and the"
            " rates u' <= -kappa_a for y >= b_y and y' <= -kappa_b for u <= -b_u, with kappa_a ="
            " k_lo b_y / A - 2 eta A and kappa_b = b_u / A - psi. Missing in the language: a"
            " `lasts` whose claim holds until a goal is met (this is `always` that ends at the"
            " goal of the next `happens`); each such region claim is not monotone over a whole"
            " turn of a circle, so `lasts` cannot hold it for ever"
        )
    )


@theorem
def a_late_moment_that_is_not_a_yes_has_a_hit_to_come():
    """A: at a late moment t where the test does not say yes, r < 1.01 d now, or r <= 1.005 d later.

    - The moment is late: L(t) >= L*, `from_a_named_size_of_L_every_smallness_holds`.
    - Not yes: P_t(d) >= -Delta_t. By `the_value_at_d_is_at_least_minus_c_squared`, B above covers
      c <= k_c too.
    - Case N, P_t(d1) < 7 mu / 8: `a_pair_with_a_small_value_at_the_first_margin_is_below_the_
      second` with Delta = Delta_t <= mu / 8 shows r_t < d2, so r_t < 1.01 d now.
    - Case F, P_t(d1) >= 7 mu / 8: for each s >= t, `the_value_at_x_moves_little_later` with x = d1
      gives P_s(d1) >= 7 mu / 8 - Theta >= 3 mu / 4, and `the_pair_comes_down_to_d1_in_a_time`.

    **Joined by hand:** the case split, the values of Delta_t and Theta from k_h and k_c, x = d1 in
    `the_value_at_x_moves_little_later` (that lemma is for x between 0 and 2 d), and that a
    moment at which the pair is at r < 1.01 d is a hit for `settled_by`.
    """
    return (
        the_roots_are_real()
        and the_spin_is_at_most_so_much()
        and the_value_at_d_is_at_least_minus_c_squared()
        and the_value_at_x_moves_little_later()
        and a_pair_with_a_small_value_at_the_first_margin_is_below_the_second()
        and from_a_named_size_of_L_every_smallness_holds()
        and the_pair_comes_down_to_d1_in_a_time()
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
    1.01 d, now or later). Two numbers are compared, and there is no case left over. There is no
    limit in either, and the margin 1/100 is used by N.
    """
    return (
        a_late_moment_that_is_not_a_yes_has_a_hit_to_come()
        and the_test_says_yes_when_the_value_at_d_is_low_enough()
    )
