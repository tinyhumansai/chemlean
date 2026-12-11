"""Three bodies with energy 0: if P stays bounded, all three distances tend to infinity.

A part of `what_is_left_at_zero_energy` in `fact_what_is_left.chem.py`. It builds on
`fact_zero_push.chem.py`, which says what rho, u, W and P = rho u^2 are. P never falls. Here it is
also at most some number P top for ever. The other case is in `fact_zero_one_leaves.chem.py`.

The idea: a close pair pulls hard, and that makes P grow. How much it grows for one visit does not
depend on how large the size is by then. So each time that a pair comes near and parts again costs
the same amount of P. P has a top, so it can pay for finitely many visits only.

"Near" is measured against the size: a pair is near while r <= delta rho. Three numbers are picked
once, in this order. P0 is the value of P at some moment with u > 0. For the pair i, j, alpha is
G m_i m_j / M and k12 is m_i m_j / M^2. Take the least of each over the three pairs, so that one
choice does for all:

    delta: with delta P top <= alpha
    k:     with 2 k^2 delta <= P0 alpha k12
    e:     with 2 e < k delta, and 2 delta e < alpha

The tree:

1. P settles: from some moment on it is from P inf - e to P inf. Shown, by `settles`.
2. While a pair is near, P' >= u W >= u alpha / r: shown.
3. Then P' >= k (r / rho)' too, as k12 r'^2 <= 2 W: shown.
4. So a pair within delta rho / 2 after that moment can never part to delta rho again, as P would
   have to grow by more than e: shown.
5. And a pair that is near for ever makes P grow by alpha / (2 delta) each time that the size
   doubles. That is more than e: shown.
6. So with a pair within delta rho / 2 after that moment, P goes past P inf. It never does that,
   so there is no such pair: 4 and 5 are joined by `joined`, and "so there is none" is in words.
7. Each distance is above delta rho / 2 from that moment on, and rho goes past every length. So
   each distance does too: shown.

7 says more than was asked: the three distances stay of the order of the size, as Marchal and Saari
(J. Differential Equations 20, 1976) have it for what they call h_A = 0. Their paper was not read,
and nothing here rests on it. Nor does anything here use that the distances are at least d.
"""

from chemlean import *

_push = use("fact_zero_push")
rho, u, W, P, P0 = _push.rho, _push.u, _push.W, _push.P, _push.P0
r, pair_speed = _push.r, _push.pair_speed

_moves = [*_push.size_moves, (r, pair_speed)]
_alpha = unknown("alpha", "m^3 s^-2", above=0)
_top = unknown("P top", "m^3 s^-2", above=0)
_delta, _share = unknown("delta", above=0), unknown("k12", above=0)
_k = unknown("k", "m^3 s^-2", above=0)
_e = unknown("e", "m^3 s^-2", above=0)
_settled = unknown("P inf", "m^3 s^-2")
_rho1, _P1 = unknown("rho1", "m", above=0), unknown("P1", "m^3 s^-2")
_length = quantity("1 m")
_flow = quantity("1 m^3 s^-2")


@theorem
def P_settles():
    """P never falls and is at most P top. So there is one number P inf that it settles at.

    `throughout` is `P_never_falls` and `the_size_grows_no_faster_than_the_pull_allows` of
    `fact_zero_push`, and the case that this file is about, P <= P top.
    """
    return settles(
        P,
        _push.size_moves,
        at=_settled,
        within=_e,
        never_above=_top,
        throughout=[rho > 0, 2 * W >= u**2, u > 0, P <= _top],
    )


# What is true at every moment, near or not, with r the distance of one pair, the same all along.
_kept = [
    rho > 0,
    u > 0,
    r > 0,
    P >= P0,
    P <= _top,
    W * r >= _alpha,  # the pull of this pair alone
    _share * pair_speed**2 <= 2 * W,  # its own speed takes part in T = U
]
_picked = [_delta * _top <= _alpha, 2 * _k**2 * _delta <= P0 * _alpha * _share]
_example = [
    *[x == _length for x in (rho, _rho1)],
    u == quantity("1 m/s"),
    *[x == _flow for x in (_settled, _top, P0, _alpha, _P1)],
    _delta == quantity("1") / 4,
    r == _length / 8,
    _share == quantity("1") / 8,
    _k == _flow / 4,
    _e == _flow / 64,
    W == quantity("8 m^2 s^-2"),
    pair_speed == quantity("0 m/s"),
]
_push_up = [
    W >= _alpha / r,
    _alpha / r >= _alpha / (_delta * rho),
    _alpha / (_delta * rho) >= _top / rho,
    _top / rho >= u**2,
    u * (2 * W - u**2) >= u * W,
]


@theorem
def a_near_pair_pushes_P_up():
    """While r <= delta rho: P' = u (2 W - u^2) >= u W, and that is at least u alpha / r.

    W >= alpha / r is the pull of the pair alone. u^2 = P / rho <= P top / rho is at most alpha / r
    as well, as delta P top <= alpha. So u^2 <= W.
    """
    with given(r <= _delta * rho, *_kept, *_picked, example=_example):
        return show(change(P, _moves) >= u * W, using=_push_up) and show(
            change(P, _moves) >= u * _alpha / r, using=[u * W >= u * (_alpha / r)]
        )


_paid = [
    (_k * pair_speed / rho) ** 2 <= 2 * _k**2 * W / (_share * rho**2),
    2 * _k**2 * W / (_share * rho**2) <= P0 * _alpha * W / (_delta * rho**2),
    P0 * _alpha * W / (_delta * rho**2) <= u**2 * W * _alpha / (_delta * rho),
    u**2 * W * _alpha / (_delta * rho) <= u**2 * W * W,
    (_k * pair_speed / rho) ** 2 <= (u * W) ** 2,
    u * W >= _k * pair_speed / rho,
]


@theorem
def a_pair_parts_no_faster_than_P_pays_for():
    """While r <= delta rho: u W >= k r' / rho, and that is at least k (r / rho)'.

    Both sides squared: k^2 r'^2 / rho^2 <= 2 k^2 W / (k12 rho^2) <= P0 alpha W / (delta rho^2)
    <= u^2 W alpha / (delta rho) <= u^2 W^2.
    """
    with given(r <= _delta * rho, *_kept, *_picked, example=_example):
        return show(u * W >= _k * pair_speed / rho, using=[*_push_up[:2], *_paid])


@theorem
def a_pair_that_is_near_late_stays_near():
    """With r <= delta rho / 2 and P >= P inf - e at one moment: r < delta rho from then on.

    P - k r / rho never falls while the pair is near. If r came to delta rho, r / rho would have
    grown by delta / 2, so P by k delta / 2 > e, and P would be above P inf.
    """
    with given(2 * _e < _k * _delta, *_picked, example=_example):
        return lasts(
            _moves,
            always=[r < _delta * rho],
            never_falls=[P - _k * r / rho >= _settled - _e - _k * _delta / 2],
            throughout=[*_kept, P <= _settled],
            using=[*_push_up, *_paid, u * (2 * W - u**2) >= _k * pair_speed / rho],
            example=_example,
        )


@theorem
def a_pair_that_stays_near_makes_P_climb():
    """P - P1 >= (alpha / delta) (1 - rho1 / rho), with P1 and rho1 the values at the start.

    P' >= u alpha / r >= u alpha / (delta rho), and (1 - rho1 / rho)' = rho1 u / rho^2 <= u / rho.
    """
    return lasts(
        _moves,
        always=[],
        never_falls=[rho >= _rho1, P - _P1 >= _alpha / _delta * (1 - _rho1 / rho)],
        throughout=[rho > 0, r > 0, u > 0, r < _delta * rho, change(P, _moves) >= u * _alpha / r],
        using=[
            u * (_alpha / r) >= u * (_alpha / (_delta * rho)),
            u * _alpha / (_delta * rho) >= u * _alpha * _rho1 / (_delta * rho**2),
        ],
        example=_example,
    )


_least = unknown("w", "m/s", above=0)


@theorem
def P_passes_where_it_settles_before_the_size_has_doubled():
    """P > P inf comes, if a pair stays near from a moment with P1 >= P inf - e on.

    While P <= P inf, the size has not doubled: at rho = 2 rho1, P would be at least
    P1 + alpha / (2 delta) > P inf - e + e. And the size grows at w or faster, as in
    `the_size_goes_past_every_length`, for a w with w^2 2 rho1 <= P0.
    """
    with given(_P1 >= _settled - _e, 2 * _delta * _e < _alpha, _least**2 * 2 * _rho1 <= P0):
        return happens(
            P > _settled,
            _moves,
            counts_down=2 * _rho1 - rho,
            by=_least,
            throughout=[rho > 0, u > 0, P >= P0, P - _P1 >= _alpha / _delta * (1 - _rho1 / rho)],
            using=[
                _e < _alpha / (2 * _delta),
                _alpha / _delta * (1 - _rho1 / rho) <= _alpha / (2 * _delta),
                1 - _rho1 / rho <= quantity("1") / 2,
                rho <= 2 * _rho1,
                _least**2 <= u**2,
                u >= _least,
            ],
            example=[*_example, _least == quantity("1 m/s") / 2],
        )


@theorem
def a_pair_that_is_near_late_takes_P_past_where_it_settles():
    """From r <= delta rho / 2 and P >= P inf - e at one moment, P > P inf at a later one.

    But P <= P inf at every moment, and the motion goes on. So no pair is within delta rho / 2 at
    any moment after the one that `P_settles` gives for e. That last step is in words.
    """
    return joined(
        [
            a_pair_that_is_near_late_stays_near,
            a_near_pair_pushes_P_up,
            a_pair_that_stays_near_makes_P_climb,
            P_passes_where_it_settles_before_the_size_has_doubled,
        ],
        _moves,
        once=[P > _settled],
        start=[2 * r <= _delta * rho, rho == _rho1, P == _P1],
        throughout=[
            *_kept,
            P <= _settled,
            _P1 >= _settled - _e,
            *_picked,
            2 * _e < _k * _delta,
            2 * _delta * _e < _alpha,
            _least**2 * 2 * _rho1 <= P0,
        ],
        example=[*_example, _least == quantity("1 m/s") / 2],
    )


_far = unknown("B", "m", above=0)


@theorem
def each_distance_goes_past_every_length():
    """r >= delta rho / 2, and rho >= 2 B / delta from some moment on. So r >= B from then on."""
    with given(2 * r >= _delta * rho, _delta * rho >= 2 * _far):
        return show(r >= _far)


@theorem
def if_P_is_bounded_all_three_part():
    """E = 0, no hit, and P <= P top for ever: each of the three distances tends to infinity."""
    return (
        _push.what_holds_at_energy_0()
        and P_settles()
        and a_pair_that_is_near_late_takes_P_past_where_it_settles()
        and each_distance_goes_past_every_length()
    )
