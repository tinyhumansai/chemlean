"""Three bodies with energy 0: if P stays bounded, all three distances tend to infinity.

A part of `what_is_left_at_zero_energy` in `fact_what_is_left.chem.py`. It builds on
`fact_zero_push.chem.py`, which says what rho, u, W and P = rho u^2 are. P never falls. Here it is
also at most some number P top for ever. The other case is in `fact_zero_one_leaves.chem.py`.

The idea: a close pair pulls hard, and that makes P grow. How much it grows for one visit does not
depend on how large the size is by then. So each time that a pair comes near and parts again costs
the same amount of P. P has a top, so it can pay for finitely many visits only.

"Near" is measured against the size: a pair is near while r <= delta rho. Four numbers are picked
once, in this order, with alpha the least G m_i m_j / M, C the largest of `fact_zero_push`, and P0
the value of P at some moment with u > 0:

    delta: at most 1 / 2, with delta P top <= alpha
    k:     with k^2 C delta <= P0 alpha^2
    e:     with 2 e < k delta, and 2 delta e < alpha

The tree:

1. P settles: from some moment on it is from P inf - e to P inf. Shown, by `settles`.
2. While a pair is near, P' >= u alpha / r: shown.
3. Then P' >= k (r / rho)' too, as r' is at most sqrt(C / r): shown.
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
r, pair_speed, C = _push.r, _push.pair_speed, _push.C

_moves = [*_push.size_moves, (r, pair_speed)]
_alpha = unknown("alpha", "m^3 s^-2", above=0)
_top = unknown("P top", "m^3 s^-2", above=0)
_delta = unknown("delta", above=0)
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
        throughout=[2 * W >= u**2, u > 0, P <= _top],
    )


@theorem
def a_near_pair_pushes_P_up():
    """While r <= delta rho: P' = u (2 W - u^2) >= u alpha / r.

    W >= alpha / r is the pull of the pair alone. u^2 = P / rho <= P top / rho is at most alpha / r
    as well, as delta P top <= alpha.
    """
    with given(u > 0, P <= _top, r <= _delta * rho, _delta * _top <= _alpha, W * r >= _alpha):
        enough = show(
            2 * W - u**2 >= _alpha / r,
            using=[
                W >= _alpha / r,
                _alpha / r >= _alpha / (_delta * rho),
                _alpha / (_delta * rho) >= _top / rho,
                _top / rho >= u**2,
            ],
        )
    with given(u > 0, 2 * W - u**2 >= _alpha / r):
        rate = show(change(P, _moves) >= u * _alpha / r)
    return enough and rate


@theorem
def a_pair_parts_no_faster_than_P_pays_for():
    """While r <= delta rho: u alpha / r >= k r' / rho, and that is at least k (r / rho)'.

    Both sides squared: k^2 r'^2 / rho^2 <= k^2 C / (r rho^2) <= P0 alpha^2 / (delta r rho^2)
    <= P0 alpha^2 / (r^2 rho) <= u^2 alpha^2 / r^2. That r'^2 r <= C is
    `the_nearest_pair_moves_no_faster_than_its_pull`.
    """
    with given(
        u > 0,
        P >= P0,
        r <= _delta * rho,
        pair_speed**2 * r <= C,
        _k**2 * C * _delta <= P0 * _alpha**2,
    ):
        steps = [
            (_k * pair_speed / rho) ** 2 <= _k**2 * C / (r * rho**2),
            _k**2 * C / (r * rho**2) <= P0 * _alpha**2 / (_delta * r * rho**2),
            P0 * _alpha**2 / (_delta * r * rho**2) <= P0 * _alpha**2 / (r**2 * rho),
            P0 * _alpha**2 / (r**2 * rho) <= u**2 * _alpha**2 / r**2,
        ]
        return show(
            u * _alpha / r >= _k * pair_speed / rho,
            using=[*steps, (_k * pair_speed / rho) ** 2 <= (u * _alpha / r) ** 2],
        )


@theorem
def a_pair_that_is_near_late_stays_near():
    """With r <= delta rho / 2 and P >= P inf - e at one moment: r < delta rho from then on.

    P - k r / rho never falls while the pair is near. If r came to delta rho, r / rho would have
    grown by delta / 2, so P by k delta / 2 > e, and P would be above P inf.
    """
    with given(2 * _e < _k * _delta):
        return lasts(
            _moves,
            always=[r < _delta * rho],
            never_falls=[P - _k * r / rho >= _settled - _e - _k * _delta / 2],
            throughout=[
                u > 0,
                P <= _settled,
                change(P, _moves) >= u * _alpha / r,
                u * _alpha / r >= _k * pair_speed / rho,
            ],
            example=[
                rho == _length,
                u == quantity("1 m/s"),
                _settled == _flow,
                _delta == quantity("1") / 2,
                r == _length / 8,
                _k == _flow,
                _e == _flow / 8,
                _alpha == _flow,
                W == quantity("10 m^2 s^-2"),
                pair_speed == quantity("0 m/s"),
            ],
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
        throughout=[
            u > 0,
            r <= _delta * rho,
            change(P, _moves) >= u * _alpha / r,
        ],
    )


_least = unknown("w", "m/s", above=0)


@theorem
def the_size_doubles():
    """rho >= 2 rho1 comes. It is `the_size_goes_past_every_length`, for B = 2 rho1."""
    return happens(
        rho >= 2 * _rho1,
        _moves,
        counts_down=2 * _rho1 - rho,
        by=_least,
        throughout=[u > 0, P >= P0, _least**2 * 2 * _rho1 <= P0],
        using=[_least**2 <= u**2, u >= _least],
    )


@theorem
def once_the_size_has_doubled_P_is_past_where_it_settles():
    """P >= P1 + alpha / (2 delta) > P inf - e + e."""
    half = quantity("1") / 2
    with given(
        rho >= 2 * _rho1,
        P - _P1 >= _alpha / _delta * (1 - _rho1 / rho),
        _P1 >= _settled - _e,
        2 * _delta * _e < _alpha,
    ):
        return show(
            P > _settled,
            using=[
                _rho1 / rho <= half,
                _alpha / _delta * (1 - _rho1 / rho) >= _alpha / _delta * half,
                _e < _alpha / _delta * half,
            ],
        )


@theorem
def a_pair_that_is_near_late_takes_P_past_where_it_settles():
    """From r <= delta rho / 2 and P >= P inf - e at one moment, P > P inf at a later one.

    But P <= P inf at every moment, and the motion goes on. So no pair is within delta rho / 2 at
    any moment after the one that `P_settles` gives for e. That last step is in words.
    """
    return joined(
        [
            a_near_pair_pushes_P_up,
            a_pair_parts_no_faster_than_P_pays_for,
            a_pair_that_is_near_late_stays_near,
            a_pair_that_stays_near_makes_P_climb,
            the_size_doubles,
            once_the_size_has_doubled_P_is_past_where_it_settles,
        ],
        _moves,
        once=[P > _settled],
        start=[2 * r <= _delta * rho, P >= _settled - _e, rho == _rho1, P == _P1],
        throughout=[u > 0],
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
