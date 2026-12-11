"""The scaled energy of three bodies with E > 0 never rises, and what that gives in numbers.

A part of the tree of `fact_someone_leaves.chem.py`, for its one `sorry`. All of this is shown
for every case, and uses no limit.

Let x_i be the places in the frame of the centre of mass, I = sum of m_i |x_i|^2 / 2, J = I',
T = E + U the kinetic energy, and u_i = v_i - x_i / t how fast body i moves in the scaled places
x_i / t. Then (x_i / t)' = u_i / t, so u says how fast the shape of the three changes.

1. `the_scaled_energy_never_rises`: P = E t^2 - t J + I has P' = - t U. So P never rises.
2. `the_scaled_kinetic_energy_is_P_over_t_squared_plus_the_pull`: with S the sum of m_i |u_i|^2 / 2,
   S = U + P / t^2. This is the W of the brief, W = S - U = P / t^2, and its rate is
   W' = - (2 W + U) / t = (U - 2 S) / t. It is not signed. P is.
3. `the_shape_moves_less_than_the_pull_in_the_end`: S <= U + P0 / t^2 from t0 on, so the shape
   cannot move fast while the pull is small.
4. `a_pair_that_is_far_for_ever_has_a_speed_in_the_end`: a distance r with r'' <= K / t^2 and
   r >= s t for every t >= t1 has r' >= s - K / t1 at t1. In numbers, and no limit.

What this does not give: a bound pair keeps S above 0 (its inside speeds), so S -> 0 is false and
`x / t` converges only for the centre of the pair. See `fact_someone_leaves.chem.py`.
"""

from chemlean import *

_t = unknown("t", "s")
_i, _j = unknown("I", "kg m^2"), unknown("I'", "kg m^2/s")
_u, _du = unknown("U", "kg m^2 s^-2"), unknown("U'", "kg m^2 s^-3")
_e = unknown("E", "kg m^2 s^-2", above=0)
_t0 = unknown("t at t0", "s")
_i0, _j0 = unknown("I at t0", "kg m^2"), unknown("I' at t0", "kg m^2/s")


@theorem
def the_scaled_energy_never_rises():
    """P = E t^2 - t I' + I has P' = - t U, so - P = t I' - I - E t^2 never falls.

    The rate of the formula is worked out by `change`: with I' = J and J' = 2 E + U (the
    Lagrange-Jacobi law, `the_size_grows_like_time_squared`), (t J)' = J + t (2 E + U), so
    P' = 2 E t - J - t (2 E + U) + J = - t U. `throughout`: U >= 0, as U is the sum of
    G m m' / r. And `always`: t > 0, as the time runs up from a start above 0.
    """
    with given(_t0 > 0, _t > 0):
        return lasts(
            [(_t, quantity("1")), (_i, _j), (_j, 2 * _e + _u), (_u, _du)],
            always=[_t > 0],
            never_falls=[
                _t >= _t0,
                _t * _j - _i - _e * _t**2 >= _t0 * _j0 - _i0 - _e * _t0**2,
            ],
            throughout=[_u >= 0 * _u],
        )


_ms = [unknown(f"m{k}", "kg", above=0) for k in (1, 2, 3)]
_xs = [unknown(f"x{k}", "m") for k in (1, 2, 3)]
_vs = [unknown(f"v{k}", "m/s") for k in (1, 2, 3)]
_tk, _jj = unknown("T", "kg m^2 s^-2"), unknown("J", "kg m^2/s")
_ss = unknown("S", "kg m^2 s^-2")


@theorem
def the_scaled_speeds_are_the_speeds_less_a_part():
    """S = T - J / t + I / t^2, one coordinate at a time, and so for the sum of all three.

    S is the sum of m (v - x / t)^2 / 2, T the sum of m v^2 / 2, J the sum of m x v, and I the sum
    of m x^2 / 2. The three coordinates of each body are added in the same way, term by term.
    """
    with given(_t > 0):
        inside = sum(m * (v - x / _t) ** 2 / 2 for m, x, v in zip(_ms, _xs, _vs, strict=True))
        moving = sum(m * v**2 / 2 for m, v in zip(_ms, _vs, strict=True))
        cross = sum(m * x * v for m, x, v in zip(_ms, _xs, _vs, strict=True))
        size = sum(m * x**2 / 2 for m, x in zip(_ms, _xs, strict=True))
        return show(inside == moving - cross / _t + size / _t**2)


@theorem
def the_scaled_kinetic_energy_is_P_over_t_squared_plus_the_pull():
    """With S = T - J / t + I / t^2 and T = E + U: S = U + P / t^2, P = E t^2 - t J + I.

    Written without a division: S t^2 = U t^2 + P. So W = S - U = P / t^2, the kinetic energy of
    the scaled places less the pull.
    """
    with given(
        _t > 0,
        _ss * _t**2 == _tk * _t**2 - _jj * _t + _i,
        _tk == _e + _u,
        example=[
            _t == quantity("1 s"),
            _tk == quantity("3 kg m^2 s^-2"),
            _jj == quantity("1 kg m^2/s"),
            _i == quantity("1 kg m^2"),
            _ss == quantity("3 kg m^2 s^-2"),
            _e == quantity("1 kg m^2 s^-2"),
            _u == quantity("2 kg m^2 s^-2"),
        ],
    ):
        return show(_ss * _t**2 == _u * _t**2 + _e * _t**2 - _t * _jj + _i)


_pp0 = unknown("P at t0", "kg m^2")
_pt = unknown("P", "kg m^2")
_c = unknown("c", "m/s")


@theorem
def the_shape_moves_less_than_the_pull_in_the_end():
    """From t0 on, S t^2 <= U t^2 + P0, where P0 = P at t0, if P <= P0 and S t^2 = U t^2 + P.

    `the_scaled_energy_never_rises` gives P <= P0 and the theorem above gives S t^2 = U t^2 + P.
    So S <= U + P0 / t^2: the kinetic energy of the scaled places, the sum of m |x'/t ...| ... is
    at most the pull plus a term that falls like t^-2. Where the pull is at most c, every body
    moves in the scaled places at a speed of at most sqrt(2 (c + P0 / t^2) / m) / t.
    """
    with given(_t > 0, _ss * _t**2 == _u * _t**2 + _pt, _pt <= _pp0):
        return show(_ss * _t**2 <= _u * _t**2 + _pp0)


_rr, _pr, _br = unknown("r", "m"), unknown("r'", "m/s"), unknown("r''", "m s^-2")
_k = unknown("K", "m", above=0)
_s = unknown("s", "m/s", above=0)
_t1 = unknown("t at t1", "s")
_r1, _p1 = unknown("r at t1", "m"), unknown("r' at t1", "m/s")


@theorem
def a_pull_at_most_K_over_t_squared_never_lets_r_prime_climb_by_more_than_K_over_t1():
    """From t1 on, r' + K / t does not rise, so r' <= r'(t1) + K / t1.

    `throughout`: r'' <= K / t^2, as for two bodies far from the third, in
    `fact_someone_leaves.a_ratio_that_does_not_fall_does_not_fall_much`, from the other side.
    """
    with given(_t1 > 0, _t > 0):
        return lasts(
            [(_t, quantity("1")), (_rr, _pr), (_pr, _br)],
            always=[_t > 0],
            never_falls=[_t >= _t1, -_pr - _k / _t >= -_p1 - _k / _t1],
            throughout=[_k / _t**2 - _br >= 0],
        )


@theorem
def a_distance_with_a_slow_start_is_below_s_t_in_the_end():
    """If r' <= c from t1 on, with c below s, then r < s t at some time, at most (r1 - s t1) / (s - c).

    `counts_down` is r - s t, which falls at least at s - c, as long as r >= s t.
    """
    with given(_t1 > 0, _t > 0, _c < _s):
        return happens(
            _rr < _s * _t,
            [(_t, quantity("1")), (_rr, _pr), (_pr, _br)],
            counts_down=_rr - _s * _t,
            by=_s - _c,
            throughout=[_pr <= _c],
        )


_motion = [(_t, quantity("1")), (_rr, _pr), (_pr, _br)]


@theorem
def a_distance_that_is_far_for_ever_has_a_speed_in_the_end():
    """If r'' <= K / t^2 from t1 on and r' (t1) + K / t1 < s, then r < s t some day.

    So a distance with r >= s t for every t >= t1 has r' (t1) >= s - K / t1, at each such t1. This
    is "r' tends to at least s" in numbers: the least speed that it can have at t1, and no limit.
    The day is at most (r1 - s t1) / (s - c) after t1, for c = r' (t1) + K / t1.
    `joined`: the speed theorem shows r' <= c at every moment, as r' + K / t does not rise and
    K / t is above 0. The theorem of the day assumes it, and takes c as that number.
    """
    with given(_t1 > 0, _t > 0):
        with given(_p1 + _k / _t1 < _s):
            return joined(
                [
                    a_pull_at_most_K_over_t_squared_never_lets_r_prime_climb_by_more_than_K_over_t1,
                    a_distance_with_a_slow_start_is_below_s_t_in_the_end.where(
                        [(_c, _p1 + _k / _t1)]
                    ),
                ],
                _motion,
                once=[_rr < _s * _t],
                always=[_pr <= _p1 + _k / _t1],
                start=[_t >= _t1, -_pr - _k / _t >= -_p1 - _k / _t1],
                throughout=[_t > 0, _k / _t**2 - _br >= 0],
            )
