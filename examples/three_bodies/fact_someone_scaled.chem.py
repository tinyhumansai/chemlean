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
