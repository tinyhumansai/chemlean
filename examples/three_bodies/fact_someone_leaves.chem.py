"""scratch"""

from chemlean import *

_t = unknown("t", "s")
_i, _j = unknown("I", "kg m^2"), unknown("I'", "kg m^2/s")
_u, _du = unknown("U", "kg m^2 s^-2"), unknown("U'", "kg m^2 s^-3")
_e = unknown("E", "kg m^2 s^-2", above=0)
_j0, _i0 = unknown("I' at the start", "kg m^2/s"), unknown("I at the start", "kg m^2")
_t0 = unknown("t at the start", "s")


@theorem
def the_size_grows_like_time_squared():
    """I'' = 2 E + U."""
    with given(_u >= 0 * _u):
        return lasts(
            [(_t, quantity("1")), (_i, _j), (_j, 2 * _e + _u), (_u, _du)],
            always=[],
            never_falls=[
                _j - 2 * _e * _t >= _j0 - 2 * _e * _t0,
                _i - _e * _t**2 - (_j0 - 2 * _e * _t0) * _t
                >= _i0 - _e * _t0**2 - (_j0 - 2 * _e * _t0) * _t0,
            ],
            throughout=[_u >= 0 * _u],
        )


_x, _v, _a = unknown("x", "m"), unknown("v", "m/s"), unknown("a", "m s^-2")
_x0, _v0 = unknown("x at the start", "m"), unknown("v at the start", "m/s")
_k = unknown("K", "m", above=0)


@theorem
def a_pull_of_at_most_K_over_t_squared_moves_the_speed_by_at_most_K_over_t():
    """From t0 on, |v - v0| <= K / t0, and x stays within K / t0 of the line."""
    with given(_t0 > 0, _t > 0):
        return lasts(
            [(_t, quantity("1")), (_x, _v), (_v, _a)],
            always=[_t > 0],
            never_falls=[
                _v - _k / _t >= _v0 - _k / _t0,
                -_v - _k / _t >= -_v0 - _k / _t0,
                _x - (_v0 - _k / _t0) * _t >= _x0 - (_v0 - _k / _t0) * _t0,
                -_x + (_v0 + _k / _t0) * _t >= -_x0 + (_v0 + _k / _t0) * _t0,
            ],
            throughout=[_a + _k / _t**2 >= 0, _k / _t**2 - _a >= 0],
        )
