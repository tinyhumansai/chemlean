"""scratch"""

from chemlean import *

_t = unknown("t", "s")
_i, _j = unknown("I", "kg m^2"), unknown("I'", "kg m^2/s")
_u = unknown("U", "kg m^2 s^-2")
_e = unknown("E", "kg m^2 s^-2", above=0)
_j0, _i0 = unknown("I' at the start", "kg m^2/s"), unknown("I at the start", "kg m^2")
_t0 = unknown("t at the start", "s")


@theorem
def the_size_grows_like_time_squared():
    """I'' = 2 E + U."""
    with given(_u >= 0 * _u):
        return lasts(
            [(_t, quantity("1")), (_i, _j), (_j, 2 * _e + _u)],
            always=[],
            never_falls=[
                _j - 2 * _e * _t >= _j0 - 2 * _e * _t0,
                _i - _e * _t**2 - (_j0 - 2 * _e * _t0) * _t >= _i0 - _e * _t0**2 - (_j0 - 2 * _e * _t0) * _t0,
            ],
            throughout=[_u >= 0 * _u],
        )
