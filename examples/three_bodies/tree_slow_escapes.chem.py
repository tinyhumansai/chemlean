from chemlean import *

_gm = unknown("G M", "m^3 s^-2", above=0)
_far, _speed, _gain = unknown("R", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
_far0, _speed0 = unknown("R0", "m", above=0), unknown("v0", "m/s")
_kick = unknown("c", "m^4 s^-2", above=0)
_reach = unknown("A", "m", above=0)
_far2 = unknown("R2", "m", above=0)


def _energy(far, speed):
    return speed**2 / 2 - _gm / far


@theorem
def the_pull_is_near_one_over_R_squared_far_out():
    """x"""
    with given(_far >= 2 * _reach):
        low = show(
            _gm / (_far - _reach) ** 2 - _gm / _far**2 <= 8 * _gm * _reach / _far**3,
        )
        high = show(_gm * _reach / (_far - _reach) ** 3 <= 8 * _gm * _reach / _far**3)
        return low and high

@theorem
def above_the_band_the_old_test_passes():
    with given(_far >= 2 * _reach, _far > 0):
        e = _energy(_far, _speed)
        with given(e - 4 * _gm * _reach / _far**2 > 0):
            return show(_speed**2 - 2 * _gm / (_far - _reach) > 0)
