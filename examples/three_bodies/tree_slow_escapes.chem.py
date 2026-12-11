from chemlean import *

_gm = unknown("G M", "m^3 s^-2", above=0)
_far, _speed, _gain = unknown("R", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
_far0, _speed0 = unknown("R0", "m", above=0), unknown("v0", "m/s")
_kick = unknown("c", "m^4 s^-2", above=0)
_reach = unknown("A", "m", above=0)
_spin = unknown("H2", "m^4 s^-2", above=0)


def _energy(far, speed):
    return speed**2 / 2 - _gm / far


@theorem
def far_out_the_pull_is_gravity_with_a_small_error():
    with given(_far >= 2 * _reach, _gm * _reach > 0, example=[_far == quantity("10 m"), _reach == quantity("1 m"), _gm == quantity("1 m^3 s^-2"), _gain == quantity("0 m/s^2")]):
        with given(_gain * (_far - _reach) ** 2 + _gm >= 0):
            claim = _gain * _far**3 + _gm * _far + 8 * _gm * _reach
            first = claim * (_far - _reach) ** 2 >= 0
            steps = [
                _far**3 * (_gain * (_far - _reach) ** 2 + _gm) >= 0,
                _gm * _reach * (6 * _far**2 - 15 * _reach * _far + 8 * _reach**2) >= 0,
            ]
            poly = show(steps[1].of >= 0, using=[_gm * _reach * (_far - 2 * _reach) >= 0, _gm * _reach**2 > 0])
            return poly and show(first, using=steps) and show(claim >= 0, using=[first])
