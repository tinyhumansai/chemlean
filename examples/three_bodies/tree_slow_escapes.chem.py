from chemlean import *

_pull = unknown("G M", "m^3 s^-2", above=0)
_far, _speed, _gain = unknown("R", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
_first_far, _first_speed = unknown("R0", "m", above=0), unknown("v0", "m/s")
_kick = unknown("c", "m^4 s^-2", above=0)


def _energy(far, speed):
    return speed**2 / 2 - _pull / far


@theorem
def going_out_e_cannot_fall_far():
    spare = _energy(_first_far, _first_speed) - _kick / (2 * _first_far**2)
    with given(_far > 0, spare > 0):
        return lasts(
            [(_far, _speed), (_speed, _gain)],
            always=[_speed > 0, _far > 0],
            never_falls=[
                _far >= _first_far,
                _energy(_far, _speed) - _kick / (2 * _far**2)
                >= _energy(_first_far, _first_speed) - _kick / (2 * _first_far**2),
            ],
            throughout=[_gain + _pull / _far**2 + _kick / _far**3 >= 0],
        )
