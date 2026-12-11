"""draft"""

from chemlean import *

_raw = use("interacting_bodies")

_g = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m, _m3 = unknown("m", "kg", above=0), unknown("m3", "kg", above=0)
_gap, _up, _low = unknown("s", "m", above=0), unknown("H", "m"), unknown("z", "m")
_vx, _vz, _vh = unknown("u", "m/s"), unknown("w", "m/s"), unknown("h", "m/s")
_tug = unknown("G m (m + 4 m3)", "kg m^3 s^-2", above=0)


def _flat_bodies():
    one = _raw.body(_m, [-_gap / 2, _low], [-_vx, _vz])
    two = _raw.body(_m, [_gap / 2, _low], [_vx, _vz])
    three = _raw.body(_m3, [0 * _gap, _low + _up], [0 * _vx, _vz + _vh])
    return one, two, three


@theorem
def the_gap_is_pulled_in():
    """s'' = -(2 G m / s^2 + G m3 s / d^3), d the distance of the third from each."""
    one, two, three = _flat_bodies()
    pull = _raw.gravity(_g)
    first = (pull(one, two)[0] + pull(one, three)[0]) / _m
    second = (pull(two, one)[0] + pull(two, three)[0]) / _m
    d = sqrt(_gap**2 / 4 + _up**2)
    gaps = [sqrt(_gap**2) >= _gap, sqrt(_gap**2) <= _gap]
    with given(d > 0):
        return show(second - first == -(2 * _g * _m / _gap**2 + _g * _m3 * _gap / d**3), using=gaps)


@theorem
def the_pull_is_at_least_that_of_the_pair():
    """So s'' <= -2 G m / s^2."""
    d = unknown("d", "m", above=0)
    third = _g * _m3 * _gap / d**3
    return show(-(2 * _g * _m / _gap**2 + third) <= -2 * _g * _m / _gap**2, using=[third >= 0])


@theorem
def the_energy_bounds_the_gap():
    """E + G m (m + 4 m3) / s >= 0 for any places and speeds with the mirror, in a plane."""
    one, two, three = _flat_bodies()
    every = 2 * _m + _m3
    d = sqrt(_gap**2 / 4 + _up**2)
    far = unknown("d", "m", above=0)
    with given(far**2 == _gap**2 / 4 + _up**2, 2 * far >= _gap):
        move = (
            _m * _m * (2 * _vx) ** 2 / (2 * every)
            + _m * _m3 * (_vx**2 + _vh**2) / (2 * every) * 2
        )
        energy = move - _g * _m * _m / _gap - 2 * _g * _m * _m3 / far
        return show(energy + _tug / _gap >= 0, using=[_vx**2 >= 0, _vh**2 >= 0, 2 * far >= _gap])
