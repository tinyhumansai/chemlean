"""Test piece 1."""

from chemlean import *

_third = unknown("G m3", "m^3 s^-2", above=0)
_spin, _spin_rate = unknown("c", "m^2/s"), unknown("c'", "m^2 s^-2")
_level, _level_rate = unknown("h", "m^2 s^-2"), unknown("h'", "m^2 s^-3")
_room, _room_rate = unknown("L", "m"), unknown("L'", "m/s")
_slow = unknown("w", "m/s", above=0)
_reach = unknown("A", "m", above=0)
_root = unknown("S", "m^2/s", above=0)
_start = unknown("L at the start", "m", above=0)
_low, _high = unknown("c low", "m^2/s"), unknown("c high", "m^2/s")
_h_low, _h_high = unknown("h low", "m^2 s^-2"), unknown("-h high", "m^2 s^-2", above=0)
_case = [
    _third == quantity("1 m^3 s^-2"),
    _spin == quantity("5 m^2/s"),
    _spin_rate == quantity("0 m^2 s^-2"),
    _level == quantity("-1 m^2 s^-2"),
    _level_rate == quantity("0 m^2 s^-3"),
    _room == quantity("10 m"),
    _room_rate == quantity("1 m/s"),
    _slow == quantity("1 m/s"),
    _reach == quantity("2 m"),
    _root == quantity("3 m^2/s"),
    _start == quantity("10 m"),
    _low == quantity("4 m^2/s"),
    _high == quantity("6 m^2/s"),
    _h_low == quantity("-2 m^2 s^-2"),
    _h_high == quantity("0.5 m^2 s^-2"),
]


@theorem
def the_spin_and_energy_settle_both_ways():
    """x"""
    with given(_room > 0, example=_case):
        return lasts(
            [(_spin, _spin_rate), (_level, _level_rate), (_room, _room_rate)],
            always=[_room > 0, _level < 0],
            never_falls=[
                _room >= _start,
                _spin - _third * _reach**2 / (_slow * _room**2) >= _low,
                -_spin - _third * _reach**2 / (_slow * _room**2) >= -_high,
                _level - _third * _root / (_slow * _room**2) >= _h_low,
                -_level - _third * _root / (_slow * _room**2) >= _h_high,
            ],
            throughout=[
                _room_rate >= _slow,
                _spin_rate + 2 * _third * _reach**2 / _room**3 >= 0,
                -_spin_rate + 2 * _third * _reach**2 / _room**3 >= 0,
                _level_rate + 2 * _third * _root / _room**3 >= 0,
                -_level_rate + 2 * _third * _root / _room**3 >= 0,
            ],
            example=_case,
        )
