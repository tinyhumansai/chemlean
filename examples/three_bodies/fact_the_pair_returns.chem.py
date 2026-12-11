"""Test piece 1."""

from chemlean import *

_third = unknown("G m3", "m^3 s^-2", above=0)
_spin, _spin_rate = unknown("c", "m^2/s"), unknown("c'", "m^2 s^-2")
_level, _level_rate = unknown("h", "m^2 s^-2"), unknown("h'", "m^2 s^-3")
_room, _room_rate = unknown("L", "m"), unknown("L'", "m/s")
_slow = unknown("w", "m/s", above=0)
_reach = unknown("A", "m", above=0)
_root = unknown("S", "m^2/s", above=0)


@theorem
def the_spin_and_energy_settle_both_ways():
    """x"""
    with given(_room > 0):
        return lasts(
            [(_spin, _spin_rate), (_level, _level_rate), (_room, _room_rate)],
            always=[_room > 0, _level < 0],
            never_falls=[
                _room >= unknown("L at the start", "m", above=0),
                _spin - _third * _reach**2 / (_slow * _room**2) >= unknown("c low", "m^2/s"),
                -_spin - _third * _reach**2 / (_slow * _room**2) >= unknown("-c high", "m^2/s"),
                _level - _third * _root / (_slow * _room**2) >= unknown("h low", "m^2 s^-2"),
                -_level - _third * _root / (_slow * _room**2) >= unknown("-h high", "m^2 s^-2"),
            ],
            throughout=[
                _room_rate >= _slow,
                _spin_rate + 2 * _third * _reach**2 / _room**3 >= 0,
                -_spin_rate + 2 * _third * _reach**2 / _room**3 >= 0,
                _level_rate + 2 * _third * _root / _room**3 >= 0,
                -_level_rate + 2 * _third * _root / _room**3 >= 0,
            ],
        )
