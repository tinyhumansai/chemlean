from chemlean import *

_h, _s2, _floor, _w, _spare = (unknown(n, above=0) for n in ("-E of the pair", "s^2", "F", "W", "d"))


@theorem
def spin_to_spare_is_energy_to_spare():
    """If s^2 >= (1 + d) F / W and -E_pair s^2 <= F, then -E_pair <= W / (1 + d)."""
    with given(_h * _s2 <= _floor, _s2 * _w >= (1 + _spare) * _floor):
        return show(
            _h * (1 + _spare) <= _w,
            using=[
                _h * (_s2 * _w) >= _h * ((1 + _spare) * _floor),
                _w * (_h * _s2) <= _w * _floor,
            ],
        )


_a = [unknown(f"w.D{i}") for i in (1, 2, 3, 4)]
_l = [unknown(f"l{i}", above=0) for i in (1, 2, 3)]


@theorem
def a_cone_that_fills_space_leaves_no_rising_mix():
    with given(*(x >= 0 for x in _a), _a[3] + sum(l * x for l, x in zip(_l, _a)) == 0):
        return all(
            show(x <= 0, using=[l * x >= 0 for l, x in zip(_l, _a)]) for x in _a
        )


@main
def go():
    print(spin_to_spare_is_energy_to_spare(), a_cone_that_fills_space_leaves_no_rising_mix())
