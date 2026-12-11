"""Try."""

from chemlean import *

_r, _v, _a = unknown("r", "m", above=0), unknown("r'", "m/s"), unknown("r''", "m s^-2")
_jerk = unknown("r'''", "m s^-3")
_g = unknown("g", "m^3 s^-2", above=0)
_s2 = unknown("c^2", "m^4 s^-2")
_h = unknown("h", "m^2 s^-2")
_f = unknown("f", "m s^-2")
_q = unknown("q", "m", above=0)
_gap = unknown("gap", "m", above=0)
_A = unknown("A", "m", above=0)
_S = unknown("S", "m^2/s", above=0)
_e = unknown("e", "m^4 s^-2", above=0)
_F = unknown("F", "m s^-2", above=0)
_by = unknown("kappa", "m s^-2", above=0)


def _P(x):
    return 2 * _h * x**2 + 2 * _g * x - _s2


_slope = _g + 2 * _h * _q
_x = _r - _q
_top = (_v**2 + _r * _a) * _x - _r * _v**2
_now = [2 * _h * _r**2 == _r**2 * _v**2 + _s2 - 2 * _g * _r, _r**3 * _a == _s2 - _g * _r + _f * _r**3]


@theorem
def ident():
    """top * r = - P(q) - slope x + f r^2 x."""
    h = _v**2 / 2 + _s2 / (2 * _r**2) - _g / _r
    a = _s2 / _r**3 - _g / _r**2 + _f
    top = (_v**2 + _r * a) * _x - _r * _v**2
    pq = 2 * h * _q**2 + 2 * _g * _q - _s2
    return show(top * _r == -pq - (_g + 2 * h * _q) * _x + _f * _r**2 * _x)


@theorem
def is_change():
    with given(_x > 0):
        return show(change(_r * _v / _x, [(_r, _v), (_v, _a)]) == _top / _x**2)


_p, _t, _y2 = unknown("P(q)", "m^4 s^-2"), unknown("u", "m^3 s^-2"), unknown("y^2", "m^4 s^-2")


@theorem
def square():
    h = _v**2 / 2 + _s2 / (2 * _r**2) - _g / _r
    pq = 2 * h * _q**2 + 2 * _g * _q - _s2
    return show(_r**2 * _v**2 == pq + 2 * (_g + 2 * h * _q) * _x + 2 * h * _x**2)


_d = unknown("x", "m", above=0)


@theorem
def half():
    with given(_y2 >= 0, _h < 0, _y2 == _p + 2 * _t * _d + 2 * _h * _d**2):
        return show(-_t * _d <= _p / 2, using=[(-_h) * _d**2 >= 0])


_w = unknown("top", "m^3 s^-2")


@theorem
def falls():
    """top <= - e / (4 A)."""
    with given(
        _r <= _A, _d <= _A, _p >= _e, -_t * _d <= _p / 2,
        _w * _r == -_p - _t * _d + _f * _r**2 * _d,
        _f <= _F, 4 * _F * _A**3 <= _e,
        example=[_r == quantity("1 m"), _A == quantity("2 m"), _d == quantity("1 m"), _p == quantity("4 m^4 s^-2"), _e == quantity("4 m^4 s^-2"), _t == quantity("0 m^3 s^-2"), _f == quantity("0 m s^-2"), _F == quantity("0.1 m s^-2"), _w == quantity("-4 m^3 s^-2")],
    ):
        a = show(_f * _r**2 * _d <= _F * _A**3, using=[(_F - _f) * _r**2 * _d >= 0, _F * (_A - _d) * _r**2 >= 0, _F * _A * (_A**2 - _r**2) >= 0])
        b = show(_w * _r <= -_e / 4, using=[_f * _r**2 * _d <= _F * _A**3])
        return a and b and show(_w * _A <= -_e / 4, using=[_w * _r <= -_e / 4, _w <= 0, (_A - _r) * _w <= 0])


@theorem
def rate():
    with given(_d <= _A, _w * _A <= -_e / 4):
        return show(_w / _d**2 <= -_e / (4 * _A**3), using=[_w<=-_e/(4*_A), _w *_A**2 <= _w * _d**2, _w * _A**3 <= -_e / 4 * _d**2])


@theorem
def down():
    with given(_r > _q):
        return happens(
            _r <= _q + _gap,
            [(_r, _v), (_v, _a), (_a, _jerk)],
            counts_down=_r * _v / _x + _S / _gap,
            by=_by,
            throughout=[_r > _q, _r * _v >= -_S, _top / _x**2 <= -_by],
            example=[_r == quantity("3 m"), _v == quantity("0 m/s"), _a == quantity("-1 m s^-2"), _q == quantity("1 m"), _gap == quantity("1 m"), _S == quantity("1 m^2/s"), _by == quantity("0.1 m s^-2")],
        )
