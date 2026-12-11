"""scratch"""

from chemlean import *

_raw = use("interacting_bodies")

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_masses = (_m1, _m2, _m3)
_all = _m1 + _m2 + _m3
_PAIRS = ((0, 1), (0, 2), (1, 2))


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


def _size(arrow):
    return sqrt(sum(a**2 for a in arrow))


def _less(one, other):
    return [a - b for a, b in zip(one, other, strict=True)]


def _cross(one, other):
    (a, b, c), (x, y, z) = one, other
    return [b * z - c * y, c * x - a * z, a * y - b * x]


_places = [_arrow(f"x{i}", "m") for i in (1, 2, 3)]
_speeds = [_arrow(f"v{i}", "m/s") for i in (1, 2, 3)]
_three = [_raw.body(m, x, v) for m, x, v in zip(_masses, _places, _speeds, strict=True)]
_apart = [_size(_less(_places[j], _places[i])) for i, j in _PAIRS]


def _pulled(bodies):
    pull = _raw.gravity(_strength)
    gains = []
    for one in bodies:
        pulls = [pull(one, other) for other in bodies if other is not one]
        gains.append([sum(forces) / one.mass for forces in zip(*pulls, strict=True)])
    return gains


def _motion():
    rates = []
    for place, speed, gain in zip(_places, _speeds, _pulled(_three), strict=True):
        rates += [*zip(place, speed, strict=True), *zip(speed, gain, strict=True)]
    return rates


def _spin():
    total = [0, 0, 0]
    for i, j in _PAIRS:
        turn = _cross(_less(_places[j], _places[i]), _less(_speeds[j], _speeds[i]))
        total = [t + _masses[i] * _masses[j] / _all * a for t, a in zip(total, turn, strict=True)]
    return total


@theorem
def the_spin_stays():
    with given(*(d > 0 for d in _apart)):
        rates = _motion()
        import time
        for part in _spin():
            t = time.time()
            show(change(part, rates) == 0)
            pass
        return True


def _stored(a, b, s):
    """U a b s: G times the sum of m_i m_j over the distance, times the product of the three."""
    return _strength * (_m1 * _m2 * b * s + _m1 * _m3 * a * s + _m2 * _m3 * a * b)


def _size_of(a, b, s):
    """I, the sum over pairs of m_i m_j d^2 / M."""
    return (_m1 * _m2 * a**2 + _m1 * _m3 * b**2 + _m2 * _m3 * s**2) / _all


_pairs_sum = _m1 * _m2 + _m1 * _m3 + _m2 * _m3
_hill_bound = 4 * _strength**2 * _pairs_sum**3 / _all  # f <= this at a tie

_a, _b, _s, _far = unknown("d12", "m"), unknown("d13", "m"), unknown("d23", "m"), unknown("L", "m")
_p, _q = _pairs_sum, _strength
_kept = unknown("-2 E c^2", "kg^3 m^6 s^-4")

import time
def _t(label, f):
    t = time.time(); r = f(); print(label, round(time.time() - t, 2), flush=True); return r


_case = [
    _q == quantity("1 m^3 kg^-1 s^-2"),
    *[m == quantity("1 kg") for m in _masses],
    _a == quantity("0.25 m"), _b == quantity("4 m"), _s == quantity("4 m"), _far == quantity("4 m"),
    _kept == quantity("40 kg^3 m^6 s^-4"),
]


_u, _i = unknown("U", "kg m^2 s^-2"), unknown("I", "kg m^2")
_case2 = [*_case, _u == quantity("4.5 kg m^2 s^-2"), _i == quantity("10.6875 kg m^2")]


@theorem
def step_two():
    gp = _q * _p
    with given(_a > 0, _b >= _a, _s >= _a, _far >= _b, _far >= _s, _kept * _all > 4 * gp**2 * _p,
               _u * _a * _b * _s == _stored(_a, _b, _s), _i * _all == _all * _size_of(_a, _b, _s),
               _u**2 * _i >= _kept, _u > 0, _i > 0, example=_case2):
        c1 = _t("c1", lambda: show(_u * _a <= gp, using=[(_b - _a) * _s * _m1 * _m3, (_s - _a) * _b * _m2 * _m3]))
        c2 = _t("c2", lambda: show(_i * _all <= _p * _far**2, using=[(_far - _a) * (_far + _a), (_far - _b) * (_far + _b), (_far - _s) * (_far + _s)]))
        c3 = _t("c3", lambda: show((_u * _a)**2 <= gp**2, using=[(gp - _u * _a) * (gp + _u * _a)]))
        c4 = _t("c4", lambda: show(_u**2 * _a**2 * _i * _all <= gp**2 * _p * _far**2, using=[(gp**2 - (_u*_a)**2) * _i * _all, gp**2 * (_p * _far**2 - _i * _all)]))
        c6 = _t("c6", lambda: show(_kept * _all * _a**2 <= gp**2 * _p * _far**2, using=[(_u**2 * _i - _kept) * _all * _a**2]))
        c7 = _t("c7", lambda: show(_far > 2 * _a, using=[(_kept * _all - 4 * gp**2 * _p) * _a**2]))
        return c1 and c2 and c3 and c4 and c6 and c7
