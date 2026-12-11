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
            print(time.time() - t)
        return True


def _stored(a, b, s):
    """U a b s: G times the sum of m_i m_j over the distance, times the product of the three."""
    return _strength * (_m1 * _m2 * b * s + _m1 * _m3 * a * s + _m2 * _m3 * a * b)


def _size_of(a, b, s):
    """I, the sum over pairs of m_i m_j d^2 / M."""
    return (_m1 * _m2 * a**2 + _m1 * _m3 * b**2 + _m2 * _m3 * s**2) / _all


_pairs_sum = _m1 * _m2 + _m1 * _m3 + _m2 * _m3
_hill_bound = 4 * _strength**2 * _pairs_sum**3 / _all  # f <= this at a tie

_a, _b, _s = unknown("d12", "m"), unknown("d13", "m"), unknown("d23", "m")
_da, _db, _ds = unknown("d12'", "m/s"), unknown("d13'", "m/s"), unknown("d23'", "m/s")
_kept = unknown("-2 E c^2", "kg^3 m^6 s^-4")
_room = unknown("room", "kg^3 m^6 s^-4", above=0)


@theorem
def the_closest_pair_stays_closest():
    ties = []
    with given(_kept >= _hill_bound + _room):
        return lasts(
            [(_a, _da), (_b, _db), (_s, _ds)],
            always=[_b - _a > 0, _s - _a > 0],
            never_falls=[_kept - _hill_bound - _room >= 0],
            throughout=[
                _a > 0, _b > 0, _s > 0,
                _a + _b >= _s, _a + _s >= _b, _b + _s >= _a,
                _stored(_a, _b, _s) ** 2 * _size_of(_a, _b, _s) >= _kept * (_a * _b * _s) ** 2,
            ],
            example=[
                _strength == quantity("1 m^3 kg^-1 s^-2"),
                *[m == quantity("1 kg") for m in _masses],
                _a == quantity("0.25 m"), _b == quantity("4 m"), _s == quantity("4 m"),
                _kept == quantity("100 kg^3 m^6 s^-4"),
                _room == quantity("1 kg^3 m^6 s^-4"),
            ],
        )
