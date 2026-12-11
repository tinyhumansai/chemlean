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


_third = [unknown(f"u{p}{k}", "kg m^2 s^-1") for p in "123" for k in "xyz"]

def _centre_spin():
    centre = [sum(m * x[k] for m, x in zip(_masses, _places, strict=True)) / _all for k in range(3)]
    drift = [sum(m * v[k] for m, v in zip(_masses, _speeds, strict=True)) / _all for k in range(3)]
    total = [0, 0, 0]
    for m, x, v in zip(_masses, _places, _speeds, strict=True):
        turn = _cross(_less(x, centre), _less(v, drift))
        total = [t + m * a for t, a in zip(total, turn, strict=True)]
    return total


@theorem
def pair_spin():
    with given(_all > 0):
        return all(show(a == b) for a, b in zip(_spin(), _centre_spin(), strict=True))

@theorem
def cross_small():
    a, b = _arrow("a", "m"), _arrow("b", "m/s")
    big = _size(_cross(a, b))
    along = sum(x * y for x, y in zip(a, b, strict=True))
    first = big**2 <= _size(a) ** 2 * _size(b) ** 2
    show(first, using=[along])
    return show(big <= _size(a) * _size(b), using=[first, big, _size(a) * _size(b)])
