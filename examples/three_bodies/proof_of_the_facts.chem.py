"""The facts of physics behind "thrown out", shown from the gravity of the library.

`proof_in_python.chem.py` takes two facts for true at every moment. Here they are shown for any
masses, places, and speeds, while no two bodies meet and the leaver is farther from the centre of
the pair than the pair is wide. Nothing here uses Lean.

The leaver is at D from the centre of the pair. One of the pair is at -m2 s from that centre and the
other at m1 s, so that s is their distance apart over m1 + m2. Any three places can be written so.
Between the two programs the names are matched by hand: R, v, and a there are the length of D, its
change, and the change of that here; r is the distance within the pair.
"""

from chemlean import *

_raw = use("interacting_bodies")

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_pair, _all = _m1 + _m2, _m1 + _m2 + _m3


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _size(arrow):
    return sqrt(sum(a**2 for a in arrow))


def _turned(one, other):
    """What is left of one arrow across the other: all zero if they point the same way."""
    (a, b, c), (x, y, z) = one, other
    return [a * y - b * x, a * z - c * x, b * z - c * y]


def _from(start, times, arrow):
    return [a + times * b for a, b in zip(start, arrow, strict=True)]


# The centre of the pair, the way from there to the leaver, and s; and how fast each changes.
_c, _d, _s = _arrow("c", "m"), _arrow("D", "m"), _arrow("s", "m/kg")
_cv, _dv, _sv = _arrow("c'", "m/s"), _arrow("D'", "m/s"), _arrow("s'", "m/kg/s")

_one = _raw.body(_m1, _from(_c, -_m2, _s), _from(_cv, -_m2, _sv))
_two = _raw.body(_m2, _from(_c, _m1, _s), _from(_cv, _m1, _sv))
_three = _raw.body(_m3, _from(_c, 1, _d), _from(_cv, 1, _dv))
_bodies = [_one, _two, _three]


def _away(one, other):
    return [a - b for a, b in zip(one.place, other.place, strict=True)]


_to_one, _to_two = _away(_three, _one), _away(_three, _two)
_d1, _d2 = _size(_to_one), _size(_to_two)
_far, _near = _size(_d), _size(_away(_two, _one))

_numbers = [
    *[_strength == quantity("1 m^3 kg^-1 s^-2"), *(m == quantity("1 kg") for m in (_m1, _m2, _m3))],
    *[c == quantity("0 m") for c in _c],
    *[d == quantity(size) for d, size in zip(_d, ["9 m", "2 m", "6 m"], strict=True)],
    *[s == quantity(size) for s, size in zip(_s, ["1 m/kg", "0 m/kg", "0 m/kg"], strict=True)],
]


def _apart():
    """No two bodies meet, and the leaver is farther out than the pair is wide."""
    return _far > 0, _near > 0, _d1 > 0, _d2 > 0, _far > _near


def _rates():
    """Newton's law, with the pulls of the library."""
    pull = _raw.gravity(_strength)
    gains = []
    for one in _bodies:
        pulls = [pull(one, other) for other in _bodies if other is not one]
        gains.append([sum(forces) / one.mass for forces in zip(*pulls, strict=True)])
    centre = [(_m1 * a + _m2 * b) / _pair for a, b in zip(gains[0], gains[1], strict=True)]
    leaver = [a - b for a, b in zip(gains[2], centre, strict=True)]
    within = [(b - a) / _pair for a, b in zip(gains[0], gains[1], strict=True)]
    places, speeds = [*_c, *_d, *_s], [*_cv, *_dv, *_sv]
    return [
        *zip(places, speeds, strict=True),
        *zip(speeds, [*centre, *leaver, *within], strict=True),
    ]


def _no_closer():
    """Claims that lead to |leaver - one of the pair| >= R - r, each from those before it."""
    size, along = _size(_s), _dot(_d, _s)
    return [
        _near >= _pair * size,
        _far * size >= -along,
        _far * size >= along,
        _d1**2 >= (_far - _m2 * size) ** 2,
        _d2**2 >= (_far - _m1 * size) ** 2,
        _d1 >= _far - _m2 * size,
        _d2 >= _far - _m1 * size,
        _d1 >= _far - _near,
        _d2 >= _far - _near,
    ]


@theorem
def the_leaver_stays_away_from_both():
    """Neither of the pair is closer to the leaver than R - r."""
    with given(*_apart(), example=_numbers):
        steps = _no_closer()
        using = [*_turned(_d, _s), *steps[:-2]]
        return show(steps[-2], using=using) and show(steps[-1], using=using)


def _own_energy():
    """All the energy, without that of the motion of the three as a whole."""
    stored = _m1 * _m2 / _near + _m1 * _m3 / _d1 + _m2 * _m3 / _d2
    moving = [sum(x.mass * x.velocity[i] for x in _bodies) for i in range(3)]
    whole = sum(p**2 for p in moving) / (2 * _all)
    return _raw.energy_of_motion(_bodies) - whole - _strength * stored


@theorem
def their_own_energy_never_changes():
    """It is shown for M times this energy. M never changes either."""
    with given(*_apart(), example=_numbers):
        return show(change(_all * _own_energy(), _rates()) == 0)


@theorem
def gravity_slows_the_leaver_by_no_more():
    """R'' >= -GM / (R - r)^2, with M the mass of all three. Both sides are times m1 + m2."""
    with given(*_apart(), example=_numbers):
        rates = _rates()
        speed, least = change(_far, rates), (_far - _near) ** 2
        steps = _no_closer()
        for mass, other, way, apart in (
            (_m1, _m2, _to_one, _d1),
            (_m2, _m1, _to_two, _d2),
        ):
            along = _dot(_d, way)
            steps += [
                *[other * a for a in _turned(_d, _s)],
                (_far * apart) ** 2 >= along**2,
                _far * apart >= along,
                1 / apart**2 <= 1 / least,
                along / (_far * apart**3) <= 1 / apart**2,
                along / (_far * apart**3) <= 1 / least,
                *[
                    _strength * one * mass * along / (_far * apart**3)
                    <= _strength * one * mass / least
                    for one in (_m1, _m2, _m3)
                ],
            ]
        steps += [*_turned(_d, _dv), _dot(_dv, _dv) / _far >= speed**2 / _far]
        steps.append(_pair * _dot(_dv, _dv) / _far >= _pair * speed**2 / _far)
        gain = _pair * change(speed, rates)
        return show(gain >= -_strength * _all * _pair / least, using=[*_turned(_d, _s), *steps])


@theorem
def the_pair_is_bound_by_at_least_this():
    """G m1 m2 / r >= n R'^2 / 2 - G m3 (m1 + m2) / (R - r) - E, with n = m3 (m1 + m2) / M."""
    with given(*_apart(), example=_numbers):
        speed, gap = change(_far, _rates()), _far - _near
        share = _m3 * _pair / _all
        steps = [
            *_no_closer(),
            _strength * _m1 * _m3 / _d1 <= _strength * _m1 * _m3 / gap,
            _strength * _m2 * _m3 / _d2 <= _strength * _m2 * _m3 / gap,
            share * _dot(_dv, _dv) / 2 >= share * speed**2 / 2,
        ]
        bound = share * speed**2 / 2 - _strength * _m3 * _pair / gap - _own_energy()
        hints = [*_turned(_d, _s), *_turned(_d, _dv)]
        return show(_strength * _m1 * _m2 / _near >= bound, using=[*hints, *steps])
