"""Why "thrown out" is right, shown by Chemlean itself for every case at once.

`proof_leaving.chem.py` has the same claim from Lean. This one needs nothing but Python. Nobody has
chosen the numbers below, so what is shown holds for all that meet the conditions.

It starts from two facts of physics, in `throughout`, which are **assumed here**. Lean shows both
from Newton's law, in `lean/Leaving.lean`:

1. Each of the pair is at least R - r from the leaver, so gravity slows the leaver by at most
   GM / (R - r)^2, with GM for all three masses.
2. The energy E never changes, and the energy of motion within the pair is not below zero. So what
   binds the pair, G m1 m2 / r, is at least n v^2 / 2 - G m3 (m1 + m2) / (R - r) - E.

It also takes for granted that the motion goes on, with distances that change without a jump.
"""

from chemlean import *

_GM = unknown("GM", "m^3 s^-2", above=0)
_n = unknown("n", "kg", above=0)
_pull = unknown("G m3 (m1 + m2)", "kg m^3 s^-2", above=0)
_inner = unknown("G m1 m2", "kg m^3 s^-2", above=0)
_E = unknown("E", "kg m^2 s^-2")

# How far the leaver is from the centre of the pair, how fast that grows, and how fast that changes.
_R, _v, _a = unknown("R", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
# The distance within the pair, and how fast it changes.
_r, _r_rate = unknown("r", "m", above=0), unknown("r'", "m/s")

_A = unknown("A", "m", above=0)
_first = unknown("R at the start", "m", above=0)
_w = unknown("w", "m/s", above=0)
_kept = unknown("c", "m^2 s^-2")

_example = [
    _GM == quantity("1 m^3 s^-2"),
    _n == quantity("1 kg"),
    _pull == quantity("1 kg m^3 s^-2"),
    _inner == quantity("20 kg m^3 s^-2"),
    _E == quantity("-15 kg m^2 s^-2"),
    _R == quantity("20 m"),
    _v == quantity("3 m/s"),
    _a == quantity("0 m/s^2"),
    _r == quantity("1 m"),
    _r_rate == quantity("0 m/s"),
    _A == quantity("2 m"),
    _first == quantity("20 m"),
    _w == quantity("1 m/s"),
    _kept == quantity("2 m^2 s^-2"),
]


@theorem
def a_body_that_is_far_and_fast_leaves_for_ever():
    """If r < A < R and v > w, with room to spare as in `least_speed`, then that is so for ever.

    The room to spare is that v^2 - 2 GM / (R - A) is at least some c above w^2, and that the pair
    is bound by more than G m1 m2 / A.
    """
    with given(_first > _A, _R > _r, _R > _A, _kept > _w**2, example=_example):
        bound = _n * _w**2 / 2 - _pull / (_first - _A) - _E
        with given(bound > _inner / _A, example=_example):
            return lasts(
                [(_R, _v), (_v, _a), (_r, _r_rate)],
                always=[_v > _w, _r < _A, _R > _A],
                never_falls=[_R >= _first, _v**2 - 2 * _GM / (_R - _A) >= _kept],
                throughout=[
                    _a >= -_GM / (_R - _r) ** 2,
                    _inner / _r >= _n * _v**2 / 2 - _pull / (_R - _r) - _E,
                ],
                using=[
                    _v**2 > _w**2,
                    _GM / (_R - _A) ** 2 >= _GM / (_R - _r) ** 2,
                    _a >= -_GM / (_R - _A) ** 2,
                    _pull / (_first - _A) >= _pull / (_R - _r),
                    _n * _v**2 >= _n * _w**2,
                    _inner / _r > _inner / _A,
                ],
                example=_example,
            )
