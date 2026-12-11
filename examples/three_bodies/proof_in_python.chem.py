"""Why "thrown out" is right, shown by Chemlean itself for every case at once.

`proof_leaving.chem.py` has the same claim from Lean. This one needs nothing but Python. Nobody has
chosen the numbers below, so what is shown holds for all that meet the conditions.

It starts from three things, in `throughout`, which are **assumed here**. The first two are shown
from the gravity of the library in `proof_of_the_facts.chem.py`, and by Lean in
`lean/Leaving.lean`, with R - A for R - r in the first:

1. Each of the pair is at least R - r from the leaver, so gravity slows the leaver by at most
   GM / (R - r)^2, with GM for all three masses.
2. The energy E never changes, and the energy of motion within the pair is not below zero. So what
   binds the pair, G m1 m2 / r, is at least n v^2 / 2 - G m3 (m1 + m2) / (R - r) - E.
3. The pair never meets, so r stays above zero. Nobody can show this, as two bodies may collide.
   After that, Newton's law says nothing about them.

The first two are shown for R > r. That is so for as long as they are needed here: until the first
time that a claim in `always` would fail, and at that time, r <= A and R is at least R at the start,
which is above A. Nothing but a reader checks this step, or that the names of both programs match.

It also takes for granted that the motion goes on, with distances that change without a jump.
"""

from chemlean import *

_gm = unknown("GM", "m^3 s^-2", above=0)
_share = unknown("n", "kg", above=0)
_pull = unknown("G m3 (m1 + m2)", "kg m^3 s^-2", above=0)
_inner = unknown("G m1 m2", "kg m^3 s^-2", above=0)
_energy = unknown("E", "kg m^2 s^-2")

# How far the leaver is from the centre of the pair, how fast that grows, and how fast that changes.
_far, _speed, _gain = unknown("R", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
# The distance within the pair, and how fast it changes.
_near, _near_rate = unknown("r", "m"), unknown("r'", "m/s")

_reach = unknown("A", "m", above=0)
_first = unknown("R at the start", "m", above=0)
_least = unknown("w", "m/s", above=0)
_kept = unknown("c", "m^2 s^-2")

_example = [
    _gm == quantity("1 m^3 s^-2"),
    _share == quantity("1 kg"),
    _pull == quantity("1 kg m^3 s^-2"),
    _inner == quantity("20 kg m^3 s^-2"),
    _energy == quantity("-15 kg m^2 s^-2"),
    _far == quantity("20 m"),
    _speed == quantity("3 m/s"),
    _gain == quantity("0 m/s^2"),
    _near == quantity("1 m"),
    _near_rate == quantity("0 m/s"),
    _reach == quantity("2 m"),
    _first == quantity("20 m"),
    _least == quantity("1 m/s"),
    _kept == quantity("2 m^2 s^-2"),
]


@theorem
def a_body_that_is_far_and_fast_leaves_for_ever():
    """If r < A < R and v > w, with room to spare as in `least_speed`, then that is so for ever.

    The room to spare is that v^2 - 2 GM / (R - A) is at least some c above w^2, and that the pair
    is bound by more than G m1 m2 / A.
    """
    with given(
        _first > _reach, _near > 0, _far > _near, _far > _reach, _kept > _least**2, example=_example
    ):
        bound = _share * _least**2 / 2 - _pull / (_first - _reach) - _energy
        with given(bound > _inner / _reach, example=_example):
            return lasts(
                [(_far, _speed), (_speed, _gain), (_near, _near_rate)],
                always=[_speed > _least, _near < _reach, _far > _reach],
                never_falls=[_far >= _first, _speed**2 - 2 * _gm / (_far - _reach) >= _kept],
                throughout=[
                    _near > 0,
                    _gain >= -_gm / (_far - _near) ** 2,
                    _inner / _near >= _share * _speed**2 / 2 - _pull / (_far - _near) - _energy,
                ],
                using=[
                    _speed**2 > _least**2,
                    _gm / (_far - _reach) ** 2 >= _gm / (_far - _near) ** 2,
                    _gain >= -_gm / (_far - _reach) ** 2,
                    _pull / (_first - _reach) >= _pull / (_far - _near),
                    _share * _speed**2 >= _share * _least**2,
                    _inner / _near > _inner / _reach,
                ],
                example=_example,
            )
