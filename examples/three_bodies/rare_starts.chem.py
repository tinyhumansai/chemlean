"""Starts beside the tree: one that `fate` cannot see, and how rare the open kinds are.

`for_ever.chem.py` is about every start. This is about what a start picked at random does: the kinds
that nobody can settle may have no volume, as a line has no area. Most of it is known from papers,
and one step is an open question. None of it is needed for an answer to be right.
"""

from math import isqrt as _isqrt

from chemlean import *

_fates = use("three_body_fates")


# --- A start that needs more than 3000 digits. ---

_TINY = exact(1) / 10**3100


def _root_below(x):
    """A fraction below the square root of x, by at most 10^-3205."""
    return exact(_isqrt(x.numerator * 10**6410 // x.denominator)) / 10**3205


def _loose_pair():
    """Three bodies of mass 1, with G = 1: a pair that is barely bound, and a slow third far away.

    The two are sqrt(2) m apart and pass each other at sqrt(2) a, at right angles to the line
    between them. So H = a^2 / 2 - 1 / sqrt(2), and a is chosen to make that about -10^-3100. Also
    given are H and the energy of all three, both a little too high.
    """
    m, speed, kg = quantity("1 m"), quantity("1 m/s"), quantity("1 kg")
    half = _root_below(exact(1) / 2)
    a = _root_below(2 * (half - _TINY))
    pair = a**2 / 2 - half
    far, slow = exact(10) ** 3102, exact(8) / 10**1551
    bodies = [
        _fates.body(kg, [side * m / 2, side * m / 2], [-side * a * speed / 2, side * a * speed / 2])
        for side in (-1, 1)
    ]
    bodies.append(_fates.body(kg, [far * m, 0 * m], [slow * speed, 0 * speed]))
    # The energy of all three is less than this by the pull of the third.
    return bodies, pair, (pair + slow**2 / 3) * kg * speed**2


@theorem
def three_thousand_digits_can_be_too_few():
    """`fate` works out the energy and its test with at most 3000 digits, however many bits it has.
    So it cannot see every escape.

    Here H is about -10^-3100, and so is the energy. The test holds for the exact start. The proof
    uses an energy that is a little too high, which makes the test harder to pass. With the energy
    worked out to 3000 digits, as `fate` does, the test fails, and even the sign of the energy stays
    open.
    """
    bodies, pair, above = _loose_pair()
    strength = quantity("1 m^3 kg^-1 s^-2")
    with digits(3000):
        seen = _fates.energy(bodies, strength)
        return (
            -exact("1.01") * _TINY < pair < -exact("0.99") * _TINY
            and above < 0 * above
            and seen.least < 0 < seen.most
            and _fates.least_speed(bodies, strength, 2, above) is not None
            and _fates.least_speed(bodies, strength, 2, seen) is None
        )


# --- How rare the open kinds of starts are, in a plane or in space. ---


@theorem
def every_motion_is_of_a_known_kind():
    """Without a collision and with E below 0, a motion is a clean escape, or bounded, or a slow
    escape (R' goes to 0), or it swings out for ever: further each time, and always back.
    """
    return sorry(
        "known: Chazy (1922), as stated in Guardia, Martin, Paradela, Seara, arXiv:2207.14351"
    )


@theorem
def collisions_are_rare():
    """In a plane or in space, the starts that lead to a collision have no volume."""
    return sorry(
        "known: Saari (1971, 1973); Fleischer and Knauf, arXiv:1802.08564, theorem 2.5, for any "
        "number of bodies in 2 or more directions"
    )


@theorem
def starts_without_energy_are_rare():
    """The starts with E = 0 have no volume."""
    return sorry("known, and short: E = 0 fixes the size of the speeds once all else is chosen")


@theorem
def slow_escapes_are_rare():
    """The starts from which a body leaves a bound pair with R' going to 0 have no volume."""
    return sorry(
        "known in part: they form a smooth surface in three special cases (McGehee, 1973, "
        "doi:10.1016/0022-0396(73)90077-6); we have opened no proof for all masses"
    )


@theorem
def swinging_out_for_ever_is_rare():
    """The starts whose motion swings out for ever have no volume."""
    return sorry(
        "open: a conjecture that Alekseev ascribed to Kolmogorov; see arXiv:2207.14351, question "
        "1.2, and Gorodetski and Kaloshin, arXiv:2610.25750"
    )


@theorem
def unfinished_fates_are_rare():
    """In a plane or in space, the starts that are neither clean escapes, nor bounded, nor with
    E > 0 have no volume.

    On a line this is false: there every start leads to a collision (Saari, 1973). Only
    `swinging_out_for_ever_is_rare` is known to be an open question.
    """
    return (
        every_motion_is_of_a_known_kind()
        and collisions_are_rare()
        and starts_without_energy_are_rare()
        and slow_escapes_are_rare()
        and swinging_out_for_ever_is_rare()
    )
