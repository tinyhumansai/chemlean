"""Why "thrown out" and "flies apart" are right. A part of `the_plan`.

Let r be the distance within the pair, R the distance from its centre to the leaver, M the mass of all
three, and r < A < R. The words are those of `least_speed` in `three_body_fates`.
"""

from chemlean import *

_fates = use("three_body_fates")
_lean = use("proofs_in_lean")


@theorem
def the_pull_on_the_leaver_is_bounded():
    """While r < A, each of the pair is over R - A from the leaver, so R'' >= -G M / (R - A)^2."""
    return sorry("R'' >= -G M / (R - A)^2 while r < A < R, from Newton's law for three bodies")


@theorem
def a_leaver_keeps_its_speed():
    """If R'' >= -G M / (R - A)^2 and R' > 0 with w^2 > 0 at first, then R' >= w for as long."""
    return sorry("R'^2 / 2 - G M / (R - A) cannot fall while R' > 0, and so R' never gets to 0")


@theorem
def the_pair_stays_small():
    """The energy gives G m1 m2 / r >= K, so r <= G m1 m2 / K, while R' >= w and r < A."""
    return sorry("the energy as seen from the common centre splits into pair, leaver, and pulls")


@theorem
def neither_can_fail_first():
    """If r <= B < A holds whenever r < A has held so far, then r < A for ever."""
    return sorry("a distance that changes without a jump cannot get from below B to A")


@theorem
def thrown_out_is_right():
    """A body for which `least_speed` finds a speed keeps it for ever, until the pair collides."""
    return (
        the_pull_on_the_leaver_is_bounded()
        and a_leaver_keeps_its_speed()
        and the_pair_stays_small()
        and neither_can_fail_first()
    )


@theorem
def the_size_bends_up():
    """I = sum of m x^2 obeys I'' = 2 T + 2 E (Lagrange and Jacobi)."""
    return sorry("I'' = 4 T + 2 V for gravity, where V is the energy of the pulls")


@theorem
def flies_apart_is_right():
    """With E > 0 and no collision, I grows without end, so the three do not stay together."""
    return the_size_bends_up() and sorry("I'' >= 2 E > 0 for ever, so I goes to infinity")
