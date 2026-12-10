"""Why "stays together" is right, and what could be shown beyond it. A part of `the_plan`.

Two equal masses m mirror each other through an axis, and a third, m3, is on the axis. q is the arrow
from the axis to one of the two, c = 2 m |q x q'| their spin, and d the distance of the third from each.
"""

from chemlean import *

_fates = use("three_body_fates")
_lean = use("proofs_in_lean")


@theorem
def the_mirror_stays():
    """Half a turn swaps the equal two and changes nothing, so the motion keeps the symmetry."""
    return sorry("a start has only one motion, and the turned motion is one from the same start")


@theorem
def the_spin_stays():
    """c = 2 m |q x q'| does not change, as every force on the two lies in the plane of q and axis."""
    return sorry("the part of the force across the axis points along q, so q x q' stays the same")


@theorem
def turning_energy_has_a_floor():
    """c^2 / (4 m x^2) - G m^2 / (2 x) >= -G^2 m^5 / (4 c^2), for every x > 0 and c not 0."""
    return _lean.holds_in_lean("Together.lean", "turning_energy_has_a_floor")


@theorem
def the_third_cannot_get_away():
    """E below the floor makes d at most 2 G m m3 / (-E - G^2 m^5 / (4 c^2))."""
    return turning_energy_has_a_floor() and sorry("E is at least the floor less 2 G m m3 / d")


@theorem
def stays_together_is_right():
    """The start that `longest_reach` accepts stays within it for ever, and nothing collides."""
    return (
        the_mirror_stays()
        and the_spin_stays()
        and the_third_cannot_get_away()
        and sorry("no two collide, so the motion goes on for ever")
    )


@theorem
def some_livelier_motions_stay_too():
    """Above that energy, a closed surface in the space of mirrored motions can fence some in."""
    return sorry("find one start with 4 E c^2 > -G^2 m^5 and a surface that it cannot cross")


@theorem
def some_motions_without_a_mirror_stay():
    """For one exact start with no symmetry, the three stay together for ever."""
    return sorry("no finite proof is known to us; a small third mass may allow one (KAM)")
