"""Why "thrown out" and "flies apart" are right. A part of `the_plan`.

Let r be the distance within the pair, R the distance from its centre to the leaver, M the mass of
all three, and r < A < R. The words are those of `least_speed` in `three_body_fates`.

Every step here is shown in `lean/Leaving.lean`, for bodies on a line, in a plane, or in space. The
bodies there are moving points with exact masses above zero, and `Newton` says that each one speeds
up as gravity asks. R' is called `growth`, and Lean shows that it is the change of R. Time 0 is the
moment at which the test is made.

**What these steps do not show.** `least_speed` and `energy` work with numbers that have bounds. So
they speak of the true bodies only if those are inside the bounds, which is `proof_bounds`, and if
Chemlean's arithmetic keeps its bounds. And Newton's law says nothing after a collision, so nothing
is claimed of a pair that bounces.
"""

from chemlean import *

_lean = use("proofs_in_lean")


@theorem
def the_pull_on_the_leaver_is_bounded():
    """While r < A, each of the pair is over R - A from the leaver, so R'' >= -G M / (R - A)^2.

    Lean: `the_pull_on_the_leaver_is_bounded`. It assumes Newton's law and r < A < R at one moment.
    It also shows that R and R' do change smoothly then.
    """
    return _lean.holds_in_lean("Leaving.lean", "the_pull_on_the_leaver_is_bounded")


@theorem
def a_leaver_keeps_its_speed():
    """If R'' >= -G M / (R - A)^2 and R' > 0 with w^2 > 0 at first, then R' >= w for as long.

    Lean: `a_leaver_keeps_its_speed`, for any distance R whose R'' has this bound while A < R. Here
    w > 0 and w^2 is at most R'^2 - 2 G M / (R - A) at first. It also shows R >= R(0) + w t.
    """
    return _lean.holds_in_lean("Leaving.lean", "a_leaver_keeps_its_speed")


@theorem
def the_energy_stays_the_same():
    """The energy as `energy` counts it, pair by pair, does not change while no two collide.

    Lean: `the_energy_stays_the_same`. So the energy of the exact start may be used at any later
    time, as `fate` does.
    """
    return _lean.holds_in_lean("Leaving.lean", "the_energy_stays_the_same")


@theorem
def the_pair_stays_small():
    """The energy gives G m1 m2 / r >= K, so r <= G m1 m2 / K, while R' >= w and r < A.

    Lean: `the_pair_stays_small`, with the K of `least_speed`, if K > 0. It takes a length D, which
    is R - A at first, and assumes that the leaver is at least D from each of the pair. The first
    two steps show that.
    """
    return _lean.holds_in_lean("Leaving.lean", "the_pair_stays_small")


@theorem
def neither_can_fail_first():
    """If r <= B < A holds whenever r < A has held so far, then r < A for ever.

    Lean: `neither_can_fail_first`, for any r that changes without a jump and starts below A.
    """
    return _lean.holds_in_lean("Leaving.lean", "neither_can_fail_first")


@theorem
def only_a_collision_ends_the_motion():
    """If a motion cannot go on past a time T, the distance of some two bodies goes to 0 at T.

    Lean: `only_a_collision_ends_the_motion`. Painlevé showed this for three bodies in 1895. With
    four or more it is false. `every_start_has_a_motion` adds that each start with the bodies apart
    does have a motion, for ever or up to such a T, and `one_start_has_one_motion` that it has only
    one.
    """
    return all(
        _lean.holds_in_lean("Leaving.lean", name)
        for name in (
            "only_a_collision_ends_the_motion",
            "every_start_has_a_motion",
            "one_start_has_one_motion",
        )
    )


@theorem
def thrown_out_is_right():
    """A body for which `least_speed` finds a speed keeps it for ever, until the pair collides.

    Lean puts the steps together. `thrown_out` assumes what `least_speed` checks at time 0: r < A <
    R, R' > 0, w^2 = R'^2 - 2 G M / (R - A) > 0, K > 0, and G m1 m2 / K < A. Then at each later time
    up to which the pair has not collided, r < A, R' >= w, and R >= R(0) + w t. The leaver also
    stays over R(0) - A from both, so it cannot collide. `only_the_pair_can_end_it` shows that if
    the motion ends, the pair collides then. `thrown_out_for_ever` says all this from the start
    alone, so it takes no motion for granted.
    """
    return (
        the_pull_on_the_leaver_is_bounded()
        and a_leaver_keeps_its_speed()
        and the_energy_stays_the_same()
        and the_pair_stays_small()
        and neither_can_fail_first()
        and only_a_collision_ends_the_motion()
        and _lean.holds_in_lean("Leaving.lean", "thrown_out")
        and _lean.holds_in_lean("Leaving.lean", "only_the_pair_can_end_it")
        and _lean.holds_in_lean("Leaving.lean", "thrown_out_for_ever")
    )


@theorem
def the_size_bends_up():
    """I = sum of m x^2 obeys I'' = 2 T + 2 E (Lagrange and Jacobi).

    Lean: `the_size_bends_up`, at any moment when no two bodies are in one place. The places x, the
    energy of motion T, and the energy E are all as seen from the common centre.
    """
    return _lean.holds_in_lean("Leaving.lean", "the_size_bends_up")


@theorem
def flies_apart_is_right():
    """With E > 0 and no collision, I grows without end, so the three do not stay together.

    Lean: `the_size_outgrows_a_parabola` shows I >= I(0) + I'(0) t + E t^2 up to any time before
    which no two collide. `flies_apart` shows that I goes to infinity. It also shows that for any
    length, some two bodies are further apart than that from some time on. It may be another two at
    another time. `flies_apart_or_collides` says from the start alone that this happens, or that
    some two collide.
    """
    return (
        the_size_bends_up()
        and the_energy_stays_the_same()
        and only_a_collision_ends_the_motion()
        and _lean.holds_in_lean("Leaving.lean", "the_size_outgrows_a_parabola")
        and _lean.holds_in_lean("Leaving.lean", "flies_apart")
        and _lean.holds_in_lean("Leaving.lean", "flies_apart_or_collides")
    )
