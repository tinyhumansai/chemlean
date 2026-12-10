"""Why "stays together" is right, and what could be shown beyond it. A part of `the_plan`.

Two equal masses m mirror each other through an axis, and a third, m3, is on the axis. q is the
arrow from the axis to one of the two, c = 2 m |q x q'| their spin, and d the distance of the third
from each. E is the energy seen from the common centre.

**What is shown.** Every start that `longest_reach` accepts stays together for ever, in any number
of directions. Lean has checked that from Newton's law and the start alone, in
`lean/Together.lean`. Two more kinds of start are shown to stay: one lively swing, found between two
speeds, and one start in four directions that has no mirror.

**What is open.** A whole region of lively swings, and any start in two or three directions with
neither a mirror nor a solved motion. Each is split into links below. The links that end in `sorry`
say what has to be shown, for which numbers, and how it could be checked.
"""

from itertools import chain as _chain
from itertools import pairwise as _pairwise

from chemlean import *

_lean = use("proofs_in_lean")
_bounds = use("proof_bounds")
_fates = use("three_body_fates")


# --- Why "stays together" is right. ---


@theorem
def a_start_has_one_motion():
    """Two motions that obey Newton's law and start alike are alike for as long as both last.

    Lean: `a_start_has_one_motion`, for any three masses and any number of directions.
    """
    return _lean.holds_in_lean("Together.lean", "a_start_has_one_motion")


@theorem
def the_mirror_stays():
    """The turn that swaps the equal two at the start does so for ever, so they keep the mirror.

    The turn leaves the axis alone and reverses all that is across it. In three directions with the
    third off the middle, or moving, that is half a turn. Turned and swapped, the motion is one from
    the same start, so it is the same motion. Lean: `the_mirror_stays`. It assumes only the four
    right angles that `longest_reach` checks at the start.
    """
    return a_start_has_one_motion() and _lean.holds_in_lean("Together.lean", "the_mirror_stays")


@theorem
def the_spin_stays():
    """c = 2 m |q x q'| stays the same, as each force on the two lies in the plane of q and axis.

    Lean: `the_spin_stays`. It speaks of c^2, worked out as the program does, from the arrow between
    the two. As c is not negative, it stays the same too.
    """
    return the_mirror_stays() and _lean.holds_in_lean("Together.lean", "the_spin_stays")


@theorem
def the_energy_stays():
    """E stays the same, for any three masses. Lean: `the_energy_stays`."""
    return _lean.holds_in_lean("Together.lean", "the_energy_stays")


@theorem
def turning_energy_has_a_floor():
    """c^2 / (4 m x^2) - G m^2 / (2 x) >= -G^2 m^5 / (4 c^2), for every x > 0 and c not 0."""
    return _lean.holds_in_lean("Together.lean", "turning_energy_has_a_floor")


@theorem
def the_third_cannot_get_away():
    """E below the floor makes d at most 2 G m m3 / (-E - G^2 m^5 / (4 c^2)).

    It also makes the equal two at least c^2 / (G m^2 (m + 4 m3)) apart, and d at least half of
    that. Lean: `Accepted.bounds`. It is about places and speeds at one moment, with the mirror.
    """
    return turning_energy_has_a_floor() and _lean.holds_in_lean("Together.lean", "Accepted.bounds")


@theorem
def nothing_collides():
    """With the mirror and some spin no two ever meet, whatever E is, and the motion never ends.

    Lean: `mirrored_bodies_move_for_ever`.
    """
    return (
        the_mirror_stays()
        and the_spin_stays()
        and the_energy_stays()
        and _lean.holds_in_lean("Together.lean", "mirrored_bodies_move_for_ever")
    )


@theorem
def the_program_and_lean_ask_the_same():
    """`longest_reach` finds 96/65 for the start of which Lean proves that its `reach` is 96/65.

    This compares one start, and shows that Lean's conditions can be met. That the conditions are
    the same for all starts has to be read, side by side: the program asks for equal masses, four
    right angles, an area that is not 0, and room under the floor. `Accepted` asks for the same. The
    program also wants the third to move along the axis, which Lean does not need. The program works
    out E with bounds, and says yes only if all of them leave room. Lean: `an_accepted_start`.
    """
    one = quantity("1")
    start = [
        _fates.body(one, [x * one for x in place], [v * one for v in velocity])
        for place, velocity in (
            ((1, 0, 0), (0, 1, 0)),
            ((-1, 0, 0), (0, -1, 0)),
            ((0, 0, 0), (0, 0, exact("1/2"))),
        )
    ]
    return agrees(_fates.longest_reach(start, one), exact("96/65") * one) and _lean.holds_in_lean(
        "Together.lean", "an_accepted_start"
    )


@theorem
def stays_together_is_right():
    """The start that `longest_reach` accepts stays within it for ever, and nothing collides.

    Lean: `stays_together_is_right`, in space of any number of directions. From such a start there
    is a motion that obeys Newton's law for ever. Every motion from it keeps the third within
    `reach` of each of the others, and the equal two within twice that of each other. Nothing is
    assumed but the law and the start, with masses and G above 0.
    """
    return (
        the_mirror_stays()
        and the_spin_stays()
        and the_energy_stays()
        and the_third_cannot_get_away()
        and nothing_collides()
        and the_program_and_lean_ask_the_same()
        and _lean.holds_in_lean("Together.lean", "stays_together_is_right")
    )


# --- Livelier motions with the mirror: what can be shown without a fence. ---


@theorem
def the_equal_two_never_part():
    """With the mirror, some spin, and E < 0, the two stay within G m (m + 4 m3) / -E for ever.

    So above the floor only the third can leave. Lean: `a_mirrored_pair_never_parts`.
    """
    return nothing_collides() and _lean.holds_in_lean(
        "Together.lean", "a_mirrored_pair_never_parts"
    )


@theorem
def a_third_at_rest_in_the_middle_stays():
    """It stays in the middle for ever, so with E < 0 and some spin all three stay together.

    This is Euler's motion. It can have 4 E c^2 above -G^2 m^5, so the floor is not the limit. Lean:
    `a_third_at_rest_in_the_middle_stays`.
    """
    return the_equal_two_never_part() and _lean.holds_in_lean(
        "Together.lean", "a_third_at_rest_in_the_middle_stays"
    )


_slow, _fast = exact("2.324"), exact("2.327")  # Speeds of the third that the swing lies between.
_from, _to = exact("1.031"), exact("1.105")  # The third comes to rest between these times.
_TUBES = 16
_FINE = 2**60


def _mirrored(masses, pace, speed):
    """A pair at 1/2 and -1/2 that moves across at `pace`, and a third thrown up from the middle."""
    one, half = quantity("1"), exact("1/2")
    places = ((half, 0, 0), (-half, 0, 0), (0, 0, 0))
    paces = ((0, exact(pace), 0), (0, -exact(pace), 0), (0, 0, exact(speed)))
    return [
        _fates.body(exact(m) * one, [x * one for x in p], [v * one for v in q])
        for m, p, q in zip(masses, places, paces, strict=True)
    ]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _moments(speed):
    """The swing at the start and after each step up to `_to`: how far apart, and how it moves.

    Each number but the time has bounds that hold the true motion.
    """
    found = []
    swing = _mirrored((1, 1, "1/10"), "1/2", speed)
    later = _fates.follow(swing, quantity("1"), 160, 96)
    for clock, bodies in _chain([(0 * quantity("1"), swing)], later):
        x, y, z = (b.place for b in bodies)
        u, v, w = (b.velocity for b in bodies)
        pairs = ((x, y), (x, z), (y, z))
        arrows = [[b - a for a, b in zip(p, q, strict=True)] for p, q in pairs]
        found.append(
            thing(
                "moment",
                clock=clock.value,
                apart=[sqrt(_dot(a, a)) for a in arrows],
                height=2 * z[2] - x[2] - y[2],
                climb=2 * w[2] - u[2] - v[2],
                parting=_dot(arrows[0], [b - a for a, b in zip(u, v, strict=True)]),
            )
        )
        if clock.value >= _to:
            return found
    raise ChemError("the swing was not followed for long enough")


def _rounded_up(x):
    return exact(-(-x.numerator * _FINE // x.denominator)) / _FINE


def _tube(speed, width):
    """What holds for every speed that is within `width` of this one: it turns back in time.

    U and V bound how far the other motion is from this one, over places and over velocities, as the
    root of the sum of m |difference|^2. They start at 0 and at `width` times the root of 1/10. In a
    step they grow as in `_grow` of `three_body_fates`: with r the least distance, and s the largest
    sum over the two others of 2 (m1 + m2) / r^3, they grow no faster than cosh and sinh of sqrt(s)
    t say. In a step an arrow changes by at most 1/16 of its length, and the two motions differ by
    at most 1/128 of it, which is checked. So r is at least 119/128 of the distance before the step.
    """
    moments = _moments(speed)
    masses = (exact(1), exact(1), exact("1/10"))
    light = (exact(1), exact(1), exact("3.163"))  # At least 1 over the root of each mass.
    off, slip = exact(0), width * exact("0.3163")
    climbs = falls = False
    for now, then in _pairwise(moments):
        time, r = then.clock - now.clock, [d.least for d in now.apart]
        cubes = [(d * 119 / 128) ** 3 for d in r]
        p, q, s = (
            2 * (masses[i] + masses[j]) / cube
            for (i, j), cube in zip(((0, 1), (0, 2), (1, 2)), cubes, strict=True)
        )
        stiff = _rounded_up(max(p + q, p + s, q + s))
        angle = stiff * time**2
        even = 1 + angle / 2 + angle**2 / 23
        odd = time * (1 + angle / 6 + angle**2 / 117)
        off, slip = (
            _rounded_up(off * even + slip * odd),
            _rounded_up(slip * even + off * stiff * odd),
        )
        gaps = (off * (light[0] + light[1]), off * (light[0] + light[2]))
        if angle * 25 > 1 or gaps[0] * 128 > r[0] or gaps[1] * 128 > min(r[1:]):
            return False
        # 2 |e3| + |e1| + |e2| is at most the root of 4 / (1/10) + 1 + 1 times U or V.
        if then.clock > _from:
            farthest = now.apart[1].most + now.apart[2].most
            if not now.height.least - farthest / 16 - exact("6.49") * off > 0:
                return False
        if _from <= then.clock <= _to:
            climbs = climbs or then.climb.least > exact("6.49") * slip
            falls = falls or then.climb.most < -exact("6.49") * slip
    return climbs and falls


def _end(speed, way):
    """Whether the two are near between the times, and at one step both signs are those of `way`."""
    moments = _moments(speed)
    pairs = list(_pairwise(moments))
    near = all(
        now.apart[0].most * 17 / 16 < exact("5/14") for now, then in pairs if then.clock > _from
    )
    return (
        near
        and moments[0].clock < _from
        and any(
            (way * m.climb).least > 0 and (way * m.parting).least > 0
            for m in moments
            if _from <= m.clock <= _to
        )
    )


@theorem
def the_third_turns_back_in_time():
    """Thrown at any speed from 2.324 to 2.327, the third comes to rest between 1.031 and 1.105.

    The masses are 1, 1 and 1/10, and G is 1. The two start at 1/2 and -1/2 on a line and move
    across it at 1/2, and the third is thrown from the middle. Motions at 16 speeds are followed,
    and around each a tube that surely holds the motions with nearly the same speed. Together they
    cover all the speeds. From 1.031 to 1.105 the third is above the two, climbs at some time, and
    falls at another.
    """
    width = (_fast - _slow) / (2 * _TUBES)
    return _bounds.the_bounds_hold() and all(
        _tube(_slow + (2 * k + 1) * width, width) for k in range(_TUBES)
    )


@theorem
def the_pair_is_nearest_too_soon_or_too_late():
    """At 2.324 the two still close in as the third begins to fall. At 2.327 they part by then.

    From 1.031 to 1.105 they are within 5/14 of each other, which is 2 c^2 / (G m^2 (m + 4 m3)).
    There the spin outdoes the pull, so once they part they go on parting.
    """
    return _bounds.the_bounds_hold() and _end(_slow, -1) and _end(_fast, 1)


@theorem
def one_lively_swing_stays():
    """For some speed from 2.324 to 2.327 the three above stay together for ever, as they repeat.

    Here c = 1/2 and E is about -0.894, above the floor of -1, so `longest_reach` finds nothing. At
    that speed the third comes to rest at the moment at which the two are nearest. Then the second
    half of a swing is the first one run backwards. The speed is given by this rule, and not by its
    digits. No fence is used, and nothing is said of the speeds next to it. Lean:
    `a_lively_swing_stays`. It assumes just what the two theorems before this one find by computing.
    """
    return (
        the_third_turns_back_in_time()
        and the_pair_is_nearest_too_soon_or_too_late()
        and _lean.holds_in_lean("Together.lean", "a_lively_swing_stays")
    )


# --- Livelier motions with the mirror: a fence around many (Theorem B of note 4). ---
#
# The start: G = 1, masses 1, 1, 1/10. The two are at 1/2 and -1/2 and move across at 11/10. The
# third is in the middle and moves up at 1/2. The section: the moments at which the two are nearest.
# With E and c known, the height h of the third and its speed h' then say all. P takes (h, h') to
# what they are the next time that the two are nearest.


@theorem
def the_start_has_energy_enough_to_part():
    """Here c = 11/10 and E = -187/1050, so 4 E c^2 is about -0.862, above -G^2 m^5 = -1.

    By the other theorems nothing collides, the motion never ends, and the two stay within 7.87 of
    each other. Only the third could leave.
    """
    start, one = _mirrored((1, 1, "1/10"), "11/10", "1/2"), quantity("1")
    total, spin = _fates.energy(start, one), exact("121/100")
    return (
        the_equal_two_never_part()
        and agrees(total, exact("-187/1050") * one)
        and (4 * spin * total).least > -1
        and _fates.longest_reach(start, one) is None
        and exact("14/10") / exact("187/1050") < exact("7.87")
    )


@theorem
def the_two_come_back_each_time():
    """P is defined, one to one, and without jumps either way, on |h| <= 1/5 and |h'| <= 13/20."""
    return the_start_has_energy_enough_to_part() and sorry(
        "from each such point with this E and c, the two are nearest again after 29 to 30 units of"
        " time, with r'' > 0 there, and |h| < 5/4 all the while; by bounds on a cover of boxes (we"
        " measured 29.06 to 29.26, and |h| up to 1.10, at 169 points of that region)"
    )


@theorem
def the_share_is_far_from_fractions():
    """w = (405 - sqrt(5)) / 1390, about 0.28976, has |k w - l| >= 1 / (6 k) for all whole k, l.

    So k turns by w never come close to a whole number of turns. A curve that turns by a share like
    this is hard to break. Lean: `the_share_is_far_from_fractions`, for k from 1 up.
    """
    return _lean.holds_in_lean("Mirror.lean", "the_share_is_far_from_fractions")


@theorem
def a_curve_nearly_closes():
    """There is a list of numbers for a closed curve K that P turns by w, up to a tiny error."""
    return the_two_come_back_each_time() and sorry(
        "20 odd Fourier coefficients of K, which meets h = 0 near h' = 0.59 and -0.59, with"
        " |P(K(a)) - K(a + w)| <= 10^-20 for all complex a within 1/8 of the real line, where a"
        " counts full turns; and bounds there on the first two derivatives of P"
    )


@theorem
def a_true_curve_is_near():
    """A closed curve that P carries to itself exactly lies within 10^-10 of K."""
    return (
        the_share_is_far_from_fractions()
        and a_curve_nearly_closes()
        and sorry(
            "a KAM theorem for maps that keep area, with explicit constants (Figueras, Haro and"
            " Luque 2017), and its one inequality for this K, with g = 1/6 and t = 1; the twist it"
            " needs was measured as 0.04 turns per unit of (h')^2, in units where E is -1"
        )
    )


@theorem
def the_start_is_inside():
    """The start, h = 0 and h' = 1/2, is inside that curve, with over 1/20 to spare."""
    return a_curve_nearly_closes() and sorry(
        "K goes round (0, 1/2) once and stays over 1/20 from it, by bounds on K over short arcs"
        " (we measured 0.068)"
    )


@theorem
def a_closed_fence_is_never_crossed():
    """If P carries a closed curve onto itself, then what starts inside it stays inside for ever.

    Lean: `a_fence_holds`, for any closed and bounded set in two or more directions. Being inside
    means that one cannot go far without crossing it. It assumes that P is one to one and without
    jumps either way on an open region that holds the curve and its inside, as
    `the_two_come_back_each_time` has to show.
    """
    return _lean.holds_in_lean("Mirror.lean", "a_fence_holds")


@theorem
def some_livelier_motions_stay_too():
    """Above that energy, a closed surface in the space of mirrored motions can fence some in.

    The start is the one above. Its section points stay inside the curve, each return takes at most
    30 units of time with |h| < 5/4, and the two stay within 7.87 of each other. So all three stay
    together, and so do all near starts with the mirror and the same E and c.

    **The hardest link** is `a_curve_nearly_closes`, as it needs tight bounds on P over complex
    points, through a whole return in which the two go from 1.0 to 6.8 apart and back. The KAM
    inequality may ask for more than they give. Then the plan fails, though the claim may be true.
    """
    return (
        the_start_has_energy_enough_to_part()
        and the_two_come_back_each_time()
        and a_true_curve_is_near()
        and the_start_is_inside()
        and a_closed_fence_is_never_crossed()
    )


# --- Motions without a mirror. ---


@theorem
def one_without_a_mirror_stays_in_four_directions():
    """Three different masses in four directions of space stay together for ever.

    G = 1 and the masses are 1, 9/10, 11/10. They start at (1,0,0,0), (-1,0,0,0), (0,0,4/3,0) with
    velocities (0,3/4,0,0), (0,-3/4,0,0), (1/10,0,0,1). As no two masses are equal, nothing mirrors.
    In four directions the spin can be of a kind that no body can carry away alone, so every pair
    has to keep some. Then too little energy to part is enough again, as in Theorem A of note 4.
    Lean: `one_start_with_no_mirror_stays`. It assumes Newton's law and that start, and
    `held_bodies_stay_together` is the same for every start that passes a test of numbers.

    It says nothing of two or three directions, where this argument must fail.
    """
    return _lean.holds_in_lean("Together.lean", "one_start_with_no_mirror_stays")


@theorem
def a_row_that_comes_back_stays():
    """Three in a row that all move straight across it, twice, stay together for ever.

    Between the two moments and after them the motion is the same, run backwards and turned. So it
    repeats, and no distance is new after twice the time between them. This holds for any masses.
    Lean: `a_row_that_comes_back_stays`. It assumes a motion that obeys Newton's law for ever.
    """
    return _lean.holds_in_lean("Together.lean", "a_row_that_comes_back_stays")


@theorem
def a_row_comes_back():
    """In a plane, with masses 1, 1/2, 1/10 and G = 1, a row at 0, 1, 3 comes back as a row.

    The first is at rest, and the others move across the row at v and w. The numbers come from an
    ordinary search, which proves nothing: v = 1.2341346, w = 1.1860205, and a row again after
    3.4400975, with the third on the other side. Distances were between 0.99 and 3.33 at both rows.
    """
    return sorry(
        "some v and w within 10^-6 of 1.2341346 and 1.1860205 give a row near the time 3.4401 in"
        " which both others move straight across; by an interval Newton step, as the two rates at"
        " which distances change there vary with v and w as [[-1.418, -0.043], [0.124, -1.758]]"
    )


@theorem
def the_row_goes_on_for_ever():
    """Nothing collides before the second row, so the motion of `a_row_comes_back` never ends."""
    return a_row_comes_back() and sorry(
        "all distances stay above 1/2 up to the second row, by bounds on the run; then they do for"
        " ever, as the motion repeats, and `a_motion_goes_on` in Together.lean gives the rest"
    )


@theorem
def some_motions_without_a_mirror_stay():
    """For one exact start in a plane with no mirror, the three stay together for ever.

    The start is the row of `a_row_comes_back`. Its masses are all different, so no turn swaps two
    of them. It does look the same when run backwards. Its two speeds are given by a rule, and not
    by their digits. The hardest link is `a_row_comes_back`: two numbers have to be hit at once, so
    the argument between two speeds that `one_lively_swing_stays` uses is not enough.
    """
    return a_row_that_comes_back_stays() and the_row_goes_on_for_ever()


@theorem
def one_start_in_fractions_stays():
    """A start in a plane that is written in fractions, with no mirror, stays together for ever.

    This asks for more than `some_motions_without_a_mirror_stay`, and the plan does not wait for it.
    """
    return sorry(
        "open, and we know no method: G = 1, masses 1, 1/1000, 1/1000, at (0,0), (1,0), (-3,0) with"
        " velocities (0,0), (0,1), (0,-577/1000). KAM theory says that most starts near it may stay"
        " if the small masses are small enough, and computing with bounds cannot tell which"
    )
