"""`stay` is true: the three stay together for ever, and no two are ever nearer than is said.

A part of `general_theorem.chem.py`. `any_start` says `stay` with no run at all, for two kinds of
start:

1. **A mirror with spin**, and too little energy for anyone to leave. `for_ever_after.
   stays_together_is_right` shows it.
2. **A shape that never changes**: three equal sides, or three on a line at Euler's distances, with
   speeds that turn and stretch it as one. `tree_shapes_that_stay.chem.py` shows it, but for one
   step that it leaves to a textbook: that there is a motion zeta of one body in the pull
   `- k zeta / |zeta|^3`. That step is shown here, from what the general theorem rests on anyway.

**The idea.** Put three *equal* bodies at the corners of a triangle with equal sides, and let their
speeds be turned by a third of a circle from one to the next, as the places are. Their motion goes
on for as long as no two meet (`fact_the_motion_goes_on`). Turn the whole motion by a third, and
give each body the name of the next. That is a motion too, as gravity does not care about
directions or names, and it starts in the same way. A start has only one motion, so the two are the
same, and the triangle keeps its equal sides. Then the pull of the other two on a body is
`- k x / |x|^3`, with x its place and `k = G m / sqrt(3)`. So that body moves as zeta has to, and
for each k above 0 there is a mass that gives it.

**Joined by reading:**

- that the turned motion has the same start, which is how the start was chosen, and that
  `for_ever_after.a_start_has_one_motion` then says that the two are one;
- that the distances are `sqrt(3) |x|`, so that the motion goes on for as long as |x| is above 0;
- a length of 1 m for each 1 of zeta. The pull is the same for all lengths;
- the join of `tree_shapes_that_stay.the_shape_stays`, as its docstring says it;
- that the code asks the exact questions that these theorems are about.
"""

from chemlean import *

_after = use("for_ever_after")
_motion = use("fact_the_motion_goes_on")
_shapes = use("tree_shapes_that_stay")

_c, _s = unknown("cos"), unknown("sin")
_one = [unknown(f"a{way}", "m") for way in "xyz"]
_two = [unknown(f"b{way}", "m") for way in "xyz"]


def _turned(x):
    """The arrow x, turned about the third axis by the angle of `cos` and `sin`."""
    return [_c * x[0] - _s * x[1], _s * x[0] + _c * x[1], x[2]]


def _square(x):
    return sum(a**2 for a in x)


@theorem
def a_turn_keeps_every_distance():
    """|R b - R a|^2 = |b - a|^2 for a turn R, so each share (b - a) / |b - a|^3 is turned as well.

    A pull is G m times that share, so the pulls of a turned motion are the turned pulls, and a
    turned motion obeys the law. The turn is the same at all times, so it comes out of each change.
    """
    way = [b - a for a, b in zip(_one, _two, strict=True)]
    moved = [b - a for a, b in zip(_turned(_one), _turned(_two), strict=True)]
    flat, rest, all_ = unknown("flat", "m^2"), unknown("rest", "m^2"), unknown("c^2 + s^2")
    same = show(_square(moved) == (_c**2 + _s**2) * (way[0] ** 2 + way[1] ** 2) + way[2] ** 2)
    with given(all_ == 1):  # c^2 + s^2 = 1, for any angle.
        one = show(all_ * flat + rest == flat + rest)
    return same and one and all(show(a == b) for a, b in zip(moved, _turned(way), strict=True))


_n = unknown("n", above=0)  # It is 3. The prover takes the root of an unknown, and not of a number.
_three = sqrt(_n)
_x, _y = unknown("x", "m"), unknown("y", "m")


def _third(x, y):
    """The place (x, y), turned by a third of a circle."""
    return -x / 2 - _three * y / 2, _three * x / 2 - y / 2


@theorem
def three_turns_by_a_third_are_none():
    """So giving each body the name of the next fits for all three of them."""
    with given(_n == 3):
        x, y = _third(*_third(*_third(_x, _y)))
        return show(x == _x, using=[_n * _x == 3 * _x]) and show(y == _y, using=[_n * _y == 3 * _y])


@theorem
def the_other_two_are_sqrt_3_times_as_far_and_pull_to_the_centre():
    """With b, c the turned places: |b - a|^2 = |c - a|^2 = 3 |a|^2, and b + c - 2 a = - 3 a."""
    with given(_n == 3):
        b = _third(_x, _y)
        c = _third(*b)
        size = _x**2 + _y**2
        help_ = [_n * _x**2 == 3 * _x**2, _n * _y**2 == 3 * _y**2]
        help_ += [_n * _x == 3 * _x, _n * _y == 3 * _y]
        far = all(show((p - _x) ** 2 + (q - _y) ** 2 == 3 * size, using=help_) for p, q in (b, c))
        return (
            far
            and show(b[0] - _x + c[0] - _x == -3 * _x, using=help_)
            and show(b[1] - _y + c[1] - _y == -3 * _y, using=help_)
        )


@theorem
def that_is_the_pull_of_one_centre():
    """The two pulls, G m (- 3 x) / (sqrt(3) s)^3, are - k x / s^3 with k = G m / sqrt(3)."""
    size = unknown("s", "m", above=0)
    strength = unknown("G m", "m^3 s^-2", above=0)
    with given(_n == 3):
        return show(
            strength * (-3 * _x) / (_three * size) ** 3 == -(strength / _three) * _x / size**3,
            using=[_n * _x == 3 * _x],
        )


@theorem
def each_k_has_a_mass():
    """m = sqrt(3) k / G is above 0 and has G m / sqrt(3) = k."""
    pull, strength = (
        unknown("k", "m^3 s^-2", above=0),
        unknown("G", "m^3 kg^-1 s^-2", above=0),
    )
    mass = _three * pull / strength
    return show(mass > 0) and show(strength * mass / _three == pull)


@theorem
def one_body_about_a_centre_has_a_motion():
    """For k > 0 and any start but 0 there is a motion with zeta'' = - k zeta / |zeta|^3.

    It lasts for as long as |zeta| is above 0. This is `tree_shapes_that_stay.
    the_reduced_motion_exists`, which is a `sorry` there. The idea is at the top of this file.
    """
    return (
        _motion.the_motion_goes_on_while_it_stays_apart()
        and _after.a_start_has_one_motion()
        and a_turn_keeps_every_distance()
        and three_turns_by_a_third_are_none()
        and the_other_two_are_sqrt_3_times_as_far_and_pull_to_the_centre()
        and that_is_the_pull_of_one_centre()
        and each_k_has_a_mass()
    )


@theorem
def the_least_size_is_above_0():
    """(k - w) / (2 lost) > 0 for w^2 = k^2 - 2 lost h^2 and h > 0. So no two of a shape ever meet.

    It is the lower root in `the_size_stays_between_the_roots_of_its_energy`. Every distance is that
    of the start times the size, so each stays above a number that is not 0.
    """
    k, lost = unknown("k", "s^-2", above=0), unknown("lost", "s^-2", above=0)
    spin, root = unknown("h", "s^-1", above=0), unknown("w", "s^-2", above=0)
    with given(root**2 == k**2 - 2 * lost * spin**2):
        below = show(root < k, using=[(k - root) * (k + root) > 0])
        return below and show((k - root) / (2 * lost) > 0, using=[root < k])


@theorem
def a_shape_that_stays_is_right():
    """Energy below 0, with a turn: the size stays between two numbers above 0, for ever.

    These are the parts of `tree_shapes_that_stay.an_exact_start_gets_its_answer` that are about
    this answer, with `one_body_about_a_centre_has_a_motion` in place of its `sorry`. Two others
    that it names are not needed. That no other shape can stay is about starts that get no `stay`.
    That the two bounds are reached says only that they are the best ones.
    """
    return (
        _shapes.equal_sides_make_every_pull_point_to_the_centre()
        and _shapes.masses_with_eulers_ratio_make_every_pull_point_to_the_centre()
        and _shapes.a_pull_is_the_masses_and_the_way_over_the_cube_of_the_distance()
        and _shapes.a_turned_copy_is_as_many_times_as_far_across_as_its_size()
        and _shapes.a_copy_that_is_moved_by_a_turning_size_obeys_the_pull()
        and one_body_about_a_centre_has_a_motion()
        and _shapes.the_spin_stays_and_the_size_obeys_its_law()
        and _shapes.the_energy_of_the_size_stays()
        and _shapes.the_size_stays_between_the_roots_of_its_energy()
        and the_least_size_is_above_0()
        and _shapes.the_stored_energy_of_equal_sides_is_k_times_the_size()
        and _shapes.the_stored_energy_of_eulers_line_is_k_times_the_size()
        and _shapes.turning_and_stretching_make_the_motion_energy_in_proportion_to_the_size()
    )


@theorem
def stay_is_true():
    """Both kinds of start that `any_start` says `stay` of."""
    return _after.stays_together_is_right() and a_shape_that_stays_is_right()
