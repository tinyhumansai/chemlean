"""Question 7 of the tree, for starts whose shape stays the same: is there a size they never pass?

A part of `for_ever.chem.py`, for the open leaves of `for_ever_cases`. Here the start is one of
two shapes that gravity does not bend: an equilateral triangle (Lagrange), or three on a line at
the distances that Euler's equation asks for. If the speeds turn and stretch that shape as one,
the shape stays for ever, and each body moves as one of two bodies does. For these starts the
question has an exact answer, yes or no, and a function below works it out.

```text
7. Is there a size that they never get past?                    (asked for these shapes only)
   7a. Is it a triangle with three equal sides, or three on a    yes or no, exact:
       line with Euler's ratio, and do the speeds turn and       `the_shape`
       stretch the places as one?
       no:  not this branch. A shape that stays has to be one of these two (Euler 1767,
            Lagrange 1772), so "no" here means that the shape does not stay.   sorry, named
       yes: the size s (1 at the start) obeys s'' = h^2 / s^3 - k / s^2 and nothing else
   7b. Is e = (a^2 + h^2) / 2 - k below 0?     a = how fast s grows at the start, h = the turning
                                               (in turns of one radian), k = the pull per length
                                               (all exact, and e is signed by squares)
       yes: 7c. Is the turning h above 0?
            yes: they stay together for ever, never meet, and s keeps between two exact
                 numbers: the two roots of 2 e s^2 + 2 k s - h^2.          shown
                 (that both are reached: Kepler's ellipse)                 sorry, named
            no:  all three meet at one point after a finite time           shown (question 5: yes)
       no:  7d. Is e = 0 or above?  (they pass any size: question 7 is no)
            h above 0: they leave together. With e above 0 that is question 1, and with e = 0 the
                 speed goes to 0 as they go: they leave with no speed to spare, so question 8 is
                 yes, and exactly so.                                       shown
            h = 0:  a above 0: as for h above 0.  a below 0: all three meet. shown
```

**What is shown, from the gravity of the library, for all masses.**

1. The pulls point to the centre and are in proportion to the places. For three equal sides
   (`equal_sides_make_every_pull_point_to_the_centre`), and for Euler's line when the masses
   obey his equation, which is linear in them (`masses_with_eulers_ratio_...`).
2. The shape is kept: a turned and stretched copy that obeys the same law is built, and a start
   has one motion (`for_ever_after.a_start_has_one_motion`). The theorems here do not call that
   one, because it takes minutes to check. The join is in `the_shape_stays`.
3. The size s: spin and energy stay (`change`), `lasts` keeps both, the two roots bound s, and
   without spin s reaches 0.

**What a reader has to check**, as the machine does not (`chemlean --evidence` lists the rest):

- *Names.* Each theorem names its numbers as the next one does. The joins are written in the
  docstring of `the_shape_stays` and of `an_exact_start_gets_its_answer`.
- *Moments.* `throughout=[s > 0]` is assumed, and means "up to a collision". It is the same
  assumption as in `for_ever_after`, where a collision is the only end of a motion.
- *Open.* `the_reduced_motion_exists`, `only_these_two_shapes_can_stay`, and
  `the_roots_are_reached`. The first is Picard and Lindelof, as in
  `for_ever_after.a_motion_goes_on_from_each_state`, which this file does not use either.
- *Exactness.* The functions use squares, never a float, so a sign is never in doubt. The two
  extremes are numbers with a bound on the error, as they involve square roots.
"""

from chemlean import *

_raw = use("interacting_bodies")

_PAIRS = ((0, 1), (0, 2), (1, 2))

# --- Functions: an exact answer for an exact start. ---


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _minus(one, other):
    return [a - b for a, b in zip(one, other, strict=True)]


def _across(one, other):
    """The cross product of two arrows with three parts each."""
    (a, b, c), (x, y, z) = one, other
    return [b * z - c * y, c * x - a * z, a * y - b * x]


def _vanishes(parts):
    return all(x == 0 * x for x in parts)


def _about_the_centre(bodies):
    """The places and the velocities of the bodies, seen from their common centre, and the mass."""
    every = sum(b.mass for b in bodies)
    place = [sum(b.mass * b.place[k] for b in bodies) / every for k in range(3)]
    speed = [sum(b.mass * b.velocity[k] for b in bodies) / every for k in range(3)]
    return (
        [_minus(b.place, place) for b in bodies],
        [_minus(b.velocity, speed) for b in bodies],
        every,
    )


def _between(places):
    """The three indices, as (an end, the middle one, the other end) for places on a line."""
    for k in range(3):
        a, b = (i for i in range(3) if i != k)
        if _dot(_minus(places[a], places[k]), _minus(places[b], places[k])) < 0 * _dot(
            places[0], places[0]
        ):
            return a, k, b
    raise ChemError("three different places on a line have one in the middle")


def euler_weights(ratio):
    """What multiplies m1, m2, and m3 in Euler's equation, for the ratio s / r of the two gaps.

    The equation is `one m1 + two m2 = three m3`, with the first body at one end, and s / r the
    gap to the other end over the gap from the first. With `ratio` times that denominator on both
    sides it is the equation of fifth degree
    (m1 + m2) x^5 + (3 m1 + 2 m2) x^4 + (3 m1 + m2) x^3 - (m2 + 3 m3) x^2 - (2 m2 + 3 m3) x
    - (m2 + m3) = 0. `three` is above 0, so m3 is found from m1, m2 and the ratio, and a rational
    ratio is enough.
    """
    one = 1 + ratio - 1 / (1 + ratio) ** 2
    two = ratio - 1 / ratio**2
    three = 1 / ratio**2 + 1 / ratio - ratio / (1 + ratio) ** 2
    return one, two, three


def third_mass(ratio, first, middle):
    """The mass of the last body of Euler's line, for the first two masses and the ratio s / r."""
    one, two, three = euler_weights(ratio)
    last = (one * first + two * middle) / three
    if not last > 0 * first:
        raise ChemError(
            f"a ratio of {ratio} needs a mass below 0 at the end for these two masses: "
            "give the middle body less mass, or a ratio of 1 or more"
        )
    return last


def the_shape(bodies, strength):
    """The shape that three bodies keep, or `None`: `kind`, `kappa_squared`, `alpha`, `spin_squared`.

    The bodies have a mass, a place, and a velocity with three parts, all exact. The answer is
    `None` unless the places are an equilateral triangle, or on a line with Euler's ratio, and the
    velocities seen from the centre are v = alpha x + w x x, with the arrow w across the places.
    Then the pull on each is -k x (`kappa_squared` is k^2), and the size s of the shape, which is
    1 at the start, obeys s'' = h^2 / s^3 - k / s^2, s' = alpha at the start, h^2 = |w|^2.

    Nothing here is inexact: k is a root, so only its square is worked out.
    """
    if len(bodies) != 3 or any(len(b.place) != 3 or len(b.velocity) != 3 for b in bodies):
        raise ChemError("this is for three bodies, each with a place and a velocity of 3 parts")
    places, speeds, every = _about_the_centre(bodies)
    squares = [_dot(_minus(places[i], places[j]), _minus(places[i], places[j])) for i, j in _PAIRS]
    if any(square == 0 * square for square in squares):
        raise ChemError(
            "two of the bodies are at one place, so the pull between them is not defined"
        )
    masses = [b.mass for b in bodies]
    if squares[0] == squares[1] == squares[2]:
        kind, kappa_squared = "equilateral", strength**2 * every**2 / squares[0] ** 3
    else:
        along, wide = _minus(places[1], places[0]), _minus(places[2], places[0])
        if _dot(along, along) * _dot(wide, wide) != _dot(along, wide) ** 2:
            return None
        end, middle, other = _between(places)
        near, far = _minus(places[middle], places[end]), _minus(places[other], places[middle])
        ratio = _dot(near, far) / _dot(near, near)
        one, two, three = euler_weights(ratio)
        if one * masses[end] + two * masses[middle] - three * masses[other] != 0 * masses[end]:
            return None
        # The pull on the first end is G (m2 / r^2 + m3 / (r + s)^2), and k r = pull 1 less pull 2.
        weight = masses[end] + masses[middle] - masses[other] / ratio**2
        weight += masses[other] / (1 + ratio) ** 2
        kind, kappa_squared = "on a line", strength**2 * weight**2 / _dot(near, near) ** 3
    here = next(i for i in range(3) if not _vanishes(places[i]))
    x, v = places[here], speeds[here]
    size = _dot(x, x)
    alpha, turn = _dot(x, v) / size, [c / size for c in _across(x, v)]
    for place, speed in zip(places, speeds, strict=True):
        moved = [alpha * a + b for a, b in zip(place, _across(turn, place), strict=True)]
        if not _vanishes(_minus(speed, moved)) or not _vanishes([_dot(turn, place)]):
            return None
    return thing(
        "shape",
        kind=kind,
        kappa_squared=kappa_squared,
        alpha=alpha,
        spin_squared=_dot(turn, turn),
        shortest=min(squares),
        longest=max(squares),
    )


def what_happens(bodies, strength):
    """What becomes of three bodies whose shape stays, or `None` if it is not such a start.

    The answer has `verdict`, `stays_within_a_size` (question 7), and `all_meet` (question 5). With
    `verdict` "stay together for ever" it has the `greatest` and `least` distance of any two
    bodies, as numbers with a bound on the error. The energy is E = I e with I above 0, so e and E
    have one sign, and e is told from 0 by comparing squares: (a^2 + h^2) / 2 and k are both
    at least 0.
    """
    shape = the_shape(bodies, strength)
    if shape is None:
        return None
    half = (shape.alpha**2 + shape.spin_squared) / 2
    below = half**2 < shape.kappa_squared
    level = half**2 == shape.kappa_squared
    turning = shape.spin_squared != 0 * shape.spin_squared
    outward = shape.alpha > 0 * shape.alpha
    if not turning and not (outward and not below):
        verdict = "all three meet at one point"
    elif below:
        verdict = "stay together for ever"
    elif level:
        verdict = "leave together, with no speed to spare"
    else:
        verdict = "fly apart together, with speed to spare"
    together = verdict == "stay together for ever"
    answer = {
        "kind": shape.kind,
        "verdict": verdict,
        "energy_below_zero": below,
        "energy_zero": level,
        "stays_within_a_size": together,
        "all_meet": verdict == "all three meet at one point",
    }
    if together:
        pull = sqrt(shape.kappa_squared)
        lost = pull - half
        reach = pull**2 - 2 * shape.spin_squared * lost
        most = (pull + sqrt(reach)) / (2 * lost)
        least = shape.spin_squared / (2 * lost * most)
        answer["greatest"] = most * sqrt(shape.longest)
        answer["least"] = least * sqrt(shape.shortest)
    return thing("answer", **answer)


_kg, _m, _s = quantity("1 kg"), quantity("1 m"), quantity("1 s")
_G = quantity("1 m^3 kg^-1 s^-2")  # Strong enough for small things to circle in seconds.


def a_start_that_turns_and_stretches(masses, places, alpha, turn, drift=(0, 0, 0)):
    """Bodies whose velocities are alpha x + turn x x, seen from the centre, plus a drift.

    `masses` are in kg, `places` in m, `alpha` and the arrow `turn` per s, the drift in m/s.
    """
    every = sum(exact(m) for m in masses)
    centre = [
        sum(exact(m) * exact(p[k]) for m, p in zip(masses, places, strict=True)) / every
        for k in range(3)
    ]
    bodies = []
    for mass_, place in zip(masses, places, strict=True):
        x = [exact(a) - c for a, c in zip(place, centre, strict=True)]
        way = _across([exact(w) for w in turn], x)
        v = [exact(alpha) * a + b + exact(d) for a, b, d in zip(x, way, drift, strict=True)]
        bodies.append(
            _raw.body(exact(mass_) * _kg, [exact(a) * _m for a in place], [q * _m / _s for q in v])
        )
    return bodies


def _triangle(alpha, turn, drift=(0, 0, 0)):
    """Masses 1, 2, 3 at the three corners of the unit cube that touch the origin's neighbours."""
    places = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    return a_start_that_turns_and_stretches([1, 2, 3], places, alpha, turn, drift)


def _line(alpha, turn, masses=(1, 1, 1), ratio=1, drift=(0, 0, 0)):
    """Three on the x axis, with gaps 1 and `ratio`."""
    places = [(0, 0, 0), (1, 0, 0), (1 + exact(ratio), 0, 0)]
    return a_start_that_turns_and_stretches(masses, places, alpha, turn, drift)


# --- The pulls point to the centre, for all masses. ---

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_masses = (_m1, _m2, _m3)
_all = _m1 + _m2 + _m3
_rest = [quantity("0 m/s")] * 3


@theorem
def a_pull_is_the_masses_and_the_way_over_the_cube_of_the_distance():
    """The pull of the library on a from b is G ma mb w / d^3, with w the way from a to b.

    d is the length of w. The two theorems after this one start from that, with a name D for each
    d, so that no root is left in them. D is the distance between the two, wherever they are.
    """
    ma, mb = unknown("ma", "kg", above=0), unknown("mb", "kg", above=0)
    here = [unknown(f"a{way}", "m") for way in "xyz"]
    way = [unknown(f"w{way}", "m") for way in "xyz"]
    one = _raw.body(ma, here, _rest)
    other = _raw.body(mb, [p + q for p, q in zip(here, way, strict=True)], _rest)
    far = sqrt(sum(x**2 for x in way))
    with given(far > 0):
        pull = _raw.gravity(_strength)(one, other)
        return all(
            show(f == _strength * ma * mb * w / far**3) for f, w in zip(pull, way, strict=True)
        )


@theorem
def equal_sides_make_every_pull_point_to_the_centre():
    """With all three sides l, the pull on each is -(G M / l^3) times its place from the centre.

    Each pull is the sum of G mj (xj - xi) / l^3 from the theorem above, with D = l for all three.
    So a triangle with three equal sides is a central shape, for any three masses. The sides
    being equal is what puts l for each D, and it is for the reader to take it from the start.
    """
    places = [[unknown(f"x{i}{way}", "m") for way in "xyz"] for i in (1, 2, 3)]
    side = unknown("l", "m", above=0)
    centre = [sum(m * x[k] for m, x in zip(_masses, places, strict=True)) / _all for k in range(3)]
    steps = []
    for i in range(3):
        for k in range(3):
            pull = sum(_masses[j] * (places[j][k] - places[i][k]) for j in range(3) if j != i)
            steps.append(
                show(
                    _strength * pull / side**3
                    == -(_strength * _all / side**3) * (places[i][k] - centre[k])
                )
            )
    return all(steps)


@theorem
def masses_with_eulers_ratio_make_every_pull_point_to_the_centre():
    """On a line with gaps r and s = x r, the same, if m3 is what `euler_weights` asks for.

    The pulls are those of the theorem above with D = r, s, and r + s. The last mass is
    (one m1 + two m2) / three, and `three` is above 0, so every mass that obeys Euler's equation
    is of this form. Then the pull on each is -k (place less centre), k = (pull 1 less pull 2) / r.
    """
    gap, first, ratio = unknown("r", "m", above=0), unknown("x1", "m"), unknown("x", above=0)
    one = 1 + ratio - 1 / (1 + ratio) ** 2
    two = ratio - 1 / ratio**2
    three = 1 / ratio**2 + 1 / ratio - ratio / (1 + ratio) ** 2
    last = (one * _m1 + two * _m2) / three
    wide = ratio * gap
    pull_1 = _strength * (_m2 / gap**2 + last / (gap + wide) ** 2)
    pull_2 = _strength * (last / wide**2 - _m1 / gap**2)
    pull_3 = -_strength * (_m1 / (gap + wide) ** 2 + _m2 / wide**2)
    k = (pull_1 - pull_2) / gap
    places = [first, first + gap, first + gap + wide]
    centre = (_m1 * places[0] + _m2 * places[1] + last * places[2]) / (_m1 + _m2 + last)
    return all(
        show(pull == -k * (x - centre))
        for pull, x in zip((pull_1, pull_2, pull_3), places, strict=True)
    )


@theorem
def every_ratio_has_masses_and_one_of_two_equal_masses_is_the_middle():
    """The weights are above 0 (so m3 is found), and for a ratio of 1 the ends have equal mass.

    For a ratio at least 1, `two` is at least 0, so any m1 and m2 give a mass m3 above 0. For
    a ratio below 1 the middle mass has to be small enough that `third_mass` is above 0.
    """
    ratio = unknown("x", above=0)
    one = 1 + ratio - 1 / (1 + ratio) ** 2
    three = 1 / ratio**2 + 1 / ratio - ratio / (1 + ratio) ** 2
    two = ratio - 1 / ratio**2
    with given(ratio >= 1):
        large = show(two >= 0)
    return (
        show(one > 0)
        and show(three > 0)
        and large
        and show(euler_weights(exact(1))[0] == euler_weights(exact(1))[2])
        and show(euler_weights(exact(1))[1] == 0)
    )


# --- The shape is kept. ---


@theorem
def a_turned_copy_is_as_many_times_as_far_across_as_its_size():
    """Turning and scaling a way by zeta = p + i q gives |zeta| times its length.

    So the pull between two bodies at zeta u_a and zeta u_b is that at u_a and u_b, turned by zeta
    and divided by |zeta|^3 (the first theorem, with d = |zeta| D). Adding over the others, the
    pull on a body at zeta u is zeta times the pull at u, over |zeta|^3.
    """
    p, q, x, y = (unknown(name) for name in "pqxy")
    here = sqrt((p * x - q * y) ** 2 + (p * y + q * x) ** 2)
    return show(here == sqrt(p**2 + q**2) * sqrt(x**2 + y**2))


@theorem
def a_copy_that_is_moved_by_a_turning_size_obeys_the_pull():
    """If zeta'' = -k zeta / |zeta|^3, then the body at zeta u has z'' = zeta (-k u) / |zeta|^3.

    -k u is the pull at the shape (the theorems above), so the right side is the pull of the
    library on the body at zeta u, by the theorem before. This is for the x part of one body.
    The y part, and the other bodies, differ in names only. The places are in the plane of the
    shape, with its first two axes along it, which is no loss as gravity does not care about axes.
    """
    p, q = unknown("p"), unknown("q")
    big_p, big_q = unknown("P", "s^-1"), unknown("Q", "s^-1")
    k = unknown("k", "s^-2", above=0)
    a, b = unknown("a", "m"), unknown("b", "m")
    n = sqrt(p**2 + q**2)
    with given(n > 0):
        rates = [(p, big_p), (q, big_q), (big_p, -k * p / n**3), (big_q, -k * q / n**3)]
        x_part = p * a - q * b
        pull_x = (p * (-k * a) - q * (-k * b)) / n**3
        pull_y = (q * (-k * a) + p * (-k * b)) / n**3
        y_part = p * b + q * a
        return show(change(change(x_part, rates), rates) == pull_x) and show(
            change(change(y_part, rates), rates) == pull_y
        )


@theorem
def the_reduced_motion_exists():
    """The motion zeta of one body in the pull -k zeta / |zeta|^3 exists, for as long as |zeta| > 0.

    With zeta = 1 and zeta' = alpha + i h at the start. It is a smooth law away from 0.
    """
    return sorry(
        "for k > 0 and any start zeta(0) = 1, zeta'(0) = alpha + i h there is a motion of the "
        "plane with zeta'' = -k zeta / |zeta|^3, for as long as |zeta| stays above 0 (Picard and "
        "Lindelof, Teschl 2012, theorem 2.2); the prover has no words for 'there is a motion'"
    )


@theorem
def only_these_two_shapes_can_stay():
    """If the shape of three bodies stays for a time, it is equilateral or Euler's line.

    The pulls of a shape that stays are zeta'' times the places, and the turn part is 0, as the
    spin about the centre stays. That makes the shape central.
    """
    return sorry(
        "a central configuration of three bodies is an equilateral triangle or three on a line "
        "(Lagrange 1772 for the triangle, Euler 1767 for the line, and no others)"
    )


@theorem
def the_shape_stays():
    """A start that is a shape and turns and stretches as one keeps its shape, while no two meet.

    Join, by hand: let the body i be at z_i(t) = zeta(t) u_i, with u_i the places at the start
    and zeta from `the_reduced_motion_exists`. Then this obeys the law of gravity: the first
    theorem here gives each pull, and `a_copy_that_is_moved_by_a_turning_size_obeys_the_pull`
    says z'' = pull, with -k u_i the pull at the shape, from the two theorems on pulls. Its start
    is the start, as zeta'(0) u_i = (alpha + i h) u_i is v_i. By `for_ever_after.a_start_has_one_motion`
    the true motion is this one for as long as both last, and by
    `for_ever_after.only_a_collision_can_end_the_motion` the true one lasts while |zeta| is
    above 0. This file does not call those two, and so does not rest on their open step; the
    results here rest on it, as every statement of a motion for ever does.
    """
    return (
        a_pull_is_the_masses_and_the_way_over_the_cube_of_the_distance()
        and a_turned_copy_is_as_many_times_as_far_across_as_its_size()
        and a_copy_that_is_moved_by_a_turning_size_obeys_the_pull()
        and the_reduced_motion_exists()
    )


# --- The size s = |zeta|. ---

_big, _speed = unknown("s"), unknown("v", "s^-1")
_turn, _pull = unknown("h", "s^-1", above=0), unknown("k", "s^-2", above=0)
_lost = unknown("-e", "s^-2", above=0)


def _bend(size_, pull):
    """s'' = h^2 / s^3 - k / s^2."""
    return _turn**2 / size_**3 - pull / size_**2


@theorem
def the_spin_stays_and_the_size_obeys_its_law():
    """With h = p Q - q P, h stays, and n = |zeta| has n' = v and v' = h^2 / n^3 - k / n^2."""
    p, q = unknown("p"), unknown("q")
    big_p, big_q = unknown("P", "s^-1"), unknown("Q", "s^-1")
    k = unknown("k", "s^-2", above=0)
    n = sqrt(p**2 + q**2)
    with given(n > 0):
        rates = [(p, big_p), (q, big_q), (big_p, -k * p / n**3), (big_q, -k * q / n**3)]
        spin = p * big_q - q * big_p
        speed = (p * big_p + q * big_q) / n
        energy = (big_p**2 + big_q**2) / 2 - k / n
        return (
            show(change(spin, rates) == 0)
            and show(change(energy, rates) == 0)
            and show(change(n, rates) == speed)
            and show(change(speed, rates) == spin**2 / n**3 - k / n**2)
        )


@theorem
def the_energy_of_the_size_stays():
    """e = v^2 / 2 + h^2 / (2 s^2) - k / s stays. The start has e0, and `lasts` keeps it there.

    Here e0 = -`lost` is below 0. `throughout` says s > 0: no collision yet.
    """
    with given(_big > 0):
        energy = _speed**2 / 2 + _turn**2 / (2 * _big**2) - _pull / _big
        return lasts(
            [(_big, _speed), (_speed, _bend(_big, _pull))],
            always=[],
            never_falls=[energy + _lost >= 0, -_lost - energy >= 0],
            throughout=[_big > 0],
            example=[
                _big == 1,
                _speed == quantity("1 s^-1"),
                _turn == quantity("1 s^-1"),
                _pull == quantity("1.75 s^-2"),
                _lost == quantity("0.75 s^-2"),
            ],
        )


@theorem
def the_size_stays_between_the_roots_of_its_energy():
    """If s^2 v^2 + h^2 - 2 k s + 2 `lost` s^2 = 0, then (k - w) / (2 lost) <= s <= (k + w) / (2 lost).

    w^2 = k^2 - 2 lost h^2. The equation is e = -lost, times 2 s^2. The roots are those of
    2 e s^2 + 2 k s - h^2, and w is real: the radicand is at least (2 lost s - k)^2 less ... 0.
    """
    reach = unknown("w", "s^-2", above=0)
    with given(
        _big**2 * _speed**2 + _turn**2 - 2 * _pull * _big + 2 * _lost * _big**2 == 0,
        _big > 0,
        reach**2 == _pull**2 - 2 * _lost * _turn**2,
        example=[
            _big == 1,
            _speed == quantity("1 s^-1"),
            _turn == quantity("1 s^-1"),
            _pull == quantity("1.75 s^-2"),
            _lost == quantity("0.75 s^-2"),
            reach == quantity("1.25 s^-2"),
        ],
    ):
        room = show(2 * _lost * _big**2 - 2 * _pull * _big + _turn**2 <= 0, using=[_big * _speed])
        around = 2 * _lost * _big - _pull
        both = show(
            around**2 <= reach**2,
            using=[room, _lost * (2 * _lost * _big**2 - 2 * _pull * _big + _turn**2)],
        )
        return show(around <= reach, using=[both]) and show(-reach <= around, using=[both])


@theorem
def the_roots_are_reached():
    """Both roots are reached, in turn, again and again: the size has this greatest and least value.

    It is the ellipse of Kepler, with the sun at the centre, and s oscillates between the roots.
    """
    return sorry(
        "if k > 0, h > 0 and e < 0, the size reaches each root of 2 e s^2 + 2 k s - h^2 in some "
        "finite time, and the time to go from one to the other is the same each way (Kepler's "
        "first law, ellipses; Newton, Principia, 1687, book 1, proposition 11)"
    )


@theorem
def with_no_spin_and_energy_below_zero_the_size_bends_in_by_a_fixed_amount():
    """For h = 0, s^2 v^2 = 2 k s - 2 lost s^2, so s <= k / lost, and s'' = -k / s^2 <= -lost^2 / k."""
    with given(_big > 0, _big**2 * _speed**2 - 2 * _pull * _big + 2 * _lost * _big**2 == 0):
        near = show(_big * _lost <= _pull, using=[_big * _speed])
        return show(_pull / _big**2 >= _lost**2 / _pull, using=[near])


@theorem
def what_bends_in_for_ever_reaches_zero():
    """If s'' <= -c for ever, with c > 0, then s <= s0 + s0' t - c t^2 / 2."""
    clock, size_, rate, bend = unknown("t"), unknown("D"), unknown("D'"), unknown("D''")
    first, pace, least = unknown("D0"), unknown("D0'"), unknown("c", above=0)
    return lasts(
        [(clock, 1), (size_, rate), (rate, bend)],
        always=[clock > -1],
        never_falls=[
            clock >= 0,
            pace - least * clock - rate >= 0,
            first + pace * clock - least * clock**2 / 2 - size_ >= 0,
        ],
        throughout=[bend <= -least],
    )


@theorem
def that_bound_goes_below_zero():
    """At any time t above 1 with c t / 2 > s0 + |s0'|."""
    clock, first, pace = unknown("t"), unknown("s0", above=0), unknown("s0'")
    least, speed = unknown("c", above=0), unknown("|s0'|")
    with given(pace <= speed, speed >= 0, clock > 1, least * clock / 2 > first + speed):
        return show(
            first + pace * clock - least * clock**2 / 2 < 0,
            using=[
                pace * clock <= speed * clock,
                first * clock > first,
                clock * (least * clock / 2 - first - speed) > 0,
            ],
        )


@theorem
def falling_in_with_no_spin_goes_on_until_the_size_is_0():
    """With h = 0 and a start that falls in (v0 = a < 0), s <= 1 and s'' <= -k, for any energy.

    So s reaches 0 in finite time, by the two theorems above with c = k: all three meet at once,
    at the centre, and a collision ends the motion. With e below 0 it needs no direction of start:
    s <= k / lost bends it in by lost^2 / k.
    """
    drop = unknown("a", "s^-1")
    with given(_big > 0, drop < 0):
        return lasts(
            [(_big, _speed), (_speed, -_pull / _big**2)],
            always=[],
            never_falls=[drop - _speed >= 0, 1 - _big >= 0],
            throughout=[_big > 0],
            example=[
                _big == 1,
                _speed == quantity("-1 s^-1"),
                drop == quantity("-1 s^-1"),
                _pull == quantity("1 s^-2"),
            ],
        )


@theorem
def with_no_spin_they_all_meet():
    """Question 5 is yes for these starts when h = 0 and (e < 0, or the start falls in).

    Join: s <= 1, or s <= k / lost, gives s'' <= -c with c = k or lost^2 / k, in the theorems
    above, and `what_bends_in_for_ever_reaches_zero` with `that_bound_goes_below_zero` takes s
    below 0, which cannot be, so s meets 0 first. All distances are s times those at the start.
    """
    return (
        with_no_spin_and_energy_below_zero_the_size_bends_in_by_a_fixed_amount()
        and falling_in_with_no_spin_goes_on_until_the_size_is_0()
        and what_bends_in_for_ever_reaches_zero()
        and that_bound_goes_below_zero()
    )


# --- With e at 0 or above, no size holds them. ---


@theorem
def the_square_of_the_size_bends_up_by_four_e_and_two_k_over_s():
    """S = s^2 has S'' = 4 e + 2 k / s, with e = v^2 / 2 + h^2 / (2 s^2) - k / s."""
    with given(_big > 0):
        energy = _speed**2 / 2 + _turn**2 / (2 * _big**2) - _pull / _big
        rates = [(_big, _speed), (_speed, _bend(_big, _pull))]
        return show(change(change(_big**2, rates), rates) == 4 * energy + 2 * _pull / _big)


@theorem
def a_size_that_bends_up_passes_its_bound():
    """If s <= B, e >= 0, then S'' >= 2 `least` with least = k / B, and S >= S0 + S0' t + least t^2."""
    clock, size_, rate, bend = unknown("t"), unknown("S"), unknown("S'"), unknown("S''")
    first, pace, least = unknown("S0"), unknown("S0'"), unknown("least", above=0)
    return lasts(
        [(clock, 1), (size_, rate), (rate, bend)],
        always=[clock > -1],
        never_falls=[
            clock >= 0,
            rate - 2 * least * clock >= pace,
            size_ - pace * clock - least * clock**2 >= first,
        ],
        throughout=[bend >= 2 * least],
    )


@theorem
def that_takes_it_past_any_bound():
    """At some time the lower bound is above B^2, so s does not stay below B."""
    clock, first, pace = unknown("t"), unknown("S0"), unknown("S0'")
    least, bound, speed = unknown("least", above=0), unknown("B", above=0), unknown("|S0'|")
    with given(first >= 0, pace >= -speed, speed >= 0, clock > 1, least * clock > speed + bound**2):
        return show(
            first + pace * clock + least * clock**2 > bound**2,
            using=[
                pace * clock >= -speed * clock,
                clock * (least * clock - speed - bound**2) > 0,
                bound**2 * clock > bound**2,
            ],
        )


@theorem
def with_the_energy_at_0_or_above_the_spin_keeps_them_apart():
    """If e >= 0 and h > 0, then s > f for any f > 0 with 2 e f^2 + 2 k f < h^2, so no collision.

    From s^2 v^2 = 2 e s^2 + 2 k s - h^2 at least 0. The left side grows with s.
    """
    most, least = unknown("e", "s^-2", above=0), unknown("f", above=0)
    with given(
        _big > 0,
        2 * most * least**2 + 2 * _pull * least < _turn**2,
        2 * most * _big**2 + 2 * _pull * _big - _turn**2 >= 0,
    ):
        return show(_big > least)


@theorem
def with_no_energy_the_speed_is_the_escape_speed():
    """With e = 0 the speed |zeta'| of the whole motion has |zeta'|^2 = 2 k / s, which goes to 0.

    So when s grows without end, each body slows to 0: it leaves with no speed to spare.
    """
    p, q = unknown("p"), unknown("q")
    big_p, big_q = unknown("P", "s^-1"), unknown("Q", "s^-1")
    n = sqrt(p**2 + q**2)
    with given(n > 0):
        with given((big_p**2 + big_q**2) / 2 - _pull / n == 0):
            return show(big_p**2 + big_q**2 == 2 * _pull / n)


@theorem
def with_the_energy_at_0_or_above_they_stay_within_no_size():
    """e >= 0: s stays within no size B, and for h > 0 nothing collides, so they leave together.

    Join: `the_square_of_the_size_bends_up_by_four_e_and_two_k_over_s` gives S'' >= 2 k / B > 0 as
    long as s <= B. The next two theorems then make s exceed B at a finite time, so s passes any B.
    S = s^2 is convex and not bounded, so it goes to infinity and s with it, and it stays
    above any size from some time on. With h > 0, `with_the_energy_at_0_or_above_the_spin_keeps_
    them_apart` keeps every distance above f times that at the start, so nothing collides. For
    e = 0 `with_no_energy_the_speed_is_the_escape_speed` gives the speed. That is question 8, yes.
    """
    return (
        the_square_of_the_size_bends_up_by_four_e_and_two_k_over_s()
        and a_size_that_bends_up_passes_its_bound()
        and that_takes_it_past_any_bound()
        and with_the_energy_at_0_or_above_the_spin_keeps_them_apart()
        and with_no_energy_the_speed_is_the_escape_speed()
    )


# --- The energy of the start is e times the size. ---


@theorem
def the_stored_energy_of_equal_sides_is_k_times_the_size():
    """U = G (m1 m2 + m1 m3 + m2 m3) / l is k I, with k = G M / l^3 and I = sum of mi mj l^2 / M."""
    side = unknown("l", "m", above=0)
    pairs = _m1 * _m2 + _m1 * _m3 + _m2 * _m3
    return show(_strength * pairs / side == _strength * _all / side**3 * (pairs * side**2 / _all))


@theorem
def the_stored_energy_of_eulers_line_is_k_times_the_size():
    """The same for gaps r and s = x r, with I = (m1 m2 r^2 + m2 m3 s^2 + m1 m3 (r + s)^2) / M."""
    gap, ratio = unknown("r", "m", above=0), unknown("x", above=0)
    one = 1 + ratio - 1 / (1 + ratio) ** 2
    two = ratio - 1 / ratio**2
    three = 1 / ratio**2 + 1 / ratio - ratio / (1 + ratio) ** 2
    last = (one * _m1 + two * _m2) / three
    wide = ratio * gap
    every = _m1 + _m2 + last
    stored = _strength * (_m1 * _m2 / gap + _m2 * last / wide + _m1 * last / (gap + wide))
    size_ = (_m1 * _m2 * gap**2 + _m2 * last * wide**2 + _m1 * last * (gap + wide) ** 2) / every
    k = _strength * (_m1 + _m2 - last / ratio**2 + last / (1 + ratio) ** 2) / gap**3
    return show(stored == k * size_)


@theorem
def turning_and_stretching_make_the_motion_energy_in_proportion_to_the_size():
    """|alpha x + w x x|^2 = (alpha^2 + |w|^2) |x|^2 - (w.x)^2, and w.x = 0 for the shapes.

    `the_shape` tests w.x = 0 for each place. So T = (alpha^2 + h^2) I / 2, E = T - U = I e, with
    e = (alpha^2 + h^2) / 2 - k, as the theorem before gives U = k I. I > 0, so E and e have one sign.
    """
    x = [unknown(f"x{way}", "m") for way in "xyz"]
    w = [unknown(f"w{way}", "s^-1") for way in "xyz"]
    alpha = unknown("alpha", "s^-1")
    moved = [alpha * a + b for a, b in zip(x, _across(w, x), strict=True)]
    return show(_dot(moved, moved) == (alpha**2 + _dot(w, w)) * _dot(x, x) - _dot(w, x) ** 2)


# --- Exact answers for exact starts. ---


@theorem
def an_exact_euler_start_exists_for_each_rational_ratio():
    """Start from the ratio 2 and masses 1 and 1: the last is 167/19, and the shape passes."""
    last = third_mass(exact(2), 1 * _kg, 1 * _kg)
    line = _line(0, (0, 0, "1/2"), (1, 1, exact("167/19")), 2)
    shape = the_shape(line, _G)
    return (
        last == exact("167/19") * _kg
        and shape is not None
        and shape.kind == "on a line"
        and not the_shape(_line(0, (0, 0, "1/2"), (1, 1, 2), 2), _G)
    )


@theorem
def the_equilateral_start_with_spin_and_too_little_energy_stays_together():
    """Masses 1, 2, 3 at the corners of the unit cube, turning about (1, 1, 1): k^2 = 9/2."""
    answer = what_happens(_triangle(0, (1, 1, 1)), _G)
    return (
        answer.kind == "equilateral"
        and answer.verdict == "stay together for ever"
        and answer.stays_within_a_size
        and answer.least > 0 * _m
        and answer.greatest > answer.least
        and what_happens(_triangle(0, (1, 1, 1)), _G).energy_below_zero
    )


@theorem
def the_equilateral_start_with_no_spin_meets():
    """The same triangle, held at rest: all three fall to the centre at once."""
    answer = what_happens(_triangle(0, (0, 0, 0)), _G)
    return answer.verdict == "all three meet at one point" and answer.all_meet


@theorem
def the_equilateral_start_with_much_spin_flies_apart():
    """Turning at 2 about (1, 1, 1): h^2 = 12, so (a^2 + h^2) / 2 = 6 is above k = 2.12."""
    answer = what_happens(_triangle(0, (2, 2, 2)), _G)
    return (
        answer.verdict == "fly apart together, with speed to spare"
        and not answer.stays_within_a_size
    )


@theorem
def eulers_line_with_equal_masses_stays_together_and_has_a_ratio_of_1():
    """Three of mass 1 at -1, 0, 1 turning once a second: k = 5/4, e = 1/2 - 5/4 below 0."""
    answer = what_happens(_line(0, (0, 0, 1)), _G)
    return (
        answer.kind == "on a line"
        and answer.verdict == "stay together for ever"
        and answer.greatest > 1 * _m
        and answer.least < 1 * _m
    )


@theorem
def eulers_line_with_exactly_no_energy_leaves_with_no_speed_to_spare():
    """a = 3/2 and h = 1/2: (a^2 + h^2) / 2 = 5/4 = k exactly, so e = 0, and question 8 is yes."""
    answer = what_happens(_line(exact("3/2"), (0, 0, exact("1/2"))), _G)
    return answer.verdict == "leave together, with no speed to spare" and answer.energy_zero


@theorem
def a_start_that_drifts_or_leaves_the_shape_gets_the_answer_of_its_shape_or_none():
    """A drift of the whole changes nothing. A third body that moves up out of the plane is no shape."""
    drifted = what_happens(_line(0, (0, 0, 1), drift=(3, 1, 0)), _G)
    lifted = _line(0, (0, 0, 1))
    top = lifted[2]
    lifted[2] = _raw.body(
        top.mass, top.place, [top.velocity[0], top.velocity[1], top.velocity[2] + 1 * _m / _s]
    )
    bent = _line(0, (0, 0, 1), (1, 1, 2))
    return (
        drifted.verdict == "stay together for ever"
        and what_happens(lifted, _G) is None
        and what_happens(bent, _G) is None
    )


@theorem
def an_exact_start_gets_its_answer():
    """Question 7 for a shape that stays, answered by `what_happens` and shown by the theorems.

    Join, by hand, for a start that `the_shape` accepts, with the names of its answer:

    - energy below 0 and h above 0: `the_energy_of_the_size_stays` and `the_size_stays_between_
      the_roots_of_its_energy` give the greatest and the least size, so a size they never get
      past: yes. `the_shape_stays` makes the size that of every body. `the_roots_are_reached` is
      open and says that those two numbers are the best ones.
    - energy below 0 and h = 0, or h = 0 and a below 0: `with_no_spin_they_all_meet`.
    - energy 0 or above, h above 0, or h = 0 and a above 0: `with_the_energy_at_0_or_above_they_
      stay_within_no_size`, so question 7 is no, and for energy 0 question 8 is yes.
    - not a shape: `only_these_two_shapes_can_stay`, open, says that the shape does not stay.
    - energy and the size: `turning_and_stretching_make_...` with the stored energy theorems.
    """
    return (
        equal_sides_make_every_pull_point_to_the_centre()
        and masses_with_eulers_ratio_make_every_pull_point_to_the_centre()
        and the_shape_stays()
        and the_spin_stays_and_the_size_obeys_its_law()
        and the_energy_of_the_size_stays()
        and the_size_stays_between_the_roots_of_its_energy()
        and the_roots_are_reached()
        and with_no_spin_they_all_meet()
        and with_the_energy_at_0_or_above_they_stay_within_no_size()
        and the_stored_energy_of_equal_sides_is_k_times_the_size()
        and the_stored_energy_of_eulers_line_is_k_times_the_size()
        and turning_and_stretching_make_the_motion_energy_in_proportion_to_the_size()
        and only_these_two_shapes_can_stay()
    )
