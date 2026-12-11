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
        raise ChemError("two of the bodies are at one place, so the pull between them is not defined")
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
    centre = [sum(exact(m) * exact(p[k]) for m, p in zip(masses, places, strict=True)) / every for k in range(3)]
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
