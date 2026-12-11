"""Question 5 of `for_ever_cases`, "do two of them ever collide?", split into smaller questions.

A part of `for_ever.chem.py`. Bounds on a start only show that two bodies come near, as every box
of starts holds starts that never collide (`a_bound_alone_never_shows_a_collision`). What shows a
collision, or shows that there is none, is an **exact** question about the start: an equation. So
each question below is one that exact numbers settle. Where both answers can be found, the first
is a collision, and the second a proof that nothing collides, which a run never gives.

```text
5. Do two of them ever collide?
   5.1 At rest, at the corners of an equilateral triangle?    yes: all three meet     settled
       no
   5.2 Two equal ones that mirror each other, the third on the axis?
       spin about the axis not 0?                             yes: nothing collides   settled
       spin 0, and E < 0?                                     yes: two (or three) meet settled
       spin 0, and E >= 0?                                    open (E > 0 is question 1)
       no
   5.3 Is the spin L about the centre not 0?                  yes: no triple collision settled
                                                                     two may still meet: OPEN
       no
   5.4 A pair with spin, far from the third?                  yes: apart until a time  partly shown
   5.5 None of these (no equation of symmetry)?               OPEN, and bounds cannot do it
```

**What follows from each answer.** A yes to 5.1 or to the second of 5.2 ends the motion: the
answer to question 5 is yes, and nothing else is asked. A yes to the first of 5.2 is a proof of a
no to question 5 for that start. A yes to 5.3 takes the triple collision out of what may end the
motion: what is left is two bodies meeting, which is a leaf that is still open. 5.4 says that a
pair with spin cannot meet before a stated time, if it stays together and the third stays away.

**What is not checked by the machine.** The pieces of each theorem join by the names written in
its docstring. The motions in the mirror start stay in a plane, and a start has one motion: those
are `the_mirror_stays`, `the_spin_stays`, and `a_start_has_one_motion` in `for_ever_after`. They
are not called here, as `use("for_ever_after")` runs all of that program, which takes minutes.

`--evidence` lists what is assumed. Most of it is `throughout` facts that are shown in another
theorem here, or in `for_ever_after`.
"""

from chemlean import *

_raw = use("interacting_bodies")

_g = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m, _m3 = unknown("m", "kg", above=0), unknown("m3", "kg", above=0)
_gap, _up, _low = unknown("s", "m", above=0), unknown("H", "m"), unknown("z", "m")
_vx, _vz, _vh = unknown("u", "m/s"), unknown("w", "m/s"), unknown("h", "m/s")
_tug = _g * _m * (_m + 4 * _m3)


def _flat_bodies():
    one = _raw.body(_m, [-_gap / 2, _low], [-_vx, _vz])
    two = _raw.body(_m, [_gap / 2, _low], [_vx, _vz])
    three = _raw.body(_m3, [0 * _gap, _low + _up], [0 * _vx, _vz + _vh])
    return one, two, three


@theorem
def the_gap_is_pulled_in():
    """s'' = -(2 G m / s^2 + G m3 s / d^3), d the distance of the third from each."""
    one, two, three = _flat_bodies()
    pull = _raw.gravity(_g)
    first = (pull(one, two)[0] + pull(one, three)[0]) / _m
    second = (pull(two, one)[0] + pull(two, three)[0]) / _m
    d = sqrt(_gap**2 / 4 + _up**2)
    gaps = [sqrt(_gap**2) >= _gap, sqrt(_gap**2) <= _gap]
    with given(d > 0):
        return show(second - first == -(2 * _g * _m / _gap**2 + _g * _m3 * _gap / d**3), using=gaps)


@theorem
def the_pull_is_at_least_that_of_the_pair():
    """So s'' <= -2 G m / s^2."""
    d = unknown("d", "m", above=0)
    third = _g * _m3 * _gap / d**3
    return show(-(2 * _g * _m / _gap**2 + third) <= -2 * _g * _m / _gap**2, using=[third >= 0])


@theorem
def the_energy_bounds_the_gap():
    """E + G m (m + 4 m3) / s >= 0 for any places and speeds with the mirror, in a plane.

    E is the energy as `energy` in `three_body_fates` works it out, written out for this start. Its
    `given` facts are `the_third_on_the_axis_is_never_nearer_than_half_the_gap`.
    """
    every = 2 * _m + _m3
    far = unknown("d", "m", above=0)
    with given(far**2 == _gap**2 / 4 + _up**2, 2 * far >= _gap):
        move = (
            _m * _m * (2 * _vx) ** 2 / (2 * every) + _m * _m3 * (_vx**2 + _vh**2) / (2 * every) * 2
        )
        energy = move - _g * _m * _m / _gap - 2 * _g * _m * _m3 / far
        return show(energy + _tug / _gap >= 0, using=[_vx**2 >= 0, _vh**2 >= 0, 2 * far >= _gap])


@theorem
def with_energy_below_zero_the_pull_has_a_floor():
    """If E < 0 and E + T/s >= 0, with T = G m (m + 4 m3), then 2 G m / s^2 >= 2 G m E^2 / T^2."""
    spare = unknown("-E", "kg m^2 s^-2", above=0)
    with given(_tug / _gap - spare >= 0):
        return show(
            2 * _g * _m / _gap**2 >= 2 * _g * _m * spare**2 / _tug**2,
            using=[_gap * spare <= _tug, _tug**2 >= (_gap * spare) ** 2],
        )


@theorem
def a_gap_that_bends_in_reaches_zero():
    """If r'' <= -k for ever, with k > 0, then r is not above 0 at some time, or the motion ends.

    First r' comes down to -1, as it falls by at least k a second, and then it stays there or below.
    So r falls by at least 1 a second from then on, and gets to 0. The units are any that fit, so 1
    stands for any speed. By `happens` this takes at most (r0' + 1) / k, if that is above 0, and
    then at most what r is at that moment.
    """
    size, rate, bend, least = unknown("r"), unknown("r'"), unknown("r''"), unknown("k", above=0)
    motion = [(size, rate), (rate, bend), (bend, unknown("r'''"))]
    inward = [bend <= -least]
    turns = happens(rate <= -1, motion, counts_down=rate + 1, by=least, throughout=inward)
    stays = lasts(motion, always=[], never_falls=[-1 - rate >= 0], throughout=inward)
    return (
        turns
        and stays
        and happens(size <= 0, motion, counts_down=size, by=1, throughout=[rate <= -1])
    )


@theorem
def a_small_enough_floor_is_given_by_a_formula():
    """E f^2 + T f < c^2/m for f = (c^2/m) / (2 (T + w)), where w^2 = E (c^2/m).

    Here E >= 0, T > 0, and c is not 0.

    So the floor `f` in `the_two_never_meet` can be written down, whatever the energy.
    """
    most, tug, twist = unknown("E or 0"), unknown("T", above=0), unknown("c^2/m", above=0)
    root = unknown("w", above=-1)
    with given(most >= 0, root >= 0, root**2 == most * twist):
        least = twist / (2 * (tug + root))
        return show(
            most * least**2 + tug * least < twist,
            using=[
                least * (tug + root) == twist / 2,
                root * least <= twist / 2,
                tug * least <= twist / 2,
            ],
        )


_a, _b, _c = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_edge = unknown("a", "m", above=0)


@theorem
def an_equilateral_triangle_is_pulled_straight_at_its_centre():
    """Corners (a, 0, 0), (0, a, 0), (0, 0, a): each is pulled to the centre of mass c by G M / D^3.

    D = sqrt(2 a^2) is the side, and M is the whole mass. So a(i) = -(G M / D^3) (x(i) - c) for
    every i, whatever the three masses. Any equilateral triangle is a rotated copy of this one.
    """
    zero = 0 * _edge
    places = [[_edge, zero, zero], [zero, _edge, zero], [zero, zero, _edge]]
    masses = [_a, _b, _c]
    still = [quantity("0 m/s")] * 3
    bodies = [_raw.body(m, p, still) for m, p in zip(masses, places, strict=True)]
    whole = _a + _b + _c
    pull = _raw.gravity(_g)
    side = sqrt(2 * _edge**2)
    centre = [sum(m * p[k] for m, p in zip(masses, places, strict=True)) / whole for k in range(3)]
    claims = []
    for one, place in zip(bodies, places, strict=True):
        others = [x for x in bodies if x is not one]
        force = [sum(pull(one, o)[k] for o in others) / one.mass for k in range(3)]
        want = [-_g * whole / side**3 * (place[k] - centre[k]) for k in range(3)]
        claims += [show(f == w) for f, w in zip(force, want, strict=True)]
    return all(claims)


@theorem
def a_scale_below_one_is_pulled_in_at_least_as_hard_as_at_one():
    """If 0 < L <= 1 then -kappa / L^2 <= -kappa, for kappa = G M / D^3 above 0.

    The scaled triangle c + L (x(i) - c) has side L D, and the pull on each corner there is
    kappa / L^2 times that at L = 1. This is by hand: a pull is G m / d^2 over a distance d.
    """
    scale, kappa = unknown("L", above=0), unknown("kappa", above=0)
    with given(scale <= 1):
        return show(-kappa / scale**2 <= -kappa, using=[scale**2 <= 1])


# --- Sundman: with spin, the three never meet at one point. ---


def _arrow(name):
    return [unknown(name + way) for way in "xyz"]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _cross(one, other):
    (a, b, c), (x, y, z) = one, other
    return [b * z - c * y, c * x - a * z, a * y - b * x]


@theorem
def a_body_has_a_dot_and_a_cross_that_make_its_size():
    """(x.v)^2 + |x x v|^2 = |x|^2 |v|^2, so p = (x.v, x x v), four numbers, has |p| = |x| |v|."""
    place, speed = _arrow("x"), _arrow("v")
    cross = _cross(place, speed)
    return show(
        _dot(place, speed) ** 2 + _dot(cross, cross) == _dot(place, place) * _dot(speed, speed)
    )


@theorem
def the_dot_of_four_numbers_squared_is_at_most_the_product_of_their_squares():
    """(p.q)^2 <= (p.p) (q.q): the difference is the sum of the squares of p(i) q(j) - p(j) q(i)."""
    p = [unknown(f"p{i}") for i in range(4)]
    q = [unknown(f"q{i}") for i in range(4)]
    turns = [p[i] * q[j] - p[j] * q[i] for i in range(4) for j in range(i + 1, 4)]
    return show(_dot(p, p) * _dot(q, q) - _dot(p, q) ** 2 == sum(t**2 for t in turns)) and show(
        _dot(p, q) ** 2 <= _dot(p, p) * _dot(q, q), using=[t**2 >= 0 for t in turns]
    )


@theorem
def a_number_whose_square_is_small_is_small():
    """If d^2 <= (n n')^2 and n, n' >= 0, then d <= n n'."""
    size, other, dot = unknown("n"), unknown("n'"), unknown("d")
    with given(size >= 0, other >= 0, dot**2 <= (size * other) ** 2):
        return show(dot <= abs(dot)) and show(
            abs(dot) <= size * other, using=[abs(dot) ** 2 == dot**2]
        )


@theorem
def the_spin_and_the_slide_are_at_most_the_size_times_the_motion():
    """P^2 + |L|^2 <= I (2 T).

    Here I = sum m |x|^2, 2 T = sum m |v|^2, P = sum m x.v, and L = sum m x x v.

    Here n(i) = |x(i)| |v(i)|, and e(i, j) is p(i).p(j) for p = (x.v, x x v). The names join by
    hand: P^2 + |L|^2 is |sum m p|^2, which is the left side below; a_body_has_a_dot_and_a_cross
    gives |p(i)| = n(i), and four_numbers_obey_cauchy_and_schwarz (with the next theorem) gives
    each e(i, j) <= n(i) n(j), which is what `given` says.
    """
    masses = [unknown(f"m{i}", above=0) for i in (1, 2, 3)]
    sizes = [unknown(f"|x{i}|", above=-1) for i in (1, 2, 3)]
    speeds = [unknown(f"|v{i}|", above=-1) for i in (1, 2, 3)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    dots = {pair: unknown(f"e{pair[0] + 1}{pair[1] + 1}") for pair in pairs}
    with given(
        *(s >= 0 for s in sizes),
        *(v >= 0 for v in speeds),
        *(dots[i, j] <= sizes[i] * speeds[i] * sizes[j] * speeds[j] for i, j in pairs),
    ):
        left = sum(masses[i] ** 2 * (sizes[i] * speeds[i]) ** 2 for i in range(3)) + 2 * sum(
            masses[i] * masses[j] * dots[i, j] for i, j in pairs
        )
        right = sum(m * s**2 for m, s in zip(masses, sizes, strict=True)) * sum(
            m * v**2 for m, v in zip(masses, speeds, strict=True)
        )
        turns = [
            masses[i] * masses[j] * (sizes[i] * speeds[j] - sizes[j] * speeds[i]) ** 2
            for i, j in pairs
        ]
        return show(
            left <= right,
            using=[
                masses[i] * masses[j] * (sizes[i] * speeds[i] * sizes[j] * speeds[j] - dots[i, j])
                >= 0
                for i, j in pairs
            ]
            + [t >= 0 for t in turns]
            + [
                right
                - sum(m**2 * (s * v) ** 2 for m, s, v in zip(masses, sizes, speeds, strict=True))
                - 2
                * sum(
                    masses[i] * masses[j] * sizes[i] * speeds[i] * sizes[j] * speeds[j]
                    for i, j in pairs
                )
                == sum(turns),
            ],
        )


@theorem
def the_size_bends_up_by_at_least_its_slide_squared_over_four_and_the_spin():
    """I I'' - I'^2 / 4 >= L2 + 2 E I, where I' = 2 P, I'' = 2 T + 2 E, and L2 = |L|^2.

    The first two are `the_size_bends_up` in `for_ever_after`, and the slide of the size. The
    last is the theorem above, which says P^2 + L2 <= I (2 T).
    """
    size, slide, spin2 = unknown("I", above=0), unknown("P"), unknown("L2")
    motion, energy = unknown("2T"), unknown("E")
    with given(slide**2 + spin2 <= size * motion):
        bend = motion + 2 * energy
        return show(size * bend - (2 * slide) ** 2 / 4 >= spin2 + 2 * energy * size)


@theorem
def the_fourth_root_of_the_size_bends_up_by_a_fixed_amount():
    """Write I = u^4, w = u', b = u''. Then 6 u^6 w^2 + 3 u^7 b >= (3/4) (L2 + 2 E u^4).

    I' = 4 u^3 w and I'' = 4 u^3 b + 12 u^2 w^2, so I I'' - I'^2 / 4 is 4 u^7 b + 8 u^6 w^2.
    """
    u, w, b = unknown("u", above=0), unknown("w"), unknown("b")
    spin2, energy = unknown("L2"), unknown("E")
    size, slide, bend = u**4, 4 * u**3 * w, 4 * u**3 * b + 12 * u**2 * w**2
    with given(size * bend - slide**2 / 4 >= spin2 + 2 * energy * size):
        return show(6 * u**6 * w**2 + 3 * u**7 * b >= exact("3/4") * (spin2 + 2 * energy * u**4))


@theorem
def the_fourth_root_is_not_driven_to_zero():
    """K = 9 u^4 w^2 / 2 + 3 c / (2 u^2) falls or stays, as long as w <= 0, with c = L2 / 2.

    K' = 3 w (6 u^6 w^2 + 3 u^7 b - c) / u^3. The bracket is at least 3/4 (L2 + 2 E u^4) - c,
    which is not below 0 if 2 |E| u^4 <= L2 / 2. This is the `throughout` fact, and it is by hand
    that it is the theorem above. The start has K = K0, and `w <= 0` is shown, by hand, near a
    collision.
    """
    clock, u, w, b = unknown("t"), unknown("u", above=0), unknown("w"), unknown("b")
    k0, c = unknown("K0"), unknown("c", above=0)
    k = exact("9/2") * u**4 * w**2 + exact("3/2") * c / u**2
    return lasts(
        [(clock, 1), (u, w), (w, b)],
        always=[clock > -1],
        never_falls=[clock >= 0, k0 - k >= 0],
        throughout=[u > 0, w <= 0, 6 * u**6 * w**2 + 3 * u**7 * b - c >= 0],
    )


@theorem
def a_bounded_k_keeps_the_size_above_zero():
    """If K <= K0, then u^2 >= 3 c / (2 K0), so I = u^4 >= (3 c / (2 K0))^2 > 0."""
    u, w = unknown("u", above=0), unknown("w")
    k0, c = unknown("K0", above=0), unknown("c", above=0)
    with given(k0 >= exact("9/2") * u**4 * w**2 + exact("3/2") * c / u**2):
        return show(
            u**2 * k0 >= exact("3/2") * c,
            using=[u**2 * (exact("9/2") * u**4 * w**2) >= 0],
        ) and show(u**2 >= exact("3/2") * c / k0)


@theorem
def a_size_that_rises_does_not_go_to_zero():
    """If I'' >= 0 from t1 on, and I'(t1) > 0, then I stays at or above what it is at t1."""
    size, rate, bend = unknown("I"), unknown("I'"), unknown("I''")
    first, pace = unknown("I(t1)", above=0), unknown("I'(t1)", above=0)
    return lasts(
        [(size, rate), (rate, bend)],
        always=[rate > 0],
        never_falls=[rate >= pace, size >= first],
        throughout=[bend >= 0],
    )


@theorem
def with_spin_not_zero_the_three_never_meet_at_one_point():
    """Question 5.3. Suppose that the motion ends at a time t* with I -> 0, and that |L| > 0.

    Then three things. (1) E and L are fixed, so for I below L2 / (4 |E|) the `throughout` fact
    of `the_fourth_root_is_not_driven_to_zero` holds, with c = L2 / 2: that is the algebra above,
    from `the_size_bends_up` (I'' = 2 T + 2 E) and the spin bound. (2) Near t*, I' <= 0. (3) Then
    K <= K0 on the way to t*, so I stays above (3 c / (2 K0))^2, against I -> 0.

    (2) is `a_size_that_rises_does_not_go_to_zero`: were I' > 0 at a time t1 after which I'' >= 0,
    I would stay at or above I(t1), against I -> 0. There is such a t1 before t*, as I'' >= L2 / I
    + 2 E from the theorem above, which is above 0 once I < L2 / (2 |E|). Joining them is by hand.
    """
    return (
        the_spin_and_the_slide_are_at_most_the_size_times_the_motion()
        and the_size_bends_up_by_at_least_its_slide_squared_over_four_and_the_spin()
        and the_fourth_root_of_the_size_bends_up_by_a_fixed_amount()
        and the_fourth_root_is_not_driven_to_zero()
        and a_bounded_k_keeps_the_size_above_zero()
        and a_size_that_rises_does_not_go_to_zero()
    )


# --- Mirror starts. ---


@theorem
def the_third_on_the_axis_is_never_nearer_than_half_the_gap():
    """d = sqrt(s^2 / 4 + H^2) >= s / 2: the third meets one of the two only if s is 0 as well."""
    d = sqrt(_gap**2 / 4 + _up**2)
    return show(d >= _gap / 2, using=[d**2 >= (_gap / 2) ** 2, d >= 0])


@theorem
def a_mirror_without_spin_and_with_energy_below_zero_has_two_that_collide():
    """Question 5.2, spin 0 and E < 0, yes.

    Two equal bodies, a third on the axis, no spin about it, and E < 0.

    The motion stays in one plane, with the third on the axis and the two the same height: by
    hand, from `the_mirror_stays`, `the_spin_stays`, and `a_start_has_one_motion`, all in
    `for_ever_after`.
    With no spin, out x out' = 0, so the gap s = |out| is along a fixed line. Then, for as long as
    s > 0 (so the third is not on one of the two, by `the_third_on_the_axis...`):

    1. `the_gap_is_pulled_in` and `the_pull_is_at_least_that_of_the_pair`: s'' <= -2 G m / s^2.
    2. `the_energy_bounds_the_gap`: E + T / s >= 0 with T = G m (m + 4 m3). With E < 0, s <= T / -E.
    3. `with_energy_below_zero_the_pull_has_a_floor`: so s'' <= -k, with k = 2 G m E^2 / T^2 > 0.
    4. `a_gap_that_bends_in_reaches_zero` and `that_bound_goes_below_zero`: s would be below 0.

    So s reaches 0, and two bodies meet, or all three. Both are collisions, and the motion ends
    there, at a time that is at most max(1, 2 / k) + 1 after the start.
    The pair is bounded by s <= T / -E whatever the third does. If the third is far away that is
    crude, as the pull of the third is small, and the time is long if E is near 0. It does not
    stop a collision. The answer is found at the start, from exact numbers, and needs no run.
    """
    return (
        the_third_on_the_axis_is_never_nearer_than_half_the_gap()
        and the_gap_is_pulled_in()
        and the_pull_is_at_least_that_of_the_pair()
        and the_energy_bounds_the_gap()
        and with_energy_below_zero_the_pull_has_a_floor()
        and a_gap_that_bends_in_reaches_zero()
    )


@theorem
def a_mirror_with_spin_never_has_a_collision_whatever_the_energy():
    """Question 5.2, spin not 0, yes: nothing collides.

    Two equal bodies, a third on the axis, and a spin c about it that is not 0.

    For E <= 0 and E above 0 alike, `the_two_never_meet` in `for_ever_after` says r > f for any
    f > 0 with E f^2 + T f < c^2 / m (E is "E or 0" there). It needs no sign of E. The first
    theorem here writes f out, f = (c^2 / m) / (2 (T + w)), with w = sqrt(E (c^2 / m)), so that
    one f always exists, and the two never meet. The third is at least r / 2 > f / 2 from each
    of them, by `the_third_on_the_axis...`. So nothing ever collides, and the motion goes on for
    ever (`only_a_collision_can_end_the_motion`). That does not say that the three stay together.
    """
    return a_small_enough_floor_is_given_by_a_formula() and (
        the_third_on_the_axis_is_never_nearer_than_half_the_gap()
    )


@theorem
def a_scale_at_rest_never_rises():
    """If L starts at 1 at rest and L'' = -kappa / L^2, then L <= 1 for as long as L > 0."""
    scale, rate, pull = unknown("L"), unknown("L'"), unknown("kappa", above=0)
    with given(scale > 0):
        bend = -pull / scale**2
    return lasts(
        [(scale, rate), (rate, bend)],
        always=[],
        never_falls=[-rate >= 0, 1 - scale >= 0],
        throughout=[scale > 0],
    )


@theorem
def from_rest_at_the_corners_of_an_equilateral_triangle_all_three_meet():
    """Question 5.1, yes.

    Three bodies of any masses, at rest, at the corners of an equilateral triangle.

    Take x(i)(t) = c + L(t) (x(i)(0) - c), with c the centre of mass, L(0) = 1, and L'(0) = 0.
    `an_equilateral_triangle_is_pulled_straight_at_its_centre` is the pull at L = 1. A pull is
    G m / d^2 over a distance d, so at the scale L it is 1 / L^2 times as much: that, and that this
    is Newton's law whenever L'' = -kappa / L^2 with kappa = G M / D^3, is by hand. By
    `a_start_has_one_motion` (`for_ever_after`) this is the motion. Then, with D as s above:

    1. `a_scale_below_one_is_pulled_in...`: L'' <= -kappa for L <= 1. By
       `a_scale_at_rest_never_rises`, L <= 1 stays true, so that holds at every moment.
    2. `a_gap_that_bends_in_reaches_zero` with r = L and k = kappa: L gets to 0.

    So L reaches 0, and all three meet at c. The spin is 0 here too, as
    `with_spin_not_zero_the_three_never_meet_at_one_point` says that it has to be.
    The exact time is (pi / 2) sqrt(D^3 / (2 G M)), not shown.
    """
    return (
        an_equilateral_triangle_is_pulled_straight_at_its_centre()
        and a_scale_below_one_is_pulled_in_at_least_as_hard_as_at_one()
        and a_scale_at_rest_never_rises()
        and a_gap_that_bends_in_reaches_zero()
    )


# --- A pair far from the third. ---


@theorem
def the_spin_of_a_pair_is_at_most_its_distance_times_its_speed():
    """With q = (a, b) and q' = (p, w): |a w - b p| <= r V if p^2 + w^2 <= V^2, as r = |q|.

    So a spin l that is not 0 keeps r above |l| / V: the two cannot meet while it lasts.
    """
    a, b, p, w = (unknown(n) for n in "abpw")
    reach, top = unknown("r", above=0), unknown("V", above=0)
    with given(reach**2 == a**2 + b**2, p**2 + w**2 <= top**2):
        spin = a * w - b * p
        return (
            show((a * w - b * p) ** 2 + (a * p + b * w) ** 2 == (a**2 + b**2) * (p**2 + w**2))
            and show(spin**2 <= (reach * top) ** 2, using=[(a * p + b * w) ** 2 >= 0])
            and show(abs(spin) <= reach * top, using=[abs(spin) ** 2 == spin**2])
        )


@theorem
def the_pull_of_the_pair_does_not_turn_its_spin():
    """For q'' = -k q / r^3 + f, the spin l = a w - b p changes by l' = a f_y - b f_x only."""
    a, b, p, w = (unknown(n) for n in "abpw")
    k, fx, fy = unknown("k", above=0), unknown("fx"), unknown("fy")
    r = sqrt(a**2 + b**2)
    with given(r > 0):
        rates = [(a, p), (b, w), (p, -k * a / r**3 + fx), (w, -k * b / r**3 + fy)]
        return show(change(a * w - b * p, rates) == a * fy - b * fx)


@theorem
def a_spin_that_loses_at_most_kappa_a_second_stays_above_this():
    """If l' >= -kappa at every moment, then l >= l0 - kappa t."""
    clock, spin, change_of_spin = unknown("t"), unknown("l"), unknown("l'")
    first, kappa = unknown("l0"), unknown("kappa", above=0)
    return lasts(
        [(clock, 1), (spin, change_of_spin)],
        always=[clock > -1],
        never_falls=[clock >= 0, spin - first + kappa * clock >= 0],
        throughout=[change_of_spin >= -kappa],
    )


@theorem
def a_pair_whose_spin_has_lost_at_most_half_stays_apart():
    """If l >= l0 - kappa t, t <= l0 / (2 kappa), and l <= r V, then r >= l0 / (2 V)."""
    first, kappa, clock = unknown("l0", above=0), unknown("kappa", above=0), unknown("t")
    spin, reach, top = unknown("l"), unknown("r", above=0), unknown("V", above=0)
    with given(
        spin >= first - kappa * clock, clock >= 0, 2 * kappa * clock <= first, spin <= reach * top
    ):
        return show(spin >= first / 2) and show(
            reach >= first / (2 * top), using=[reach * top >= first / 2]
        )


@theorem
def a_pair_far_from_the_third_keeps_its_spin_for_a_while():
    """Question 5.4. Two bodies, far from the third, with a relative spin l0 about each other.

    Let q be the arrow from one to the other, r = |q|, l = q x q' in the plane of the pair (the
    spin per unit of reduced mass), and f the pull of the third on the one less on the other. Then:

    - `the_pull_of_the_pair_does_not_turn_its_spin`: l' = q x f. Only the third turns it.
    - `the_spin_of_a_pair_is_at_most...`, with (q, f) for (q, q'): |q x f| <= r |f|.
      If |f| <= tau r, which `two_pulls_differ_by_at_most_this` in `for_ever_after` gives while
      the third is at least D from both, with tau = 2 G m3 L / D^3 for its L, then
      |l'| <= tau r^2 <= kappa = tau R^2 if r <= R.
    - `a_spin_that_loses_at_most_kappa...`: l >= l0 - kappa t.
    - `a_pair_whose_spin_has_lost_at_most_half...`: so up to t = l0 / (2 kappa), r >= l0 / (2 V)
      if the pair never goes faster than V. The two do not meet before then.

    **Open**: r <= R, |q'| <= V, and the third at least D away, all for the time that is asked.
    They are assumed above. They say that the pair stays together and the third stays away, which
    is a question of the same kind as question 7. The speed needs the energy of the pair, whose
    rate is q'.f, so it grows at most at V tau R, and that gives V(t) with a bound that is
    shown with `lasts`, but not here.
    """
    return (
        the_pull_of_the_pair_does_not_turn_its_spin()
        and the_spin_of_a_pair_is_at_most_its_distance_times_its_speed()
        and a_spin_that_loses_at_most_kappa_a_second_stays_above_this()
        and a_pair_whose_spin_has_lost_at_most_half_stays_apart()
        and sorry(
            "while t <= l0 / (2 kappa): r <= R, |q'| <= V, and the third stays at least D from "
            "both, given only the start. Assumed above, with D, R, V, tau, kappa = tau R^2."
        )
    )


@theorem
def a_bound_alone_never_shows_a_collision():
    """Question 5.5. A start with no symmetry, and no line, and L not 0.

    A claim from bounds on the start holds for every start in a box. Starts that end in a collision
    are of measure 0 (Saari, 1971), so every box holds starts that never collide. So no bound on
    the start shows a collision. What shows one is an equation, such as 0 spin and a mirror, or
    a line, or all at rest at the corners of an equilateral triangle: an exact question. For a
    start with no such equation, a collision would have to be shown from the whole motion, and
    nothing is known that does it for a given start. A run only finds near misses.
    """
    return sorry(
        "open: a finite exact calculation that shows a collision for some start with no "
        "equation of symmetry in it (measure 0 of starts collide, Saari 1971)"
    )
