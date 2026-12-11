"""Mirror starts: every question that a finite exact calculation can ask, drawn as a tree.

A part of `for_ever.chem.py`, for questions 5 to 8 of `for_ever_cases.chem.py`. **The start.** Two
bodies of the same mass m mirror each other, and the third, of mass M, is on the mirror. There are
two kinds of mirror, and `the_mirror_stays` of `for_ever_after.chem.py` says that either is kept:

- *A half turn about an axis.* The second body is the first one turned by half a turn about the z
  axis, and the third is on that axis. Let u be the place of the first body in the xy plane, L = u x u'
  the spin of that, r the distance within the pair, h the height of the third above the pair, and
  d = sqrt(r^2 / 4 + h^2) the distance from the third to each of the pair.
- *A reflection in a plane.* The second body is the first one reflected, and the third is in the
  plane. The pair moves along one line, so it has no spin: L = 0. The third is at a distance w
  from the middle of the pair, within the plane, and d = sqrt(r^2 / 4 + w^2).

Both have the same three laws, which are shown from the gravity of the library:

    h'' = -G (2 m + M) h / d^3     r'' = 16 L^2 / r^3 - 2 G m / r^2 - G M r / d^3     L' = 0

(w for h, with the same law, in the plane). The energy is E = m |u'|^2 + mu h'^2 / 2 - G m^2 / r
- 2 G m M / d, with mu = 2 m M / (2 m + M). The spin of the pair is c = 2 m L. These are the words of
`for_ever_after`, where the least energy of the pair is -G^2 m^5 / (4 c^2), and
here e = -G^2 m^3 / (16 L^2) is the same number. Call it the floor.

```text
P. Is the mirror a plane, or a half turn with L = 0?      (the pair is head on, r'' < 0)
   yes: E >= 0                                  they part, or they never stay: Q1, Q2   settled
        E < 0:                                  the two collide in finite time           settled here
   no: a half turn with L != 0
S. Is E below the floor e?                      exact, both answers
   yes: the third cannot get away; the pair stays between two sizes                      settled here
   no
   Is E at least 0?                             yes: Q1, Q2                              settled
   no: e <= E < 0
   Is E exactly e?                              yes: the third has no energy to spare    OPEN
   no: e < E < 0, the window
W. Is the test (a) true at the start, or at some time later?   (a yes is found by a run)
   yes: the third gets away, and the pair stays apart for ever                           settled here
   no
   Is the test (b) true for a height H, at the start of a swing?   exact, both answers
   yes: that swing turns back before H                                                   settled here
   no: nothing is said
   Does the third turn back at every swing? yes: stays together; no: gets away, or
        swings out farther and farther, and comes back each time                         OPEN
M. If M is exactly 0 (Sitnikov's problem): the pair is Kepler's, and the third is a test body.
   Is the pair circular?                        yes: one question, E3 >= 0, settles all  settled here
   no: an ellipse, with r between f and R: (a) with f, (b) with R, and a gap             OPEN
```

**The two tests.** Let a = G (2 m + M), and let f and R be a lower and an upper bound of r that
hold for ever, which `the_pair_stays_between_these` gives for E < 0, with f = 4 m L^2 / (G m (m + 4 M))
and R = G m (m + 4 M) / -E. A swing starts at a height h with a speed v > 0 upward.

- (a) v^2 / 2 >= a / sqrt(f^2 / 4 + h^2). The pull on the third is at most that of a ring of
  width f, so the third keeps going up, and passes every height.
- (b) v^2 / 2 - a / sqrt(R^2 / 4 + h^2) < -a / sqrt(R^2 / 4 + H^2). The pull is at least that of a
  ring of width R, so the third cannot get to H with a speed above 0: it turns back below H.

**Which answers a run finds.** If the third gets away with a speed to spare at the end, then (a) is
true some day, as the energy of the ring never falls while the third goes up. So "does the third ever
pass a height with more than the speed it needs" is (a) at some time, and a yes is found by a run.
(b) has two answers, but its yes is about one swing. A run that shows a turn at every swing so far is
a "no so far" to the question "does it get away". (b) cannot say that every swing turns back,
because the sizes f and R are far apart: `no_ring_test_covers_every_swing` shows the best that this
kind of test can give, and that it is never enough.

**What is not shown.** The steps that are `sorry` are listed by `chemlean --sorries`:

- The motion goes on until two bodies meet. It is the open step of `for_ever_after`.
- The third at E = e exactly, and the third at every swing, which is question 7 and 8.
- With M = 0 and an ellipse for the pair: oscillating motions exist, a theorem of other people.

**How the theorems join** is by hand, as the machine checks one theorem at a time. Each says in its
words which names of the one before it stand for which. What is assumed is in `--evidence`.
"""

from chemlean import *

_raw = use("interacting_bodies")

_g = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m, _big = unknown("m", "kg", above=0), unknown("M", "kg", above=0)
_ux, _uy, _h = unknown("ux", "m"), unknown("uy", "m"), unknown("h", "m")
_vx, _vy, _vh, _vp = (unknown(name, "m/s") for name in ("vx", "vy", "vh", "vp"))
_far = unknown("d", "m", above=0)
_pull = unknown("G (2 m + M)", "m^3 s^-2", above=0)
_ring = unknown("f", "m", above=0)
_wide = unknown("R", "m", above=0)


def _pulled(bodies):
    """How fast each velocity changes, with the pulls of the library."""
    pull = _raw.gravity(_g)
    gains = []
    for one in bodies:
        pulls = [pull(one, other) for other in bodies if other is not one]
        gains.append([sum(forces) / one.mass for forces in zip(*pulls, strict=True)])
    return gains


def _adds_up(formula, *parts):
    """The formula is the sum of these products, and no factor of them is below zero.

    Each part is a tuple of factors. One in a list stands for its square, which never is. So the
    formula is not below zero either. That is left to the reader, as in `for_ever_after`.
    """
    total = 0
    for factors in parts:
        whole = 1
        for factor in factors:
            if isinstance(factor, list):
                whole = whole * factor[0] ** 2
            else:
                show(factor >= 0)
                whole = whole * factor
        total = total + whole
    return show(formula == total)


def _energy(bodies):
    """The energy as `energy` in `three_body_fates`: a sum over pairs, from mass, place, speed."""
    every = sum(body[0] for body in bodies)
    total = 0
    for i, one in enumerate(bodies):
        for other in bodies[i + 1 :]:
            both = one[0] * other[0]
            passing = sum((a - b) ** 2 for a, b in zip(one[2], other[2], strict=True))
            apart = sqrt(sum((a - b) ** 2 for a, b in zip(one[1], other[1], strict=True)))
            total = total + both * passing / (2 * every) - _g * both / apart
    return total


# --- The laws of the two mirrors, from the gravity of the library. ---


@theorem
def the_half_turn_start_obeys_the_reduced_laws():
    """With r = |2 u| and d = |third - first|, the pulls are as in the head of this program.

    The first body is at u = (ux, uy, 0), the second at -u, the third at (0, 0, h). The pull on the
    first is -k u in the plane, with k = 2 G m / r^3 + G M / d^3, and the third has no pull sideways.
    The third rises over the middle of the pair as h'' = -G (2 m + M) h / d^3. By the translation
    of the whole, only differences of height count, so the middle of the pair may be at any height.
    """
    zero = 0 * _ux
    r = sqrt(4 * (_ux**2 + _uy**2))
    d = sqrt(_ux**2 + _uy**2 + _h**2)
    with given(_ux**2 + _uy**2 > 0, 4 * (_ux**2 + _uy**2) > 0, _ux**2 + _uy**2 + _h**2 > 0):
        one = _raw.body(_m, [_ux, _uy, zero], [_vx, _vy, zero])
        two = _raw.body(_m, [-_ux, -_uy, zero], [-_vx, -_vy, zero])
        three = _raw.body(_big, [zero, zero, _h], [zero, zero, _vh])
        a1, a2, a3 = _pulled([one, two, three])
        k = 2 * _g * _m / r**3 + _g * _big / d**3
        return (
            show(a1[0] == -k * _ux)
            and show(a1[1] == -k * _uy)
            and show(a2[0] == k * _ux)
            and show(a2[1] == k * _uy)
            and show(a3[0] == 0)
            and show(a3[1] == 0)
            and show(a1[2] == a2[2])
            and show(a3[2] - a1[2] == -_g * (2 * _m + _big) * _h / d**3)
        )


@theorem
def the_plane_mirror_obeys_the_same_laws():
    """The first body is at (ux, 0, 0), the second at (-ux, 0, 0), the third at (0, y, z) in the plane.

    The pair is pulled by -k ux along the line, with the same k, where d is the distance from the
    third. The third, seen from the middle of the pair, has the pull -G (2 m + M) (y, z) / d^3,
    which is the law of h with (y, z) for h. And the pair has no spin, since both of them are on a line.
    """
    zero = 0 * _ux
    y, z = unknown("y", "m"), unknown("z", "m")
    r = sqrt(4 * _ux**2)
    d = sqrt(_ux**2 + y**2 + z**2)
    with given(_ux**2 > 0, 4 * _ux**2 > 0, _ux**2 + y**2 + z**2 > 0):
        one = _raw.body(_m, [_ux, zero, zero], [zero, zero, zero])
        two = _raw.body(_m, [-_ux, zero, zero], [zero, zero, zero])
        three = _raw.body(_big, [zero, y, z], [zero, zero, zero])
        a1, a2, a3 = _pulled([one, two, three])
        k = 2 * _g * _m / r**3 + _g * _big / d**3
        way = _g * (2 * _m + _big) / d**3
        return (
            show(a1[0] == -k * _ux)
            and show(a2[0] == k * _ux)
            and show(a3[0] == 0)
            and show(a1[1] == a2[1])
            and show(a1[2] == a2[2])
            and show(a3[1] - a1[1] == -way * y)
            and show(a3[2] - a1[2] == -way * z)
        )


@theorem
def the_pair_distance_obeys_this_law():
    """r'' = 16 L^2 / r^3 - 2 G m / r^2 - G M r / d^3, for the pull -k u of the two theorems above.

    `d` is any distance above 0 here: it is the third's distance to each of the pair, in either mirror.
    For the plane, uy = vy = 0, so that L = 0.
    """
    r = sqrt(4 * (_ux**2 + _uy**2))
    spin = _ux * _vy - _uy * _vx
    with given(_ux**2 + _uy**2 > 0, 4 * (_ux**2 + _uy**2) > 0):
        k = 2 * _g * _m / r**3 + _g * _big / _far**3
        rates = [(_ux, _vx), (_uy, _vy), (_vx, -k * _ux), (_vy, -k * _uy)]
        rdot = 4 * (_ux * _vx + _uy * _vy) / r
        law = 16 * spin**2 / r**3 - 2 * _g * _m / r**2 - _g * _big * r / _far**3
        return show(change(rdot, rates) == law, using=[r**2 == 4 * (_ux**2 + _uy**2)])


@theorem
def the_spin_of_the_pair_stays_the_same():
    """L' = 0 for L = ux vy - uy vx, as the pull on the first is a multiple of u."""
    r = sqrt(4 * (_ux**2 + _uy**2))
    with given(_ux**2 + _uy**2 > 0, 4 * (_ux**2 + _uy**2) > 0):
        k = 2 * _g * _m / r**3 + _g * _big / _far**3
        rates = [(_ux, _vx), (_uy, _vy), (_vx, -k * _ux), (_vy, -k * _uy)]
        return show(change(_ux * _vy - _uy * _vx, rates) == 0)


# --- The energy, and what it says of the pair. ---


@theorem
def the_energy_of_a_half_turn_start():
    """E = m |u'|^2 + mu h'^2 / 2 - G m^2 / r - 2 G m M / d, from the sum over pairs.

    The heights and their speeds are any: only differences count, as in `energy`. Here vp is how fast
    the pair rises, and vp + vh how fast the third does.
    """
    r = sqrt(4 * (_ux**2 + _uy**2))
    d = sqrt(_ux**2 + _uy**2 + _h**2)
    mu = 2 * _m * _big / (2 * _m + _big)
    with given(_ux**2 + _uy**2 > 0, 4 * (_ux**2 + _uy**2) > 0, _ux**2 + _uy**2 + _h**2 > 0):
        low = 0 * _h
        one = (_m, [_ux, _uy, low], [_vx, _vy, _vp])
        two = (_m, [-_ux, -_uy, low], [-_vx, -_vy, _vp])
        three = (_big, [low, low, _h], [0 * _vx, 0 * _vx, _vp + _vh])
        return show(
            _energy([one, two, three])
            == _m * (_vx**2 + _vy**2) + mu * _vh**2 / 2 - _g * _m**2 / r - 2 * _g * _m * _big / d
        )


@theorem
def the_pair_is_never_below_its_floor():
    """m |u'|^2 - G m^2 / r + G^2 m^3 / (16 L^2) is a sum of squares, so it is not below 0.

    So the energy of the pair never goes below the floor e = -G^2 m^3 / (16 L^2), whatever r is.
    """
    r = sqrt(4 * (_ux**2 + _uy**2))
    spin = _ux * _vy - _uy * _vx
    with given(
        _ux**2 + _uy**2 > 0, 4 * (_ux**2 + _uy**2) > 0, spin != 0, spin**2 > 0, 16 * spin**2 > 0
    ):
        show(r**2 == 4 * (_ux**2 + _uy**2))
        return _adds_up(
            _m * (_vx**2 + _vy**2) - _g * _m**2 / r + _g**2 * _m**3 / (16 * spin**2),
            (_m * 4 / r**2, [_ux * _vx + _uy * _vy]),
            (_m, [2 * spin / r - _g * _m / (4 * spin)]),
        )


@theorem
def the_energy_is_high_up_close():
    """E + G m (m + 4 M) / r - 4 m L^2 / r^2 is a sum of squares and of d - r / 2, so it is above 0.

    Whatever the height of the third is, 2 d >= r. This is `the_energy_is_high_up_close` of
    `for_ever_after`, with 4 m L^2 for c^2 / m.
    """
    r = sqrt(4 * (_ux**2 + _uy**2))
    d = sqrt(_ux**2 + _uy**2 + _h**2)
    mu = 2 * _m * _big / (2 * _m + _big)
    spin = _ux * _vy - _uy * _vx
    with given(_ux**2 + _uy**2 > 0, 4 * (_ux**2 + _uy**2) > 0, _ux**2 + _uy**2 + _h**2 > 0):
        energy = _m * (_vx**2 + _vy**2) + mu * _vh**2 / 2 - _g * _m**2 / r - 2 * _g * _m * _big / d
        show(r**2 == 4 * (_ux**2 + _uy**2))
        show(d**2 == _ux**2 + _uy**2 + _h**2)
        show(2 * d - r >= 0, using=[4 * d**2 >= r**2])
        return _adds_up(
            energy + _g * _m * (_m + 4 * _big) / r - 4 * _m * spin**2 / r**2,
            (4 * _m / r**2, [_ux * _vx + _uy * _vy]),
            (mu / 2, [_vh]),
            (2 * _g * _m * _big / (r * d), 2 * d - r),
        )


@theorem
def the_pair_stays_between_these():
    """If E < 0, then 4 m L^2 / (G m (m + 4 M)) < r <= G m (m + 4 M) / -E, whatever else is true.

    `twist` is 4 m L^2, and `tug` is G m (m + 4 M). It follows from the theorem before, as the square
    of what is summed is not below 0. These are the f and R of the two tests. They hold at every
    time, as the energy and the spin do not change. So the pair never meets, and never parts.
    """
    r = unknown("r", "m", above=0)
    energy = unknown("E", "kg m^2 s^-2")
    twist = unknown("4 m L^2", "kg m^4 s^-2")
    tug = unknown("G m (m + 4 M)", "kg m^3 s^-2", above=0)
    with given(energy < 0, twist >= 0, energy + tug / r - twist / r**2 >= 0):
        return show(r > twist / tug) and show(r <= tug / -energy)


@theorem
def any_mirror_start_has_energy_above_minus_the_pull():
    """E + G m (m + 4 M) / r >= 0 for both mirrors: the energy of motion is not below 0.

    The pulls are G m^2 / r within the pair and 2 G m M / d from the third, and 2 d >= r in both
    mirrors, as d^2 = r^2 / 4 + h^2, or + w^2 in the plane.
    """
    energy, r = unknown("E", "kg m^2 s^-2"), unknown("r", "m", above=0)
    d = unknown("d", "m", above=0)
    with given(
        energy >= -(_g * _m**2 / r + 2 * _g * _m * _big / d),
        2 * d >= r,
        example=[
            energy == quantity("0 kg m^2 s^-2"),
            r == quantity("2 m"),
            d == quantity("1 m"),
            _g == quantity("1 m^3 kg^-1 s^-2"),
            _m == quantity("1 kg"),
            _big == quantity("1 kg"),
        ],
    ):
        show(2 * _g * _m * _big / d <= 4 * _g * _m * _big / r, using=[4 * _g * _m * _big >= 0])
        return show(energy + _g * _m * (_m + 4 * _big) / r >= 0)


# --- Branch P: a plane, or no spin. The pair is head on, and collides if E < 0. ---


@theorem
def a_pair_without_spin_is_pulled_in_by_at_least_this():
    """r'' <= -2 G m / R^2 while r <= R. With L = 0, r'' = -2 G m / r^2 - G M r / d^3."""
    r, wide = unknown("r", "m", above=0), unknown("R", "m", above=0)
    d = unknown("d", "m", above=0)
    with given(r <= wide):
        return show(-2 * _g * _m / r**2 - _g * _big * r / d**3 <= -2 * _g * _m / wide**2)


@theorem
def what_bends_in_for_ever_reaches_zero():
    """If r'' <= -k for ever, with k > 0, then r <= r0 + r0' t - k t^2 / 2, which goes below 0."""
    clock, size, rate, bend = unknown("t"), unknown("r"), unknown("r'"), unknown("r''")
    first, pace, least = unknown("r0"), unknown("r0'"), unknown("k", above=0)
    return lasts(
        [(clock, 1), (size, rate), (rate, bend)],
        always=[clock > -1],
        never_falls=[
            clock >= 0,
            pace - least * clock - rate >= 0,
            first + pace * clock - least * clock**2 / 2 - size >= 0,
        ],
        throughout=[bend <= -least],
    )


@theorem
def that_bound_goes_below_zero():
    """At any time t above 1 with k t / 2 > r0 + |r0'|."""
    clock, first, pace = unknown("t"), unknown("r0", above=0), unknown("r0'")
    least, speed = unknown("k", above=0), unknown("|r0'|")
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
def the_motion_goes_on():
    """A motion goes on from each state, until two bodies meet.

    This is `a_motion_goes_on_from_each_state` in `for_ever_after`, the one step that is open there.
    Every statement below about "for ever" waits for it, and so does this one.
    """
    return sorry(
        "for gravity, a solution that is defined for a time can be taken further, unless two bodies "
        "come together or one goes to infinity in finite time; for three bodies, that is a theorem "
        "(Painleve), but the prover has no words for equations of motion"
    )


@theorem
def without_spin_the_two_collide_if_the_energy_is_below_zero():
    """Branch P. For E < 0, r stays below R = G m (m + 4 M) / -E, so r'' <= -k, with k = 2 G m / R^2.

    The names join so: `r` and `d` are those of `the_pair_distance_obeys_this_law`, with L = 0, which
    is the law of the plane mirror. R comes from `any_mirror_start_has_energy_above_minus_the_pull`,
    as in `the_pair_stays_between_these` with `twist` = 0. Then `bend` is r'', and `first` is r at the
    start, and the two last theorems say that r goes below 0 at a time t. As r stays above 0 for as
    long as the motion lasts, it does not last for ever: the pair collides (the third can not meet
    either, as d >= r / 2 > 0). That the motion goes on until then is the step that is open.
    """
    return (
        the_pair_distance_obeys_this_law()
        and the_plane_mirror_obeys_the_same_laws()
        and any_mirror_start_has_energy_above_minus_the_pull()
        and a_pair_without_spin_is_pulled_in_by_at_least_this()
        and what_bends_in_for_ever_reaches_zero()
        and that_bound_goes_below_zero()
        and the_motion_goes_on()
    )


# --- Branch S, below the floor: the third cannot get away. ---


@theorem
def below_the_floor_the_third_stays_within_this():
    """If E < e, then d <= 2 G m M / room, with room = -(E - e) the energy that is missing.

    `pair` is the energy of the pair, which is at least the floor by
    `the_pair_is_never_below_its_floor`. `kin` is mu h'^2 / 2, which is not below 0. The energy is
    E = pair + kin - 2 G m M / d, by `the_energy_of_a_half_turn_start`.
    """
    energy = unknown("E", "kg m^2 s^-2")
    pair, kin = unknown("pair", "kg m^2 s^-2"), unknown("kin", "kg m^2 s^-2")
    floor, d = unknown("floor", "kg m^2 s^-2", above=0), unknown("d", "m", above=0)
    pull = unknown("2 G m M", "kg m^3 s^-2", above=0)
    with given(
        energy + floor < 0,
        pair + floor >= 0,
        kin >= 0,
        energy >= pair + kin - pull / d,
        energy <= pair + kin - pull / d,
    ):
        room = -(energy + floor)
        show(pull / d >= room)
        return show(d <= pull / room, using=[pull >= room * d])


@theorem
def the_third_is_no_farther_than_the_distance_to_each():
    """h <= d, as d^2 = r^2 / 4 + h^2. So the height of the third is bounded by 2 G m M / room too."""
    d, h, r = unknown("d", "m", above=0), unknown("h", "m"), unknown("r", "m", above=0)
    with given(d**2 >= r**2 / 4 + h**2, d**2 <= r**2 / 4 + h**2, h >= 0):
        return show(d >= h, using=[(d - h) * (d + h) >= 0])


@theorem
def below_the_floor_they_stay_together():
    """Branch S, E < e. All three distances stay between two sizes, and no two ever meet.

    The pair: `the_pair_stays_between_these`, if E < 0, which follows from E < e < 0. The third:
    `below_the_floor_the_third_stays_within_this`, with room above 0, and d >= r / 2 > 0. So no two
    bodies meet, none goes far, and the motion goes on for ever. This is `stays_together_is_right` in
    `for_ever_after`, shown again here in the words of the reduced laws.
    """
    return (
        the_pair_is_never_below_its_floor()
        and the_energy_of_a_half_turn_start()
        and the_energy_is_high_up_close()
        and the_pair_stays_between_these()
        and below_the_floor_the_third_stays_within_this()
        and the_third_is_no_farther_than_the_distance_to_each()
        and the_motion_goes_on()
    )


# --- Test (a): the third beats the ring of width f. ---


@theorem
def the_pull_on_the_third_is_at_most_that_of_a_ring():
    """a h / d^3 <= a h / s^3 for h >= 0, if r >= f, where s^2 = f^2 / 4 + h^2: the ring of width f.

    In the form of `a_third_that_beats_the_ring_keeps_going`: the acceleration `gain` of the third is
    h'' = -a h / d^3, and `gain s^3 >= -a h`. d is the distance to each of the pair, which is
    at least s, as the pair is at least f wide.
    """
    d, s = unknown("d", "m", above=0), unknown("s", "m", above=0)
    r, h, gain = unknown("r", "m", above=0), unknown("h", "m"), unknown("a", "m/s^2")
    with given(
        r >= _ring,
        h >= 0,
        d**2 >= r**2 / 4 + h**2,
        d**2 <= r**2 / 4 + h**2,
        s**2 >= _ring**2 / 4 + h**2,
        s**2 <= _ring**2 / 4 + h**2,
        gain * d**3 >= -_pull * h,
        gain * d**3 <= -_pull * h,
        example=[
            r == quantity("18 m"),
            _ring == quantity("10 m"),
            h == quantity("12 m"),
            d == quantity("15 m"),
            s == quantity("13 m"),
            _pull == quantity("1 m^3 s^-2"),
            gain == exact("-4/1125") * quantity("1 m s^-2"),
        ],
    ):
        show(d**2 >= s**2, using=[(r - _ring) * (r + _ring) >= 0])
        show(d >= s, using=[(d - s) * (d + s) >= 0])
        show(d**3 >= s**3, using=[(d - s) * (d**2 + d * s + s**2) >= 0])
        show(gain <= 0, using=[_pull * h >= 0])
        return show(
            gain * s**3 >= -_pull * h,
            using=[-gain >= 0, d**3 - s**3 >= 0, gain * d**3 == -_pull * h],
        )


@theorem
def a_third_that_beats_the_ring_keeps_going():
    """If v^2 / 2 - a / s >= e >= 0 and v > 0 at the start, with s = sqrt(f^2 / 4 + h^2), it stays so.

    h is the height of the third, v its speed up, and `gain` its h''. It is `throughout` that the pull
    is at most that of the ring, from the theorem before. The energy of the ring, v^2 / 2 - a / s,
    changes by v (gain + a h / s^3), which is not below 0 while v > 0. And if v is only just above 0,
    the energy says v^2 >= 2 a / s > 0. So v stays above 0 with room to spare. The start has to meet
    h0 >= 0 and the two claims in `never_falls`: that is for the reader to check.
    """
    high, speed, gain = unknown("h", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
    start, spare = unknown("h0", "m"), unknown("e", "m^2 s^-2")
    near = sqrt(_ring**2 / 4 + high**2)
    with given(start >= 0, spare >= 0):
        return lasts(
            [(high, speed), (speed, gain)],
            always=[speed > 0],
            never_falls=[speed**2 / 2 - _pull / near - spare >= 0, high - start >= 0],
            throughout=[gain * near**3 >= -_pull * high],
        )


@theorem
def a_speed_that_is_kept_takes_it_past_any_height():
    """If v >= w > 0 at every time from 0 on, then h >= h0 + w t."""
    clock, high, speed = unknown("t"), unknown("h"), unknown("v")
    start, least = unknown("h0"), unknown("w", above=0)
    return lasts(
        [(clock, 1), (high, speed)],
        always=[clock > -1],
        never_falls=[clock >= 0, high - start - least * clock >= 0],
        throughout=[speed >= least],
    )


@theorem
def that_speed_passes_the_bound():
    """At a time t above 0 with w t > B - h0, h0 + w t is above B."""
    clock, start, least, bound = unknown("t"), unknown("h0"), unknown("w", above=0), unknown("B")
    with given(clock > 0, least * clock > bound - start):
        return show(start + least * clock > bound)


@theorem
def a_speed_over_the_pull_is_at_least_this():
    """If the third stays below B, and has no energy to spare, then v >= w, w^2 = 2 a / (f / 2 + B).

    So a third at the edge of (a), with e = 0, passes every height too: a bound B would give it a
    speed w above 0 for ever, and that takes it past B, as in the two theorems before.
    """
    high, speed, near = unknown("h", "m"), unknown("v", "m/s"), unknown("s", "m", above=0)
    bound, least = unknown("B", "m", above=0), unknown("w", "m/s", above=0)
    room = _ring / 2 + bound
    with given(
        high >= 0,
        high <= bound,
        speed >= 0,
        near**2 >= _ring**2 / 4 + high**2,
        near**2 <= _ring**2 / 4 + high**2,
        near * speed**2 >= 2 * _pull,
        least**2 * room >= 2 * _pull,
        least**2 * room <= 2 * _pull,
        example=[
            high == quantity("3 m"),
            bound == quantity("4 m"),
            _ring == quantity("8 m"),
            near == quantity("5 m"),
            speed == quantity("1 m/s"),
            _pull == quantity("1 m^3 s^-2"),
            least == quantity("0.5 m/s"),
        ],
    ):
        show(near <= _ring / 2 + high, using=[(_ring / 2 + high) ** 2 >= near**2, _ring / 2 + high > 0])
        show(near <= room, using=[near <= _ring / 2 + high])
        return show(speed**2 * room >= least**2 * room, using=[speed**2 * (room - near) >= 0])


@theorem
def a_square_that_is_larger_has_a_larger_root():
    """If v >= 0, w > 0, K > 0, and v^2 K >= w^2 K, then v >= w. It ends the theorem before."""
    speed, least, room = unknown("v", "m/s"), unknown("w", "m/s", above=0), unknown("K", "m", above=0)
    with given(speed >= 0, speed**2 * room >= least**2 * room):
        show(speed**2 >= least**2, using=[(speed**2 - least**2) * room >= 0])
        return show(speed >= least, using=[speed**2 >= least**2, speed + least > 0])


@theorem
def a_third_that_beats_the_ring_gets_away():
    """Test (a). If v > 0 and v^2 / 2 >= a / sqrt(f^2 / 4 + h^2) at some time, the third passes every height.

    Take f = 4 m L^2 / (G m (m + 4 M)) when E < 0, from `the_pair_stays_between_these`. Then r >= f at
    every time, so by `the_pull_on_the_third_is_at_most_that_of_a_ring` the pull on the third is at
    most that of the ring. Let e = 0, which `a_third_that_beats_the_ring_keeps_going` allows. If h
    stayed below some B, the speed would stay above w by `a_speed_over_the_pull_is_at_least_this`, so
    h would pass B by the last two theorems before it. So h passes every B. The pair stays at least f
    wide, so nothing meets, and the motion goes on. The pair is also at most R wide, so they are
    thrown out of a pair that stays together.

    **It is not hard to be sharper than `least_speed`**, as it uses r >= f, which that does not. And
    in this family the point-mass test, with f = 0, is already shown to hold whenever `least_speed`
    finds something: see `the_ring_test_finds_more_than_least_speed`.
    """
    return (
        the_pair_stays_between_these()
        and the_pull_on_the_third_is_at_most_that_of_a_ring()
        and a_third_that_beats_the_ring_keeps_going()
        and a_speed_over_the_pull_is_at_least_this()
        and a_square_that_is_larger_has_a_larger_root()
        and a_speed_that_is_kept_takes_it_past_any_height()
        and that_speed_passes_the_bound()
        and the_motion_goes_on()
    )


def _least_speed_finds(strength, pair, third, apart, high, speed, total):
    """What `least_speed` in `three_body_fates` decides, for a pair of equal masses, in exact numbers.

    The same tests, copied for numbers that are exact: with `near` the distance within the pair, `far`
    the distance to the third, and `leaving` how fast that grows.
    """
    inner, every = 2 * pair, 2 * pair + third
    if not apart < high or not speed > 0:
        return False
    for part in (8, 4, 2):
        reach = high / part
        if not apart < reach:
            continue
        room = high - reach
        kept = speed**2 - 2 * strength * every / room
        if not kept > 0:
            continue
        bound = third * inner / every * kept / 2 - strength * third * inner / room - total
        if bound > 0 and strength * pair * pair / bound < reach:
            return True
    return False


@theorem
def the_ring_test_finds_more_than_least_speed():
    """An exact start of the family, in the window, where (a) holds and `least_speed` finds nothing.

    All three masses are 1 and G = 1. The pair is on a circle of r = 8: u = (4, 0), u' = (0, 1/4), so
    that L = 1, the floor is e = -1/16, and the pair has exactly that energy. The third is at the height
    h = 2499/25, so that d = 2501/25, and rises at 1/3 above the pair. Then E is about -0.0455, which
    is between e and 0. The test (a) holds with f = 4/5, and `least_speed` says no for 8, 4, and 2.
    """
    pair, third, strength = exact("1"), exact("1"), exact("1")
    apart, high, speed = exact("8"), exact("2499/25"), exact("1/3")
    far = exact("2501/25")
    mu = 2 * pair * third / (2 * pair + third)
    total = (
        pair * exact("1/16")
        + mu * speed**2 / 2
        - strength * pair**2 / apart
        - 2 * strength * pair * third / far
    )
    floor = -strength**2 * pair**3 / 16
    ring = exact("4/5")
    pull = strength * (2 * pair + third)
    near_squared = ring**2 / 4 + high**2
    in_window = floor < total < 0
    beats_ring = (speed**2 / 2) ** 2 * near_squared >= pull**2
    least = _least_speed_finds(strength, pair, third, apart, high, speed, total)
    return in_window and beats_ring and not least


@theorem
def the_point_test_holds_wherever_least_speed_finds_something():
    """If kept = v^2 - 2 a / (h - A) > 0 for some 0 < A < h, then v^2 h > 2 a, so v^2 / 2 > a / h: (a) with f = 0.

    `least_speed` looks for one such A as its first step, with a = G (2 m + M) for all three masses
    and h the distance to the third, which is the distance from the middle of the pair. So whenever it
    finds a speed in this family, the test (a) holds, for any f, since the ring of width f is farther
    than the point. The other way round fails: see the theorem before.
    """
    speed, room, reach = unknown("v", "m/s"), unknown("h - A", "m", above=0), unknown("A", "m", above=0)
    with given(
        speed**2 * room > 2 * _pull,
        example=[
            reach == quantity("1 m"),
            room == quantity("7 m"),
            speed == quantity("1 m/s"),
            _pull == quantity("1 m^3 s^-2"),
        ],
    ):
        show(speed**2 * (room + reach) > 2 * _pull, using=[speed**2 * reach >= 0])
        return True


# --- Test (b): the ring of width R is too much for a third that is too slow. ---


@theorem
def the_pull_on_the_third_is_at_least_that_of_a_ring():
    """a h / d^3 >= a h / S^3 for h >= 0, if r <= R, where S^2 = R^2 / 4 + h^2: the ring of width R.

    In the form of `a_third_that_is_too_slow_turns_back`: `gain S^3 <= -a h`.
    """
    d, s = unknown("d", "m", above=0), unknown("S", "m", above=0)
    r, h, gain = unknown("r", "m", above=0), unknown("h", "m"), unknown("a", "m/s^2")
    with given(
        r <= _wide,
        h >= 0,
        d**2 >= r**2 / 4 + h**2,
        d**2 <= r**2 / 4 + h**2,
        s**2 >= _wide**2 / 4 + h**2,
        s**2 <= _wide**2 / 4 + h**2,
        gain * d**3 >= -_pull * h,
        gain * d**3 <= -_pull * h,
        example=[
            r == quantity("10 m"),
            _wide == quantity("18 m"),
            h == quantity("12 m"),
            d == quantity("13 m"),
            s == quantity("15 m"),
            _pull == quantity("1 m^3 s^-2"),
            gain == exact("-12/2197") * quantity("1 m s^-2"),
        ],
    ):
        show(s**2 >= d**2, using=[(_wide - r) * (_wide + r) >= 0])
        show(s >= d, using=[(s - d) * (s + d) >= 0])
        show(s**3 >= d**3, using=[(s - d) * (s**2 + d * s + d**2) >= 0])
        show(gain <= 0, using=[_pull * h >= 0])
        return show(
            gain * s**3 <= -_pull * h,
            using=[-gain >= 0, s**3 - d**3 >= 0, gain * d**3 == -_pull * h],
        )


@theorem
def a_third_that_is_too_slow_turns_back():
    """While v >= 0, q - (v^2 / 2 - a / S) stays >= 0, if it is so at the start, with S the ring of R.

    The energy of the ring of width R, v^2 / 2 - a / S, changes by v (gain + a h / S^3), which is not
    above 0 while v >= 0. **That v >= 0 is assumed here, and it is the case that is looked at**: the
    third is still going up, and the theorem says what that costs. The same is true of h >= 0.
    `q` is any number that is at least the energy of the ring at the start.
    """
    high, speed, gain = unknown("h", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
    top, start, scale = unknown("q", "m^2 s^-2"), unknown("h0", "m"), unknown("L", "m", above=0)
    far = sqrt(_wide**2 / 4 + high**2)
    with given(start >= 0):
        return lasts(
            [(high, speed), (speed, gain)],
            always=[high > -scale],
            never_falls=[top - (speed**2 / 2 - _pull / far) >= 0, high - start >= 0],
            throughout=[gain * far**3 <= -_pull * high, speed >= 0, high >= 0],
        )


@theorem
def a_slow_third_is_nearer_than_the_goal():
    """If q + a / S_H < 0 and q >= v^2 / 2 - a / S, then S < S_H: the ring at h is nearer than at H."""
    top, speed = unknown("q", "m^2 s^-2"), unknown("v", "m/s")
    far, goal = unknown("S", "m", above=0), unknown("S_H", "m", above=0)
    near, then = unknown("u", "m^2 s^-2", above=0), unknown("u_H", "m^2 s^-2", above=0)
    with given(
        near * far >= _pull,
        near * far <= _pull,
        then * goal >= _pull,
        then * goal <= _pull,
        top - (speed**2 / 2 - near) >= 0,
        top + then < 0,
        example=[
            far == quantity("5 m"),
            goal == quantity("8.5 m"),
            speed == quantity("0 m/s"),
            top == quantity("-0.15 m^2 s^-2"),
            _pull == quantity("1 m^3 s^-2"),
            near == quantity("0.2 m^2 s^-2"),
            then == exact("2/17") * quantity("1 m^2 s^-2"),
        ],
    ):
        show(near > then, using=[speed**2 >= 0])
        return show(far < goal, using=[near * (goal - far) == (near - then) * goal])


@theorem
def a_nearer_ring_means_less_height():
    """If S < S_H, with S^2 = R^2 / 4 + h^2 and S_H^2 = R^2 / 4 + H^2, then h < H."""
    high, height = unknown("h", "m", above=0), unknown("H", "m", above=0)
    far, goal = unknown("S", "m", above=0), unknown("S_H", "m", above=0)
    with given(
        far < goal,
        far**2 >= _wide**2 / 4 + high**2,
        far**2 <= _wide**2 / 4 + high**2,
        goal**2 >= _wide**2 / 4 + height**2,
        goal**2 <= _wide**2 / 4 + height**2,
        example=[
            high == quantity("3 m"),
            _wide == quantity("8 m"),
            height == quantity("7.5 m"),
            far == quantity("5 m"),
            goal == quantity("8.5 m"),
        ],
    ):
        show(goal**2 > far**2, using=[goal - far, goal + far])
        return show(height > high, using=[height**2 > high**2, height + high])


@theorem
def a_third_that_fails_the_ring_test_turns_back_below_the_height():
    """Test (b). If q = v^2 / 2 - a / S at the start, q + a / S_H < 0, and v > 0, h >= 0, then v hits 0 below H.

    By `a_third_that_is_too_slow_turns_back`, while the third is still going up, q is at least its
    energy of the ring at every later time, with `top` = q. If it were still going up at the height H,
    the energy would be at least -a / S_H > q, by `a_slow_third_is_nearer_than_the_goal`, and
    `a_nearer_ring_means_less_height` says that h < H. So it is not: v reaches 0 at some h < H.
    """
    return (
        the_pull_on_the_third_is_at_least_that_of_a_ring()
        and a_third_that_is_too_slow_turns_back()
        and a_slow_third_is_nearer_than_the_goal()
        and a_nearer_ring_means_less_height()
        and the_pair_stays_between_these()
    )


# --- The two tests at once: what they give, and what they do not. ---


@theorem
def no_ring_test_covers_every_swing():
    """The widest that (b) can be for every swing is not narrow enough, as f < R always.

    A swing that starts at the plane (h = 0) has v^2 / 2 <= (E - e) / mu + 2 a / r, as `E` is the
    pair's energy and the third's: E = pair + mu v^2 / 2 - 4 G m M / r there, pair >= e. For (b) to hold
    at that swing, with r anywhere in f ... R, one needs it for 2 a / f too, which is more than 2 a / R,
    the most that (b) can allow as H grows. Here is the arithmetic, for numbers a, f, R with f < R.
    """
    pull, ring, wide = unknown("a", above=0), unknown("f", above=0), unknown("R", above=0)
    with given(ring < wide, example=[pull == 1, ring == 1, wide == 2]):
        return show(2 * pull / ring > 2 * pull / wide)


@theorem
def between_the_two_tests_there_is_a_gap():
    """For an ellipse of 2 <= r <= 6 and a = 2, a third at h = 4 with v^2 = 9/10 fails both tests.

    (a) with f = 2 needs (v^2 / 2)^2 (f^2 / 4 + h^2) >= a^2: 0.2025 * 17 < 4. (b) needs
    v^2 / 2 < a / sqrt(R^2 / 4 + h^2) = 2 / 5 for some H, and 9/20 > 2/5. So the tests say nothing.
    It is the start of a swing that has no answer from either: the gap that question 8 lives in.
    """
    ring, wide, pull = exact("2"), exact("6"), exact("2")
    high, speed_squared = exact("4"), exact("9/10")
    energy = speed_squared / 2
    fails_a = energy**2 * (ring**2 / 4 + high**2) < pull**2
    fails_b = energy**2 * (wide**2 / 4 + high**2) >= pull**2
    return fails_a and fails_b


# --- What a faster third can be compared with. ---


@theorem
def a_faster_third_has_more_energy_and_passes_more_tests():
    """Same pair, same height, v' > v >= 0: E' - E = mu (v'^2 - v^2) / 2 > 0; (a) is kept, (b) is lost.

    With the same u, u' and h, only h' differs, so E' - E is the difference of mu h'^2 / 2. If (a)
    holds at v it holds at v', as v^2 / 2 only grows. If (b) holds at v' it holds at v. So a start
    below the floor stays below it when it is slower, and `the_third_cannot_get_away` as well.
    """
    mu = 2 * _m * _big / (2 * _m + _big)
    slow, fast = unknown("v", "m/s"), unknown("v'", "m/s")
    ring = unknown("a / sqrt(f^2 / 4 + h^2)", "m^2 s^-2", above=0)
    top = unknown("a / sqrt(R^2 / 4 + h^2)", "m^2 s^-2", above=0)
    with given(slow >= 0, fast > slow, slow**2 / 2 >= ring):
        return (
            show(mu * fast**2 / 2 - mu * slow**2 / 2 > 0, using=[(fast - slow) * (fast + slow) > 0])
            and show(fast**2 / 2 >= ring, using=[fast**2 > slow**2])
            and show(top >= 0)
        )


@theorem
def the_pull_falls_as_the_third_climbs_far_out():
    """x (A + y)^3 >= y (A + x)^3 for y >= x >= A / 2. This is the pull h / d^3 falling when h grows.

    A is r^2 / 4, x is h^2, y is h~^2. The two sides differ by (y - x) (3 A x y + x y (x + y) - A^3),
    and the second factor is not below 0 as x, y >= A / 2. So the pull h / d^3 has its largest value
    at h^2 = r^2 / 8, and falls from there. This is what the comparison below needs.
    """
    rim, x, y = unknown("A", above=0), unknown("x", above=0), unknown("y", above=0)
    with given(y >= x, 2 * x >= rim):
        up, over = 2 * x - rim, 2 * y - rim
        show(up >= 0)
        show(over >= 0)
        show(up * over >= 0, using=[up >= 0, over >= 0])
        show(
            3 * rim * x * y + x * y * (x + y) - rim**3 >= 0,
            using=[
                up * over >= 0,
                rim * up * over >= 0,
                rim * (up + over) >= 0,
                up * over * (up + over) >= 0,
            ],
        )
        return show(
            x * (rim + y) ** 3 >= y * (rim + x) ** 3,
            using=[(y - x) * (3 * rim * x * y + x * y * (x + y) - rim**3) >= 0],
        )


@theorem
def a_cube_keeps_the_order():
    """If p >= q >= 0, then p^3 >= q^3."""
    big, small = unknown("p", above=0), unknown("q", above=0)
    with given(big >= small):
        return show(big**3 >= small**3, using=[(big - small) * (big**2 + big * small + small**2) >= 0])


@theorem
def a_wider_ring_and_a_higher_third_pull_less_in_these_squares():
    """x D^3 >= y E^3 if D >= A + y, E = A + x, y >= x >= A / 2: the square form of a~ >= a.

    D stands for d~^2, E for d^2, A for r^2 / 4, x for h^2, and y for h~^2.
    """
    rim, x, y = unknown("A", above=0), unknown("x", above=0), unknown("y", above=0)
    big, same = unknown("D", above=0), unknown("E", above=0)
    with given(
        y >= x,
        2 * x >= rim,
        big >= rim + y,
        same >= rim + x,
        same <= rim + x,
        example=[rim == 2, x == 1, y == 1, big == 3, same == 3],
    ):
        show(big**3 >= (rim + y) ** 3, using=[big - rim - y >= 0])
        show(x * big**3 >= x * (rim + y) ** 3, using=[big**3 >= (rim + y) ** 3, x >= 0])
        up, over = 2 * x - rim, 2 * y - rim
        show(up >= 0)
        show(over >= 0)
        show(up * over >= 0, using=[up >= 0, over >= 0])
        show(
            3 * rim * x * y + x * y * (x + y) - rim**3 >= 0,
            using=[
                up * over >= 0,
                rim * up * over >= 0,
                rim * (up + over) >= 0,
                up * over * (up + over) >= 0,
            ],
        )
        show(
            x * (rim + y) ** 3 >= y * (rim + x) ** 3,
            using=[(y - x) * (3 * rim * x * y + x * y * (x + y) - rim**3) >= 0],
        )
        return show(x * big**3 >= y * same**3)


@theorem
def a_faster_third_is_pulled_back_no_more():
    """If the pair of the faster third is no narrower (r~ >= r), h~ >= h, and 8 h^2 >= r^2, then a~ >= a.

    The tilde marks the faster third. a d^3 = -p h and a~ d~^3 = -p h~, with p = G (2 m + M), and
    d^2 = r^2 / 4 + h^2, d~^2 = r~^2 / 4 + h~^2. With A = r^2 / 4, x = h^2, y = h~^2, the theorem
    before gives h^2 d~^6 >= h~^2 d^6, and then the roots of both sides give h d~^3 >= h~ d^3.
    **The one fact that is assumed here is r~ >= r.** It is not shown, and it is the one that fails.
    """
    d, dd = unknown("d", "m", above=0), unknown("d~", "m", above=0)
    h, hh = unknown("h", "m", above=0), unknown("h~", "m", above=0)
    a, aa = unknown("a", "m/s^2"), unknown("a~", "m/s^2")
    with given(
        hh >= h,
        dd**3 * h >= hh * d**3,
        a * d**3 >= -_pull * h,
        a * d**3 <= -_pull * h,
        aa * dd**3 >= -_pull * hh,
        aa * dd**3 <= -_pull * hh,
        example=[
            h == quantity("4 m"),
            hh == quantity("4 m"),
            d == quantity("5 m"),
            dd == quantity("5 m"),
            _pull == quantity("1 m^3 s^-2"),
            a == exact("-4/125") * quantity("1 m s^-2"),
            aa == exact("-4/125") * quantity("1 m s^-2"),
        ],
    ):
        show(_pull * (h * dd**3 - hh * d**3) >= 0)
        show((aa - a) * d**3 * dd**3 == _pull * (h * dd**3 - hh * d**3))
        return show(aa >= a, using=[(aa - a) * (d**3 * dd**3) >= 0, d**3 * dd**3 > 0])


@theorem
def squares_in_order_give_roots_in_order():
    """If x D^3 >= y E^3 with x = h^2, y = h~^2, D = d~^2, E = d^2 (all above 0), then h d~^3 >= h~ d^3.

    This joins the two theorems before: `d~^6 = D^3`, and `(h d~^3)^2 >= (h~ d^3)^2`.
    """
    h, hh = unknown("h", "m", above=0), unknown("h~", "m", above=0)
    d, dd = unknown("d", "m", above=0), unknown("d~", "m", above=0)
    with given(
        h**2 * dd**6 >= hh**2 * d**6,
        example=[h == quantity("4 m"), hh == quantity("4 m"), d == quantity("5 m"), dd == quantity("5 m")],
    ):
        show((h * dd**3) ** 2 >= (hh * d**3) ** 2)
        return show(h * dd**3 >= hh * d**3, using=[h * dd**3 + hh * d**3 > 0])


@theorem
def a_faster_third_stays_ahead_if_the_pair_is_no_narrower():
    """While dh = h~ - h >= 0 and dv = v~ - v > 0 (the third is faster at the start), and the pair of the faster is no narrower, they stay so.

    `gap` is dh, `rate` is dv, and `bend` is a~ - a, which is not below 0 by the theorem before, while
    h~ >= h, r~ >= r, and 8 h^2 >= r^2. **Two things are assumed**, both of them in `throughout`: that
    r~ - r >= 0 at every time, and the bend. The second holds as long as h stays above r / sqrt(8), which
    is so if it starts above R / sqrt(8), where R bounds r for ever, and while v > 0. The first is the
    open one: see `the_widths_are_not_kept_in_order`. For M = 0 it is shown: see below.
    """
    gap, rate, bend = unknown("dh", "m"), unknown("dv", "m/s"), unknown("da", "m/s^2")
    wider, scale = unknown("r~ - r", "m"), unknown("L", "m", above=0)
    first = unknown("dv0", "m/s", above=0)
    with given(first > 0):
        return lasts(
            [(gap, rate), (rate, bend)],
            always=[gap > -scale, rate > 0],
            never_falls=[gap >= 0, rate - first >= 0],
            throughout=[bend >= 0, wider >= 0],
        )


@theorem
def the_widths_are_not_kept_in_order():
    """r'' falls as r grows, at a circular pair: two pairs, one at 8 and one at 9, that differ only in r.

    G = m = M = 1, 16 L^2 = 16, and the third far out, d >= 100. Then r'' (9) < r'' (8). So the law
    does not keep the order of r~ and r, and the comparison above cannot be shown by the usual
    argument for a system in which each part pulls the other up. With the same pair at the start,
    r~ = r at first, and the faster third lifts r~ above r; but later the pair swings, and r~ may fall
    below r. A float run of random starts (not part of this program) saw it in 4 of 300. So the
    claim "the faster third has the wider pair" is **not shown, and probably false**; no `sorry` says
    it, as it is not a step that is needed to be true.
    """
    near, next_ = unknown("d8", "m", above=0), unknown("d9", "m", above=0)
    with given(
        near >= 100,
        next_ >= 100,
        example=[near == quantity("100.5 m"), next_ == quantity("101 m")],
    ):
        narrow = exact("16") / 8**3 - exact("2") / 8**2 - exact("8") / near**3
        broad = exact("16") / 9**3 - exact("2") / 9**2 - exact("9") / next_**3
        return show(
            broad < narrow, using=[exact("8") / near**3 <= exact("8") / 100**3, exact("9") / next_**3 >= 0]
        )


# --- M = 0: Sitnikov's problem. The pair is Kepler's, and the third is a test body. ---


@theorem
def with_the_third_of_mass_zero_the_pair_does_not_feel_it():
    """With M = 0, r'' = 16 L^2 / r^3 - 2 G m / r^2: it has no h in it, so the pair is Kepler's.

    The same pair at the start has the same r at every time, whatever the third does, as r is the
    solution of one equation of its own. (That a solution of this equation is one is by hand.) So
    `r~ = r`, which was the open assumption above, is true here.
    """
    r = sqrt(4 * (_ux**2 + _uy**2))
    spin = _ux * _vy - _uy * _vx
    with given(_ux**2 + _uy**2 > 0, 4 * (_ux**2 + _uy**2) > 0):
        k = 2 * _g * _m / r**3
        rates = [(_ux, _vx), (_uy, _vy), (_vx, -k * _ux), (_vy, -k * _uy)]
        rdot = 4 * (_ux * _vx + _uy * _vy) / r
        return show(
            change(rdot, rates) == 16 * spin**2 / r**3 - 2 * _g * _m / r**2,
            using=[r**2 == 4 * (_ux**2 + _uy**2)],
        )


@theorem
def a_circular_pair_has_no_pull_in_or_out_left():
    """r'' = 0 when 8 L^2 = G m r, which is r = 8 L^2 / (G m): the pair stays at that r."""
    r, spin = unknown("r", "m", above=0), unknown("L", "m^2/s")
    with given(
        8 * spin**2 >= _g * _m * r,
        8 * spin**2 <= _g * _m * r,
        example=[
            r == quantity("8 m"),
            spin == quantity("1 m^2/s"),
            _g == quantity("1 m^3 kg^-1 s^-2"),
            _m == quantity("1 kg"),
        ],
    ):
        return show(16 * spin**2 / r**3 - 2 * _g * _m / r**2 == 0)


@theorem
def the_third_of_mass_zero_over_a_circular_pair_keeps_its_energy():
    """E3 = v^2 / 2 - 2 G m / sqrt(r0^2 / 4 + h^2) has E3' = 0 when r stays at r0."""
    high, speed = unknown("h", "m"), unknown("v", "m/s")
    ring = unknown("r0", "m", above=0)
    near = sqrt(ring**2 / 4 + high**2)
    rates = [(high, speed), (speed, -2 * _g * _m * high / near**3)]
    return show(change(speed**2 / 2 - 2 * _g * _m / near, rates) == 0)


@theorem
def the_third_of_mass_zero_over_an_ellipse_gains_energy_as_the_pair_widens():
    """E3' = G m r r' / (2 d^3): it is 0 only where r r' = 0. It gains while the pair opens."""
    high, speed = unknown("h", "m"), unknown("v", "m/s")
    pair, opening = unknown("r", "m", above=0), unknown("r'", "m/s")
    near = sqrt(pair**2 / 4 + high**2)
    rates = [(high, speed), (speed, -2 * _g * _m * high / near**3), (pair, opening)]
    return show(
        change(speed**2 / 2 - 2 * _g * _m / near, rates)
        == _g * _m * pair * opening / (2 * near**3)
    )


@theorem
def one_question_settles_every_start_of_a_third_of_mass_zero_over_a_circular_pair():
    """With M = 0 and r = r0 for ever, ring f = R = r0. Ask: is v^4 (r0^2 / 4 + h^2) >= 16 G^2 m^2?

    That is E3 >= 0, with a = 2 G m, squared. *Yes:* test (a) with f = r0, so the third passes every
    height, even at E3 = 0 (the case `a_speed_over_the_pull_is_at_least_this` covers). *No:* test (b)
    holds for every H with sqrt(r0^2 / 4 + H^2) > a / -E3, as then q + a / S_H < 0 with q = E3. So the
    third turns back below that H, at every swing, since the law is odd in h and E3 does not change
    (`..._keeps_its_energy`). The third passes through the plane, where d = r0 / 2 > 0, so nothing
    meets. The motion goes on for ever, as it is Kepler's two bodies and a test body in a bounded field.

    The test is exact: it asks a comparison of whole numbers. Two cases are checked below: the start
    with r0 = 6, h = 4, G m = 1 is at the edge for v^2 = 4/5, and turns back below 80 m for v^2 = 3/4.
    """
    pull, ring, high = exact("2"), exact("6"), exact("4")
    edge, below = exact("4/5"), exact("3/4")
    near_squared = ring**2 / 4 + high**2
    escapes = edge**2 * near_squared >= 16 * (pull / 2) ** 2
    bound_start = below**2 * near_squared < 16 * (pull / 2) ** 2
    energy = below / 2 - pull / exact("5")
    turns_below_80 = energy + pull / 80 < 0 and 80**2 > (pull / -energy) ** 2 - ring**2 / 4
    return (
        escapes
        and bound_start
        and turns_below_80
        and the_third_of_mass_zero_over_a_circular_pair_keeps_its_energy()
        and with_the_third_of_mass_zero_the_pair_does_not_feel_it()
        and a_circular_pair_has_no_pull_in_or_out_left()
        and a_third_that_beats_the_ring_gets_away()
        and a_third_that_fails_the_ring_test_turns_back_below_the_height()
    )


@theorem
def over_an_ellipse_the_third_of_mass_zero_has_oscillating_motions():
    """The pair on an ellipse with eccentricity e > 0 small: some starts of the third have h unbounded,
    and h comes back near the plane at times that grow without end.

    The tests (a) with f = a (1 - e) and (b) with R = a (1 + e) still hold, from the theorems above, as
    r stays between them, but `between_the_two_tests_there_is_a_gap`. In the gap the energy of the
    third changes by `..._gains_energy_as_the_pair_widens`, each time by a small amount, and nothing
    is kept. The existence of such motions is a theorem of Sitnikov (1960), who proved that they exist
    for the restricted problem, and of Alekseev (1968-69) and Moser (1973), who showed that the
    motions can be coded by any sequence of whole numbers. This is a named theorem, not a step here.
    """
    return the_third_of_mass_zero_over_an_ellipse_gains_energy_as_the_pair_widens() and sorry(
        "for the circular pair of two equal masses, with the third of mass 0 on the axis and the pair's "
        "eccentricity e > 0 small enough, there are starts with limsup |h| = infinity and "
        "liminf |h| < infinity (Sitnikov 1960; Alekseev 1968-69; Moser 1973)"
    )


# --- What is open, in the half turn with spin and E in the window. ---


@theorem
def at_the_floor_the_third_has_no_energy_to_spare():
    """If E = e, the energy of the third alone, mu h'^2 / 2 - 2 G m M / d, is not above 0, at any time.

    That is E = pair + third, with pair >= e = E. So `third` <= 0 and v^2 <= 4 a M ... / d. A third that
    gets away would then go with a speed that goes to 0, and the pair would have to go to its floor, a
    circle, at the same time. Whether any start does is open.
    """
    pair, third = unknown("pair", "kg m^2 s^-2"), unknown("third", "kg m^2 s^-2")
    floor, energy = unknown("floor", "kg m^2 s^-2", above=0), unknown("E", "kg m^2 s^-2")
    with given(pair + floor >= 0, energy + floor >= 0, energy + floor <= 0, energy >= pair + third):
        shown = show(third <= 0)
        return shown and sorry(
            "at E = e exactly, with L != 0, the third's height h is bounded for ever; or there is "
            "a start with h -> infinity and h' -> 0, for which the pair goes to its circle "
            "r = 8 L^2 / (G m): open"
        )


@theorem
def in_the_window_the_third_turns_back_at_every_swing_or_it_does_not():
    """Branch W. For e < E < 0, L != 0: does every swing turn back, so that h stays bounded?

    **What is shown.** If a swing passes (a), the third gets away: `a_third_that_beats_the_ring_gets_away`.
    If a swing starts with (b) for some H, it turns back below H. Both are tests of one state, so
    both can be asked of a run. What no such test gives, as `no_ring_test_covers_every_swing` shows, is
    that *every* swing turns back, as the pair can be as narrow as f at one swing and as wide as R at
    the next.

    **What is open.** All of: h bounded for ever (they stay together); h unbounded with
    each swing turning back (oscillating motions); h to infinity with no speed to spare. The case
    that is known for the circular pair of mass 0 is that the first and the last are settled by
    one question. There is no start, with M > 0 and the window, that is known to be any of the three
    for every start. Starts with h = 0 and h' = 0 stay (Euler's motion), by
    `a_third_at_rest_in_the_middle_stays` of `for_ever_after`.
    """
    return (
        a_third_that_beats_the_ring_gets_away()
        and a_third_that_fails_the_ring_test_turns_back_below_the_height()
        and no_ring_test_covers_every_swing()
        and between_the_two_tests_there_is_a_gap()
        and sorry(
            "for e < E < 0, L != 0, M > 0: decide for every exact start whether h is bounded for ever, "
            "whether h is unbounded and returns near the plane again and again, or whether h goes "
            "to infinity with no speed to spare; the tests of this program leave a gap, and nothing "
            "that is known fills it"
        )
    )


@theorem
def the_tree_of_mirror_starts():
    """The branches of the tree in the head of this program, each with what is shown of it.

    - P: `without_spin_the_two_collide_if_the_energy_is_below_zero`, with the step that is open.
    - S, below the floor: `below_the_floor_they_stay_together`.
    - S, E at the floor, and in the window: the two theorems above, which end in a `sorry` each.
    - M = 0: the circular pair is settled, and the ellipse leaves a gap and a theorem of others.
    - The comparison of a faster third: `a_faster_third_has_more_energy_and_passes_more_tests`, and
      `a_faster_third_stays_ahead_if_the_pair_is_no_narrower`, which assumes r~ >= r, true for M = 0.
    """
    return (
        without_spin_the_two_collide_if_the_energy_is_below_zero()
        and below_the_floor_they_stay_together()
        and at_the_floor_the_third_has_no_energy_to_spare()
        and in_the_window_the_third_turns_back_at_every_swing_or_it_does_not()
        and one_question_settles_every_start_of_a_third_of_mass_zero_over_a_circular_pair()
        and over_an_ellipse_the_third_of_mass_zero_has_oscillating_motions()
        and a_faster_third_has_more_energy_and_passes_more_tests()
        and a_faster_third_is_pulled_back_no_more()
        and a_faster_third_stays_ahead_if_the_pair_is_no_narrower()
        and the_widths_are_not_kept_in_order()
        and the_ring_test_finds_more_than_least_speed()
        and the_point_test_holds_wherever_least_speed_finds_something()
        and the_spin_of_the_pair_stays_the_same()
    )
