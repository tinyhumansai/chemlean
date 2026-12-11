"""Livelier ways to stay together for ever, where too little energy is not the reason.

`for_ever_after` shows that a mirrored start with too little energy to part stays. Here are more:

1. **Two crossings.** At a crossing the motion run backwards and turned is the motion itself. After
   two of them nothing new happens. `one_lively_swing_stays` and
   `some_motions_without_a_mirror_stay` find a start with two crossings in a small box of starts.
2. **Four directions.** There the spin can be of a kind that no body can carry away.
3. **A formula.** A row that turns like a wheel is a motion in fractions.
4. **A fence** around many starts. This is a plan, and most of its links are open.

**What rests on known theorems.** The prover has no words for "there is a motion", "some point of a
box", or "a closed curve". Such facts are `sorry`s that name the theorem and its source:
`a_motion_goes_on_from_each_state` in `for_ever_after`, `signs_on_opposite_sides_make_a_zero`, and
`a_closed_fence_is_never_crossed`. The bounds of the solver rest on one more in `for_ever_rules`,
about power series. Parts 1 and 2 rest on no others, and part 3 on none.

**What a reader has to check**, as the machine does not: how theorems fit together, which each
docstring says in words, and that `_Box` works out what `two_motions_of_a_box_stay_this_near` shows.
"""

from itertools import product as _product

from chemlean import *

_raw = use("interacting_bodies")
_grown = use("proof_of_the_ellipsoid")
_after = use("for_ever_after")
_fates = use("three_body_fates")
_escapes = use("for_ever_escapes")

_HALF = exact("1/2")


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _size(arrow):
    return sqrt(sum(a**2 for a in arrow))


def _less(one, other):
    return [a - b for a, b in zip(one, other, strict=True)]


def _plus(one, other):
    return [a + b for a, b in zip(one, other, strict=True)]


def _times(number, arrow):
    return [number * a for a in arrow]


# --- Run backwards and turned, a motion is again a motion. ---
#
# `_turned` gives an arrow of the same length. With sign 1 it is seen in a flat mirror that stands
# across k. With sign -1 it is turned half round, about k.


def _turned(arrow, k, sign, square=None):
    """sign (v - 2 (v.k) k / |k|^2). `square` is |k|^2, if it is known in a shorter form."""
    share = 2 * _dot(arrow, k) / (_dot(k, k) if square is None else square)
    return [sign * (v - share * x) for v, x in zip(arrow, k, strict=True)]


def _same(one, other):
    """Two arrows are the same, part by part."""
    return all(show(a == b) for a, b in zip(one, other, strict=True))


_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_masses = [unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3)]
_p, _q = _arrow("p", "m"), _arrow("q", "m")  # From the first body to the second, and the third.
_p_rate, _q_rate = _arrow("p'", "m/s"), _arrow("q'", "m/s")
_k, _l = _arrow("k", "m"), _arrow("l", "m")  # The ways across which the mirrors stand.


def _gains(ways, sizes, strength=_strength, masses=_masses):
    """How fast p' and q' change, for the arrows p, q, and q - p, and their lengths."""
    one, two, three = masses
    a, b, c = (_times(strength / d**3, way) for way, d in zip(ways, sizes, strict=True))
    return (
        [-(one + two) * x - three * y + three * z for x, y, z in zip(a, b, c, strict=True)],
        [-(one + three) * y - two * x - two * z for x, y, z in zip(a, b, c, strict=True)],
    )


@theorem
def a_turned_arrow_is_as_long():
    """All lengths and angles stay the same. Turned twice the same way, an arrow is as before."""
    with given(_dot(_k, _k) > 0):
        return all(
            show(_dot(_turned(_p, _k, sign), _turned(_q, _k, sign)) == _dot(_p, _q))
            and _same(_turned(_turned(_p, _k, sign), _k, sign), _p)
            for sign in (1, -1)
        )


@theorem
def the_pulls_are_those_of_the_library():
    """`_gains` is what the gravity of the library gives for p and q, wherever the three are."""
    place, still = _arrow("x", "m"), [quantity("0 m/s")] * 3
    places = (place, _plus(place, _p), _plus(place, _q))
    three = [_raw.body(m, x, still) for m, x in zip(_masses, places, strict=True)]
    ways = _p, _q, _less(_q, _p)
    with given(*(_size(way) > 0 for way in ways)):
        pull, gains = _raw.gravity(_strength), []
        for one in three:
            pulls = [pull(one, other) for other in three if other is not one]
            gains.append([sum(forces) / one.mass for forces in zip(*pulls, strict=True)])
        found = _gains(ways, [_size(way) for way in ways])
        return _same(_less(gains[1], gains[0]), found[0]) and _same(
            _less(gains[2], gains[0]), found[1]
        )


@theorem
def the_pulls_turn_with_the_bodies():
    """Turn three bodies, and the change of p' and of q' turns the same way.

    The three distances are not changed, by `a_turned_arrow_is_as_long`. Speeds are not in the law.
    So a motion run backwards obeys it too: it reverses each velocity, but not how fast that
    changes. If p(t) is a motion, then so is p(2 a - t) turned, for every moment a.
    """
    ways = _p, _q, _less(_q, _p)
    sizes = [unknown(f"d{i}", "m", above=0) for i in (12, 13, 23)]
    with given(_dot(_k, _k) > 0):
        return all(
            _same(_turned(way, _k, sign), other)
            for sign in (1, -1)
            for way, other in zip(
                _gains(ways, sizes),
                _gains([_turned(way, _k, sign) for way in ways], sizes),
                strict=True,
            )
        )


# --- Crossings. ---
#
# A crossing is a moment at which some turning keeps p and q, and reverses p' and q'. Then the
# motion that is run backwards from there and turned starts just as the true one goes on.


@theorem
def a_row_that_moves_straight_across_is_a_crossing():
    """The turning is half a turn about the row. Here q = s p, and p' and q' are across p."""
    with given(_dot(_p, _p) > 0):
        share = unknown("s")
        across = [_less(v, _times(_dot(v, _p) / _dot(_p, _p), _p)) for v in (_p_rate, _q_rate)]
        return (
            _same(_turned(_p, _p, -1), _p)
            and _same(_turned(_times(share, _p), _p, -1), _times(share, _p))
            and all(show(_dot(v, _p) == 0) for v in across)
            and all(_same(_turned(v, _p, -1), _times(-1, v)) for v in across)
        )


@theorem
def a_third_at_rest_when_the_two_are_nearest_is_a_crossing():
    """With a mirror as in `stays_together_is_right`, seen from between the equal two.

    The axis is z, `out` is the arrow between the two, and it neither grows nor shrinks, so that
    out' is across it. The third is at a height on the axis, and at rest. The mirror stands across
    out'. It keeps `out` and the height, and reverses out'. Each of p and q is made of these.
    """
    none, high = quantity("0 m"), unknown("height", "m")
    out = [unknown("out x", "m"), unknown("out y", "m"), none]
    pace = unknown("pace", "s^-1")  # out' is this times `out`, turned by a quarter.
    turn = [-out[1], out[0], none]
    with given(_dot(turn, turn) > 0, pace != 0):
        return (
            show(_dot(out, turn) == 0)
            and _same(_turned(out, turn, 1), out)
            and _same(_turned([none, none, high], turn, 1), [none, none, high])
            and _same(_turned(_times(pace, turn), turn, 1), _times(-pace, turn))
        )


@theorem
def a_crossing_seen_from_another_is_a_crossing():
    """If R turns the motion at one crossing and S at the next, then R S R does at the turned one.

    R S turns v as S' R does, where S' is the turning of the same kind about R of its way. S keeps
    p and q and reverses p' and q'. So S' does that to R p, R q, -R p', and -R q'.
    """
    with given(_dot(_k, _k) > 0, _dot(_l, _l) > 0):
        square = _dot(_l, _l)
        seen = [_turned(_l, _k, sign) for sign in (1, -1)]
        return all(
            show(_dot(way, way) == square)
            and _same(
                _turned(_turned(_p, _l, kind), _k, sign),
                _turned(_turned(_p, _k, sign), way, kind, square),
            )
            for sign, way in zip((1, -1), seen, strict=True)
            for kind in (1, -1)
        )


@theorem
def crossings_come_back_for_ever():
    """With crossings at 0 and at T, there is one at n T for every whole n from 0 up.

    The motion about n T is the one before it, run backwards and turned. So the crossing at
    (n - 1) T is seen again as long after n T as it was before, by
    `a_crossing_seen_from_another_is_a_crossing`.
    """
    before, now, count = unknown("last crossing", "s"), unknown("crossing", "s"), unknown("n")
    gap = unknown("T", "s", above=0)
    return repeats(
        [(before, now), (now, 2 * now - before), (count, count + 1)],
        start=[(before, 0 * gap), (now, gap), (count, 1)],
        keeps=[now == count * gap, before == (count - 1) * gap],
    )


@theorem
def every_moment_folds_back_to_the_first_stretch():
    """The distances at any time t > 0 are those at some time from 0 to T.

    Say t is from n T to (n + 1) T. By the crossing at n T they are the same at 2 n T - t, which is
    from (n - 1) T to n T. Do this n times. `left` counts how often it can still be done.
    """
    time, left, whole = unknown("t", "s"), unknown("left"), unknown("n")
    gap, late = unknown("T", "s", above=0), unknown("late", "s")
    with given(late >= 0, late <= gap):
        return repeats(
            [(time, 2 * left * gap - time), (left, left - 1)],
            start=[(time, whole * gap + late), (left, whole)],
            keeps=[time >= left * gap, time <= (left + 1) * gap],
        )


@theorem
def two_crossings_make_three_bodies_stay():
    """After two crossings no distance is new. So the three stay together, and nothing collides.

    At a crossing the motion that is run backwards and turned agrees with the true one, in p, q, p',
    and q'. Seen from the common centre, these give all places and velocities. Both obey gravity, so
    they are the same for as long as both last. A motion can only end
    in a collision. Say it ended at some time. Until then all distances are those of the first
    stretch, and those are all above some f > 0, as nothing collides there. So it does not end.

    This is for any masses. It needs a motion from one crossing to the next without a collision.
    """
    return (
        a_turned_arrow_is_as_long()
        and the_pulls_are_those_of_the_library()
        and the_pulls_turn_with_the_bodies()
        and _after.a_start_has_one_motion()
        and a_crossing_seen_from_another_is_a_crossing()
        and crossings_come_back_for_ever()
        and every_moment_folds_back_to_the_first_stretch()
        and _after.only_a_collision_can_end_the_motion()
    )


@theorem
def a_row_that_comes_back_stays():
    """Three in a row that all move straight across it, twice, stay together for ever."""
    return (
        a_row_that_moves_straight_across_is_a_crossing() and two_crossings_make_three_bodies_stay()
    )


# --- Some start in a small box has a second crossing. ---
#
# A start has one, two, or three numbers that can be chosen, such as speeds. A box holds all starts
# with each number within `width` of the one in the middle. The solver follows its corners, up to
# the end of one step. Some numbers have to be 0 then, such as how fast two distances grow. Bounds
# on how the other starts of the box move say that they are all 0 at once for one of them.

_PAIRS = ((0, 1), (0, 2), (1, 2))
_ONE = quantity("1")  # Masses, places, and velocities have no units in this part. G is 1.
_FINE = 2**240  # Bounds are kept to this fraction.


def _up(x):
    """A short number that is at least x."""
    return exact(-(-x.numerator * _FINE // x.denominator)) / _FINE


def _root(x):
    """A short number that is at least the root of x."""
    return _up(sqrt(x * _ONE).most)


def _across(one, other):
    """The area of two arrows in a plane. It is 0 if they point the same way, or opposite ways."""
    return one[0] * other[1] - one[1] * other[0]


def _ways(name, bodies):
    """The arrows between the places, or the velocities, of each pair."""
    return {(i, j): _less(getattr(bodies[j], name), getattr(bodies[i], name)) for i, j in _PAIRS}


class _Box:
    """The motions of a box of starts, up to a step of the solver that all corners end together.

    `start` gives the bodies for the numbers, and has to be a straight line in each. These bounds
    are worked out, with U for places and V for velocities as in the solver. U is the root of the
    sum of m |difference|^2 over the bodies, so a pair differs by at most `light` times U.

    - `off` and `slip`: U and V between any two motions of the box.
    - `bend` and `turn`: U and V between one of them and the mix of the corners that it starts as.
    - `floor` and `ceiling`: the least and the greatest distance, at any time up to the end.

    `two_motions_of_a_box_stay_this_near` says why they hold.
    """

    def __init__(self, start, middle, width, steps):
        self.signs = list(_product((-1, 1), repeat=len(middle)))
        corners = [
            start([x + sign * width for x, sign in zip(middle, row, strict=True)])
            for row in self.signs
        ]
        self.masses = masses = [one.mass.value for one in corners[0]]
        both = [(masses[i], masses[j]) for i, j in _PAIRS]
        light = [_root((a + b) / (a * b)) for a, b in both]
        force = [_root(a * b * (a + b)) for a, b in both]
        off, slip = self._widest(corners, "place"), self._widest(corners, "velocity")
        bend = turn = exact(0)
        before, bodies, floors, ceilings = exact(0), corners[0], [], []
        runs = [_fates.follow(corner, _ONE, steps, 192) for corner in corners]
        for now in zip(*runs, strict=True):
            if len({clock.value for clock, _ in now}) > 1:
                raise ChemError("the corners took different steps, so make the box smaller")
            clock = now[0][0].value
            apart = [_size(way) for way in _ways("place", bodies).values()]
            near = [d.least * exact("119/128") for d in apart]
            floors.append(min(near))
            ceilings.append(max(d.most for d in apart) * exact("137/128"))
            step = clock - before
            a, b, c = (2 * sum(two) / d**3 for two, d in zip(both, near, strict=True))
            stiff = _up(max(a + b, a + c, b + c))
            angle = stiff * step**2
            even = 1 + angle / 2 + angle**2 / 23
            odd = step * (1 + angle / 6 + angle**2 / 117)
            off, slip = _up(off * even + slip * odd), _up(slip * even + off * stiff * odd)
            turn += step * sum(
                f * 3 * (g * off) ** 2 / d**4 for f, g, d in zip(force, light, near, strict=True)
            )
            bend, turn = _up(bend * even + turn * odd), _up(turn * even + bend * stiff * odd)
            wide = any((off + bend) * g * 128 > d.least for g, d in zip(light, apart, strict=True))
            if angle * 25 > 1 or wide:
                raise ChemError("the box is too wide for these bounds")
            before, bodies = clock, now[0][1]
        self.time, self.floor, self.ceiling = before, min(floors), max(ceilings)
        self.light = dict(zip(_PAIRS, light, strict=True))
        self.gaps = {"place": (off, bend), "velocity": (slip, turn)}
        self.last = [corner for _, corner in now]

    def _widest(self, corners, name):
        """At least U, or V, between any two starts of the box."""
        return max(
            _root(
                sum(
                    m * _dot(gap, gap).value
                    for m, a, b in zip(self.masses, one, two, strict=True)
                    for gap in [_less(getattr(a, name), getattr(b, name))]
                )
            )
            for one, two in _product(corners, repeat=2)
        )

    def measure(self, corner, product, *arrows):
        """A product of two arrows for a corner, and how far the mix of these can be from the truth.

        An arrow is "place" or "velocity" and the pairs whose arrows are added up, or plain numbers.
        """
        found = []
        for arrow in arrows:
            if isinstance(arrow[0], str):
                name, *pairs = arrow
                ways = _ways(name, self.last[corner])
                share = sum(self.light[pair] for pair in pairs)
                way = [sum(parts) for parts in zip(*(ways[p] for p in pairs), strict=True)]
                found.append((way, *(share * gap for gap in self.gaps[name])))
            else:
                found.append((arrow, exact(0), exact(0)))
        (one, off, bend), (two, its_off, its_bend) = found
        size, its_size = (_root((_dot(way, way) * _ONE).most) for way in (one, two))
        gap = bend * (its_size + its_off) + (size + off) * its_bend + bend * its_bend
        return product(one, two), gap + off * its_off

    def all_zero_somewhere(self, *measures):
        """Whether these are all 0 at the end for some start of the box.

        There are as many of them as numbers. They are mixed, with weights that are found by
        solving for the numbers, so that each mix follows one number. It has to be above 0 on the
        side of the box where that number is greatest, and below 0 on the other side.
        """
        count = len(measures)
        rows = [[self.measure(k, *m) for m in measures] for k in range(len(self.signs))]
        slopes = [
            [
                sum(signs[j] * row[i][0] for signs, row in zip(self.signs, rows, strict=True)).value
                for j in range(count)
            ]
            for i in range(count)
        ]
        weights = _inverse(slopes)
        _inverse(weights)  # It has one, so if all mixes are 0, then so are all measures.
        for signs, row in zip(self.signs, rows, strict=True):
            for sign, mix in zip(signs, weights, strict=True):
                value = sign * sum(w * x for w, (x, _) in zip(mix, row, strict=True))
                if not value.least > sum(
                    abs(w) * gap for w, (_, gap) in zip(mix, row, strict=True)
                ):
                    return False
        return True


def _inverse(rows):
    """Close to the inverse of a matrix. A matrix that has none is refused."""
    count = len(rows)
    rows = [[*row, *(exact(int(i == j)) for j in range(count))] for i, row in enumerate(rows)]
    for i in range(count):
        best = max(range(i, count), key=lambda k: abs(rows[k][i]))
        rows[i], rows[best] = rows[best], rows[i]
        if not rows[i][i]:
            raise ChemError("the numbers do not settle what has to be 0")
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for k in range(count):
            if k != i:
                rows[k] = [x - rows[k][i] * y for x, y in zip(rows[k], rows[i], strict=True)]
    return [[_up(x) for x in row[count:]] for row in rows]


def _three(masses, places, velocities):
    return [
        _fates.body(exact(m) * _ONE, _times(_ONE, place), _times(_ONE, velocity))
        for m, place, velocity in zip(masses, places, velocities, strict=True)
    ]


@theorem
def two_motions_of_a_box_stay_this_near():
    """Why `off`, `slip`, `bend`, `turn`, `floor`, and `ceiling` in `_Box` are right.

    **The distance.** In a step an arrow changes by at most 1/16 of its length, as the older solver
    plans it. Motions and mixes of the corners differ from the first corner by at most 1/128 of it,
    as `wide` checks. So r is from 119/128 to 137/128 of the distance before the step.

    **Two motions.** U' <= V and V' <= s U, with s the largest sum over two pairs of 2 (m1 + m2) /
    r^3, just as in `the_bounds_of_the_older_solver_hold`. So `even` and `odd` bound the growth.

    **The mix.** Take the weights that make a start out of the corners, and mix the corner motions
    with the same weights at every time. At the start the two agree, as the start is a straight line
    in each number. Later the change of a pull along a straight line cancels in the mix. What is
    left for a pair is at most half of 6 / r^4 times the square of `light` times U. It counts by
    `force`. This is what is added to `turn`.

    Up to the first time at which a check would fail all of this holds, so there is no such time.
    """
    return (
        1 - exact("1/16") - exact("1/128") == exact("119/128")
        and 1 + exact("1/16") + exact("1/128") == exact("137/128")
        and _escapes.the_bounds_of_the_older_solver_hold()
        and _escapes.the_older_growth_is_safe()
        and _grown.an_error_stays_below_the_guess()
        and _grown.a_matrix_is_no_larger_than_its_largest_row()
        and _grown.an_arrow_is_no_longer_than_the_mass_norm_allows()
        and _grown.the_second_change_is_at_most_6_over_the_fourth()
        and _grown.a_wrong_pull_counts_as_said()
    )


@theorem
def a_product_of_a_mix_is_off_by_at_most_this():
    """`gap` in `measure`: from the mix of the products to the product of the true arrows.

    For two corners with weights w and 1 - w, the mix of a b is the product of the mixes and
    w (1 - w) (a1 - a2) (b1 - b2). For more corners it is the mix of what each is off by, times the
    same for b, so it is at most `off` times `its_off`. The rest is how far the truth is from the
    mixes A and B, which are at most |a| + off and |b| + its_off long. Parts of arrows add up.
    """
    weight = unknown("w")
    a, a2, b, b2 = (unknown(x) for x in ("a1", "a2", "b1", "b2"))
    mix, its_mix = weight * a + (1 - weight) * a2, weight * b + (1 - weight) * b2
    left = weight * (1 - weight) * (a - a2) * (b - b2)
    one, two = unknown("A"), unknown("B")
    off, its_off = unknown("a - A"), unknown("b - B")
    return show(weight * a * b + (1 - weight) * a2 * b2 == mix * its_mix + left) and show(
        (one + off) * (two + its_off) - one * two == off * two + one * its_off + off * its_off
    )


@theorem
def signs_on_opposite_sides_make_a_zero():
    """The known theorem behind `all_zero_somewhere`. The prover has no words for it."""
    return sorry(
        "if n numbers depend on the points of a box in n directions without jumps, and the k-th is "
        "below 0 on all of one side in direction k and above 0 on all of the opposite side, then "
        "all are 0 at once at some point of the box (Poincare and Miranda; C. Miranda, "
        "Un'osservazione su un teorema di Brouwer, Boll. Un. Mat. Ital. 3, 1940)"
    )


@theorem
def a_box_holds_a_start_with_all_of_them_zero():
    """What `all_zero_somewhere` says is true.

    A start on one side of the box is a mix of the corners of that side. At each of these the mix of
    measures has the right sign, with more to spare than any start on that side can be off. The
    measures depend on the start without jumps: `off` and `slip` grow from what they are at the
    start by factors that are the same for every smaller box.
    """
    return (
        two_motions_of_a_box_stay_this_near()
        and a_product_of_a_mix_is_off_by_at_most_this()
        and signs_on_opposite_sides_make_a_zero()
    )


# --- A lively swing. ---

_REST = (
    (_dot, ("place", (0, 1)), ("velocity", (0, 1))),
    (_dot, ("velocity", (0, 2), (1, 2)), (exact(0), exact(0), exact(1))),
)
_SWING = exact("0.4948791972480645873758"), exact("2.3231400743590847149066")
_SMALL = exact(10) ** -13


def _swing(numbers):
    """A pair at 1/2 and -1/2 that moves across at a pace, and a third thrown up in the middle."""
    (pace, speed), o = numbers, exact(0)
    return _three(
        (1, 1, "1/10"),
        ((_HALF, o, o), (-_HALF, o, o), (o, o, o)),
        ((o, pace, o), (o, -pace, o), (o, o, speed)),
    )


@theorem
def the_third_rests_as_the_two_are_nearest():
    """For some pace and speed within 10^-13 of 0.4948792 and 2.3231401, at one and the same moment.

    The moment is the end of step 87, near 1.06174. Until then all distances are from 0.29 to 1.21.
    """
    box = _Box(_swing, _SWING, _SMALL, 87)
    return (
        a_box_holds_a_start_with_all_of_them_zero()
        and box.all_zero_somewhere(*_REST)
        and box.floor > exact("0.29")
        and box.ceiling < exact("1.21")
    )


@theorem
def the_swing_has_energy_enough_to_part():
    """4 E c^2 is above -G^2 m^5, so `longest_reach` finds nothing for any start in the box.

    The spin c is the pace here. E grows with both numbers, so its least is at the lowest corner,
    and as E is below 0, 4 E c^2 is at least that times the greatest c^2.
    """
    low, high = ([x + sign * _SMALL for x in _SWING] for sign in (-1, 1))
    least, most = (_fates.energy(_swing(x), _ONE) for x in (low, high))
    return (
        most < 0
        and 4 * least * high[0] ** 2 > -1
        and all(_fates.longest_reach(_swing(x), _ONE) is None for x in (low, high))
    )


@theorem
def one_lively_swing_stays():
    """A third that is thrown through the middle of two equal bodies comes back for ever.

    It has energy enough to part, so it stays for another reason than `stays_together_is_right`. At
    the start all are in a row and move across it. At the end of step 87 the third rests and the two
    are nearest. Both are crossings. The mirror stays, and so does the spin, so out' is not 0.

    The start is given by this rule and not by its digits. This says nothing of those next to it.
    """
    return (
        _after.the_mirror_stays()
        and _after.the_spin_stays()
        and a_row_that_moves_straight_across_is_a_crossing()
        and a_third_at_rest_when_the_two_are_nearest_is_a_crossing()
        and the_third_rests_as_the_two_are_nearest()
        and the_swing_has_energy_enough_to_part()
        and two_crossings_make_three_bodies_stay()
    )


# --- Three different masses in a plane. ---

_ROW = (
    (_across, ("place", (0, 1)), ("place", (0, 2))),
    (_dot, ("place", (0, 1)), ("velocity", (0, 1))),
    (_dot, ("place", (0, 2)), ("velocity", (0, 2))),
)
_START = (
    exact("1.0032156787619695655512"),
    exact("1.2323370070627927754804"),
    exact("1.1854715161903280003946"),
)


def _row(numbers):
    """Three in a row at 0, a, and 3. The first is at rest, and the others move across the row."""
    (a, v, w), o = numbers, exact(0)
    return _three((1, "1/2", "1/10"), ((o, o), (a, o), (exact(3), o)), ((o, o), (o, v), (o, w)))


@theorem
def a_row_comes_back():
    """With masses 1, 1/2, and 1/10, a row at 0, a, and 3 comes back as a row.

    The three numbers are a, v, and w, within 10^-13 of 1.0032157, 1.2323370, and 1.1854715. At the
    end of step 93, near 3.46438, both others move straight across the new row, for one start of the
    box. Until then all distances are from 0.92 to 3.6. As the third is not at the first body then,
    it is some number times p away from it.
    """
    box = _Box(_row, _START, _SMALL, 93)
    return (
        a_box_holds_a_start_with_all_of_them_zero()
        and box.all_zero_somewhere(*_ROW)
        and box.floor > exact("0.92")
        and box.ceiling < exact("3.6")
    )


@theorem
def the_row_goes_on_for_ever():
    """Nothing collides before the second row, so the motion of `a_row_comes_back` never ends."""
    return a_row_comes_back() and a_row_that_comes_back_stays()


@theorem
def some_motions_without_a_mirror_stay():
    """For one exact start in a plane with no mirror, the three stay together for ever.

    Its masses are all different, so no turning swaps two of them. It does look the same when run
    backwards. Its numbers are given by a rule, and not by their digits. All distances are from 0.92
    to 3.6 at every time.
    """
    return the_row_goes_on_for_ever()


# --- Four directions: no body can carry the spin away. ---
#
# In four directions the spin L has six parts, one for each pair of directions. `_twist` of L is 0
# for two bodies alone. So if it is not 0, then each pair has to keep some spin of its own.

_PLANES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def _wide_arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyzw"]


def _spin_of(place, velocity):
    """The six parts of the spin of an arrow for each unit of mass."""
    return [place[a] * velocity[b] - place[b] * velocity[a] for a, b in _PLANES]


def _against(one, other):
    """A product of two spins. It is 0 for the spin of one arrow with itself."""
    (a, b, c, d, e, f), (u, v, w, x, y, z) = one, other
    return a * z + f * u - b * y - e * v + c * x + d * w


def _twist(spin):
    return _against(spin, spin) / 2


def _all_spin(bodies):
    """The spin about the common centre: the sum over pairs of m1 m2 / M times that of the pair."""
    every, total = sum(one.mass for one in bodies), [0] * 6
    for i, j in _PAIRS:
        one, two = bodies[i], bodies[j]
        part = _spin_of(_less(two.place, one.place), _less(two.velocity, one.velocity))
        total = _plus(total, _times(one.mass * two.mass / every, part))
    return total


_places = [_wide_arrow(f"x{i}", "m") for i in (1, 2, 3)]
_speeds = [_wide_arrow(f"v{i}", "m/s") for i in (1, 2, 3)]
_wide = [_raw.body(m, x, v) for m, x, v in zip(_masses, _places, _speeds, strict=True)]
_every = sum(_masses)


@theorem
def spin_and_energy_stay_in_four_directions():
    """All six parts of the spin stay the same, and so does the energy, while no two meet."""
    pull, rates = _raw.gravity(_strength), []
    with given(*(_size(_less(_places[j], _places[i])) > 0 for i, j in _PAIRS)):
        for one in _wide:
            pulls = [pull(one, other) for other in _wide if other is not one]
            gains = [sum(forces) / one.mass for forces in zip(*pulls, strict=True)]
            rates += [*zip(one.place, one.velocity, strict=True)]
            rates += [*zip(one.velocity, gains, strict=True)]
        return all(show(change(part, rates) == 0) for part in _all_spin(_wide)) and show(
            change(_fates.energy(_wide, _strength), rates) == 0
        )


# One pair, and the third as seen from the centre of that pair. Every three bodies can be written
# so, with any two of them as the pair.

_m1, _m2, _m3 = _masses
_pair = _m1 + _m2
_out, _out_rate = _wide_arrow("p", "m"), _wide_arrow("p'", "m/s")
_far, _far_rate = _wide_arrow("s", "m"), _wide_arrow("s'", "m/s")
_inner, _outer = _m1 * _m2 / _pair, _m3 * _pair / _every


def _seen_from_the_first():
    """The three, with the first at rest at 0. Only differences count for spin and energy."""
    places = [0 * x for x in _out], _out, _plus(_far, _times(_m2 / _pair, _out))
    speeds = [0 * x for x in _out_rate], _out_rate, _plus(_far_rate, _times(_m2 / _pair, _out_rate))
    return [_raw.body(m, x, v) for m, x, v in zip(_masses, places, speeds, strict=True)]


@theorem
def the_twist_needs_the_spin_of_the_pair():
    """L = n A + k B, with A the spin of the pair and B that of the third, for each unit of mass.

    n = m1 m2 / (m1 + m2) and k = m3 (m1 + m2) / M. A and B have no twist, so the twist of L is
    n times L against A.
    """
    whole = _all_spin(_seen_from_the_first())
    own, other = _spin_of(_out, _out_rate), _spin_of(_far, _far_rate)
    return (
        _same(whole, _plus(_times(_inner, own), _times(_outer, other)))
        and show(_against(own, own) == 0)
        and show(_against(other, other) == 0)
        and show(_twist(whole) == _inner * _against(whole, own))
    )


@theorem
def a_product_of_spins_is_at_most_their_sizes():
    """(L against A)^2 <= |L|^2 |A|^2, as the difference is a sum of squares.

    And |A|^2 is |p|^2 |p'|^2 less (p.p')^2. So twist^2 <= |L|^2 n^2 r^2 |p'|^2.
    """
    one, two = ([unknown(f"{x}{i}") for i in range(6)] for x in "LA")
    paired = [two[5], -two[4], two[3], two[2], -two[1], two[0]]  # L against A is L.paired.
    minors = [one[i] * paired[j] - one[j] * paired[i] for i in range(6) for j in range(i + 1, 6)]
    own = _spin_of(_out, _out_rate)
    return show(
        _dot(one, one) * _dot(two, two) - _against(one, two) ** 2 == sum(x**2 for x in minors)
    ) and show(
        _dot(own, own) == _dot(_out, _out) * _dot(_out_rate, _out_rate) - _dot(_out, _out_rate) ** 2
    )


@theorem
def the_energy_is_that_of_the_pair_and_the_third():
    """E = n |p'|^2 / 2 + k |s'|^2 / 2 - the three pulls. So without the second term it is less."""
    three = _seen_from_the_first()
    with given(*(_size(_less(three[j].place, three[i].place)) > 0 for i, j in _PAIRS)):
        pulls = sum(
            _strength * _masses[i] * _masses[j] / _size(_less(three[j].place, three[i].place))
            for i, j in _PAIRS
        )
        moving = _inner * _dot(_out_rate, _out_rate) + _outer * _dot(_far_rate, _far_rate)
        return show(_fates.energy(three, _strength) == moving / 2 - pulls)


# Now as plain numbers. S stands for twist^2 / |L|^2, and n, r, and v belong to one pair.

_kept = unknown("S", "kg^2 m^4 s^-2", above=0)
_share, _near, _pace = unknown("n", "kg", above=0), unknown("r", "m", above=0), unknown("v", "m/s")
_tug = unknown("G m1 m2", "kg m^3 s^-2", above=0)


@theorem
def a_pair_with_spin_has_an_energy_floor():
    """n v^2 / 2 >= S / (2 n r^2), if S <= n^2 r^2 v^2, which is what the theorems above say.

    And S / (2 n r^2) - G m1 m2 / r is a square less n (G m1 m2)^2 / (2 S).
    """
    with given(_share**2 * _near**2 * _pace**2 - _kept >= 0):
        spare = _share**2 * _near**2 * _pace**2 - _kept
        over = 1 / (2 * _share * _near**2)
        enough = show(
            _share * _pace**2 / 2 - _kept / (2 * _share * _near**2) == spare * over
        ) and show(spare * over >= 0)
    square = (_kept / _near - _tug * _share) ** 2 / (2 * _share * _kept)
    return enough and show(
        _kept / (2 * _share * _near**2) - _tug / _near + _share * _tug**2 / (2 * _kept) == square
    )


@theorem
def the_third_is_near_one_of_the_pair():
    """With `spare` = -E - n (G m1 m2)^2 / (2 S), one of the pair is within D = B / spare of it.

    B is G m3 (m1 + m2). By the theorems above, spare <= G m1 m3 / r13 + G m2 m3 / r23. If both
    distances were more than D, that would be less than B / D.
    """
    one, two = (unknown(f"G m{i} m3", "kg m^3 s^-2", above=0) for i in (1, 2))
    spare, away, more = (
        unknown("spare", "kg m^2 s^-2", above=0),
        unknown("r13 - D", "m", above=0),
        unknown("r23 - D", "m", above=0),
    )
    reach = (one + two) / spare
    return (
        show(one / (reach + away) < one / reach)
        and show(two / (reach + more) < two / reach)
        and show(one / reach + two / reach == spare)
    )


@theorem
def the_nearest_two_are_not_too_near():
    """r > S / (2 n K), where r is the least distance, E < 0, and K = G (m1 m2 + m1 m3 + m2 m3).

    All pulls together are at most K / r, so S / (2 n r^2) <= E + K / r, and that is below K / r.
    """
    all_pulls = unknown("K", "kg m^3 s^-2", above=0)
    lost = unknown("-E", "kg m^2 s^-2", above=0)
    with given(all_pulls / _near - lost - _kept / (2 * _share * _near**2) >= 0):
        return show(_near > _kept / (2 * _share * all_pulls))


def _held_within(bodies, strength):
    """How far apart the three can ever be, or None if this argument does not hold them.

    Each body is within its own D of another one, if its `spare` is above 0. So the three make a
    chain, and the two ends are at most the two largest of the three D apart.
    """
    spin, total = _all_spin(bodies), _fates.energy(bodies, strength)
    if _twist(spin) == 0 * _twist(spin):
        return None
    kept, reaches = _twist(spin) ** 2 / _dot(spin, spin), []
    for k in range(3):
        one, two = (x.mass for i, x in enumerate(bodies) if i != k)
        share, tug = one * two / (one + two), strength * one * two
        spare = -total - share * tug**2 / (2 * kept)
        if not spare > 0 * spare:
            return None
        reaches.append(strength * bodies[k].mass * (one + two) / spare)
    return sum(reaches) - min(reaches)


@theorem
def three_links_make_a_chain():
    """If each body is within D of another, the farthest two are at most two of the D apart.

    Say the third is within D3 of the first, or name the others so that it is. The second is within
    D2 of one of these two. Either way these are two links of a chain, and each distance is at most
    D2 + D3. Here the second is near the third. If it is near the first, only the names differ.
    """
    links = unknown("D2", "m", above=0), unknown("D3", "m", above=0)
    a, b, c = (unknown(f"r{i}", "m", above=0) for i in (12, 13, 23))
    with given(b <= links[1], c <= links[0], a <= b + c):
        return show(a <= sum(links)) and show(b <= sum(links)) and show(c <= sum(links))


@theorem
def speeds_have_a_ceiling_in_four_directions():
    """As in `for_ever_after`: for r >= f each G m1 m2 / r is at most G m1 m2 / f.

    So E, the same for ever, bounds the energy of motion. That and the two theorems it needs are
    for any number of directions: `steps_of_one_length_pass_any_time`, and the known one that a
    motion goes on from each state. So a motion in four directions ends only in a collision, too.
    """
    least, more = unknown("f", "m", above=0), unknown("r - f", "m")
    with given(more >= 0):
        return (
            show(_tug / (least + more) <= _tug / least)
            and _after.steps_of_one_length_pass_any_time()
            and _after.a_motion_goes_on_from_each_state()
        )


@theorem
def three_with_twist_and_little_energy_stay():
    """If each `spare` is above 0, three bodies in four directions stay together for ever.

    `_held_within` gives a length that no distance ever passes. It is worked out from spin and
    energy, and these stay the same. Nothing collides, as the nearest two keep a distance.
    """
    return (
        spin_and_energy_stay_in_four_directions()
        and the_twist_needs_the_spin_of_the_pair()
        and a_product_of_spins_is_at_most_their_sizes()
        and the_energy_is_that_of_the_pair_and_the_third()
        and a_pair_with_spin_has_an_energy_floor()
        and the_third_is_near_one_of_the_pair()
        and the_nearest_two_are_not_too_near()
        and three_links_make_a_chain()
        and speeds_have_a_ceiling_in_four_directions()
    )


@theorem
def one_without_a_mirror_stays_in_four_directions():
    """Three different masses in four directions of space stay within 11.4 of each other for ever.

    G = 1 and the masses are 1, 9/10, 11/10. They start at (1,0,0,0), (-1,0,0,0), (0,0,4/3,0) with
    velocities (0,3/4,0,0), (0,-3/4,0,0), (1/10,0,0,1). As no two masses are equal, nothing mirrors.

    It says nothing of two or three directions, where every spin has no twist and this must fail.
    """
    start = _three(
        (1, "9/10", "11/10"),
        [[exact(x) for x in row] for row in ((1, 0, 0, 0), (-1, 0, 0, 0), (0, 0, "4/3", 0))],
        [
            [exact(x) for x in row]
            for row in ((0, "3/4", 0, 0), (0, "-3/4", 0, 0), ("1/10", 0, 0, 1))
        ],
    )
    within = _held_within(start, _ONE)
    return (
        three_with_twist_and_little_energy_stay() and within is not None and within < exact("11.4")
    )


# --- One start that is written in fractions. ---


@theorem
def a_row_can_turn_like_a_wheel():
    """Masses 41, 328, and 1312 in a row at 0, 1, and 3 can turn at 41/3 (Euler found such rows).

    c and s are the parts of an arrow of length 1 that turns: c' = -w s and s' = w c, with w = 41/3.
    Take p as that arrow, and q as 3 p. Then p' and q' change just as the pulls ask for, at every
    moment. So this is a motion that obeys gravity for ever, with all three distances as they were.
    """
    c, s, zero, pace = unknown("c"), unknown("s"), exact(0), exact("41/3")
    turning, masses = [(c, -pace * s), (s, pace * c)], (exact(41), exact(328), exact(1312))
    p, q = [c, s, 0 * c], [3 * c, 3 * s, 0 * c]
    ways, sizes = (p, q, _less(q, p)), (exact(1), exact(3), exact(2))
    stays = show(change(c**2 + s**2, turning) == zero)
    found = _gains(ways, sizes, exact(1), masses)
    obeys = all(
        _same([change(change(x, turning), turning) for x in way], gain)
        for way, gain in zip((p, q), found, strict=True)
    )
    with given(c**2 + s**2 == 1, example=[c == 1, s == 0]):
        return (
            stays
            and obeys
            and all(show(_dot(way, way) == size**2) for way, size in zip(ways, sizes, strict=True))
        )


@theorem
def one_start_in_fractions_stays():
    """A start in a plane that is written in fractions, with no mirror, stays together for ever.

    G = 1 and the masses are 41, 328, and 1312, at (0, 0), (1, 0), and (3, 0), with velocities
    (0, 0), (0, 41/3), and (0, 41). No two masses are equal, so no turning swaps two of them. From
    this start there is only one motion, and it is the one that turns like a wheel.

    This settles the claim in its first line, by a start that Euler's formula solves. It does not
    settle `two_light_ones_stay_with_a_heavy_one`, the start that was asked about before.
    """
    return a_row_can_turn_like_a_wheel() and _after.a_start_has_one_motion()


@theorem
def two_light_ones_stay_with_a_heavy_one():
    """A start in fractions that no formula solves. Nothing here waits for it."""
    return sorry(
        "open, and we know no method: G = 1, masses 1, 1/1000, 1/1000, at (0,0), (1,0), (-3,0) with"
        " velocities (0,0), (0,1), (0,-577/1000) stay together for ever. KAM theory says that most"
        " starts near it may stay if the small masses are small enough. Bounds on the motion, over"
        " any finite time, hold for near starts too, and some of those may part"
    )


# --- A fence around many lively swings (Theorem B of note 4). ---
#
# The start: G = 1, masses 1, 1, 1/10. The two are at 1/2 and -1/2 and move across at 11/10. The
# third is in the middle and moves up at 1/2. The section: the moments at which the two are nearest.
# With E and c known, the height h of the third and its speed h' then say all. P takes (h, h') to
# what they are the next time that the two are nearest.


@theorem
def the_start_has_energy_enough_to_part():
    """Here c = 11/10 and E = -187/1050, so 4 E c^2 is about -0.862, above -G^2 m^5 = -1.

    Nothing collides, the motion never ends, and the two stay within G m (m + 4 m3) / -E of each
    other, which is below 7.87. Only the third could leave.
    """
    start = _swing((exact("11/10"), _HALF))
    total, spin = _fates.energy(start, _ONE), exact("11/10")
    return (
        _after.the_mirror_stays()
        and _after.the_spin_stays()
        and _after.the_energy_stays_the_same()
        and _after.with_energy_below_zero_the_two_stay_between_these()
        and _after.the_two_never_meet()
        and _after.only_a_collision_can_end_the_motion()
        and agrees(total, exact("-187/1050") * _ONE)
        and 4 * spin**2 * total > -1
        and _fates.longest_reach(start, _ONE) is None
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
def no_fraction_is_the_root_of_5():
    """If p = sqrt(5) k were whole for a whole k > 0, then p - 2 k would be a smaller such k.

    It is above 0, and sqrt(5) times it is 5 k - 2 p, which is whole too. Each time k gets smaller
    by at least 1, as whole numbers do. So after n steps k is at most the first k less n, and still
    above 0. That cannot go on for ever, so there is no such k.
    """
    k, n, first = unknown("k"), unknown("n"), unknown("k at the start", above=0)
    with given(k > 0):
        p = sqrt(5 * k**2)
        again = (
            show(p > 2 * k)
            and show(5 * k > 2 * p)
            and show((5 * k - 2 * p) ** 2 == 5 * (p - 2 * k) ** 2)
        )
    return again and repeats(
        [(k, p - 2 * k), (n, n + 1)],
        start=[(k, first), (n, 0)],
        keeps=[k > 0, k + n <= first],
        each=[p - 2 * k <= k - 1],
        example=[k == 9, n == 0, first == 9],
    )


@theorem
def two_factors_have_a_large_product():
    """Let X = 1390 l - 405 k, so that k w - l is -(X + sqrt(5) k) / 1390.

    X^2 - 5 k^2 is 2780 times the whole number 695 l^2 - 405 k l + 59 k^2. That is not 0, by the
    theorem before, so (X + sqrt(5) k) (X - sqrt(5) k) is at least 2780 in size.
    """
    k, whole, five = unknown("k"), unknown("l"), unknown("sqrt(5)")
    top, number = 1390 * whole - 405 * k, 695 * whole**2 - 405 * k * whole + 59 * k**2
    return (
        show(1390 * (k * (405 - five) / 1390 - whole) == -(top + five * k))
        and show((top + five * k) * (top - five * k) == top**2 - five**2 * k**2)
        and show(top**2 - 5 * k**2 == 2780 * number)
    )


@theorem
def the_share_is_far_from_fractions():
    """w = (405 - sqrt(5)) / 1390, about 0.28976, has |k w - l| >= 1 / (6 k) for all whole k, l.

    This is for k from 1 up. So k turns by w never come close to a whole number of turns. A curve
    that turns by a share like this is hard to break.

    Let y = |X + sqrt(5) k| in the theorem before. Then |X - sqrt(5) k| <= y + 2 sqrt(5) k, so
    2780 <= y (y + 2 sqrt(5) k). The claim is that t = 3 k y is at least 695. If it were less, the
    right side would be too small for any k from 6 up. For k up to 5 the two whole numbers on either
    side of k w are tried, and any other is farther off.
    """
    root, high = sqrt(5 * _ONE), exact("2.2361")
    few = True
    for k in range(1, 6):
        turns = k * (405 - root) / 1390
        low = turns.least // 1
        few = few and all((gap * 6 * k).least >= 1 for gap in (turns - low, low + 1 - turns))
    t, k, five = unknown("t"), unknown("k", above=0), unknown("sqrt(5)", above=0)
    with given(t >= 0, t < 695, five <= high):
        small = show(
            t**2 / 324 + 2 * five * t / 3 < 2780,
            using=[five * t <= high * t, t**2 <= 695 * t],
        )
    with given(k >= 6):
        size = t / (3 * k)
        parts = show(size * (size + 2 * five * k) == t**2 / (9 * k**2) + 2 * five * t / 3)
        less = show(1 / k**2 <= exact("1/36"))
    return (
        no_fraction_is_the_root_of_5()
        and two_factors_have_a_large_product()
        and few
        and root < high
        and small
        and parts
        and less
    )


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

    The curve does not cross itself. P is one to one and without jumps on an open region that holds
    the curve and its inside, as `the_two_come_back_each_time` has to show.

    By hand, from the known facts: P takes the inside to an open set with no edge but the curve,
    and that set is in one piece. So it is all of the inside, or all of the outside. It is not the
    outside, as that has no bound, and what P makes of the curve and its inside has one. Once this
    is so for one return, it is so for any number of them.
    """
    return sorry(
        "known, and the prover has no words for curves: a closed curve in the plane that does not"
        " cross itself has one inside and one outside, each in one piece, and it is the edge of"
        " both (Jordan; Munkres, Topology, 2nd edition, section 63); and a one-to-one map without"
        " jumps from an open set of the plane to the plane takes open sets to open sets"
        " (Brouwer; the same book, section 62)"
    )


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
