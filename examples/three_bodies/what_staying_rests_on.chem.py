"""Why three bodies can stay together for ever: the known reasons, and which a start can have.

`what_staying_needs.chem.py` says what staying is, and what every start that stays must do. Here are
the reasons that are known to be enough, as a tree. **No new start is shown to stay here.** New is
which reasons are ruled out, and what smaller claim is left for a start.

```text
Why does it stay?
1. A wall of energy and spin.
   a. with a mirror and spin, or in four directions    shown in `for_ever_staying`
   b. any other start in two or three directions       RULED OUT for E < 0, one step in words:
                                                       `energy_and_spin_wall_in_no_start`
2. A wall with room to spare: the motion goes inward
   at each point of the edge of a region               RULED OUT for every start (Liouville, a
                                                       textbook fact, and a step in words):
                                                       `no_wall_is_crossed_one_way_only`
3. A shape that never changes (Euler, Lagrange)        shown in `tree_shapes_that_stay`
4. A motion that repeats.
   a. two crossings: turned back, it is itself         `for_ever_staying`: some start in a box is
                                                       one, and nothing says which
   b. a given exact start, and a given period          digits can refute it, and not show it. No
                                                       exact start is known but those of 3
5. A symmetry that leaves two free numbers, and a
   closed curve as a fence (Moser; KAM)                mirrors with spin only: `for_ever_fence`,
                                                       and one start in `for_ever_fence_named`
6. A KAM surface with three or four free numbers       textbook: such starts have a volume, for
                                                       two light bodies and a heavy one. It fences
                                                       nothing, so the start has to be exactly on
                                                       it. OPEN for each exact start
7. The near pair keeps enough spin for ever (one
   number), so the third is held                       enough: shown. That it does: OPEN
8. The near pair never binds as deeply as E at a turn
   of the third (one number at each turn)              enough and needed: shown here, joined by
                                                       reading. That it does: OPEN
```

**What a start must have, to be shown by finitely many digits.** Its exact numbers can show exact
facts, such as a mirror. Let C be all starts with those facts. From digits alone nothing more than a
small box of C around the start is ever known. So the box has to stay: the start must lie *inside*
the starts of C that stay, and not on their edge. With reasons 1, 3, and 5 it does, in the C of that
mirror or shape. With 4 and 6 it does not, or nobody knows. A start with no exact fact has C = all
starts, and then a whole box of starts stays. That is not known for any box in two or three
directions, and would answer a question of Herman with a no (note 7).

**Which exact facts are there?** `kept_by` finds each turn, mirror, or exchange of equal masses that
carries the start to itself, or to itself run backwards. It uses fractions only. A start that has
none has no symmetry that the motion could keep, so reasons 1 (with a mirror) and 5 are out.
A crossing that comes later is not looked for: it is a question about a run, and no digits show it.

**A claim in print that is false.** Sosnitskii (arXiv:1210.0321, Theorem 1; read) says: with E < 0,
different masses, one pair that never parts (Hill), and distances that stay above some number, the
three stay within some size. That would settle the starts where one body only can leave.
`a_start_that_hill_holds_can_still_lose_its_third` has a start with all of that, and the third
passes every size. The paper speaks of all times, past and future. So the start was followed both
ways with `any_start`, and each way the third leaves, final, and no two come within 1/1000. Do not
use that theorem.

**What a reader has to check.** The joins that docstrings name, and that `kept_by` and `spin_holds`
work out what their docstrings say.
"""

from fractions import Fraction
from itertools import permutations
from pathlib import Path
from types import SimpleNamespace

from chemlean import *
from chemlean.library import check_once

_HERE = Path(__file__).resolve().parent


def _whole(name):
    """A program with its private names too, checked once."""
    return SimpleNamespace(**check_once(_HERE / f"{name}.chem.py").names)


use("the_tree")  # Checked, and kept. Its private names are reached from here.
_tree = _whole("the_tree")
_needs = use("what_staying_needs")
start = _tree.start
_raw = use("interacting_bodies")


# --- 1. Energy and spin wall in no start. ---
# a <= b <= l are the three distances, and p, q, s the products of the two masses at their ends.

_a, _b, _l = (unknown(n, above=0) for n in ("a", "b", "l"))
_p, _q, _s = (unknown(n, above=0) for n in ("p", "q", "s"))
_falls = quantity("-1 s^-1")
_rises = quantity("1 s^-1")
_second = quantity("1 s")


def _shape_number(a, b, wide):
    """U^2 I, for G = 1 and M = 1. It is a number of the shape: all lengths twice as long, same."""
    return (_p / a + _q / b + _s / wide) ** 2 * (_p * a**2 + _q * b**2 + _s * wide**2)


@theorem
def shrinking_the_shortest_side_raises_the_shape_number():
    """If a <= b and a <= l, then U^2 I does not fall while a falls, with b and l as they are."""
    with given(_a <= _b, _a <= _l):
        room = _p * _a**2 + _q * _b**2 + _s * _l**2
        pull = _p / _a + _q / _b + _s / _l
        each = [w * (r**3 - _a**3) / r >= 0 for w, r in ((_q, _b), (_s, _l))]
        more = show(room - _a**3 * pull >= 0, using=each)
        rate = change(_shape_number(_a, _b, _l), [(_a, _falls)])
        same = show(rate == 2 * pull * _p / _a**2 * (room - _a**3 * pull) * _rises)
        return more and same and show(2 * pull * _p / _a**2 * (room - _a**3 * pull) >= 0)


_x = unknown("x", above=0)
_masses3 = _m1, _m2, _m3 = tuple(unknown(f"m{i}", above=0) for i in (1, 2, 3))


def _euler(x):
    """Which way U^2 I goes on a line with gaps x and 1: above 0 if it rises with x."""
    wide = 1 + x
    return (
        _m2 * (x - 1 / x**2)
        + _m3 * (wide - 1 / wide**2)
        + _m1 * (wide / x + x / wide - wide**2 / x**2 - x**2 / wide**2)
    )


@theorem
def on_a_line_the_shape_number_goes_up_both_ways():
    """On a line with gaps x and 1, U^2 I falls until Euler's ratio, and then rises.

    Its rate has the sign of `_euler`, and `_euler` rises with x. So from any x there is a way, to a
    smaller x or to a larger one, on which U^2 I rises until two of the three meet.
    """
    wide = 1 + _x
    pull = _m1 * _m2 / _x + _m2 * _m3 + _m1 * _m3 / wide
    room = _m1 * _m2 * _x**2 + _m2 * _m3 + _m1 * _m3 * wide**2
    sign = show(
        change(pull**2 * room, [(_x, _rises)]) == 2 * pull * _m1 * _m2 * _m3 * _euler(_x) * _rises
    )
    grows = show(change(_euler(_x), [(_x, _rises)]) >= 0 * _rises)
    return sign and grows


_stored, _room = unknown("U1", above=0), unknown("I1", above=0)
_deep, _turn = unknown("W", above=0), unknown("c^2", above=0)


def _spare_motion(size):
    """What motion is left, less what the spin needs, times size^2. The shape is fixed."""
    return _stored * size - _deep * size**2 - _turn / (2 * _room)


@theorem
def a_shape_with_this_number_fits_at_this_size():
    """If U^2 I >= 2 W c^2, there is motion enough for the spin when the scale is U1 / (2 W).

    At the scale z the stored energy is U1 / z and the size I1 z^2. T = U1 / z - W has to be at
    least c^2 / (2 I1 z^2), the least that a flat turn with spin c needs.
    """
    with given(_stored**2 * _room >= 2 * _deep * _turn):
        return show(
            _spare_motion(_stored / (2 * _deep)) >= 0,
            using=[_turn / (2 * _room) <= _stored**2 / (4 * _deep)],
        )


@theorem
def all_sizes_between_two_that_fit_do():
    """If a shape fits at the scales x and y, it fits at each scale between them."""
    near, more, rest = unknown("x", above=0), unknown("z - x", above=0), unknown("y - z", above=0)
    middle, far = near + more, near + more + rest
    with given(_spare_motion(near) >= 0, _spare_motion(far) >= 0):
        return show(
            _spare_motion(middle) >= 0,
            using=[
                rest * _spare_motion(near) >= 0,
                more * _spare_motion(far) >= 0,
                (more + rest) * _spare_motion(middle)
                == rest * _spare_motion(near)
                + more * _spare_motion(far)
                + _deep * more * rest * (more + rest),
            ],
        )


@theorem
def the_size_that_fits_grows_as_two_come_near():
    """At the scale U1 / (2 W) the widest distance is at least s + p l / a over 2 W: any size."""
    return show(
        _l * (_p / _a + _q / _b + _s / _l) / (2 * _deep) >= (_p * _l / _a + _s) / (2 * _deep)
    )


@theorem
def energy_and_spin_wall_in_no_start():
    """E < 0, in two or three directions, no hit: states of any size are reached from each start
    by a way on which the energy and the spin never change.

    So no argument from energy and spin alone, the test of Hill included, can show that a start
    stays. For a pair that Hill holds, the way keeps that pair the closest, as U^2 I >= 2 W c^2 all
    along it. The third can be any distance away. Note 4 had that such states exist. Here they are
    on the same piece of the level as the start.

    The way, in words. A state with places x has U^2 I >= 2 W c^2 (Sundman; shown in
    `tree_who_can_leave`). Turn the places until they lie flat across the spin: that needs less and
    less motion. Then shrink the shortest side. The shape number rises, until two meet or the three
    are on a line. On a line go the way that rises. At each shape take the scale U1 / (2 W). First
    go to it from the scale of the start. It fits all along, and the size passes any bound before
    two meet. At each place the velocities with this energy and spin are a sphere, or one point, so
    they can follow without a jump.
    """
    return (
        shrinking_the_shortest_side_raises_the_shape_number()
        and on_a_line_the_shape_number_goes_up_both_ways()
        and a_shape_with_this_number_fits_at_this_size()
        and all_sizes_between_two_that_fit_do()
        and the_size_that_fits_grows_as_two_come_near()
        and sorry(
            "in words: the pieces in the docstring make one way without a jump, from the start to"
            " states of any size, on which energy and spin do not change. Not read in a source. The"
            " prover has no words for a way"
        )
    )


# --- 2. No wall is crossed one way only. ---


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


@theorem
def no_wall_is_crossed_one_way_only():
    """The motion keeps volume. So a bounded region that it never leaves, it never enters either.

    Say a region A is closed, bounded, has no hit, is the closure of its inside, and is never left.
    After a time t, A has become a part of A with the same volume. What is missing is open in A and
    has no volume, so nothing is missing. Each point of A comes from A. So the edge of A is made of
    whole motions. **A check that boxes are carried well inside other boxes can never show that a
    box of starts stays.** A wall has to be exact: a number that is kept, or a surface that the
    motion keeps, which needs a theorem such as that of KAM.

    Places and speeds are those seen from the common centre here, as a drift leaves every bounded
    region. They obey the same law, so their volume is kept too. This is about regions of starts
    with room in every direction. For a region inside one energy or one spin, where the volume is 0,
    it needs the share of the volume that each such level has, which the motion keeps as well. That
    is textbook too, and not shown here.

    Shown: in the law of motion x' = v and v' = pull(x), no rate depends on its own number.
    """
    strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
    masses = [unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3)]
    places = [_arrow(f"x{i}", "m") for i in (1, 2, 3)]
    speeds = [_arrow(f"v{i}", "m/s") for i in (1, 2, 3)]
    three = [_raw.body(m, x, v) for m, x, v in zip(masses, places, speeds, strict=True)]
    apart = [
        sqrt(sum((b - a) ** 2 for a, b in zip(places[i], places[j], strict=True)))
        for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    pull = _raw.gravity(strength)
    shown = []
    with given(*(d > 0 for d in apart)):
        for one in three:
            pulls = [pull(one, other) for other in three if other is not one]
            gain = [sum(forces) / one.mass for forces in zip(*pulls, strict=True)]
            for x, v, g in zip(one.place, one.velocity, gain, strict=True):
                shown.append(show(change(v, [(x, quantity("1 m/s"))]) == 0 * g))
                shown.append(show(change(g, [(v, quantity("1 m s^-2"))]) == 0 * g / _second))
    return all(shown) and sorry(
        "textbook: a motion whose rates do not depend on their own numbers keeps volume"
        " (Liouville);"
        " and, in words, the step from there to the edge of the region, as in the docstring"
    )


# --- 7 and 8. One number: what the near pair has to give. ---

_lost = unknown("W", "kg m^2 s^-2", above=0)
_held = unknown("-E of the pair", "kg m^2 s^-2")
_far_motion = unknown("T of the third", "kg m^2 s^-2")
_one, _two = (unknown(f"G m{i} m3", "kg m^3 s^-2", above=0) for i in (1, 2))
_d1, _d2 = unknown("r13", "m", above=0), unknown("r23", "m", above=0)
_gone = unknown("D", "m", above=0)
_margin = unknown("e", "kg m^2 s^-2", above=0)
_sum = -_lost == -_held + _far_motion - _one / _d1 - _two / _d2


@theorem
def a_far_third_leaves_the_pair_with_nearly_all():
    """If the third is at least D from both, the pair's own energy is at most E + B / D.

    B = G m3 (m1 + m2). E = E of the pair + T of the third about the pair - its two pulls.
    """
    with given(_sum, _far_motion >= 0 * _far_motion, _d1 >= _gone, _d2 >= _gone):
        return show(
            _held >= _lost - (_one + _two) / _gone,
            using=[_one / _d1 <= _one / _gone, _two / _d2 <= _two / _gone],
        )


@theorem
def a_pair_that_keeps_back_holds_the_third():
    """If the pair's energy is above E by e, the third is within B / e of one of the two.

    If that is so at every time, they stay within B / e + G P / W.
    """
    with given(
        _sum,
        _far_motion >= 0 * _far_motion,
        _d1 >= _gone,
        _d2 >= _gone,
        _held <= _lost - _margin,
    ):
        tight = show(
            _margin <= (_one + _two) / _gone,
            using=[_one / _d1 <= _one / _gone, _two / _d2 <= _two / _gone],
        )
        return tight and show(
            _margin * _gone <= _one + _two,
            using=[_gone * _margin <= _gone * ((_one + _two) / _gone)],
        )


@theorem
def at_a_turn_the_pair_keeps_back():
    """Let the third turn (R' = 0) at R <= S. Then the pair's energy is above E by B / (4 S).

    R is at least 8 times as wide as the pair, so each of the two is within 2 R of the third, and R
    is at least 2 j^2 / (G M), so the turning has T <= B / (4 R). Both hold beyond the explicit size
    S1 of `fact_what_is_left`. So beyond S1:

    **the three stay within a size if and only if the far body turns on each trip beyond S1, and
    there is one e > 0 with the energy of the pair that it left above E + e at each of the turns.**
    This is for every start with E < 0 and no two within d. If Hill holds a pair, the far body is
    the same one on each trip. If not, it may change from trip to trip. If they stay, take e = B /
    (4 S), with the least B of the three bodies. The other way: at each turn it is within B / e of
    one of the pair, by the theorem before, and R is largest at a turn. The pair has the energy -G
    m1 m2 / (2 a), so this says that the pair's width a stays above G m1 m2 / (2 W) by a fixed
    amount, at each turn.
    """
    away, most = unknown("R", "m", above=0), unknown("S", "m", above=0)
    both = _one + _two
    with given(
        _sum,
        _far_motion <= both / (4 * away),
        _d1 <= 2 * away,
        _d2 <= 2 * away,
        away <= most,
    ):
        keeps = show(
            _held <= _lost - both / (4 * away),
            using=[_one / _d1 >= _one / (2 * away), _two / _d2 >= _two / (2 * away)],
        )
        return keeps and show(
            _held <= _lost - both / (4 * most),
            using=[_held <= _lost - both / (4 * away), both / (4 * away) >= both / (4 * most)],
        )


@theorem
def a_pair_that_lets_the_third_go_far_has_little_spin():
    """If the third is D or more from both, with W D > B, the pair's spin s has
    s^2 <= n (G m1 m2)^2 / (2 (W - B / D)), with n = m1 m2 / (m1 + m2).

    The pair's energy is at least -n (G m1 m2)^2 / (2 s^2), by
    `a_pair_with_spin_cannot_bind_below_a_floor` in `tree_who_can_leave`. So a pair that keeps s^2
    above n (G m1 m2)^2 / (2 W), by any fixed amount, holds the third for ever. Nothing here says
    that a pair does.
    """
    floor, spin = (
        unknown("n (G m1 m2)^2 / 2", "kg^3 m^6 s^-4", above=0),
        unknown("s^2", "kg^2 m^4 s^-2", above=0),
    )
    least = _lost - (_one + _two) / _gone
    with given(least > 0 * _lost, _held >= least, _held * spin <= floor):
        return show(
            spin <= floor / least,
            using=[spin * least <= floor, spin * (_held - least) >= 0 * floor],
        )


# --- What can be asked of an exact start. ---


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _about_the_centre(start):
    """Places and velocities seen from the common centre, which is at rest there."""
    total, seen = sum(start.masses), []
    for rows in (start.places, start.velocities):
        centre = [
            sum(m * row[k] for m, row in zip(start.masses, rows, strict=True)) / total
            for k in range(len(rows[0]))
        ]
        seen.append([[x - c for x, c in zip(row, centre, strict=True)] for row in rows])
    return seen


def kept_by(start):
    """Each (order, sign) of which some turn or mirror R makes a symmetry of the start.

    R takes the place of body i to that of body order[i], of the same mass, and its velocity to
    `sign` times the velocity of that one. With sign -1 the motion is run backwards: the three are
    at a crossing now. Such an R exists exactly if all products of two of the six arrows are the
    same before and after, which is asked in fractions. The plain order with sign 1 is left out,
    as R = 1 does that for every start.
    """
    places, speeds = _about_the_centre(start)
    found = []
    for order in permutations(range(3)):
        if any(start.masses[i] != start.masses[order[i]] for i in range(3)):
            continue
        for sign in (1, -1):
            if order == (0, 1, 2) and sign == 1:
                continue
            if all(
                _dot(places[i], places[j]) == _dot(places[order[i]], places[order[j]])
                and _dot(speeds[i], speeds[j]) == _dot(speeds[order[i]], speeds[order[j]])
                and _dot(places[i], speeds[j]) == sign * _dot(places[order[i]], speeds[order[j]])
                for i in range(3)
                for j in range(3)
            ):
                found.append((order, sign))
    return found


def spin_holds(start):
    """The bodies k that cannot leave *for as long as* the pair of the other two keeps its spin.

    Asks s^2 > n (G m1 m2)^2 / (2 W) for the spin s that the pair has now, exactly.
    """
    moving, roots = _tree._energy_parts(start.masses, start.places, start.velocities, start.g)
    held = []
    for k in range(3):
        i, j = (n for n in range(3) if n != k)
        way = [b - a for a, b in zip(start.places[i], start.places[j], strict=True)]
        pace = [b - a for a, b in zip(start.velocities[i], start.velocities[j], strict=True)]
        one, two = start.masses[i], start.masses[j]
        share = one * two / (one + two)
        spin = share**2 * _tree._area_squared(way, pace)
        if spin == 0:
            continue
        bar = share * (start.g * one * two) ** 2 / (2 * spin)
        if _tree._spare(-(moving + bar), roots, True) > 0:
            held.append(k)
    return held


def what_is_left_to_show(start):
    """The smallest claim known here that would show that this start stays. E < 0 is needed.

    `numbers` is how many numbers the claim follows, or `None` if a symmetry decides. That a claim
    is about one number does not make it easy: what that number does depends on the whole motion.
    """
    if start.energy_sign >= 0:
        raise ChemError("with energy of 0 or above the three never stay together")
    kept = kept_by(start)
    if any(sign == 1 for _, sign in kept):
        return SimpleNamespace(
            reason="a symmetry", numbers=None, claim="see the mirrors and the shapes", kept=kept
        )
    hill, _ = _tree._two_never_leave(start, 0)
    held = spin_holds(start)
    if hill:
        views = [
            (_dot(x, x), k)
            for k in range(3)
            for x in [
                [b - a for a, b in zip(*(start.places[n] for n in range(3) if n != k), strict=True)]
            ]
        ]
        third = min(views)[1]
        if third in held:
            claim = f"the pair without body {third} keeps its spin above the bound"
            return SimpleNamespace(reason="one spin", numbers=1, claim=claim, kept=kept)
        claim = f"at each turn of body {third} the pair's energy is above E by one fixed amount"
        return SimpleNamespace(reason="one energy", numbers=1, claim=claim, kept=kept)
    if len(held) == 3:
        claim = "each of the three pairs keeps its spin above its bound"
        return SimpleNamespace(reason="three spins", numbers=3, claim=claim, kept=kept)
    loose = [k for k in range(3) if k not in held]
    claim = (
        "at each turn of whichever body is far, the energy of the pair that it left is above E by"
        f" one fixed amount. No spin holds {loose} even now"
    )
    return SimpleNamespace(reason="one energy, of any pair", numbers=1, claim=claim, kept=kept)


# --- What was checked. ---

_mirror = [
    (1, (1, 0, 0), (0, 1, 0)),
    (1, (-1, 0, 0), (0, -1, 0)),
    (1, (0, 0, 0), (0, 0, Fraction(1, 2))),
]


@theorem
def a_symmetry_is_found_also_if_it_is_turned_and_drifts():
    """The mirror start of note 4 is kept by a half turn. So is a copy that is turned and drifts."""
    turned = [
        (
            m,
            (
                Fraction(3, 5) * x - Fraction(4, 5) * z + 2,
                y,
                Fraction(4, 5) * x + Fraction(3, 5) * z,
            ),
            (
                Fraction(3, 5) * u - Fraction(4, 5) * w,
                v + 7,
                Fraction(4, 5) * u + Fraction(3, 5) * w,
            ),
        )
        for m, (x, y, z), (u, v, w) in _mirror
    ]
    pushed = [*_mirror[:2], (1, (Fraction(1, 10**9), 0, 0), _mirror[2][2])]
    half = ((1, 0, 2), 1)
    return (
        half in kept_by(start(_mirror))
        and half in kept_by(start(turned))
        and half not in kept_by(start(pushed))
    )


@theorem
def other_masses_have_no_symmetry_but_a_crossing():
    """With three different masses, only a motion run backwards can be a symmetry."""
    at_rest = [(1, (0, 0), (0, 0)), (2, (1, 0), (0, 0)), (3, (0, 2), (0, 0))]
    moving = [(1, (0, 0), (0, 0)), (2, (1, 0), (Fraction(1, 5), 0)), (3, (0, 2), (0, 0))]
    return kept_by(start(at_rest)) == [((0, 1, 2), -1)] and kept_by(start(moving)) == []


_thrown = [
    (1, (0, 0), (0, 0)),
    (Fraction(1, 2), (1, 0), (0, Fraction(6, 5))),
    (Fraction(1, 4), (100, 0), (1, 1)),
]


@theorem
def a_start_that_hill_holds_can_still_lose_its_third():
    """Masses 1, 1/2, 1/4 with E < 0. The first two never part, and the third passes all sizes.

    R = 100 - 1/3 from the middle of the pair, and R' = 1, as that middle moves across the way. The
    pair is never wider than a = G P / W, which is below 20. So R'^2 / 2 - G M / (R - a) is above
    0, which is above -G M / (S - a) for every S: `a_swing_that_is_too_fast_for_S_passes_S`. That
    the two never come near each other is not asked here. `any_start` says `leaves` of this start,
    final, with no two ever within 1/1000. It says the same with all velocities turned round, which
    is the motion before the start: there the two stay within 4.91, and after it within 3.17.
    """
    first = start(_thrown)
    hill, _ = _tree._two_never_leave(first, 0)
    moving, roots = _tree._energy_parts(first.masses, first.places, first.velocities, first.g)
    products = Fraction(7, 8)
    deep = _tree._spare(-(moving + products / 20), roots, True) > 0  # W > P / 20, so a < 20.
    total, away = sum(first.masses), 100 - Fraction(1, 3)
    fast = Fraction(1, 2) - total / (away - 20) > 0
    return (
        first.energy_sign < 0
        and hill
        and deep
        and fast
        and _needs.a_swing_that_is_too_fast_for_S_passes_S()
    )


@theorem
def a_pair_on_a_circle_holds_a_light_third_by_its_spin():
    """Reason 7 for a pair that starts on a circle. Reason 8 for one that is off it by 2%.

    The spin of a pair on a circle is as large as its energy allows, and the third has to take some
    of it to get away. The calm orbit of `tree_what_is_left` is off its circle by 2%. Its third is
    so light that this is already too much.
    """
    circle = [
        (1, (Fraction(-1, 4), 0), (0, -1)),
        (1, (Fraction(1, 4), 0), (0, 1)),
        (Fraction(1, 100), (10, 0), (0, Fraction(4, 9))),
    ]
    calm = [
        (1, (Fraction(-1, 2), 0), (0, Fraction(-7, 10))),
        (1, (Fraction(1, 2), 0), (0, Fraction(7, 10))),
        (Fraction(1, 1000), (10, 0), (0, Fraction(4, 9))),
    ]
    return (
        what_is_left_to_show(start(circle)).reason == "one spin"
        and what_is_left_to_show(start(calm)).reason == "one energy"
    )
