"""Three bodies, from any exact start: one function that says what happens, and where they are.

    what_happens_to(rows, size) -> what becomes of them, for ever
    what_happens_to(rows, size, time) -> what is known by that time. This always has an answer
    places_at(rows, size, time, within) -> where the three are then, as near as asked

A start is three rows of (mass, place, velocity), as exact numbers in kg, m, and m/s, in one, two,
or three directions. The masses need not be alike, and nothing about the start has to be special.
`size` is how near counts as a hit. Think of it as the size of the bodies.

| Answer | What is proved | For how long |
| --- | --- | --- |
| `stay` | They stay within a distance of each other. No two are ever within `size`. | For ever. |
| `part` | All three fly apart, and no two ever hit. | For ever. |
| `leaves` | One, named, leaves for good. The other two stay near, and never hit. | For ever. |
| `hit` | Two, named, come within `size` (give or take 1%), at the time given. | It happened. |
| `together` | No two came within `size`. Each distance at `time` has bounds. | Until `time`. |

The first four are final, and say so in `final`. A `leaves` can also come without that, if the time
is over before it is known whether the other two hit.

**Without a time** it goes on until the answer is final. For a start with energy above 0 that comes
some day, but for one rare case. For one below 0 it comes if two hit, or if one leaves with speed to
spare. A start that does neither, and that the exact questions do not know, is followed for ever.
`general_theorem.chem.py` says this in full. Give a `budget` if you cannot wait.

**With a time** an answer always comes. `together` is the one that a longer time can change. `then`
has what the exact questions of `the_tree.chem.py` say of for ever, and often that is nothing.

**How it works.**

1. The questions that need no run: those of `the_tree.chem.py` but number 6. They find `stay` for
   a mirror with spin and for a shape that never changes, if `size` is below the least distance
   that they ever have. For a mirror that least is c^2 / (G m^2 (m + 4 m3)), from
   `for_ever_after.with_energy_below_zero_the_two_stay_between_these`, or half of it for the third.
2. The steps of `settled_by.chem.py`, which miss no moment at which two are within `size`.
3. Every 4 steps, the tests of `for_ever_parting.chem.py` and `leaves_sooner`.

`places_at` takes the same steps, and goes on after a body has left. It ends at `time`, or at a hit.
If its bounds are wider than `within`, it starts over with more bits.

**What it leaves out.** The start and G are exact. One that was measured is refused, as many fates
fit it. Bodies are points with a size at which they hit, with no spin of their own, and gravity is
that of Newton. Nothing is said after a hit. The time is rounded down by less than 2^-64 of itself,
and the answer gives the time that it speaks of. There is no limit on how long it takes. It grows
with the time, with how near two bodies circle, and with how much the start magnifies small errors.

**What is joined by hand,** by reading: that the tests are asked about the bounds that the steps
give, and that `size` means the same everywhere. What they rest on is said in their own files.
"""

from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

from chemlean import *
from chemlean.library import check_once

_HERE = Path(__file__).resolve().parent


def _whole(name):
    """A program with its private names too, checked once."""
    return SimpleNamespace(**check_once(_HERE / f"{name}.chem.py").names)


use("settled_by")  # Checked, and kept. Their private names are reached from here.
use("the_tree")
_settled, _tree = _whole("settled_by"), _whole("the_tree")
_parting = use("for_ever_parting")
_ell = _settled._ell
_G = quantity("1 m^3 kg^-1 s^-2")
_m, _s = quantity("1 m"), quantity("1 s")
_PAIRS = _settled._PAIRS
_NOT_KNOWN = "what comes after this time is not known"


def _read(rows, time, size, strength):
    """The start, the time, and the size, with units. What cannot be followed is refused."""
    start = _tree.start(rows, strength)
    if not strength > 0 * strength:
        raise ChemError(f"gravity must pull, so its strength is above zero, not {strength}")
    if len({len(place) for place in start.places}) != 1:
        raise ChemError("every body needs the same number of directions")
    if len(start.places[0]) > 3:
        raise ChemError("a place has one, two, or three directions")
    for name, value in (("time", time), ("size", size)):
        if value is not None and not exact(value) > 0:
            raise ChemError(f"the {name} must be above 0, not {value}")
    return start, None if time is None else exact(time) * _s, exact(size) * _m


# --- What needs no run. ---


def _least_in_a_mirror(start):
    """A length in m that no distance ever gets down to, for a start that a mirror holds, or `None`.

    The two stay farther apart than c^2 / (G m^2 (m + 4 m3)), and the third is at least half as
    far from each of them as they are from each other.
    """
    held = _tree.held_by_a_mirror(start)
    if held is None:
        return None
    i, _, k, spin = held
    one, third = start.masses[i], start.masses[k]
    return spin / (start.g * one**2 * (one + 4 * third)) / 2


def _least_for_ever(start):
    """A length in m that no distance is ever below, for a start that stays together, or `None`."""
    if start.energy_sign >= 0:
        return None
    least = _least_in_a_mirror(start)
    if least is not None:
        return least
    shape = _tree._same_shape(start)
    if shape is None or not shape.stays_within_a_size:
        return None
    return (shape.least / _m).least


def _for_ever(start):
    """What the exact questions say of for ever: a leaf of the tree. None of them runs anything."""
    still = [one for one in _tree.QUESTIONS if one.id != "6"]
    found = _tree.walk(start, questions=still)
    if found.leaf.title == _tree.OPEN.title:
        return _NOT_KNOWN
    if found.path[-1][0] == "9":
        return f"{found.path[-1][3]}, and whether it does is not known"
    return found.leaf.meaning


# --- The answer. ---

_THEN = {
    "stay": "they stay together for ever, and no two ever hit",
    "hit": "they have hit",
    "part": "all three fly apart for ever, and no two ever hit",
    "clear": "it leaves for good, and the other two never hit and stay within a size",
    "leaves": "it leaves for good, unless two of them hit later",
}


def what_happens_to(rows, size, time=None, strength=_G, budget=None, first=False):
    """What becomes of three bodies, for any exact start, as the top of this file says.

    The answer has `kind`, `time` (when it was certain, or `None` if it was at the start), `final`
    (whether it is for ever, with nothing left open), and `then`, what is known of after that.
    `hit` has `pair` and `distance`. `leaves` has `leaver`, `speed`, which it keeps, and `within`,
    the most that the other two are ever apart if it is final. `part` has `speeds`, at which the
    three distances will always grow. `together` has `distances`. `stay` has `least`.

    Without a `time` it goes on until the answer is final. `first` is for who leaves and no more:
    then it stops as soon as one leaves, and does not ask whether the other two hit later.
    `budget` is a number of steps after which to give up with a `ChemError`, if there is one.
    """
    start, until, near = _read(rows, time, size, strength)
    least = _least_for_ever(start)
    if least is not None and least > near.value:
        return _fate("stay", None, _THEN["stay"], least=least * _m)
    for (i, j), apart in zip(_PAIRS, _settled._squares(start.bodies), strict=True):
        if apart <= (near * 101 / 100) ** 2:
            reached = _settled._length_of(start.bodies, i, j)
            return _fate("hit", 0 * _s, _THEN["hit"], pair=(i, j), distance=reached)
    spent, bits = [0], _settled._FIRST_BITS

    def count():
        spent[0] += 1
        if budget is not None and spent[0] > budget:
            raise ChemError(f"the budget of {budget} steps ran out before there was an answer")

    while True:
        try:
            return _search(start, until, near, first, max(bits, _ell._LEAST), count)
        except _ell._Lost:
            bits = bits * 3 // 2


def _fate(kind, time, then, run=None, final=True, **parts):
    names = ("pair", "distance", "leaver", "speed", "within", "speeds", "distances", "least")
    return thing(
        "fate",
        kind=kind,
        time=time,
        final=final,
        then=then,
        steps=0 if run is None else run.steps,
        bits=0 if run is None else run.bits,
        **{**dict.fromkeys(names), **parts},
    )


def _walk(run, horizon, close, near, count, sample):
    """The steps, and the samples, of `settled_by`: the loop that `settled_by_proof` is about.

    It takes `_advance` steps (of `settled_by.chem.py`, the same function) until `horizon`, or
    for ever if that is `None`. It stops at a hit, which `_advance` reports. After every 4th step,
    and at `horizon`, it calls `sample(run)`, the same moments as `settled_by._settle`. The one
    thing that `sample` can do is end the walk, by returning an answer. It cannot change a step, a
    sample moment, or what is called a hit. It gives `(run, hit, answer)`: at most one of the two
    last is not `None`. With neither, the walk reached `horizon`.
    """
    while horizon is None or run.passed < horizon:
        run, hit = _settled._advance(run, horizon, close, near, count)
        if hit is not None:
            return run, hit, None
        if run.steps % 4 == 0 or run.passed == horizon:
            answer = sample(run)
            if answer is not None:
                return run, None, answer
    return run, None, None


def _search(start, until, near, first, bits, count):
    """One try with this many bits. It raises `_Lost` if more are needed.

    `ask` is what is asked at a sample besides what `settled_by` asks. It ends the walk only with
    `part`, which is true for ever, with `leaves` and `within`, which is too (both by
    `general_theorem.what_is_final_is_true`), or, for `first` alone, with who leaves and `final`
    off, which says only what `leaves_sooner` shows, until two hit. It asks nothing else.
    """
    strength = start.strength
    with _ell._keep(bits):
        total = _settled._fates.energy(start.bodies, strength)
        run = _settled._Watched(start.bodies, strength, bits)
        horizon = None if until is None else _settled._horizon(run, until)
        close, gone = (near / run.length).value, []

        def ask(run):
            now = run.now()
            _settled._distances(now)  # It asks for more bits if two cannot be told apart.
            speeds = _parting.all_part(now, strength)
            if speeds is not None:
                return _fate("part", run.clock(), _THEN["part"], run, speeds=speeds)
            if not gone:
                gone.extend(filter(None, [_one_that_leaves(run, now, strength, total)]))
            if not gone:
                return None
            if first:
                return _fate("leaves", run.clock(), _THEN["leaves"], run, False, **gone[0])
            within = _parting.never_this_near(now, strength, gone[0]["leaver"], near, total)
            if within is None:
                return None
            return _fate("leaves", run.clock(), _THEN["clear"], run, within=within, **gone[0])

        run, hit, answer = _walk(run, horizon, close, near, count, ask)
        if hit is not None:
            return _fate("hit", run.clock(), _THEN["hit"], run, pair=hit[0], distance=hit[1])
        if answer is not None:
            return answer
        if gone:
            return _fate("leaves", run.clock(), _THEN["leaves"], run, False, **gone[0])
        ends = tuple(_settled._distances(run.now()))
        return _fate("together", run.clock(), _for_ever(start), run, False, distances=ends)


def _one_that_leaves(run, now, strength, total):
    """The body that leaves for good, and a speed that it keeps, or `None` if none is shown to."""
    leaver = run.loner()
    if leaver is None:
        return None
    speed = _settled._sooner.leaves_sooner(now, strength, leaver, total)
    if speed is None:
        speed = _parting.leaves_a_loose_pair(now, strength, leaver, total)
    return None if speed is None else {"leaver": leaver, "speed": speed}


def places_at(rows, size, time, within, strength=_G):
    """Where the three bodies are at `time`, with each number at most `within` (in m) off.

    The answer has `time`, `bodies` with a `place` and a `velocity` as bounds that hold the true
    ones, and `pair`. `pair` is `None`, or the two that hit first. Then `time` is that of the hit.
    """
    start, until, near = _read(rows, time, size, strength)
    if not exact(within) > 0:
        raise ChemError(f"the places must be allowed an error above 0, not {within}")
    for (i, j), apart in zip(_PAIRS, _settled._squares(start.bodies), strict=True):
        if apart <= (near * 101 / 100) ** 2:
            return thing("state", time=0 * _s, bodies=start.bodies, pair=(i, j), steps=0, bits=0)
    bits = _settled._FIRST_BITS
    while True:
        try:
            return _followed(start, until, near, exact(within), max(bits, _ell._LEAST))
        except _ell._Lost:
            bits = bits * 3 // 2


def _followed(start, until, near, within, bits):
    """One try with this many bits. It raises `_Lost` if more are needed."""
    with _ell._keep(bits):
        run = _settled._Watched(start.bodies, start.strength, bits)
        horizon, close = _settled._horizon(run, until), (near / run.length).value
        hit = None
        while hit is None and run.passed < horizon:
            run, hit = _settled._advance(run, horizon, close, near, lambda: None)
        bodies = run.now()
        # `most` less `least` is twice what a number can be off.
        if any(x.most - x.least > 2 * within for one in bodies for x in one.place):
            raise _ell._Lost("the bounds on a place are wider than was asked for")
        pair = None if hit is None else hit[0]
        return thing(
            "state", time=run.clock(), bodies=bodies, pair=pair, steps=run.steps, bits=bits
        )


# --- What was checked. ---

_half = Fraction(1, 2)
_visitor = (
    (1, (-_half, 0), (0, "-7/10")),
    (1, (_half, 0), (0, "7/10")),
    ("1/10", (3, 1), (-1, 0)),
)
# No two masses alike, all three directions, and nothing lined up.
_uneven = (
    (3, (0, 0, 0), (0, "1/10", "-1/7")),
    ("1/2", (2, 0, "1/3"), (0, "6/5", 0)),
    (2, (-1, 5, 2), ("2/3", 0, "1/9")),
)
_mirror = (
    (1, (1, 0, 0), (0, _half, 0)),
    (1, (-1, 0, 0), (0, -_half, 0)),
    (1, (0, 0, 1), (0, 0, 0)),
)
_line = ((1, (-1, 0), (0, -1)), (1, (0, 0), (0, 0)), (1, (1, 0), (0, 1)))
_fast = ((1, (0, 0), (0, 0)), (1, (1, 0), (0, 3)), (1, (0, 1), (-3, 0)))
# A pair that comes near once a turn, and starts far apart, with a third that leaves at once.
_late = ((1, (0, -1), ("-6/25", 0)), (1, (0, 1), ("6/25", 0)), ("1/10", (40, 0), (3, 0)))
_round = _G * Fraction(4, 5)  # With this strength, `_line` turns as one, in a circle.


def _refused(ask):
    """The message of the `ChemError` that `ask()` raises, or `None` if it does not."""
    try:
        ask()
    except ChemError as problem:
        return str(problem)
    return None


@theorem
def no_distance_gets_down_to_the_least_of_a_mirror():
    """With E < 0 and spin c, the two stay over c^2 / (G m^2 (m + 4 m3)) apart, in every case.

    As `for_ever_after.with_energy_below_zero_the_two_stay_between_these`, with the names written
    out. With r the distance of the two, the energy of their turning is c^2 / (m r^2). The pulls are
    at most G m^2 / r + 2 G m m3 / (r / 2), as the third is at least r / 2 from each. The energy of
    all other motion is at least 0. So E >= c^2 / (m r^2) - G m (m + 4 m3) / r, and E is below 0.
    """
    strength, r = unknown("G", "m^3 kg^-1 s^-2", above=0), unknown("r", "m", above=0)
    one, third = unknown("m", "kg", above=0), unknown("m3", "kg", above=0)
    spin, energy = unknown("c", "kg m^2 s^-1"), unknown("E", "kg m^2 s^-2")
    pulls = strength * one * (one + 4 * third)
    with given(energy >= spin**2 / (one * r**2) - pulls / r, energy < 0):
        return show(r > spin**2 / (strength * one**2 * (one + 4 * third)))


@theorem
def some_number_of_bits_is_enough_for_any_accuracy():
    """If n steps leave an error of at most L / p^6 with p = 2^c, then some c makes it `within`.

    As the last part of `settled_by_proof.enough_bits_keep_every_error_below_any_margin`, for the
    margin that is asked for here. n is bounded by the start, the time, and the size alone. So
    `places_at` starts over finitely often.
    """
    c, power = unknown("c", above=0), unknown("2^c", above=0)
    within, scale = unknown("within", above=0), unknown("L", above=0)
    with given(power >= c, c >= 1, c * within >= scale):
        return show(
            within * power**6 >= scale,
            using=[power**6 >= power, within * power >= within * c],
        )


@theorem
def an_ordinary_start_gets_an_answer_and_places():
    """Three unlike masses, in all directions: together at 10 s, and where, to 1e-12 m."""
    got = what_happens_to(_uneven, "1/100", 10)
    state = places_at(_uneven, "1/100", 10, "1e-12")
    return (
        got.kind == "together"
        and not got.final
        and state.pair is None
        and all(x.most - x.least <= Fraction(2, 10**12) for b in state.bodies for x in b.place)
        and all(
            agrees(one, other)
            for one, other in zip(got.distances, _settled._distances(state.bodies), strict=True)
        )
    )


@theorem
def a_body_that_leaves_is_followed_after_that():
    """The visitor leaves for good at about 4 s. Its place at 20 s is found all the same.

    The pair that it leaves never comes within 1/100 m, and stays within the size that is given.
    """
    got = what_happens_to(_visitor, "1/100")
    state = places_at(_visitor, "1/100", 20, "1/1000000")
    pair = _settled._distances(state.bodies)[0]
    return (
        got.kind == "leaves"
        and got.final
        and got.leaver == 2
        and got.time < 20 * _s
        and state.pair is None
        and state.time > 19 * _s
        and pair.most < got.within.least
    )


@theorem
def who_leaves_is_known_before_the_rest():
    """With `first` it stops as the visitor is sure to leave, and says that a hit may still come."""
    soon, full = what_happens_to(_visitor, "1/100", first=True), what_happens_to(_visitor, "1/100")
    return soon.leaver == full.leaver and not soon.final and soon.time <= full.time


@theorem
def a_pair_that_hits_after_the_third_has_left_is_found():
    """The pair comes as near as 0.26 m each turn. For a size of 3/10 m, it hits. It is not missed.

    With `first` the answer is that one leaves, if that is known before the hit.
    """
    got = what_happens_to(_late, "3/10")
    clear = what_happens_to(_late, "1/10")
    return got.kind == "hit" and got.pair == (0, 1) and clear.kind == "leaves" and clear.final


@theorem
def the_walk_ends_where_settled_by_does():
    """On starts of A, B, and C, `what_happens_to` ends at the same moment as `settled_by`.

    `settled_by.chem.py` answers A (a hit), B (one leaves), or C (together at T). Here
    `what_happens_to` is asked with `first` and the same time. It has to say a hit with the same
    pair and time, who leaves with the same leaver and time, and together with the same steps and
    distances. This is a check on four starts, and not a proof that the two loops are alike:
    `_walk` is the loop of `settled_by._settle`, with what else it asks in `ask`, as its docstring
    says, and that is read.
    """
    seen, fall = [], ((1, (0,), (0,)), (1, (1,), (0,)), (1, (50,), (0,)))
    for rows, size, span in (
        (fall, "1/10", 1),
        (_late, "3/10", 30),
        (_visitor, "1/100", 30),
        (_uneven, "1/100", 10),
    ):
        start, until, near = _read(rows, span, size, _G)
        old = _settled.settled_by(start.bodies, start.strength, until, near)
        new = what_happens_to(rows, size, span, first=True)
        same = old.time == new.time and old.steps == new.steps
        if old.answer == "A":
            same = same and new.kind == "hit" and old.pair == new.pair
        elif old.answer == "B":
            same = same and new.kind == "leaves" and old.leaver == new.leaver
        else:
            same = same and new.kind == "together"
            same = same and all(
                agrees(a, b) for a, b in zip(old.distances, new.distances, strict=True)
            )
        seen.append((old.answer, same))
    return seen == [("A", True), ("B", True), ("B", True), ("C", True)]


@theorem
def three_that_fly_apart_are_settled_for_ever():
    """Energy above 0 and none near another. With a time of 5 s as well, it is for ever."""
    got = what_happens_to(_fast, "1/100")
    return got.kind == "part" and got.final and all(x.least > 0 for x in got.speeds)


@theorem
def a_mirror_is_answered_for_ever_if_the_bodies_are_small_enough():
    """c^2 = 1 here, so no distance is ever down to 1/10 m. A size above that needs a run."""
    got = what_happens_to(_mirror, "1/100")
    wide = what_happens_to(_mirror, "1/5", "1/10")
    return (
        got.kind == "stay"
        and got.final
        and got.steps == 0
        and got.least == exact("1/10") * _m
        and wide.kind == "together"
    )


@theorem
def a_line_that_turns_as_one_stays_for_ever():
    """Its nearest two are 1 m apart all the time. For a size of 1 m or more it is a hit at once."""
    got = what_happens_to(_line, "1/100", strength=_round)
    large = what_happens_to(_line, 1, strength=_round)
    return got.kind == "stay" and got.steps == 0 and large.kind == "hit" and large.time == 0 * _s


@theorem
def both_functions_find_the_same_hit():
    """Two fall onto each other with a third far off: the same pair, and the same time."""
    rows = ((1, (0,), (0,)), (1, (1,), (0,)), (1, (50,), (0,)))
    got, state = what_happens_to(rows, "1/10"), places_at(rows, "1/10", 1, "1/1000")
    return got.kind == "hit" and got.pair == state.pair == (0, 1) and got.time == state.time


@theorem
def what_cannot_be_followed_is_refused():
    """A time, size, or error of 0, four directions, gravity that pushes, or two in a place.

    And a budget that is too small for an answer.
    """
    four = [(1, (n, 0, 0, 1), (0, 0, 0, 0)) for n in range(3)]
    same = [(1, (0, 0), (0, 0))] * 3
    said = [
        _refused(lambda: what_happens_to(_visitor, 1, 0)),
        _refused(lambda: what_happens_to(_visitor, 0)),
        _refused(lambda: places_at(_visitor, "1/100", 1, 0)),
        _refused(lambda: what_happens_to(four, "1/100")),
        _refused(lambda: what_happens_to(_visitor, "1/100", strength=-1 * _G)),
        _refused(lambda: what_happens_to(same, "1/100")),
        _refused(lambda: what_happens_to(_uneven, "1/100", budget=5)),
    ]
    words = ("time must", "size must", "error above 0", "directions", "must pull", "same place")
    return all(a is not None and b in a for a, b in zip(said, (*words, "budget"), strict=True))


# Prints:
#
#     three unlike bodies: leaves (body 1), sure at 249.964 s
#       it leaves for good, and the other two never hit and stay within a size
#     a visitor: leaves (body 2), sure at 3.91114 s
#       it leaves for good, and the other two never hit and stay within a size
#     three fast ones: part, sure at 1.76874 s
#       all three fly apart for ever, and no two ever hit
#     a mirror: stay, from the start
#       they stay together for ever, and no two ever hit
#     a line that turns: stay, from the start
#       they stay together for ever, and no two ever hit
#     the unlike ones at 10 s, to 1e-12 m:
#       3.108949595533, 2.901480305914, 0.058473069729
#       3.848080201991, 1.696332816860, 4.120603955546
#       0.541222222869, 4.723696336914, -0.066273291893
@main
def ask_about_some_starts():
    for name, rows, strength in (
        ("three unlike bodies", _uneven, _G),
        ("a visitor", _visitor, _G),
        ("three fast ones", _fast, _G),
        ("a mirror", _mirror, _G),
        ("a line that turns", _line, _round),
    ):
        got = what_happens_to(rows, "1/100", strength=strength)
        when = "from the start" if got.time is None else f"sure at {float(got.time.value):.6g} s"
        who = "" if got.leaver is None else f" (body {got.leaver})"
        print(f"{name}: {got.kind}{who}, {when}")
        print(f"  {got.then}")
    state = places_at(_uneven, "1/100", 10, "1e-12")
    print("the unlike ones at 10 s, to 1e-12 m:")
    for one in state.bodies:
        print("  " + ", ".join(f"{float(x.value):.12f}" for x in one.place))
