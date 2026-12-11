"""The tree of questions from `for_ever_cases`, as a program that walks an exact start down it.

`for_ever_cases.chem.py` draws the tree of yes-or-no questions. This file is the same tree as
data, with a function that answers each question for a start, so that a start can be sent down it:

    walk(start(rows)) -> the path of questions and answers, and the leaf where it ends

A start is exact: rows of mass, place, and velocity, as in `three_body_ellipsoid`. `plane(a, b)` is
the family of `map_fates.py`. `draw()` prints the tree. The questions can be added to, as follows.

**An entry** has an `id`, the `text` of the question, a function `ask(start, steps)`, a target for
each answer, and the name of the theorem that says what a leaf means. `ask` returns a pair of an
answer and a note for the reader. The answer is `True` (yes), `False` (no), or `None`: *not found
so far*. A question that only a run can answer gives `True` or `None`, and never `False`, as in
`for_ever_cases`. The target of an answer is a `leaf(...)`, or `"next"`, the question after it. A
`None` that ends at a leaf means that the walk stops there with that leaf.
`start` has `masses`, `places`, `velocities`, and `g` as exact fractions in SI units, `bodies` and
`strength` for `fate`, and `energy_sign` (below 0, 0, or above 0, decided exactly).

**How to plug a question in.** In a file `tree_NAME.chem.py` that does not `use` this one, define

    QUESTION = {"id": "5a", "after": "5", "text": "...", "ask": ask,
                "yes": leaf(...), "no": "next", "unknown": "next"}

where `ask` and the `leaf` come from that file: a leaf is a dict with the keys of `leaf` below. Then
add one entry to `_PLUGINS` near the end of this file: `use("tree_NAME").QUESTION`. `after` is the
id of the question that it follows. Nothing else changes: `draw` and `walk` and the map show it, and
the theorem `every_leaf_names_a_theorem_that_exists` checks the leaf's theorem.

**What is decided exactly.** Questions 1 to 4 are about the start alone. With K the energy of
motion about the common centre, a rational number, and the pulls G m m' / r with r a square root of
a rational, E = K - (sqrt(u1) + sqrt(u2) + sqrt(u3)) with u rational and above 0. `_sign`
decides the sign of such a number with no rounding: it splits off one root at a time, and
compares the two parts by squaring (`2 + sqrt 3` against `sqrt 2 + sqrt 7` needs no float).
So "is E above 0" and "is E exactly 0" are always answered. Question 4 asks the same of `-E`
less the least energy that spin leaves, and is answered the same way. Three came later, from the
branches of the tree: 3a (a mirror that is a plane), and 3b and 3c (a shape that never changes).

**A start that stays open can still be narrowed down.** Question 9 asks for two bodies that can
never leave, by the test of Hill, and is decided exactly too. Its leaf is still open, as nothing
says whether the third leaves, but it names the one body that can.

**What is not decided.** Question 5 (a collision) and questions 7 and 8 (sizes that are never
passed, and bodies that leave with no speed to spare) have no function that answers them. They say
*not found*, and the walk goes on. Question 6 runs `fate` of `three_body_ellipsoid` for a number of
steps. Its yes is proved. Its answer is *not found* when the steps run out: that is no claim. A
start that no question answers ends at the leaf "open", which says nothing about it.

**What each leaf says** is the theorem named in it. This file checks only that the name is
defined in that file (`every_leaf_names_a_theorem_that_exists`). The theorem is shown when that
file is checked. The joins that `for_ever_cases` says are by hand stay by hand.
"""

import ast
from fractions import Fraction
from pathlib import Path

from chemlean import *

_HERE = Path(__file__).resolve().parent
_PROGRAMS = {}  # name -> what `use` gives. A program that loads this file can put its own in.


def _program(name):
    """What `use(name)` gives, checked once, and only when it is first asked for."""
    if name not in _PROGRAMS:
        _PROGRAMS[name] = use(name)
    return _PROGRAMS[name]


_G = quantity("1 m^3 kg^-1 s^-2")


# --- Exact signs of sums of square roots. ---
# A number is a dict from a set of root indices to a fraction: {frozenset(): 3, frozenset({0}): -1}
# is 3 - sqrt(u0). The root of u_i squared is u_i, so a product of two sets is their xor, times
# the u of the shared ones.

_ONE = frozenset()


def _times(x, y, roots):
    out = {}
    for a, p in x.items():
        for b, q in y.items():
            coefficient = p * q
            for i in a & b:
                coefficient *= roots[i]
            out[a ^ b] = out.get(a ^ b, 0) + coefficient
    return {k: v for k, v in out.items() if v}


def _sign(x, roots):
    """-1, 0, or 1: the sign of the number `x` of the ring above, exactly.

    Pick a root i, and write x = p + q sqrt(u_i), where p and q have no i. If p and q do not have
    opposite signs the sign is plain. If they do, x has the sign of p if p^2 > q^2 u_i, and the
    other sign if it is less, and is 0 if they are equal. p^2 - q^2 u_i has no root i, so there are
    fewer roots at each step and it ends in plain fractions.
    """
    x = {k: v for k, v in x.items() if v}
    used = set().union(*x) if x else set()
    if not used:
        value = x.get(_ONE, 0)
        return (value > 0) - (value < 0)
    i = min(used)
    p = {k: v for k, v in x.items() if i not in k}
    q = {k - {i}: v for k, v in x.items() if i in k}
    sp, sq = _sign(p, roots), _sign(q, roots)
    if sq == 0:
        return sp
    if sp == 0 or sp == sq:
        return sq
    gap = _times(p, p, roots)
    for k, v in _times(q, q, roots).items():
        gap[k] = gap.get(k, 0) - v * roots[i]
    return sp * _sign(gap, roots)


def _energy_parts(masses, places, velocities, g):
    """K and the three u, with E = K - sum of sqrt(u). Each pull is g m m' / sqrt(s) = sqrt(u)."""
    total, every = Fraction(0), sum(masses)
    roots = []
    for i in range(3):
        for j in range(i + 1, 3):
            both = masses[i] * masses[j]
            passing = sum((a - b) ** 2 for a, b in zip(velocities[i], velocities[j], strict=True))
            apart = sum((a - b) ** 2 for a, b in zip(places[i], places[j], strict=True))
            total += both * passing / (2 * every)
            roots.append((g * both) ** 2 / apart)
    return total, roots


def _spare(first, roots, flip):
    """The sign of first + (sqrt(u1) + sqrt(u2) + sqrt(u3)) if `flip`, and of first - ... if not."""
    number = {_ONE: first} | {frozenset({i}): (1 if flip else -1) for i in range(3)}
    return _sign(number, roots)


# --- A start. ---


def start(rows, strength=_G):
    """Three bodies from rows of (mass, place, velocity), numbers or strings in kg, m, and m/s.

    The start is exact, and no two bodies are in the same place. `strength` is G, with units.
    """
    if len(rows) != 3:
        raise ChemError(f"the tree is about three bodies, and there are {len(rows)} rows")
    if strength.dimension != _G.dimension or strength.error:
        raise ChemError("the strength of gravity is exact, in m^3 kg^-1 s^-2")
    metre, speed, kilo = quantity("1 m"), quantity("1 m/s"), quantity("1 kg")
    fates = _program("three_body_fates")
    bodies = [
        fates.body(
            exact(m) * kilo,
            [exact(x) * metre for x in place],
            [exact(v) * speed for v in velocity],
        )
        for m, place, velocity in rows
    ]
    places = [tuple(q.value for q in b.place) for b in bodies]
    if len(set(places)) < 3:
        raise ChemError("two of the bodies start in the same place")
    masses = [b.mass.value for b in bodies]
    velocities = [tuple(q.value for q in b.velocity) for b in bodies]
    g = strength.value
    parts = _energy_parts(masses, places, velocities, g)
    sign = -_spare(-parts[0], parts[1], True)  # E = K - sum, so E has the sign of -(sum - K)
    return thing(
        "start",
        bodies=bodies,
        strength=strength,
        masses=masses,
        places=places,
        velocities=velocities,
        g=g,
        energy_sign=sign,
    )


def plane(a, b):
    """The family of `map_fates.py`: masses 1, G = 1, at (-1, 0), (1, 0), (0, 0), in a plane.

    The first two move with (a, b) and the third with (-2a, -2b), so nothing moves the centre.
    """
    a, b = Fraction(a), Fraction(b)
    return start([(1, (-1, 0), (a, b)), (1, (1, 0), (a, b)), (1, (0, 0), (-2 * a, -2 * b))])


# --- The questions. ---


def leaf(name, meaning, theorem=None, file=None):
    """Where a walk can end. `theorem`, in the program `file`, says what `meaning` means.

    A leaf with no theorem is not settled: it is open, or true by the words of the question.
    """
    return thing("leaf", title=name, meaning=meaning, theorem=theorem, file=file)


def question(id, text, ask, yes, no="next", unknown="next", after=None):
    """One entry of the tree. See the top of this file. `after` is used only by a plug-in."""
    return thing(
        "question", id=id, text=text, ask=ask, yes=yes, no=no, unknown=unknown, after=after
    )


def _leaf_of(target):
    """A leaf written as a dict, as a plug-in can, or as a leaf, or the word `next`."""
    return leaf(**target) if isinstance(target, dict) else target


OPEN = leaf("open", "no question settles it, so nothing is claimed")

# `for_ever_after` and `for_ever_cases` hold the theorems that the leaves name.
_AFTER, _CASES = "for_ever_after.chem.py", "for_ever_cases.chem.py"
_SHAPES, _MIRRORS = "tree_shapes_that_stay.chem.py", "tree_mirrors.chem.py"
_LEAVERS = "tree_who_can_leave.chem.py"


def _energy_above_zero(start, steps):
    return start.energy_sign > 0, f"E is {'above' if start.energy_sign > 0 else 'not above'} 0"


def _energy_is_zero(start, steps):
    return start.energy_sign == 0, "E is below 0" if start.energy_sign < 0 else "E = 0"


def _along(one, other):
    return sum(x * y for x, y in zip(one, other, strict=True))


def _area_squared(one, other):
    return _along(one, one) * _along(other, other) - _along(one, other) ** 2


def _on_one_line(start, steps):
    """The arrows from the first body to the others, and the speed differences, are parallel."""
    take = lambda rows, i: [a - b for a, b in zip(rows[i], rows[0], strict=True)]  # noqa: E731
    base = take(start.places, 1)
    arrows = [take(start.places, 2), take(start.velocities, 1), take(start.velocities, 2)]
    line = all(_area_squared(base, other) == 0 for other in arrows)
    return line, "all lie on one line" if line else "they span more than a line"


def held_by_a_mirror(start):
    """The two that mirror each other, the third, and c^2, if question 4 is a yes. `None` if not.

    The test of `longest_reach`, with the energy decided exactly, not with bounds.

    Two bodies of one mass m mirror each other through an axis, the third is on it and moves along
    it, and they spin (c is not 0). Then E must be below -G^2 m^5 / (4 c^2), with c^2 = m^2 A / 4
    and A the squared area of the arrows (2 q, 2 q').
    """
    masses, places, velocities, g = start.masses, start.places, start.velocities, start.g
    kinetic, roots = _energy_parts(masses, places, velocities, g)
    for k in range(3):
        i, j = (n for n in range(3) if n != k)
        if masses[i] != masses[j]:
            continue
        out = [b - a for a, b in zip(places[i], places[j], strict=True)]
        turn = [b - a for a, b in zip(velocities[i], velocities[j], strict=True)]
        rise = [2 * z - x - y for x, y, z in zip(places[i], places[j], places[k], strict=True)]
        lift = [
            2 * z - x - y
            for x, y, z in zip(velocities[i], velocities[j], velocities[k], strict=True)
        ]
        across = [_along(a, b) for a in (rise, lift) for b in (out, turn)]
        square = _area_squared(out, turn)
        if any(across) or _area_squared(rise, lift) != 0 or square == 0:
            continue
        spin = masses[i] ** 2 * square / 4
        floor = g**2 * masses[i] ** 5 / (4 * spin)
        # -E - floor = sum of sqrt(u) - K - floor, and it must be above 0.
        if _spare(-(kinetic + floor), roots, True) > 0:
            return i, j, k, spin
    return None


def _mirrored_with_spin(start, steps):
    found = held_by_a_mirror(start)
    if found is None:
        return False, "no pair of equal masses mirrors with enough spin and too little energy"
    i, j, _, _ = found
    return True, f"bodies {i} and {j} mirror each other, with spin, and E is under the floor"


def _mirrored_without_spin(start, steps):
    """Two equal ones mirror each other in a plane, and the third is on it and moves within it.

    Seen from the middle of the two, their places and speeds are along one line, and the place and
    the speed of the third are across it. This has also the half turn without spin in it.
    """
    places, velocities = start.places, start.velocities
    for k in range(3):
        i, j = (n for n in range(3) if n != k)
        if start.masses[i] != start.masses[j]:
            continue
        out = [b - a for a, b in zip(places[i], places[j], strict=True)]
        turn = [b - a for a, b in zip(velocities[i], velocities[j], strict=True)]
        rise = [2 * z - x - y for x, y, z in zip(places[i], places[j], places[k], strict=True)]
        rows = (velocities[i], velocities[j], velocities[k])
        lift = [2 * z - x - y for x, y, z in zip(*rows, strict=True)]
        if _area_squared(out, turn) == 0 and _along(rise, out) == 0 and _along(lift, out) == 0:
            return True, f"bodies {i} and {j} mirror each other in a plane"
    return False, "no pair of equal masses mirrors in a plane"


def _same_shape(start):
    """What `what_happens` says of the start, with a third direction added to a flat one."""
    raw, zero = _program("three_body_fates"), quantity("0 m")
    still = quantity("0 m/s")
    bodies = [
        raw.body(
            b.mass,
            [*b.place, *[zero] * (3 - len(b.place))],
            [*b.velocity, *[still] * (3 - len(b.velocity))],
        )
        for b in start.bodies
    ]
    return _program("tree_shapes_that_stay").what_happens(bodies, start.strength)


def _same_shape_to_one_point(start, steps):
    found = _same_shape(start)
    if found is None:
        return False, "the shape changes"
    return found.all_meet, f"{found.kind}, and they {found.verdict}".replace("they all", "all")


def _same_shape_for_ever(start, steps):
    found = _same_shape(start)
    if found is None:
        return False, "the shape changes"
    return found.stays_within_a_size, f"{found.kind}, and they {found.verdict}"


def _two_never_leave(start, steps):
    """The test of Hill, in `the_sharp_test_keeps_the_closest_pair`, decided exactly.

    K M > G^2 (S + C / 2)^2 (S + 4 C) with K = -2 E c^2, for both pairs but the closest. c^2 is a
    fraction, so this asks whether -E is above a fraction, and `_spare` decides that.
    """
    masses, places, velocities, g = start.masses, start.places, start.velocities, start.g
    kinetic, roots = _energy_parts(masses, places, velocities, g)
    every, deep = sum(masses), range(len(places[0]))
    pairs = [(0, 1), (0, 2), (1, 2)]
    apart = [[b - a for a, b in zip(places[i], places[j], strict=True)] for i, j in pairs]
    passing = [[b - a for a, b in zip(velocities[i], velocities[j], strict=True)] for i, j in pairs]
    weights = [masses[i] * masses[j] for i, j in pairs]
    spin = 0
    for a in deep:
        for b in range(a):
            rows = zip(weights, apart, passing, strict=True)
            spin += (sum(w * (x[a] * v[b] - x[b] * v[a]) for w, x, v in rows) / every) ** 2
    sizes = [_along(x, x) for x in apart]
    near = sizes.index(min(sizes))
    if spin == 0 or sizes.count(min(sizes)) > 1:
        return False, "there is no spin, or no closest pair"
    for other in range(3):
        if other == near:
            continue
        wide, rest = weights[other], sum(weights) - weights[other]
        bar = g**2 * (rest + wide / 2) ** 2 * (rest + 4 * wide) / (2 * spin * every)
        if _spare(-(kinetic + bar), roots, True) <= 0:
            return False, "the spin and the energy let the closest pair change"
    i, j = pairs[near]
    return True, f"bodies {i} and {j} never leave, so only body {3 - i - j} can"


def _not_found(why):
    """An `ask` for a question that nothing in this repository answers."""

    def ask(start, steps):
        return None, why

    return ask


def _run_fate(start, steps):
    """Question 6: follow the motion for `steps` steps. Only a yes is ever found."""
    answer = _program("three_body_ellipsoid").fate(start.bodies, start.strength, steps)
    if answer.verdict == "thrown out":
        return True, f"body {answer.leaver} leaves, after {answer.steps} steps"
    if answer.verdict == "undecided":
        return None, f"undecided after {answer.steps} steps: {answer.reason}"
    # fate finds these by bounds, so a start that came here would contradict the exact questions.
    raise ChemError(f"fate says '{answer.verdict}' for a start that questions 1 to 4 let by")


def _core():
    """Questions 1 to 8, as in `for_ever_cases`, and those that were added to them."""
    return [
        question(
            "1",
            "Is E above 0?",
            _energy_above_zero,
            leaf(
                "parts or collides",
                "E > 0: they part, unless two collide first",
                "with_energy_to_spare_they_part",
                _CASES,
            ),
        ),
        question(
            "2",
            "Is E exactly 0?",
            _energy_is_zero,
            leaf(
                "no size holds them",
                "E = 0: no size holds them, unless two collide",
                "with_no_energy_they_do_not_stay_together",
                _CASES,
            ),
        ),
        question(
            "3",
            "Do all places and speeds lie on one line?",
            _on_one_line,
            leaf(
                "collide on a line",
                "E < 0 on a line: two of them collide",
                "on_a_line_with_energy_below_zero_they_collide",
                _CASES,
            ),
        ),
        question(
            "3a",
            "Do two equal ones mirror each other in a plane that the third never leaves?",
            _mirrored_without_spin,
            leaf(
                "collide in a mirror",
                "E < 0 and no spin of the two: they collide",
                "without_spin_the_two_collide_if_the_energy_is_below_zero",
                _MIRRORS,
            ),
        ),
        question(
            "3b",
            "Does their shape stay the same, until all three meet?",
            _same_shape_to_one_point,
            leaf(
                "all three meet",
                "the shape stays the same and shrinks to a point",
                "an_exact_start_gets_its_answer",
                _SHAPES,
            ),
        ),
        question(
            "3c",
            "Does their shape stay the same for ever?",
            _same_shape_for_ever,
            leaf(
                "keep their shape",
                "they stay within a size for ever, and the shape never changes",
                "an_exact_start_gets_its_answer",
                _SHAPES,
            ),
        ),
        question(
            "4",
            "Do two equal ones mirror each other, with spin, and too little energy to part?",
            _mirrored_with_spin,
            leaf(
                "stay together",
                "they stay within a size for ever, and no two ever meet",
                "stays_together_is_right",
                _AFTER,
            ),
        ),
        question(
            "5",
            "Do two of them ever collide?",
            _not_found("no exact way to find a collision is known here"),
            leaf("collision", "the motion ends there, by the words of the question"),
        ),
        question(
            "6",
            "Does one ever leave with speed to spare?",
            _run_fate,
            leaf(
                "thrown out",
                "one leaves for ever, unless the other two collide",
                "thrown_out_is_right",
                _AFTER,
            ),
        ),
        question(
            "7",
            "Is there a size that they never get past?",
            _not_found("only each size can be tried, and a no never shows up"),
            leaf("stay together, open", "they stay together, and nothing here shows it"),
        ),
        question(
            "8",
            "Does one get farther than any size, and stay away for good?",
            _not_found("a run shows neither yes nor no"),
            leaf("leaves with no speed to spare", "it leaves, and nothing here shows it"),
        ),
        question(
            "9",
            "Are there two that can never leave?",
            _two_never_leave,
            leaf(
                "open, but two never leave",
                "only one of them can ever leave, and whether it does is open",
                "the_sharp_test_keeps_the_closest_pair",
                _LEAVERS,
            ),
        ),
    ]


# Plug-ins go here, one entry each, as the top of this file says. There are none yet.
_PLUGINS = []


def tree():
    """The questions in order: the eight, and each plug-in after the one that it names."""
    questions = _core()
    for spec in _PLUGINS:
        spec = dict(spec)
        new = question(
            **{
                **spec,
                "yes": _leaf_of(spec["yes"]),
                "no": _leaf_of(spec.get("no", "next")),
                "unknown": _leaf_of(spec.get("unknown", "next")),
            }
        )
        ids = [q.id for q in questions]
        if new.id in ids:
            raise ChemError(f"there is already a question {new.id}")
        if new.after not in ids:
            raise ChemError(f"question {new.id} follows {new.after}, and there is no such question")
        questions.insert(ids.index(new.after) + 1, new)
    return questions


QUESTIONS = tree()


def walk(start, steps=500, questions=None):
    """Send a start down the tree. The answer has `path` and `leaf`.

    `path` has a row for each question that was asked: its id, its text, `yes`, `no`, or
    `not found`, and the note of the function that answered. A `not found` goes on to the question
    after, and so does a `no`. A yes ends the walk at that question's leaf, and so does the end of
    the list, at `open`.
    """
    questions = QUESTIONS if questions is None else questions
    path = []
    for one in questions:
        answer, note = one.ask(start, steps)
        word = {True: "yes", False: "no", None: "not found"}[answer]
        path.append((one.id, one.text, word, note))
        target = {True: one.yes, False: one.no, None: one.unknown}[answer]
        if target != "next":
            return thing("walk", path=tuple(path), leaf=target)
    return thing("walk", path=tuple(path), leaf=OPEN)


def draw(questions=None):
    """The tree as text, one line for each question, with what each answer leads to."""
    lines = []
    for one in QUESTIONS if questions is None else questions:
        row = f"{one.id:>3}. {one.text}"
        for word, target in (("yes", one.yes), ("no", one.no), ("not found", one.unknown)):
            if target != "next":
                row += f"\n       {word}: {target.title}"
                if target.theorem:
                    file = target.file.removesuffix(".chem.py")
                    row += f"\n            {file}.{target.theorem}"
        lines.append(row)
    return "\n".join(lines)


def leaves(questions=None):
    """Every leaf that a walk can end at, in the order of the questions, and `open`."""
    found = []
    for one in QUESTIONS if questions is None else questions:
        found += [t for t in (one.yes, one.no, one.unknown) if t != "next"]
    return [*found, OPEN]


# --- What was checked. ---

_masses = (1, 1, 1)
_fast = [(1, (0, 0), (0, 0)), (1, (1, 0), (0, 3)), (1, (0, 1), (-3, 0))]
# Sides 3, 4, 5 and G = 40/47: the energy of motion 2/3 is the pull, so E = 0 exactly.
_zero = [(1, (0, 0), (0, 0)), (1, (3, 0), (1, 0)), (1, (0, 4), (0, 1))]
_falling = [(1, (0, 0), (0, 0)), (1, (1, 0), (0, 0)), (1, (50, 0), (0, 0))]
_turning = [(1, (-1, 0), (0, -1)), (1, (0, 0), (0, 0)), (1, (1, 0), (0, 1))]
_mirrored = [
    (1, (1, 0, 0), (0, Fraction(1, 2), 0)),
    (1, (-1, 0, 0), (0, Fraction(-1, 2), 0)),
    (1, (0, 0, Fraction(1, 2)), (0, 0, 0)),
]
_closing = [
    (1, (-1, 0), (Fraction(-1, 10), 0)),
    (1, (1, 0), (Fraction(1, 10), 0)),
    (2, (0, 2), (0, Fraction(1, 2))),
]
_corners = [(m, x, (0, 0, 0)) for m, x in ((1, (1, 0, 0)), (2, (0, 1, 0)), (3, (0, 0, 1)))]
_far_third = [
    (1, (Fraction(-1, 2), 0), (0, Fraction(-1, 2))),
    (1, (Fraction(1, 2), 0), (0, Fraction(1, 2))),
    (1, (15, 0), (0, Fraction(1, 4))),
]
_near_third = [*_far_third[:2], (1, (10, 0), (0, Fraction(1, 4)))]
_visitor = [
    (1, (Fraction(-1, 2), 0), (0, Fraction(-7, 10))),
    (1, (Fraction(1, 2), 0), (0, Fraction(7, 10))),
    (Fraction(1, 10), (3, 1), (-1, 0)),
]
_calm = [
    (1, (Fraction(-1, 2), 0), (0, Fraction(-7, 10))),
    (1, (Fraction(1, 2), 0), (0, Fraction(7, 10))),
    (Fraction(1, 1000), (10, 0), (0, Fraction(4, 9))),
]


def _ends(rows, strength, name, steps=500):
    """The leaf where a start ends, and the ids that were asked."""
    got = walk(start(rows, strength), steps)
    return got.leaf.title == name, [row[0] for row in got.path]


@theorem
def a_sign_of_roots_is_decided_without_rounding():
    """sqrt 2 + sqrt 3 against 3.146264369941972 and 973: both sides of it, and an equality.

    The sum is 3.14626436994197234..., so a float cannot tell it from the number at its 16th digit.
    """
    roots = [Fraction(2), Fraction(3)]
    near = Fraction(3146264369941972, 10**15)  # a little below the sum
    above = {_ONE: near + Fraction(1, 10**15)} | {frozenset({0}): -1, frozenset({1}): -1}
    below = {_ONE: near} | {frozenset({0}): -1, frozenset({1}): -1}
    same = {_ONE: Fraction(3)} | {frozenset({0}): -1, frozenset({1}): -1, frozenset({0, 1}): 0}
    four = {_ONE: Fraction(5)} | {frozenset({0}): -2, frozenset({1}): 0}  # 5 - 2 sqrt 2 > 0
    sums = {_ONE: Fraction(0)} | {frozenset({0}): 3, frozenset({1}): -2}  # 3 sqrt 2 - 2 sqrt 3
    same_root = {frozenset({0}): 1, frozenset({1}): -1}  # sqrt 2 - sqrt 3 < 0
    return (
        _sign(above, roots) == 1
        and _sign(below, roots) == -1
        and _sign(same, roots) == -1
        and _sign(four, roots) == 1
        and _sign(sums, roots) == 1
        and _sign(same_root, roots) == -1
        and _sign({frozenset({0}): 1, frozenset({1}): -1}, [Fraction(4), Fraction(4)]) == 0
        and _sign({frozenset({0}): 1, frozenset({1}): -1}, [Fraction(8), Fraction(2)]) == 1
    )


@theorem
def the_energy_is_decided_exactly_below_at_and_above_zero():
    """A pair at rest 1 apart with G m m' = 1 and a third: below. Fast ones: above. 3-4-5: zero."""
    low = start(_falling)
    high = start(_fast)
    zero = start(_zero, _G * Fraction(40, 47))
    nearly = start(_zero, _G * Fraction(40, 47) * (1 - Fraction(1, 10**30)))
    return (
        low.energy_sign == -1
        and high.energy_sign == 1
        and zero.energy_sign == 0
        and nearly.energy_sign == 1
    )


@theorem
def too_much_energy_ends_at_question_1():
    """A start with energy above 0 is answered at once: yes to question 1, and nothing is run."""
    return _ends(_fast, _G, "parts or collides") == (True, ["1"])


@theorem
def exactly_no_energy_ends_at_question_2():
    """The 3-4-5 start has E = 0 and is not above it: no to 1, yes to 2."""
    return _ends(_zero, _G * Fraction(40, 47), "no size holds them") == (True, ["1", "2"])


@theorem
def a_line_with_energy_below_zero_ends_at_question_3():
    """Three at rest on a line, E < 0: no to 1 and 2, yes to 3."""
    return _ends(_falling, _G, "collide on a line") == (True, ["1", "2", "3"])


@theorem
def a_mirror_in_a_plane_with_energy_below_zero_ends_at_question_3a():
    """Two equal ones part at first, and one of mass 2 moves away on the mirror: yes to 3a."""
    return _ends(_closing, _G, "collide in a mirror") == (True, ["1", "2", "3", "3a"])


@theorem
def a_triangle_at_rest_ends_at_question_3b():
    """Masses 1, 2, and 3 at rest at the corners of an equilateral triangle: yes to 3b."""
    return _ends(_corners, _G, "all three meet") == (True, ["1", "2", "3", "3a", "3b"])


@theorem
def a_line_that_turns_ends_at_question_3c():
    """The turning line of `three_body_ellipsoid`, with the same strength 4/5: yes to 3c."""
    found = _ends(_turning, _G * Fraction(4, 5), "keep their shape")
    return found == (True, ["1", "2", "3", "3a", "3b", "3c"])


@theorem
def a_mirror_with_spin_ends_at_question_4():
    """A pair that turns, and a third that falls through it along the axis: yes to 4.

    It agrees with `longest_reach`, which finds the same by bounds: it gives a length here.
    """
    found = _ends(_mirrored, _G, "stay together")
    reach = _program("three_body_fates").longest_reach(start(_mirrored).bodies, _G)
    return found == (True, ["1", "2", "3", "3a", "3b", "3c", "4"]) and reach is not None


@theorem
def two_that_never_leave_are_found_at_question_9():
    """The start at 15 of `tree_who_can_leave` passes the sharp test, and at 10 it does not."""
    found, note = _two_never_leave(start(_far_third), 0)
    return (
        found
        and note.endswith("only body 2 can")
        and not _two_never_leave(start(_near_third), 0)[0]
    )


@theorem
def a_mirror_without_enough_spin_energy_is_not_called_together():
    """The same start with strength 1/10 is bound too weakly to stay by this argument: no to 4."""
    strength = _G / 10
    one = start(_turning, strength)
    fates = _program("three_body_fates")
    return (
        _mirrored_with_spin(one, 0)[0] == (fates.longest_reach(one.bodies, strength) is not None)
        and walk(one, 8).leaf.title != "stay together"
    )


@theorem
def a_body_that_leaves_ends_at_question_6():
    """A light body passes a pair and leaves for ever, as `three_body_ellipsoid` shows."""
    found, asked = _ends(_visitor, _G, "thrown out", 400)
    return found and asked == ["1", "2", "3", "3a", "3b", "3c", "4", "5", "6"]


@theorem
def a_start_that_no_question_settles_ends_at_open():
    """A third at 10, after a few steps: not found at 5, 6, 7, and 8, and a no to all others."""
    got = walk(start(_near_third), 16)
    words = [row[2] for row in got.path]
    return got.leaf.title == "open" and words == ["no"] * 7 + ["not found"] * 4 + ["no"]


@theorem
def a_question_can_be_added_with_one_entry():
    """A new question goes in after the one it names, and a yes on it ends the walk there."""
    extra = {
        "id": "4a",
        "after": "4",
        "text": "Is the start at rest?",
        "ask": lambda s, steps: (
            all(not any(v) for v in s.velocities),
            "at rest",
        ),
        "yes": {"name": "at rest", "meaning": "a test leaf"},
    }
    saved = list(_PLUGINS)
    _PLUGINS.append(extra)
    try:
        longer = tree()
    finally:
        _PLUGINS[:] = saved
    got = walk(start(_calm, _G), 16, longer)
    still = [q.id for q in longer]
    return (
        still[still.index("4") + 1] == "4a"
        and [q.id for q in tree()] == [i for i in still if i != "4a"]
        and "4a" in [r[0] for r in got.path]
        and got.leaf.title == "open, but two never leave"
    )


@theorem
def a_question_with_no_place_or_a_second_use_of_an_id_is_refused():
    """The names must be clear: a plug-in that follows nothing, or repeats an id, is an error."""
    saved = list(_PLUGINS)
    problems = 0
    try:
        for spec in (
            {"id": "9", "after": "99", "text": "?", "ask": _not_found("x"), "yes": "next"},
            {"id": "5", "after": "4", "text": "?", "ask": _not_found("x"), "yes": "next"},
        ):
            _PLUGINS[:] = [*saved, spec]
            try:
                tree()
            except ChemError:
                problems += 1
    finally:
        _PLUGINS[:] = saved
    return problems == 2


@theorem
def two_bodies_in_one_place_are_refused():
    """A start with a collision in it is not a start."""
    rows = [(1, (0, 0), (0, 0)), (1, (0, 0), (1, 0)), (1, (1, 0), (0, 1))]
    try:
        start(rows)
    except ChemError as error:
        return "same place" in str(error)
    return False


def _defined_in(file, name):
    """Whether the program `file` beside this one defines a function called `name`."""
    tree_ = ast.parse((_HERE / file).read_text(encoding="utf-8"))
    return any(isinstance(n, ast.FunctionDef) and n.name == name for n in tree_.body)


@theorem
def every_leaf_names_a_theorem_that_exists():
    """The theorem of each leaf is defined in the file that it names. Only the name is checked."""
    return all(
        _defined_in(one.file, one.theorem) for one in leaves() if one.theorem is not None
    ) and any(one.theorem is not None for one in leaves())


# Prints:
#
#       1. Is E above 0?
#            yes: parts or collides
#                 for_ever_cases.with_energy_to_spare_they_part
#       2. Is E exactly 0?
#            yes: no size holds them
#                 for_ever_cases.with_no_energy_they_do_not_stay_together
#       3. Do all places and speeds lie on one line?
#            yes: collide on a line
#                 for_ever_cases.on_a_line_with_energy_below_zero_they_collide
#      3a. Do two equal ones mirror each other in a plane that the third never leaves?
#            yes: collide in a mirror
#                 tree_mirrors.without_spin_the_two_collide_if_the_energy_is_below_zero
#      3b. Does their shape stay the same, until all three meet?
#            yes: all three meet
#                 tree_shapes_that_stay.an_exact_start_gets_its_answer
#      3c. Does their shape stay the same for ever?
#            yes: keep their shape
#                 tree_shapes_that_stay.an_exact_start_gets_its_answer
#       4. Do two equal ones mirror each other, with spin, and too little energy to part?
#            yes: stay together
#                 for_ever_after.stays_together_is_right
#       5. Do two of them ever collide?
#            yes: collision
#       6. Does one ever leave with speed to spare?
#            yes: thrown out
#                 for_ever_after.thrown_out_is_right
#       7. Is there a size that they never get past?
#            yes: stay together, open
#       8. Does one get farther than any size, and stay away for good?
#            yes: leaves with no speed to spare
#       9. Are there two that can never leave?
#            yes: open, but two never leave
#                 tree_who_can_leave.the_sharp_test_keeps_the_closest_pair
#
#     too fast: parts or collides
#       1. yes: E is above 0
#
#     E = 0: no size holds them
#       1. no: E is not above 0
#       2. yes: E = 0
#
#     at rest on a line: collide on a line
#       1. no: E is not above 0
#       2. no: E is below 0
#       3. yes: all lie on one line
#
#     a pair that moves apart below a third: collide in a mirror
#       1. no: E is not above 0
#       2. no: E is below 0
#       3. no: they span more than a line
#       3a. yes: bodies 0 and 1 mirror each other in a plane
#
#     at rest at three corners: all three meet
#       1. no: E is not above 0
#       2. no: E is below 0
#       3. no: they span more than a line
#       3a. no: no pair of equal masses mirrors in a plane
#       3b. yes: equilateral, and all three meet at one point
#
#     turning line: keep their shape
#       1. no: E is not above 0
#       2. no: E is below 0
#       3. no: they span more than a line
#       3a. no: no pair of equal masses mirrors in a plane
#       3b. no: on a line, and they stay together for ever
#       3c. yes: on a line, and they stay together for ever
#
#     a third that falls through a pair: stay together
#       1. no: E is not above 0
#       2. no: E is below 0
#       3. no: they span more than a line
#       3a. no: no pair of equal masses mirrors in a plane
#       3b. no: the shape changes
#       3c. no: the shape changes
#       4. yes: bodies 0 and 1 mirror each other, with spin, and E is under the floor
#
#     visitor: thrown out
#       1. no: E is not above 0
#       2. no: E is below 0
#       3. no: they span more than a line
#       3a. no: no pair of equal masses mirrors in a plane
#       3b. no: the shape changes
#       3c. no: the shape changes
#       4. no: no pair of equal masses mirrors with enough spin and too little energy
#       5. not found: no exact way to find a collision is known here
#       6. yes: body 2 leaves, after 44 steps
#
#     calm orbit: open, but two never leave
#       1. no: E is not above 0
#       2. no: E is below 0
#       3. no: they span more than a line
#       3a. no: no pair of equal masses mirrors in a plane
#       3b. no: the shape changes
#       3c. no: the shape changes
#       4. no: no pair of equal masses mirrors with enough spin and too little energy
#       5. not found: no exact way to find a collision is known here
#       6. not found: undecided after 16 steps: the steps ran out
#       7. not found: only each size can be tried, and a no never shows up
#       8. not found: a run shows neither yes nor no
#       9. yes: bodies 0 and 1 never leave, so only body 2 can
#
#     a third not so far out: open
#       1. no: E is not above 0
#       2. no: E is below 0
#       3. no: they span more than a line
#       3a. no: no pair of equal masses mirrors in a plane
#       3b. no: the shape changes
#       3c. no: the shape changes
#       4. no: no pair of equal masses mirrors with enough spin and too little energy
#       5. not found: no exact way to find a collision is known here
#       6. not found: undecided after 16 steps: the steps ran out
#       7. not found: only each size can be tried, and a no never shows up
#       8. not found: a run shows neither yes nor no
#       9. no: the spin and the energy let the closest pair change
@main
def send_starts_down_the_tree():
    print(draw())
    for name, rows, strength, steps in (
        ("too fast", _fast, _G, 500),
        ("E = 0", _zero, _G * Fraction(40, 47), 500),
        ("at rest on a line", _falling, _G, 500),
        ("a pair that moves apart below a third", _closing, _G, 500),
        ("at rest at three corners", _corners, _G, 500),
        ("turning line", _turning, _G * Fraction(4, 5), 500),
        ("a third that falls through a pair", _mirrored, _G, 500),
        ("visitor", _visitor, _G, 400),
        ("calm orbit", _calm, _G, 16),
        ("a third not so far out", _near_third, _G, 16),
    ):
        got = walk(start(rows, strength), steps)
        print()
        print(f"{name}: {got.leaf.title}")
        for id_, _, word, note in got.path:
            print(f"  {id_}. {word}: {note}")
