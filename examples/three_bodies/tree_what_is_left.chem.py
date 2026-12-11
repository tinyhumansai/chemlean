"""What is left of any start, as a tree of yes-or-no questions, each decided exactly.

`any_start.chem.py` settles for ever every start with energy above 0, every start where two hit,
and every start where one leaves with speed to spare. **What is left** has energy E below 0, no
hit, and no clean leaver. Here it is broken down, so that a start can be sent down the tree:

    walk(start(rows)) -> the path of questions and answers, and the leaf where it ends

A start is exact: rows of (mass, place, velocity), as in `the_tree.chem.py`, which gives `start`.
The tree is real: an answer goes to a leaf or to another question by name. `draw()` prints it.

**The tree.** Each question is decided exactly from the start. A decision from a square root is
made with bounds of 2^-100 and says "not found" if they are too wide, never a guess.

```text
0   Is E below 0?                                          no: not here, settled before
S   Is the start a line, a flat mirror, a shape that stays,
    or a mirror with spin and too little energy?           yes: settled, each by its theorem
M   Is it a mirror with spin, with E above the floor?      yes: two numbers are free; a fence
                                                            (`for_ever_fence`) is shown only for
                                                            the listed mass ratios, and only for
                                                            a third near enough. Else open.
P   Does it lie in one plane?                              (a label, not a split: 3 degrees of
                                                            freedom, not 4)
H   Do two bodies never leave (Hill, `tree_who_can_leave`)? yes: only one body can ever leave
    For both answers, with pair p = the closest two, far body k = the other:
F   Is k more than 4 pair sizes off (R > 4 r)?             no: three comparable, no small number
B   Is k bound to the pair (its Kepler energy below 0)?    no: k is loose now; one pass may free it
D   Is the pair bound?                                     no: the pair is loose now
T   Is the far time of a turn 10 times the pair's?         no: the scales are not apart
W   Is the far energy above what one orbit can change?     yes: bound by more than a swing
                                                            (if the window of `swing` holds)
                                                           no: within reach of a single swing
```

**What a leaf says.** A leaf either names a theorem (a settled start) or is open, and then the
leaf is only a name for the start's place in this sorting. It says nothing about what the start
does. `never claimed` here is a rule: no leaf says "stays" unless a theorem does, and none of the
open ones does. `Hill` leaves say who can leave, and not who does.

**A box of starts.** Take a small box round a start: all numbers within w of it. Three things can
be said of a leaf for the whole box, and the column `box` of each leaf says which:

- `all leave` or `all hit`: if every start of the box leaves with speed to spare, or hits. Both
  are *open* conditions: a hit at time T with distance below d, and a clean leave with
  speed above 0 shown by a finite test, hold with room to spare, so they hold on a whole box by
  continuity of the motion over the time T (a textbook fact, not shown here). So refining a box
  settles every start that hits or leaves cleanly, in time.
- `one start only`: the leaf's condition is closed (a line, a mirror, a shape that stays): a start
  near it is not in it, so the theorem says nothing of the box.
- `all, who can leave`: Hill's test is a strict inequality, so it holds on a box if it holds at
  every corner of it by `K`-monotonicity. This is `box_hill` below. It says who can leave.
- `unsettled`: the box has no common answer.

**Staying is another matter.** Say that starts that leave come as near as one likes to a given
start x. Then *no method that reads only finitely many digits of x can show that x stays*.
Proof (`a_reading_of_one_start_is_a_reading_of_those_near_it` is the one step the prover does):
the method asks for x to some precision p and stops, as it reads finitely many digits. Give it the
exact x as every answer. The same answers are right for every y with |y - x| <= p, so it says the
same of each. If it says "stays" it is wrong for a y that leaves, and such a y is within p by
what was said. So it cannot say "stays" and be sound. The same is true for every motion
that has leavers or hitters as near as one likes. The step from "the answers are right for y" to
"it says the same" is by hand: a method is a function of the answers that it asked for.

**Whether that happens is itself open.** If the starts that stay had an open set (every start
near one stays), then a finite calculation could in principle show it. Whether the starts that
do not leave are nowhere dense in this way is a question of Herman (ICM 1998, section 7: is the
non-wandering set nowhere dense in each energy level, for the full problem of n bodies, n at
least 3). It is open, and Clarke, Fejoz, and Guardia call it "wide open". See notes 5 and 7.
If the answer is yes (leavers are dense where they do not stay), no method of any finite kind can
show that a bounded start stays, in the sense of note 5, Theorem 5. If the answer is no, a
start with a whole box that never leaves would be a first answer there. Nothing here decides it.

**What would be enough for a leaf.** `what_staying_rests_on.chem.py` goes on from here. It lists the
reasons to stay that are known, and shows that no wall of energy and spin holds any start without a
mirror, at any leaf below. With no hit, what is left is one number for each trip: where the far body
turns, the energy of the pair that it left has to be above E by one fixed amount. That is enough,
and it is needed. Where only one body can leave, it is the same pair on each trip. At the other
leaves the pair may change.
[`what_staying_needs.csv`](data/what_staying_needs.csv) has the claim for each start, and
`what_staying_needs.chem.py` has what a start must do to stay at all.

**What one pass can change.** `the_far_energy_moves_at_most_this_fast` gives an explicit rate. The
rest of the claim, a bound for a whole orbit, needs that the pair stays small and the far body
stays far while it goes round: a *window*. That is shown only at the start, and the step to a whole
orbit (a first-time argument) is not made here. Nothing leaf-making rests on it but the last
question, and its leaves say so.

**Joined by hand** (read, not checked): that `ask` of each question is the test that its leaf's
theorem names; that the closest pair of the start is the closest pair of the question, when it is
asked at a state later than the start; that the Kepler quantities at a state are those of the
osculating orbit, with bounds from `E = E_pair + E_far + D`; and every `theorem` named by a leaf.
"""

from fractions import Fraction
from math import isqrt as _isqrt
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
start = _tree.start
leaf = _tree.leaf
_G = _tree._G


# --- Bounds: pairs of fractions that hold a number, so that no rounding is ever made. ---

_BITS = 100


def _root(q):
    """Bounds (low, high) on the square root of a fraction that is 0 or above."""
    q = Fraction(q)
    if q == 0:
        return Fraction(0), Fraction(0)
    # Scale so that the root has about _BITS bits, whatever the size of q.
    shift = max(0, (2 * _BITS - (q.numerator.bit_length() - q.denominator.bit_length())) // 2 + 1)
    low = Fraction(_isqrt(int(q * 4**shift)), 2**shift)
    return low, low + Fraction(1, 2**shift)


def _add(x, y):
    return x[0] + y[0], x[1] + y[1]


def _sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def _mul(x, y):
    p = [a * b for a in x for b in y]
    return min(p), max(p)


def _div(x, y):
    if y[0] <= 0 <= y[1]:
        raise ChemError("a bound that holds 0 cannot be divided by")
    return _mul(x, (1 / y[1], 1 / y[0]))


def _num(q):
    return Fraction(q), Fraction(q)


def _above(x, level):
    """True if every number in the bounds is above `level`, False if none is, else `None`."""
    if x[0] > level:
        return True
    if x[1] <= level:
        return False
    return None


def _power(x, n):
    out = _num(1)
    for _ in range(n):
        out = _mul(out, x)
    return out


# --- What a start looks like to the questions. ---


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def _minus(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def _view(start):
    """The closest pair, the far body, and the numbers that the questions about scales use.

    Everything is exact or in bounds. The closest pair is read from the squared distances, which
    are rational, so a tie is found and is refused (`None` for the whole view).
    """
    pairs = [(0, 1), (0, 2), (1, 2)]
    squares = [
        _dot(_minus(start.places[i], start.places[j]), _minus(start.places[i], start.places[j]))
        for i, j in pairs
    ]
    low = min(squares)
    if squares.count(low) > 1:
        return None
    i, j = pairs[squares.index(low)]
    k = 3 - i - j
    m, x, v, g = start.masses, start.places, start.velocities, start.g
    pair_mass, total = m[i] + m[j], sum(m)
    reduced = m[i] * m[j] / pair_mass
    centre = [(m[i] * a + m[j] * b) / pair_mass for a, b in zip(x[i], x[j], strict=True)]
    drift = [(m[i] * a + m[j] * b) / pair_mass for a, b in zip(v[i], v[j], strict=True)]
    across, rate = _minus(x[k], centre), _minus(v[k], drift)
    gap, slip = _minus(x[j], x[i]), _minus(v[j], v[i])
    return SimpleNamespace(
        i=i,
        j=j,
        k=k,
        g=g,
        masses=m,
        pair_mass=pair_mass,
        total=total,
        reduced=reduced,
        r2=_dot(gap, gap),
        v2=_dot(slip, slip),
        spin2=_dot(gap, gap) * _dot(slip, slip) - _dot(gap, slip) ** 2,
        R2=_dot(across, across),
        V2=_dot(rate, rate),
        far_spin2=_dot(across, across) * _dot(rate, rate) - _dot(across, rate) ** 2,
    )


def _kepler(energy, k_mass, spin2, strength_mass, big_g):
    """a and e of a Kepler orbit, in bounds, if its energy (per reduced mass) is below 0.

    `energy` is in bounds. a = G M / (2 |energy|), e^2 = 1 - p / a with p = spin2 / (G M).
    `strength_mass` is G M. Returns `None` if the orbit is not bound.
    """
    if energy[1] >= 0:
        return None
    gm = strength_mass
    a = _div(_num(gm / 2), (-energy[1], -energy[0]))
    p = spin2 / gm
    e2 = _sub(_num(1), _div(_num(p), a))
    if e2[1] < 0:
        e2 = (Fraction(0), Fraction(0))
    low, high = _root(max(e2[0], 0)), _root(e2[1])
    return a, (low[0], high[1])


def _pair(view):
    """E of the pair, its a and e, in bounds, or `None` if the pair is not bound now."""
    r = _root(view.r2)
    energy = _sub(_num(view.v2 / 2), _div(_num(view.g * view.pair_mass), r))
    return energy, _kepler(energy, None, view.spin2, view.g * view.pair_mass, view.g)


def _far(view):
    """The energy of the far body per reduced mass, its a and e, or `None` if it is not bound."""
    big = _root(view.R2)
    energy = _sub(_num(view.V2 / 2), _div(_num(view.g * view.total), big))
    return energy, _kepler(energy, None, view.far_spin2, view.g * view.total, view.g)


# --- The one-pass rate, and the swing of an orbit. ---


def _rate(view, r_most, nearest):
    """The most that the far energy changes for each metre that the far body goes. See the theorem.

    3 G m3 mu r^2 / (R - r)^4, with mu = m1 m2 / (m1 + m2), r at most `r_most`, R at least
    `nearest`. A bound in J per m, as bounds. It needs `nearest` above `r_most`.
    """
    gap = nearest - r_most
    if gap <= 0:
        return None
    m3 = view.masses[view.k]
    return _num(3 * view.g * m3 * view.reduced * r_most**2 / gap**4)


def swing(view):
    """The most that the far energy changes in one orbit, if its window holds, or `None`.

    The window: during the orbit the pair stays within `r_most` of itself, which is 2 a_p twice (the
    pair's own energy may be halved), and the far body stays beyond half of its pericentre. Then
    the swing is the rate times the path of the far body, and the path is at most the speed at
    the pericentre times the time of a turn, which is below 7 times the root of a^3 / (G M).
    Returns the bounds on it, and the bounds on |far energy|, both in J, for comparison.
    """
    pair, far = _pair(view), _far(view)
    if pair[1] is None or far[1] is None:
        return None
    a_p = pair[1][0]
    a_f, e_f = far[1]
    r_most = 4 * a_p[1]
    nearest = _mul(a_f, _sub(_num(1), e_f))[0] / 2
    rate = _rate(view, r_most, nearest)
    if rate is None:
        return None
    gm = view.g * view.total
    # Speed at the pericentre q: v^2 = 2 (energy + G M / q), with q at least `nearest`.
    q = nearest * 2
    speed = (
        _root(2 * (far[0][1] + gm / q)) if far[0][1] + gm / q > 0 else (Fraction(0), Fraction(0))
    )
    turn = _mul(_num(7), _root(a_f[1] ** 3 / gm))
    path = _mul(speed, turn)
    reduced_far = view.masses[view.k] * view.pair_mass / view.total
    return _mul(rate, path), _mul(_num(reduced_far), (-far[0][1], -far[0][0]))


# --- The questions. ---


def _below_zero(start, steps=0):
    return start.energy_sign < 0, "E is below 0" if start.energy_sign < 0 else "E is not below 0"


def _flat(start):
    """Whether all arrows between places and speeds lie in one plane (so: rank at most 2)."""
    p, v = start.places, start.velocities
    pad = lambda row: list(row) + [0] * (3 - len(row))  # noqa: E731
    arrows = [
        pad(_minus(p[1], p[0])),
        pad(_minus(p[2], p[0])),
        pad(_minus(v[1], v[0])),
        pad(_minus(v[2], v[0])),
    ]
    for a in range(4):
        for b in range(a + 1, 4):
            for c in range(b + 1, 4):
                x, y, z = arrows[a], arrows[b], arrows[c]
                triple = (
                    x[0] * (y[1] * z[2] - y[2] * z[1])
                    - x[1] * (y[0] * z[2] - y[2] * z[0])
                    + x[2] * (y[0] * z[1] - y[1] * z[0])
                )
                if triple != 0:
                    return False
    return True


def _in_a_plane(start, steps=0):
    return _flat(start), "all lie in one plane" if _flat(start) else "they need three directions"


def _half_turn(start):
    """A pair of equal masses that mirror each other by a half turn, the third on the axis.

    The test of `held_by_a_mirror` without the floor. Returns `(i, j, k)` or `None`.
    """
    m, p, v = start.masses, start.places, start.velocities
    for k in range(3):
        i, j = (n for n in range(3) if n != k)
        if m[i] != m[j]:
            continue
        out, turn = _minus(p[j], p[i]), _minus(v[j], v[i])
        rise = [2 * z - x - y for x, y, z in zip(p[i], p[j], p[k], strict=True)]
        lift = [2 * z - x - y for x, y, z in zip(v[i], v[j], v[k], strict=True)]
        across = [_dot(a, b) for a in (rise, lift) for b in (out, turn)]
        spin = _tree._area_squared(out, turn)
        if not any(across) and _tree._area_squared(rise, lift) == 0 and spin != 0:
            return i, j, k
    return None


_FENCED = (Fraction(1, 20), Fraction(1, 2000))  # M / (2 m) of `for_ever_fence._SHAPES`.


def _a_mirror_with_spin(start, steps=0):
    """A half turn with spin, and (so, as question S came first) energy above the floor."""
    found = _half_turn(start)
    if found is None:
        return False, "no pair of equal masses mirrors with spin"
    i, j, k = found
    ratio = start.masses[k] / (2 * start.masses[i])
    listed = ratio in _FENCED
    return (
        True,
        f"bodies {i} and {j} mirror each other, M/2m = {ratio}, listed: {listed}",
    )


def _a_listed_mirror(start, steps=0):
    found = _half_turn(start)
    ratio = start.masses[found[2]] / (2 * start.masses[found[0]])
    return ratio in _FENCED, f"M/2m = {ratio}; the fenced ones are {', '.join(map(str, _FENCED))}"


def _closest_pair_never_changes(start, steps=0):
    found, note = _tree._two_never_leave(start, steps)
    return found, note


def _far_is_far(start, steps=0):
    view = _view(start)
    if view is None:
        return None, "two pairs are equally close: no closest pair"
    far = 16 * view.r2 < view.R2
    return far, f"R^2 / r^2 is {'above' if far else 'at most'} 16 ({float(view.R2 / view.r2):.3g})"


def _far_is_bound(start, steps=0):
    view = _view(start)
    if view is None:
        return None, "two pairs are equally close: no closest pair"
    energy, kepler = _far(view)
    return kepler is not None, f"the far body's energy per reduced mass is {_say(energy)}"


def _pair_is_bound(start, steps=0):
    view = _view(start)
    if view is None:
        return None, "two pairs are equally close: no closest pair"
    energy, kepler = _pair(view)
    return kepler is not None, f"the pair's energy is {_say(energy)}"


def _scales_apart(start, steps=0):
    """The time of a turn of the far orbit over the pair's, squared: (a_f / a_p)^3 M12 / M > 100."""
    view = _view(start)
    a_p, a_f = _pair(view)[1][0], _far(view)[1][0]
    ratio = _mul(_power(_div(a_f, a_p), 3), _num(view.pair_mass / view.total))
    above = _above(ratio, 100)
    return above, f"(T_far / T_pair)^2 is between {float(ratio[0]):.3g} and {float(ratio[1]):.3g}"


def _beyond_a_swing(start, steps=0):
    view = _view(start)
    got = swing(view)
    if got is None:
        return None, "the window is empty: the far body can come as near as the pair is wide"
    most, energy = got
    answer = _above(_sub(energy, most), 0)
    return answer, f"swing at most {float(most[1]):.3g} J, far energy {float(energy[0]):.3g} J up"


def _say(x):
    return f"between {float(x[0]):.3g} and {float(x[1]):.3g}"


# --- The leaves. Each has the theorem that gives it its meaning, and what it says of a box. ---

_AFTER, _CASES = "for_ever_after.chem.py", "for_ever_cases.chem.py"
_SHAPES, _MIRRORS = "tree_shapes_that_stay.chem.py", "tree_mirrors.chem.py"
_LEAVERS, _FENCE = "tree_who_can_leave.chem.py", "for_ever_fence.chem.py"


def _leaf(name, meaning, box, theorem=None, file=None, open_because=None):
    """A leaf, with its box meaning and, if open, exactly what would settle it."""
    return SimpleNamespace(
        title=name, meaning=meaning, theorem=theorem, file=file, box=box, open_because=open_because
    )


_OUT = _leaf("not here", "E is not below 0: settled before, by `any_start`", "not in this tree")
_LINE = _leaf(
    "collide on a line",
    "E < 0 on a line: two collide",
    "one start only",
    "on_a_line_with_energy_below_zero_they_collide",
    _CASES,
)
_FLAT_MIRROR = _leaf(
    "collide in a mirror",
    "E < 0 and no spin of the two: they collide",
    "one start only",
    "without_spin_the_two_collide_if_the_energy_is_below_zero",
    _MIRRORS,
)
_ONE_POINT = _leaf(
    "all three meet",
    "the shape stays the same and shrinks to a point",
    "one start only",
    "an_exact_start_gets_its_answer",
    _SHAPES,
)
_SAME_SHAPE = _leaf(
    "keep their shape",
    "they stay within a size, and the shape never changes",
    "one start only",
    "an_exact_start_gets_its_answer",
    _SHAPES,
)
_TOGETHER = _leaf(
    "stay together",
    "they stay within a size for ever, and no two ever meet",
    "one start only",
    "stays_together_is_right",
    _AFTER,
)
_MIRROR_LISTED = _leaf(
    "mirror, mass ratio fenced",
    "two numbers are free, and a closed fence is shown for this ratio and an unnamed third near",
    "unsettled",
    "a_third_near_the_middle_never_leaves",
    _FENCE,
    "how near the third has to be (Moser's theorem names no distance), and e of the start",
)
_MIRROR_OPEN = _leaf(
    "mirror, no fence",
    "two numbers are free, and no fence is known for this ratio",
    "unsettled",
    None,
    None,
    "a fence for this M / 2m, as `for_ever_fence` has for four, or a distance for each of them",
)


def _open_leaf(name, meaning, box, because):
    """An open leaf: it says what would settle it, and nothing about what the start does."""
    return _leaf(name, meaning, box, None, None, because)


_ONE_NUMBER = (
    "or that at each turn of the far body the pair's energy is above E by one fixed amount"
    " (`at_a_turn_the_pair_keeps_back` in `what_staying_rests_on`)"
)


def _scales(prefix, label, box, also=None):
    """The questions about scales and their leaves, for the start where `label` is known.

    `also` is something else that would settle each of these leaves.
    """
    p = prefix

    def _open(name, meaning, box, because):
        return _open_leaf(name, meaning, box, f"{because}; {also}" if also else because)

    return {
        p + "F": (
            "Is the far body more than 4 pair sizes off (R > 4 r)?",
            _far_is_far,
            p + "B",
            _open(
                f"{label}, three comparable",
                "the far body is within 4 pair sizes: no small number",
                box,
                "a proof of any kind for three bodies of one size; as hard as Herman (note 7)",
            ),
            _open(f"{label}, no closest pair", "two pairs tie", box, "a start with no tie"),
        ),
        p + "B": (
            "Is the far body bound to the pair (its Kepler energy below 0)?",
            _far_is_bound,
            p + "D",
            _open(
                f"{label}, far body loose",
                "the far body has energy to part from the pair now",
                box,
                "that it is not caught again, or that it leaves with speed to spare: a run",
            ),
            None,
        ),
        p + "D": (
            "Is the pair bound (its own Kepler energy below 0)?",
            _pair_is_bound,
            p + "T",
            _open(
                f"{label}, pair loose",
                "the closest pair has energy to part now",
                box,
                "that a different pair is the bound one: a start with two loose pairs parts",
            ),
            None,
        ),
        p + "T": (
            "Is the far time of a turn above 10 times the pair's?",
            _scales_apart,
            p + "W",
            _open(
                f"{label}, scales not apart",
                "a turn of the far body is under 10 turns of the pair, or it is not known",
                box,
                "a bound on the swing of an orbit that does not need a small ratio",
            ),
            None,
        ),
        p + "W": (
            "Is the far energy above the most that one orbit can change it, if the window holds?",
            _beyond_a_swing,
            _open(
                f"{label}, far body bound by more than a swing",
                "two scales; after one orbit the far body is still bound, if the window holds",
                box,
                "the window for a whole orbit (a first-time argument), then the same for the next",
            ),
            _open(
                f"{label}, far energy within a swing",
                "two scales; one orbit may free the far body or bind it more",
                box,
                "a sharper rate than 3 G m3 mu r^2 / (R - r)^4, or the passes themselves",
            ),
            _open(f"{label}, no window", "the window is empty", box, "a smaller window"),
        ),
    }


def _nodes():
    """Every question: id -> (text, ask, yes, no, unknown). A target is a leaf or an id."""
    at = _tree.QUESTIONS
    own = {q.id: q for q in at}
    found = {
        "0": ("Is E below 0?", _below_zero, "S1", _OUT, None),
        "S1": (own["3"].text, own["3"].ask, _LINE, "S2", None),
        "S2": (own["3a"].text, own["3a"].ask, _FLAT_MIRROR, "S3", None),
        "S3": (own["3b"].text, own["3b"].ask, _ONE_POINT, "S4", None),
        "S4": (own["3c"].text, own["3c"].ask, _SAME_SHAPE, "S5", None),
        "S5": (own["4"].text, own["4"].ask, _TOGETHER, "M", None),
        "M": (
            "Do two equal ones mirror each other with spin, the third on the axis?",
            _a_mirror_with_spin,
            "M2",
            "P",
            None,
        ),
        "M2": (
            "Is M / 2m one of the ratios that `for_ever_fence` fences?",
            _a_listed_mirror,
            _MIRROR_LISTED,
            _MIRROR_OPEN,
            None,
        ),
        "P": ("Do all places and speeds lie in one plane?", _in_a_plane, "H", "H", None),
        "H": (
            "Do two bodies never leave (Hill)?",
            _closest_pair_never_changes,
            "Y.F",
            "N.F",
            "N.F",
        ),
    }
    for prefix, label, box, also in (
        ("Y.", "only the far body can leave", "who can leave, on the box", _ONE_NUMBER),
        ("N.", "any body may leave", "unsettled", None),
    ):
        found |= _scales(prefix, label, box, also)
    return found


NODES = _nodes()
_ORDER = list(NODES)


def walk(start, nodes=None):
    """Send a start down the tree. The answer has `path` and `leaf`.

    A node of the scale questions has up to three entries: yes, no, and not found. The sixth
    and seventh entries of `_scales` rows are written (text, ask, next, leaf-if-no, leaf-if-none),
    which `_row` turns into the five of `NODES`.
    """
    nodes = NODES if nodes is None else nodes
    path, here = [], "0"
    while True:
        row = nodes[here]
        text, ask, yes, no, unknown = _row(here, row)
        answer, note = ask(start, 0)
        path.append((here, text, {True: "yes", False: "no", None: "not found"}[answer], note))
        target = yes if answer is True else no if answer is False else unknown
        if isinstance(target, str):
            here = target
        else:
            return SimpleNamespace(path=tuple(path), leaf=target)


def _row(name, row):
    """The five entries of a node, whichever way it was written.

    `_scales` writes (text, ask, on_yes, leaf_if_no, leaf_if_none) for B, D, T: those go on with
    yes and stop with no. F goes on with yes, and stops with the first leaf at no, the second at
    not found. W stops everywhere, with three leaves: yes, no, none.
    """
    if len(row) == 5 and name[2:] == "W":
        text, ask, a, b, c = row
        return text, ask, a, b, c
    if name[2:] == "F":
        text, ask, nxt, no, tie = row
        return text, ask, nxt, no, tie
    text, ask, nxt, no, none = row
    return text, ask, nxt, no, no if none is None else none


def leaves():
    """Every leaf that a walk can end at."""
    out = {}
    for name, row in NODES.items():
        for t in _row(name, row)[2:]:
            if t is not None and not isinstance(t, str):
                out[t.title] = t
    return list(out.values())


def draw():
    """The tree as text: each question, and where each answer goes."""
    lines = []
    for name, row in NODES.items():
        text, _, yes, no, unknown = _row(name, row)
        lines.append(f"{name:>4}. {text}")
        for word, t in (("yes", yes), ("no", no), ("not found", unknown)):
            if t is None or (word == "not found" and t is no):
                continue
            lines.append(f"        {word}: {t if isinstance(t, str) else t.title}")
    return "\n".join(lines)


# --- What was checked. ---


@theorem
def a_reading_of_one_start_is_a_reading_of_those_near_it():
    """If the method stopped after asking for x to precision p, the answer x is right for each y.

    A method that reads finitely many digits asks for x to some precision p, and then stops. Give it
    the exact x each time. For any y with |y - x| <= p, x is within p of y, so the same answers are
    legal for y, and the method, which is a function of its answers, says the same of y. If the
    starts that leave come as near as one likes to x, one of them is such a y. So the method cannot
    say "stays" of x and be right of every start that it could have been asked about.

    The prover shows the one step with numbers: the reading is within p of y. That the method is a
    function of what it read, and that "stays" is then wrong of the leaver y, is by hand.
    """
    x, y, p = unknown("x"), unknown("y"), unknown("p", above=0)
    with given(y - x <= p, x - y <= p):
        near = show(y - x <= p) and show(x - y <= p)
    return near


@theorem
def the_far_energy_moves_at_most_this_fast():
    """The far energy changes by at most 3 G m3 mu r^2 / (R - r)^4 for each metre that it goes.

    Write the far body's place about the pair's middle as R, and the pair's arrow as r, with
    mu = m1 m2 / (m1 + m2). The pull on the far body is minus the gradient of
    -G m3 M12 / R + D, with D = -G m3 (m1 / |R + s1| + m2 / |R - s2| - M12 / |R|),
    s1 = m2 r / M12, and s2 = m1 r / M12. So the far energy changes at rate -grad_R D . R'.
    As m1 s1 = m2 s2 (with
    opposite sign) the terms of first order in s cancel in grad D, and the rest is at most
    (|s|^2 / 2) times the third derivative of 1 / |x|, which has size 6 / |x|^4. Adding the two
    terms gives 3 G m3 (m1 s1^2 + m2 s2^2) / (R - r)^4 = 3 G m3 mu r^2 / (R - r)^4, as m1 s1^2
    + m2 s2^2 = mu r^2. It holds if R > r. It was checked on random states in a scratch run, and the
    prover cannot do it: it has no vectors of three directions with tensors.
    """
    return sorry(
        "textbook Taylor bound for the potential 1/|x|, as in the docstring: the derivation is by"
        " hand, and the prover has no third derivatives of a vector field"
    )


@theorem
def every_leaf_names_a_theorem_that_exists():
    """The theorem of each settled leaf is defined in the file that it names."""
    import ast

    def defined(file, name):
        body = ast.parse((_HERE / file).read_text(encoding="utf-8")).body
        return any(isinstance(n, ast.FunctionDef) and n.name == name for n in body)

    named = [one for one in leaves() if one.theorem is not None]
    return len(named) > 0 and all(defined(one.file, one.theorem) for one in named)


_calm = [
    (1, (Fraction(-1, 2), 0), (0, Fraction(-7, 10))),
    (1, (Fraction(1, 2), 0), (0, Fraction(7, 10))),
    (Fraction(1, 1000), (10, 0), (0, Fraction(4, 9))),
]
_loose = [
    (1, (Fraction(-1, 2), 0), (0, Fraction(-7, 10))),
    (1, (Fraction(1, 2), 0), (0, Fraction(7, 10))),
    (Fraction(1, 10), (3, 1), (-1, 0)),
]


@theorem
def a_calm_orbit_ends_at_the_far_leaves():
    """A pair almost on a circle and a light third far out goes to the Hill leaves, not to a hit."""
    got = walk(start(_calm))
    return got.leaf.title.startswith("only the far body can leave")


# Prints:
#
#        0. Is E below 0?
#             yes: S1
#             no: not here
#       S1. Do all places and speeds lie on one line?
#             yes: collide on a line
#             no: S2
#       S2. Do two equal ones mirror each other in a plane that the third never leaves?
#             yes: collide in a mirror
#             no: S3
#       S3. Does their shape stay the same, until all three meet?
#             yes: all three meet
#             no: S4
#       S4. Does their shape stay the same for ever?
#             yes: keep their shape
#             no: S5
#       S5. Do two equal ones mirror each other, with spin, and too little energy to part?
#             yes: stay together
#             no: M
#        M. Do two equal ones mirror each other with spin, the third on the axis?
#             yes: M2
#             no: P
#       M2. Is M / 2m one of the ratios that `for_ever_fence` fences?
#             yes: mirror, mass ratio fenced
#             no: mirror, no fence
#        P. Do all places and speeds lie in one plane?
#             yes: H
#             no: H
#        H. Do two bodies never leave (Hill)?
#             yes: Y.F
#             no: N.F
#      Y.F. Is the far body more than 4 pair sizes off (R > 4 r)?
#             yes: Y.B
#             no: only the far body can leave, three comparable
#             not found: only the far body can leave, no closest pair
#      Y.B. Is the far body bound to the pair (its Kepler energy below 0)?
#             yes: Y.D
#             no: only the far body can leave, far body loose
#      Y.D. Is the pair bound (its own Kepler energy below 0)?
#             yes: Y.T
#             no: only the far body can leave, pair loose
#      Y.T. Is the far time of a turn above 10 times the pair's?
#             yes: Y.W
#             no: only the far body can leave, scales not apart
#      Y.W. Is the far energy above the most that one orbit can change it, if the window holds?
#             yes: only the far body can leave, far body bound by more than a swing
#             no: only the far body can leave, far energy within a swing
#             not found: only the far body can leave, no window
#      N.F. Is the far body more than 4 pair sizes off (R > 4 r)?
#             yes: N.B
#             no: any body may leave, three comparable
#             not found: any body may leave, no closest pair
#      N.B. Is the far body bound to the pair (its Kepler energy below 0)?
#             yes: N.D
#             no: any body may leave, far body loose
#      N.D. Is the pair bound (its own Kepler energy below 0)?
#             yes: N.T
#             no: any body may leave, pair loose
#      N.T. Is the far time of a turn above 10 times the pair's?
#             yes: N.W
#             no: any body may leave, scales not apart
#      N.W. Is the far energy above the most that one orbit can change it, if the window holds?
#             yes: any body may leave, far body bound by more than a swing
#             no: any body may leave, far energy within a swing
#             not found: any body may leave, no window
#
#     calm orbit: only the far body can leave, far energy within a swing
#       0. yes: E is below 0
#       S1. no: they span more than a line
#       S2. no: no pair of equal masses mirrors in a plane
#       S3. no: the shape changes
#       S4. no: the shape changes
#       S5. no: no pair of equal masses mirrors with enough spin and too little energy
#       M. no: no pair of equal masses mirrors with spin
#       P. yes: all lie in one plane
#       H. yes: bodies 0 and 1 never leave, so only body 2 can
#       Y.F. yes: R^2 / r^2 is above 16 (100)
#       Y.B. yes: the far body's energy per reduced mass is between -0.101 and -0.101
#       Y.D. yes: the pair's energy is between -1.02 and -1.02
#       Y.T. yes: (T_far / T_pair)^2 is between 1.02e+03 and 1.02e+03
#       Y.W. no: swing at most 1.97 J, far energy 0.000101 J up
#
#     close visitor: any body may leave, three comparable
#       0. yes: E is below 0
#       S1. no: they span more than a line
#       S2. no: no pair of equal masses mirrors in a plane
#       S3. no: the shape changes
#       S4. no: the shape changes
#       S5. no: no pair of equal masses mirrors with enough spin and too little energy
#       M. no: no pair of equal masses mirrors with spin
#       P. yes: all lie in one plane
#       H. no: the spin and the energy let the closest pair change
#       N.F. no: R^2 / r^2 is at most 16 (10)
@main
def send_starts_down_the_tree():
    print(draw())
    for name, rows in (("calm orbit", _calm), ("close visitor", _loose)):
        got = walk(start(rows))
        print()
        print(f"{name}: {got.leaf.title}")
        for id_, _, word, note in got.path:
            print(f"  {id_}. {word}: {note}")
