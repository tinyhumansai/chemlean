"""Two bodies under forces that nature does not have, and what their motion must obey anyway.

Two numbers describe how a pair moves. `u` is how fast the distance grows, as a share of itself, and
`w` is how fast the pair turns, both per second. The push between them is made of steady parts, of
parts that grow with `u` or `w`, and of parts that grow with their squares. It is multiplied by the
distance, so a small pair and a large one move alike.

Then `u` and `w` follow a rule of their own, which holds no distance, no direction, and no mass. If
they come back to where they were, the pair moves to a beat: each beat repeats the last one, turned
and perhaps grown. A beat with no others beside it is a *rhythm*. Paths near it are drawn to it, or
pushed away. Springs and gravity have no rhythm.

No such force is known between two bodies on their own. Most of these take energy from nowhere, as
living or driven things seem to. An AI wrote the proofs that a theorem here does not hold, and no
mathematician has checked them. They are in `docs/research/invented-forces`, with what was known.
"""

from itertools import pairwise
from math import comb

from chemlean import *
from chemlean.units import middle

_moving = use("moving_bodies")
_follow = use("simulation").follow
_second = quantity("1 s")
_PARTS = ("1", "u", "w", "uu", "uw", "ww")
_TWISTED = {"along": ("w", "uw"), "sideways": ("1", "u", "uu", "ww")}


def force(along=None, sideways=None):
    """A push with a part along the line between the bodies, and one sideways to it.

    Each names how much there is of `1`, `u`, `w`, `uu`, `uw`, and `ww`, in seconds. For a distance
    r, the push along `{"1": -3, "u": 2}` changes their relative speed by (-3 + 2 u) r each second:
    a spring that pulls, and a push that grows as they part. Sideways is to the left, seen from one
    body to the other, so that a pair that turns anticlockwise has w above zero.
    """

    def listed(parts):
        for part in parts:
            if part not in _PARTS:
                raise ChemError(f"{part!r} is not one of the parts {', '.join(_PARTS)}")
        numbers = {
            part: much if isinstance(much, Unknown) else exact(much) for part, much in parts.items()
        }
        return {
            part: much
            for part, much in numbers.items()
            if isinstance(much, Unknown) or much  # what is there none of is left out
        }

    return thing("force", along=listed(along or {}), sideways=listed(sideways or {}))


def _sum(parts, u, w):
    sizes = {"1": 1, "u": u, "w": w, "uu": u * u, "uw": u * w, "ww": w * w}
    return sum((much * sizes[part] for part, much in parts.items()), start=exact(0))


def pushes(one):
    """This force as a push between two bodies in a plane, for `pushes` of `moving_bodies`.

    Each body gets the same push, in opposite directions. Heavy pairs are pushed harder, so that
    their masses do not change how they move around each other.
    """

    def push(body, other):
        u, w = growth_and_turning(body, other)
        u, w = u * _second, w * _second
        along, sideways = (_sum(parts, u, w) / _second**2 for parts in (one.along, one.sideways))
        x, y = _away(body, other)
        shared = body.mass * other.mass / (body.mass + other.mass)
        # What the other body feels is the push on their difference. This one feels the opposite.
        return [-shared * (along * x - sideways * y), -shared * (along * y + sideways * x)]

    return push


def _away(body, other):
    if len(body.place) != 2 or len(other.place) != 2:
        raise ChemError("give places in a plane, with two numbers each")
    return [b - a for a, b in zip(body.place, other.place, strict=True)]


def growth_and_turning(body, other):
    """How fast the distance between two bodies grows, as a share of itself, and their turning."""
    x, y = _away(body, other)
    p, q = (b - a for a, b in zip(body.velocity, other.velocity, strict=True))
    square = x * x + y * y
    return (x * p + y * q) / square, (x * q - y * p) / square


def changes(one, u, w):
    """How fast `u` and `w` change under a force. With no push that is w^2 - u^2 and -2 u w."""
    return _sum(one.along, u, w) + w * w - u * u, _sum(one.sideways, u, w) - 2 * u * w


def twists(one):
    """The parts of a force that would change if it were seen in a mirror.

    A mirror turns left into right, and so w into -w and a sideways push around.
    """
    return [
        f"{name} {part}"
        for name, parts in (("along", one.along), ("sideways", one.sideways))
        for part in parts
        if part in _TWISTED[name]
    ]


def _with_free_motion(one):
    """What changes u and w altogether, as the parts of two sums."""
    along, sideways = (
        {part: parts.get(part, exact(0)) for part in _PARTS} for parts in (one.along, one.sideways)
    )
    along |= {"uu": along["uu"] - 1, "ww": along["ww"] + 1}
    return along, sideways | {"uw": sideways["uw"] - 2}


def _turning_only_if_turned(one):
    """The sideways push has only parts with `w` and `uw`, and not exactly 2 of `uw`."""
    return set(one.sideways) <= {"w", "uw"} and one.sideways.get("uw", 0) != 2


def _as_in_a_mirror(one):
    """The force is the same in a mirror, and its sideways push has not exactly 2 of `uw`."""
    return not twists(one) and _turning_only_if_turned(one)


@law(when=_turning_only_if_turned)
def a_beat_grows_as_the_sideways_push_says(one, average):
    """The average of `u` over a beat follows from the sideways push alone, whatever the beat does.

    The turning w changes by w (b + c u), so ln w changes by b + c u. It is back after a beat, so
    b + c u is zero on average, and u is -b / c. Without a sideways push the pair keeps its spin, b
    is zero, and every beat leaves the distance as it was. This compares to a millionth, as beats
    are followed in steps.
    """
    _, sideways = _with_free_motion(one)
    return abs(average + sideways["w"] / sideways["uw"]) < exact("0.000001")


def drift(one):
    """What carries all paths the same way under a force that is the same in a mirror."""
    along, sideways = _with_free_motion(one)
    return along["u"] - 2 * along["uu"] * sideways["w"] / sideways["uw"]


@law(when=_as_in_a_mirror)
def a_mirror_leaves_no_rhythm(one, rhythms):
    """A force that is the same in a mirror has no rhythm: a beat always has others beside it.

    If its `drift` is not zero, no path ever comes back, other than a pair that keeps u and w for
    ever. If it is zero, all paths around a centre do. This follows from a rule of Dulac and the
    theorem `a_mirror_leaves_one_drift`.
    """
    return rhythms == 0


def _slopes(one, u, w):
    """How the changes of u and of w grow with u and with w, at one place."""
    return [
        (
            parts["u"] + 2 * parts["uu"] * u + parts["uw"] * w,
            parts["w"] + parts["uw"] * u + 2 * parts["ww"] * w,
        )
        for parts in _with_free_motion(one)
    ]


def _pace_around(one, u, w):
    """How fast paths very near a steady pair go around it, in radians per second."""
    (a, b), (c, d) = _slopes(one, u, w)
    if (a - d) ** 2 + 4 * b * c >= 0:
        raise ChemError(f"paths near u = {u} and w = {w} do not go round it")
    return sqrt(-b * c - (a - d) ** 2 / 4)


def neutral_order(one, u, w):
    """How many rhythms can be freed from a steady pair by small changes to the force: 0 to 3.

    A pair that keeps `u` and `w` can draw paths near it in, or push them off. In between it does
    neither at first, and higher and higher terms decide. Bautin found in 1952 that the third term
    is the last for rules like these, and that as many rhythms can be freed as there are terms that
    vanish. If all do, every path near it comes back, and the answer is `None`.
    """
    u, w = exact(u), exact(w)
    along, sideways = _with_free_motion(one)
    if changes(one, u, w) != (0, 0):
        raise ChemError(f"u = {u} and w = {w} do not stay as they are")

    (a, b), (c, d) = _slopes(one, u, w)
    _pace_around(one, u, w)  # refuses what paths do not go around
    if a + d != 0:
        return 0
    square = a * d - b * c  # of the pace at which paths go round

    # A pair (p, q) stands for p + q i n, where n is the pace.
    def times(one, other):
        return one[0] * other[0] - one[1] * other[1] * square, one[0] * other[1] + one[1] * other[0]

    def product(*numbers):
        result = (exact(1), exact(0))
        for number in numbers:
            result = times(result, number)
        return result

    def add(one, other, much=1):
        return one[0] + much * other[0], one[1] + much * other[1]

    def conjugate(one):
        return one[0], -one[1]

    # z = c du + (i n - a) dw turns at the pace n. These are du and dw for z and its mirror image.
    in_u = (exact(1) / (2 * c), -a / (2 * c * square))
    in_w = (exact(0), -exact(1) / (2 * square))
    ways_u, ways_w = (in_u, conjugate(in_u)), (in_w, conjugate(in_w))

    def bent(i, j):
        def part(parts):
            crossed = add(times(ways_u[i], ways_w[j]), times(ways_w[i], ways_u[j]))
            total = add((0, 0), times(ways_u[i], ways_u[j]), parts["uu"])
            total = add(total, crossed, parts["uw"] / 2)
            return add(total, times(ways_w[i], ways_w[j]), parts["ww"])

        return add(times((c, exact(0)), part(along)), times((-a, exact(1)), part(sideways)))

    first, middle, last = bent(0, 0), add((0, 0), bent(0, 1), 2), bent(1, 1)
    image = conjugate(middle)
    length = times(middle, image)[0] - times(last, conjugate(last))[0]
    shared = add(image, first, 2)
    terms = (
        product(first, middle),
        product(shared, add(first, image, -2), image, last),
        product((length, exact(0)), shared, image, image, last),
    )
    return next((order for order, term in enumerate(terms, start=1) if term[1] != 0), None)


# --- Forces that the search found ---------------------------------------------------------------

three_beats = force({"1": 1, "w": -5, "uu": 2, "uw": -2}, {"1": -3, "u": 1, "uu": 2, "uw": 2})
"""In its rhythm, u and w go round a circle, and the pair is back where it was after three beats."""

one_twist = force({"1": 3, "u": 4, "uu": 4, "ww": -3}, {"uu": -2})
"""One part tells left from right, and yet the pair with u = -1 and w = 1 can free two rhythms."""

two_rhythms = force(
    {"1": exact("2.29"), "u": exact("4.18"), "uu": exact("4.29"), "ww": exact("-3.96")},
    {"w": exact("0.9"), "uu": exact("-1.53"), "uw": exact("0.74")},
)
"""A neighbour of `one_twist` with both rhythms in view, one inside the other."""

turning_drag = force({"u": exact("-0.5"), "w": -2, "uw": exact("0.5")})
"""A push along the line only. Its drag becomes a push once the pair turns by over 1 per second."""


def follow(one, u, w, time, steps):
    """The values of (u, w, ln r, angle) on the way, from a pair with distance 1 and angle 0."""

    def rule(state):
        u, w, _, _ = state
        return (*changes(one, u, w), u, w)

    start = (exact(u), exact(w), exact(0), exact(0))
    return _follow(rule, start, time / steps, steps)


def fence(one, centre, start, count=100):
    """A closed line around a steady pair, through `start` beyond it, for `crossing` to judge.

    It is a path under a slightly different rule, with an even push away from the centre that is
    tuned until the path closes. So the paths of the force itself all cross it one way. Each of its
    edges is a curve with four marks (Bezier): its ends, and two that say how it leaves and arrives.
    """
    u, w = centre = tuple(exact(x) for x in centre)
    if changes(one, u, w) != (0, 0):
        raise ChemError(f"u = {u} and w = {w} do not stay as they are")
    first = (u + exact(start), w)
    upwards = changes(one, *first)[1] > 0

    def pushed(push):
        def rule(state):
            rates = changes(one, *state)
            return tuple(v + push * (x - m) for v, x, m in zip(rates, state, centre, strict=True))

        return rule

    def back(push, pace):
        """The log of how much further out the path comes back, and when. Some do not."""
        state, time, rule = first, exact(0), pushed(push)
        for _ in range(20 * count):
            after = _follow(rule, state, pace, 1)[1]
            if after[0] > u and (state[1] < w <= after[1] if upwards else state[1] > w >= after[1]):
                break
            state, time = after, time + pace
            if max(abs(x - m) for x, m in zip(state, centre, strict=True)) > 100 * exact(start):
                return None
        else:
            return None
        low, high = exact(0), pace  # It comes back at some moment within this step.
        for _ in range(40):
            half = (low + high) / 2
            after = _follow(rule, state, half, 1)[1]
            low, high = (half, high) if (after[1] < w) == upwards else (low, half)
        return middle(log((after[0] - u) / exact(start))).value, middle(time + low)

    pace = middle(2 * pi / _pace_around(one, u, w) / count).value
    push, found = exact(0), back(exact(0), pace)
    if found is None:
        raise ChemError("the path from here does not come back around the centre")
    (gap, time), step = found, -found[0] / found[1]
    for _ in range(30):
        if abs(gap) < exact("1e-12"):
            break
        found = back(middle(push + step), pace)
        if found is None:
            step = step / 2
            continue
        before, push = (push, gap), middle(push + step)
        gap, time = found
        if gap != before[1]:
            step = gap * (push - before[0]) / (before[1] - gap)
    pace, rule = middle(time / count), pushed(push)
    states = [*_follow(rule, first, pace, count)[:count], first]
    third = pace / 3
    return [
        (
            _rounded(here),
            _rounded(x + v * third for x, v in zip(here, rule(here), strict=True)),
            _rounded(x - v * third for x, v in zip(there, rule(there), strict=True)),
            _rounded(there),
        )
        for here, there in pairwise(states)
    ]


def _rounded(place):
    """Nearby numbers with twelve digits. Any line will do, as what is said of it is exact."""
    return tuple(exact(round(x * 10**12)) / 10**12 for x in place)


# A formula on an edge is a list of numbers, one for each mark (Bernstein). It lies between the
# lowest and the highest of them, so if all are above zero, then so is the formula all the way.
def _product(one, other):
    m, n = len(one) - 1, len(other) - 1
    total = [exact(0)] * (m + n + 1)
    for i, a in enumerate(one):
        for j, b in enumerate(other):
            total[i + j] += a * b * comb(m, i) * comb(n, j)
    return [x / comb(m + n, k) for k, x in enumerate(total)]


def _combined(*weighted):
    """A sum of numbers times formulas, once all are written with as many marks."""
    most = max(len(one) for _, one in weighted)
    raised = [(much, _product(one, [exact(1)] * (most - len(one) + 1))) for much, one in weighted]
    return [sum(much * one[k] for much, one in raised) for k in range(most)]


def crossing(one, centre, edges):
    """Which way all paths cross a fence: 1 for outwards, -1 for inwards, and 0 if not shown.

    This is exact, and does not rely on how the fence was made. It shows three things for all points
    of each edge: the fence goes on around the centre, paths go around the same way, and they cross.
    """
    u, w = (exact(x) for x in centre)
    along, sideways = _with_free_motion(one)
    signs, rounds = set(), 0
    for edge, following in zip(edges, edges[1:] + edges[:1], strict=True):
        if edge[3] != following[0]:
            raise ChemError("each edge of a fence has to start where the last one ends")
        x, y = [mark[0] for mark in edge], [mark[1] for mark in edge]
        sizes = {"1": [exact(1)], "u": x, "w": y}
        sizes |= {a + b: _product(sizes[a], sizes[b]) for a, b in ("uu", "uw", "ww")}
        p, q = (
            _combined(*((parts[name], sizes[name]) for name in _PARTS))
            for parts in (along, sideways)
        )
        dx, dy = ([3 * (b - a) for a, b in pairwise(way)] for way in (x, y))
        far_x, far_y = [a - u for a in x], [a - w for a in y]
        shown = []
        for (a, b), (c, d) in (
            ((far_x, far_y), (dx, dy)),
            ((far_x, far_y), (p, q)),
            ((p, q), (dx, dy)),
        ):
            turned = _combined((1, _product(a, d)), (-1, _product(b, c)))
            shown.append(1 if min(turned) > 0 else -1 if max(turned) < 0 else 0)
        signs.add(tuple(shown))
        rounds += far_x[3] > 0 and (far_y[0] < 0 <= far_y[3] or far_y[0] > 0 >= far_y[3])
    if len(signs) != 1 or rounds != 1:
        return 0
    fence_turns, path_turns, across = signs.pop()
    return across * fence_turns if fence_turns == path_turns else 0


def _opposite(one, centre, inner, outer):
    """Paths cross the two fences in opposite directions, and the outer one starts further out."""
    ways = crossing(one, centre, inner), crossing(one, centre, outer)
    return 0 not in ways and ways[0] == -ways[1] and inner[0][0][0] < outer[0][0][0]


@law(when=_opposite)
def a_rhythm_lies_between(one, centre, inner, outer):
    """Two fences that paths cross in opposite directions have a beat between them.

    Either what is between them never gets out, or it never got in. Nothing stands still there:
    along any line from the centre, how fast paths turn is linear in the distance, and they turn the
    right way on both fences. So some path comes back to where it was (Poincare and Bendixson).
    """
    return changes(one, *(exact(x) for x in centre)) == (0, 0)
