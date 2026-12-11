"""Two motions of three bodies that stay together for ever, and no symmetry is used to show it.

Leaf B of `the_end_state.chem.py` is open for every start without a symmetry. It asks for a set J
of states, made of whole motions, that the start is in, and on which the three stay near and no
two hit. Here J is **one closed motion**: a motion that comes back to its own start, turned by an
angle. Such a motion repeats for ever, so its distances at any time are those of one round.

**What is proved, for each of the two.** There is a start x* in a named box, 2^-47 wide in each of
four numbers, such that the motion from x* is back at x*, turned, after one round. For all t, the
three distances stay between two named numbers. So STAY and NOHIT of `the_end_state` hold for x*,
with those numbers as S and d. E < 0 for both.

```text
                         near Lagrange's triangle           three alike
masses                   100, 2, 1                          3, 4, 5
distances, for all t     0.82 to 1.17                       0.69 to 2.9
ever in one line?        never (proved)                     yes (seen, not proved)
its own mirror?          no (proved)                        yes, in time (seen, not proved)
```

**The first has no symmetry at all.** Its three masses differ, so no two bodies can be swapped.
Its spin is not 0, so its mirror image and its run backwards are other motions: both have the
spin the other way. What is left is the mirror image run backwards. That has the same spin, but
its triangle is the other way round, and the triangle of this motion never changes its sense, as
the three are never in one line. So no state of it can have a symmetry of the kind that `kept_by` of
`what_staying_rests_on` looks for, and the motion as a whole has none either. It is not the
motion of Lagrange, where the triangle keeps its shape: here two sides differ at the start.

**The second is of the kind that the 195 open starts are:** three masses of about one size, and no
symmetry that the motion keeps. The search that found it began on a line with the speeds across,
so it is its own mirror image in time at two moments. That is not used, and not proved.
`leaf_b_three_alike.chem.py` has a third, with masses 3, 4, 5 and no symmetry at all. It takes
minutes, so it has a file of its own, and uses `closed` of this one.

**What is not proved.** x* is known to 15 digits, and not exactly. It is not a start in fractions,
and very likely no start in fractions lies on such a motion. So leaf A, "the start is in J", holds
for x* and for no start of the 195. Nothing is said of the starts next to x*: J is a curve with no
inside, as Liouville asks (`no_wall_is_crossed_one_way_only`). **Leaf B stays open** for every
exact start without a symmetry. Note 12 says what this does and does not change.

**How.** A start is four free numbers, each within 2^-48 of its middle. Each number of the motion
is kept as a *form* c + a . s + [-e, e]: a middle, a slope for each free number s in [-1, 1], and
a bound on the rest. `_follow` takes forms through the motion with Taylor series in time
(`_series`), and bounds what the series leaves out on a box that the motion cannot leave
(`_holding_box`). `closed` then writes "back at the start, turned" as four equations G(s) = 0. It
has G within c + A s + [-E, E], and asks that |1 - C A| + |C c| + |C| E < 1 in each row, for a
matrix C that is about the inverse of A. Then s - C G(s) maps the cube into itself, and a fixed
point of it is a zero of G (Brouwer). A long round can be cut into legs, each from a box of its
own (`Start.stops`), with the equations that one leg ends where the next begins.

To have no roots in the laws, 1 / r of each pair is followed as a number of its own. Its law is
(1 / r)' = -(d . d') / r^3 (`one_over_the_distance_needs_no_root`).

**What it rests on.** Two facts from textbooks, each a `sorry` that names it: the fixed point of
Brouwer, and three facts on motions (one motion from each start, which changes evenly with the
start; a box that holds it; Taylor's rest). The bounds of the forms are argued in the docstrings
and checked by no second program. The algebra that turns four equations into "all of it is back"
is shown by the prover. A search in floats found the middles; nothing rests on it.

**Sources.** The way of proof is that of Kapela and Zgliczynski, "The existence of simple
choreographies for the N-body problem: a computer-assisted proof", Nonlinearity 16 (2003) 1899,
arXiv:math/0304404, and Kapela and Simo, Nonlinearity 20 (2007) 1241, who use Krawczyk's test
where this uses Brouwer's. The closed motions round the triangle of Lagrange are those of
Lyapunov's centre theorem; the triangle is steady for these masses by Routh's test, 27 (m1 m2 + m1
m3 + m2 m3) < (m1 + m2 + m3)^2 (textbook; neither is used in the proof). Abstracts read, and the
sections on the method.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import cache as _cache
from math import isqrt as _isqrt

from chemlean import *

# --- 1. The laws, with no roots in them, and what they keep. ---

_PAIRS = ((0, 1), (0, 2), (1, 2))
_m = [unknown(f"m{i}", above=0) for i in (1, 2, 3)]
_px = [unknown(f"x{i}") for i in (1, 2, 3)]
_py = [unknown(f"y{i}") for i in (1, 2, 3)]
_vx = [unknown(f"x{i}'") for i in (1, 2, 3)]
_vy = [unknown(f"y{i}'") for i in (1, 2, 3)]
_near = [unknown(f"1/r{i + 1}{j + 1}", above=0) for i, j in _PAIRS]


def _law():
    """The rates of the 15 numbers: places, velocities, and 1 / r of each pair. G is 1."""
    ax, ay = [0, 0, 0], [0, 0, 0]
    rates = []
    for p, (i, j) in enumerate(_PAIRS):
        dx, dy = _px[j] - _px[i], _py[j] - _py[i]
        cube = _near[p] ** 3
        ax[i], ay[i] = ax[i] + _m[j] * dx * cube, ay[i] + _m[j] * dy * cube
        ax[j], ay[j] = ax[j] - _m[i] * dx * cube, ay[j] - _m[i] * dy * cube
        nearing = dx * (_vx[j] - _vx[i]) + dy * (_vy[j] - _vy[i])
        rates.append((_near[p], -nearing * cube))
    for i in range(3):
        rates += [(_px[i], _vx[i]), (_py[i], _vy[i]), (_vx[i], ax[i]), (_vy[i], ay[i])]
    return rates


@theorem
def one_over_the_distance_needs_no_root():
    """Let n be a number with n' = -(d . d') n^3, for the gap d of a pair. Then k = n^2 |d|^2 - 1
    has k' = -2 (d . d') n^2 k. So k stays 0 if it starts at 0, and n stays 1 / |d|.

    With n = 1 / |d| the pulls of `_law` are those of Newton, m d / |d|^3. So the places of a
    motion of `_law` that starts with each n = 1 / |d| are a motion of the three bodies.
    """
    rates = _law()
    for p, (i, j) in enumerate(_PAIRS):
        dx, dy = _px[j] - _px[i], _py[j] - _py[i]
        nearing = dx * (_vx[j] - _vx[i]) + dy * (_vy[j] - _vy[i])
        k = _near[p] ** 2 * (dx**2 + dy**2) - 1
        if not show(change(k, rates) == -2 * nearing * _near[p] ** 2 * k):
            return False
    return True


def _energy():
    moving = sum(_m[i] * (_vx[i] ** 2 + _vy[i] ** 2) for i in range(3)) / 2
    return moving - sum(_m[i] * _m[j] * _near[p] for p, (i, j) in enumerate(_PAIRS))


def _spin():
    return sum(_m[i] * (_px[i] * _vy[i] - _py[i] * _vx[i]) for i in range(3))


@theorem
def energy_spin_and_push_stay():
    """The motion of `_law` keeps the energy, the spin, and the push of all three."""
    rates = _law()
    return (
        show(change(_energy(), rates) == 0)
        and show(change(_spin(), rates) == 0)
        and show(change(sum(_m[i] * _vx[i] for i in range(3)), rates) == 0)
        and show(change(sum(_m[i] * _vy[i] for i in range(3)), rates) == 0)
    )


@theorem
def a_turn_takes_a_motion_to_a_motion():
    """Turn all places and velocities by one angle. The gaps turn with them, and d . d' and |d|^2
    are multiplied by cos^2 + sin^2, which is 1. So each 1 / r and its rate stay, and each pull
    turns as its gap does."""
    c, s = unknown("cos"), unknown("sin")
    dx, dy, ex, ey = unknown("dx"), unknown("dy"), unknown("dx'"), unknown("dy'")
    one = c**2 + s**2
    tx, ty = c * dx - s * dy, s * dx + c * dy
    ux, uy = c * ex - s * ey, s * ex + c * ey
    return show(tx * ux + ty * uy == one * (dx * ex + dy * ey)) and show(
        tx**2 + ty**2 == one * (dx**2 + dy**2)
    )


@theorem
def energy_and_spin_tell_the_third_body():
    """With the centre at rest, let r and d be the gaps from body 1 to bodies 2 and 3, and r', d'
    their rates. With the arm p = (m1 + m2) d - m2 r and its pace u = (m1 + m2) d' - m2 r':

        2 M (m1 + m2) (energy of motion) = m3 |u|^2 + m1 m2 M |r'|^2
          M (m1 + m2) (spin)             = m3 (p x u) + m1 m2 M (r x r')
        (p . u)^2 = |p|^2 |u|^2 - (p x u)^2

    So two states with the same r, r', d (as seen along r), energy, and spin have the same |u|^2
    and p x u, and so the same (p . u)^2. If p . u has one sign in both, it is the same, and then
    u is, as p is not 0. So d' is the same too.
    """
    m1, m2, m3 = _m
    pair, whole = m1 + m2, m1 + m2 + m3
    r, rv = (unknown("rx"), unknown("ry")), (unknown("rx'"), unknown("ry'"))
    d, dv = (unknown("dx"), unknown("dy")), (unknown("dx'"), unknown("dy'"))
    q1 = [-(m2 * r[n] + m3 * d[n]) / whole for n in range(2)]
    v1 = [-(m2 * rv[n] + m3 * dv[n]) / whole for n in range(2)]
    places = [q1, [q1[n] + r[n] for n in range(2)], [q1[n] + d[n] for n in range(2)]]
    paces = [v1, [v1[n] + rv[n] for n in range(2)], [v1[n] + dv[n] for n in range(2)]]
    moving = sum(_m[i] * (paces[i][0] ** 2 + paces[i][1] ** 2) for i in range(3)) / 2
    spin = sum(_m[i] * (places[i][0] * paces[i][1] - places[i][1] * paces[i][0]) for i in range(3))
    p = [pair * d[n] - m2 * r[n] for n in range(2)]
    u = [pair * dv[n] - m2 * rv[n] for n in range(2)]
    across, along = p[0] * u[1] - p[1] * u[0], p[0] * u[0] + p[1] * u[1]
    return (
        show(
            2 * whole * pair * moving
            == m3 * (u[0] ** 2 + u[1] ** 2) + m1 * m2 * whole * (rv[0] ** 2 + rv[1] ** 2)
        )
        and show(
            whole * pair * spin == m3 * across + m1 * m2 * whole * (r[0] * rv[1] - r[1] * rv[0])
        )
        and show(along**2 == (p[0] ** 2 + p[1] ** 2) * (u[0] ** 2 + u[1] ** 2) - across**2)
    )


@theorem
def seen_by_pairs():
    """With the centre at rest and at 0: M times the spin is the sum over pairs of m_i m_j (gap x
    its rate), and 2 M times the energy of motion is the sum of m_i m_j |rate of the gap|^2.
    `_judged` reads the signs of spin and energy off these."""
    whole = sum(_m)
    centre = [sum(_m[i] * q[i] for i in range(3)) for q in (_px, _py, _vx, _vy)]
    spin = sum(
        _m[i]
        * _m[j]
        * ((_px[j] - _px[i]) * (_vy[j] - _vy[i]) - (_py[j] - _py[i]) * (_vx[j] - _vx[i]))
        for i, j in _PAIRS
    )
    moving = sum(
        _m[i] * _m[j] * ((_vx[j] - _vx[i]) ** 2 + (_vy[j] - _vy[i]) ** 2) for i, j in _PAIRS
    )
    twice = sum(_m[i] * (_vx[i] ** 2 + _vy[i] ** 2) for i in range(3))
    return show(whole * _spin() == spin + centre[0] * centre[3] - centre[1] * centre[2]) and show(
        whole * twice == moving + centre[2] ** 2 + centre[3] ** 2
    )


@theorem
def a_cube_that_is_mapped_into_itself_has_a_fixed_point():
    """Textbook (Brouwer, 1911). Used once, in `closed`."""
    return sorry(
        "textbook: a map of a cube [-1, 1]^n into itself that changes evenly (is continuous)"
        " has a point that it leaves in place (Brouwer's fixed point theorem)"
    )


@theorem
def a_motion_follows_its_start():
    """Textbook, for laws that are polynomials, as `_law` is. Used by `_holding_box`, `_step`,
    `_shifted`, and `closed`."""
    return sorry(
        "textbook, for x' = f(x) with f a polynomial: (1) through each start goes one motion,"
        " and where it is at a time changes evenly with the start; (2) if X + t f(B) lies in the"
        " box B for all |t| <= h, the motions from X last for |t| <= h and stay in B"
        " (Picard and Lindelof); (3) x(h) is its Taylor series up to h^N, and a rest that is the"
        " next term of the series at some moment between (Lagrange)"
    )


# --- 2. Forms: a middle, a slope for each free number, and a bound on the rest. ---

_BITS = 256  # A form counts in units of 2**-_BITS.
_ORDER = 24  # Of the Taylor series in time.
_REST = 1 << (_BITS - 124)  # The most that a step may leave to the rest of its series.

# A form is (c, a, e): for each s in [-1, 1]^k it stands for one number within e of c + a . s, in
# units of 2**-_BITS. All of c, a, e are whole numbers, and e >= 0. A form with k = 0 is a ball.
# Each function below returns a form that holds the result for each s. Where it rounds, it adds
# to e at least what was lost: one unit for each division that rounds down, and one for each
# slope, as |s| <= 1.


def _whole(n, k):
    return (n << _BITS, (0,) * k, 0)


def _fraction(x, k):
    """A form for the fraction x. Rounding down loses less than one unit."""
    c, rest = divmod(x.numerator << _BITS, x.denominator)
    return (c, (0,) * k, 1 if rest else 0)


def _add(x, y):
    return (x[0] + y[0], tuple(p + q for p, q in zip(x[1], y[1], strict=True)), x[2] + y[2])


def _sub(x, y):
    return (x[0] - y[0], tuple(p - q for p, q in zip(x[1], y[1], strict=True)), x[2] + y[2])


def _neg(x):
    return (-x[0], tuple(-p for p in x[1]), x[2])


def _times(x, n):
    """x times a whole number: exact."""
    return (x[0] * n, tuple(p * n for p in x[1]), x[2] * abs(n))


def _over(x, n):
    """x over a whole number n > 0. The middle and each slope round down: 1 + k units."""
    return (x[0] // n, tuple(p // n for p in x[1]), -(-x[2] // n) + 1 + len(x[1]))


def _by(x, q):
    """x times the fraction q."""
    return _over(_times(x, q.numerator), q.denominator)


def _reach(x):
    """The most that the slopes can add: the sum of their sizes."""
    return sum(abs(p) for p in x[1])


def _top(x):
    """The largest size that x can have."""
    return abs(x[0]) + _reach(x) + x[2]


def _low(x):
    return x[0] - _reach(x) - x[2]


def _high(x):
    return x[0] + _reach(x) + x[2]


def _ball(x):
    """The same numbers, as a ball: the slopes go into the bound."""
    return (x[0], (), _reach(x) + x[2])


def _dot(xs, ys):
    """The sum of x * y over the pairs.

    (c1 + a1.s + r1) (c2 + a2.s + r2) with |r| <= e has the middle c1 c2 and the slopes c1 a2 +
    c2 a1. What is left is (a1.s) (a2.s), at most reach1 * reach2, and (c1 + a1.s) r2, (c2 + a2.s)
    r1, and r1 r2, at most (|c1| + reach1) e2 + (|c2| + reach2) e1 + e1 e2. The three shifts round
    down, by less than one unit each: 2 + k units.
    """
    k = len(xs[0][1])
    c, a, e = 0, [0] * k, 0
    for (c1, a1, e1), (c2, a2, e2) in zip(xs, ys, strict=True):
        c += c1 * c2
        n1 = n2 = 0
        for i in range(k):
            p, q = a1[i], a2[i]
            a[i] += c1 * q + c2 * p
            n1 += abs(p)
            n2 += abs(q)
        e += n1 * n2 + (abs(c1) + n1) * e2 + (abs(c2) + n2) * e1 + e1 * e2
    return (c >> _BITS, tuple(p >> _BITS for p in a), (e >> _BITS) + k + 2)


def _mul(x, y):
    return _dot([x], [y])


def _cross(a, b):
    return _sub(_mul(a[0], b[1]), _mul(a[1], b[0]))


def _one_over_root(q):
    """A form for 1 / sqrt(q), for a form q that is surely above 0.

    y is a guess: 1 / sqrt of the middle, with the slopes of the tangent. Let m = y^2 q - 1, a
    form, and |m| <= t < 1/2. As y > 0, the true value is y / sqrt(1 + m). The slope of 1 / sqrt(1
    + m) is at most (1/2) (1/2)^(-3/2) < 2 there, so the true value is within 2 y t of y.
    """
    y0 = _isqrt((1 << (3 * _BITS)) // q[0])
    y = (y0, tuple(-(y0**3 * p) >> (3 * _BITS + 1) for p in q[1]), 0)
    miss = _top(_sub(_mul(_mul(y, y), q), _whole(1, len(q[1]))))
    if _low(q) <= 0 or _low(y) <= 0 or 2 * miss >= 1 << _BITS:
        raise ChemError("the root is not sure; make the box of starts smaller")
    return (y[0], y[1], ((2 * _top(y) * miss) >> _BITS) + 1)


# --- 3. The motion of forms. ---


def _series(masses, state, order):
    """The Taylor coefficients in time, 0 to `order`, of the motion of `_law` from `state`.

    state is 15 forms: x1 y1 x2 y2 x3 y3, their rates, and 1 / r12, 1 / r13, 1 / r23. Coefficient
    n + 1 of a number is coefficient n of its rate, over n + 1. A product of two series has the
    sums of products as its coefficients, which is what `_dot` of one list and the other turned
    round gives.
    """
    xs = [[v] for v in state]
    zero = (0, (0,) * len(state[0][1]), 0)
    squares, cubes, nearings = [[], [], []], [[], [], []], [[], [], []]
    gaps = [[[], [], [], []] for _ in _PAIRS]
    for n in range(order):
        rates = [zero] * 15
        for i in range(6):
            rates[i] = xs[6 + i][n]
        for p, (i, j) in enumerate(_PAIRS):
            near = xs[12 + p]
            dx, dy, dvx, dvy = gaps[p]
            dx.append(_sub(xs[2 * j][n], xs[2 * i][n]))
            dy.append(_sub(xs[2 * j + 1][n], xs[2 * i + 1][n]))
            dvx.append(_sub(xs[6 + 2 * j][n], xs[6 + 2 * i][n]))
            dvy.append(_sub(xs[7 + 2 * j][n], xs[7 + 2 * i][n]))
            squares[p].append(_dot(near, near[::-1]))
            cubes[p].append(_dot(squares[p], near[::-1]))
            cube = cubes[p][::-1]
            fx, fy = _dot(dx, cube), _dot(dy, cube)
            rates[6 + 2 * i] = _add(rates[6 + 2 * i], _times(fx, masses[j]))
            rates[7 + 2 * i] = _add(rates[7 + 2 * i], _times(fy, masses[j]))
            rates[6 + 2 * j] = _sub(rates[6 + 2 * j], _times(fx, masses[i]))
            rates[7 + 2 * j] = _sub(rates[7 + 2 * j], _times(fy, masses[i]))
            nearings[p].append(_dot(dx + dy, dvx[::-1] + dvy[::-1]))
            rates[12 + p] = _neg(_dot(nearings[p], cube))
        for v in range(15):
            xs[v].append(_over(rates[v], n + 1))
    return xs


def _rates(masses, state):
    return [xs[1] for xs in _series(masses, state, 1)]


def _at(xs, j):
    """The sum of xs[n] / 2^(j n). Each shift rounds down: 1 + k units for each term."""
    k = len(xs[0][1])
    c, a, e = 0, [0] * k, 0
    for n, (cn, an, en) in enumerate(xs):
        c += cn >> (j * n)
        for i in range(k):
            a[i] += an[i] >> (j * n)
        e += -(-en >> (j * n)) + 1 + k
    return (c, tuple(a), e)


def _holding_box(masses, state, j):
    """Balls that hold the motion from `state` for a time of 2^-j either way, or None.

    The box B is `state` as balls, each wider by 2 g. If 2^-j |f| <= 2 g on B for each number,
    then X + t f(B) lies in B for |t| <= 2^-j, and (2) of `a_motion_follows_its_start` says that
    the motions from `state` stay in B for that long. g starts at 2^-j |f| on the state itself.
    A motion that stays in B is at X + t f(B) at the time t, so it stays in the smaller box that
    is `state` made wider by 2^-j |f| on B. That one is returned.
    """
    here = [_ball(v) for v in state]
    grow = [(_top(r) >> j) + 1 for r in _rates(masses, here)]
    for _ in range(6):
        box = [(v[0], (), v[2] + 2 * g) for v, g in zip(here, grow, strict=True)]
        need = [(_top(r) >> j) + 1 for r in _rates(masses, box)]
        if all(n <= 2 * g for n, g in zip(need, grow, strict=True)):
            return [(v[0], (), v[2] + n) for v, n in zip(here, need, strict=True)]
        grow = [max(n, g) for n, g in zip(need, grow, strict=True)]
    return None


def _step(masses, state, j):
    """The state a time 2^-j later, and the box that holds the motion between; or None.

    By (3) of `a_motion_follows_its_start` each number is its series up to `_ORDER`, and a rest:
    coefficient `_ORDER` + 1 of the motion from some state between, times 2^(-j (_ORDER + 1)). All
    states between are in the box, so the coefficient is in what `_series` gives for the box.
    """
    box = _holding_box(masses, state, j)
    if box is None:
        return None
    last = [(_top(xs[-1]) >> (j * (_ORDER + 1))) + 1 for xs in _series(masses, box, _ORDER + 1)]
    if max(last) > _REST:
        return None
    new = [_at(xs, j) for xs in _series(masses, state, _ORDER)]
    return [(c, a, e + r) for (c, a, e), r in zip(new, last, strict=True)], box


def _follow(masses, state, ticks, grain):
    """The state after `ticks` times 2^-grain, and the boxes that hold the motion on the way.

    Each step is 2^-j for the least j that `_step` allows, and ends on a whole number of 2^-j.
    """
    done, j, boxes = 0, 5, []
    while done < ticks:
        while True:
            unit = 1 << (grain - j) if j <= grain else 0
            if unit == 0:
                raise ChemError("a step would be shorter than the grain of the clock")
            if unit <= ticks - done and done % unit == 0:
                got = _step(masses, state, j)
                if got is not None:
                    break
            j += 1
        state, box = got
        boxes.append(box)
        done += unit
        if j > 1 and done % (2 * unit) == 0:
            j -= 1
    return state, boxes


def _shifted(masses, state, d, j):
    """The state a time d later, for a form d with |d| <= 2^-j, and the box for that time.

    As `_step`, with the series summed by Horner's rule in the form d, and |d| <= 2^-j in the
    rest.
    """
    box = _holding_box(masses, state, j)
    if box is None or _top(d) > 1 << (_BITS - j):
        raise ChemError("the moment of return is too far from the last tick of the clock")
    rest = _series(masses, box, _ORDER + 1)
    out = []
    for xs, more in zip(_series(masses, state, _ORDER), rest, strict=True):
        total = xs[_ORDER]
        for n in range(_ORDER - 1, -1, -1):
            total = _add(_mul(total, d), xs[n])
        out.append((total[0], total[1], total[2] + (_top(more[-1]) >> (j * (_ORDER + 1))) + 1))
    return out, box


# --- 4. A start, and what "back at the start, turned" asks. ---


@dataclass(frozen=True)
class Start:
    """A box of starts, and boxes for the states at moments on the way, if there are any.

    Lengths are in units of the first gap, and G is 1. Seen from body 1, with body 2 at r = (1, 0):
    r' = (lean, swing), body 3 at d = (a, b) with d' = (a', b'). `middle` is (a, b, a', b') in
    units of 10^-places, and each may be off by 2^-fine. The centre of the three is at rest.

    The clock has ticks of 2^-grain. `stops` are states on the way: each is the number of ticks
    since the one before, and the middles of r, r', d, d' there, 8 numbers, each free by 2^-fine
    too. After the last stop the clock runs for `ticks` more, and the return is within 2^-last of
    that. The three distances are claimed to stay between `least` and `most`.
    """

    name: str
    masses: tuple[int, int, int]
    lean: Fraction
    swing: Fraction
    middle: tuple[int, int, int, int]
    ticks: int
    grain: int
    last: int
    least: Fraction
    most: Fraction
    stops: tuple[tuple[int, tuple[int, ...]], ...] = ()
    places: int = 18
    fine: int = 48


TRIANGLE = Start(
    "near Lagrange's triangle",
    (100, 2, 1),
    Fraction(-22, 125),
    Fraction(5047, 500),
    (358366191155703812, 895533263274679680, -9513398062674631590, 4204910388430309406),
    46143,
    16,
    16,
    Fraction(82, 100),
    Fraction(117, 100),
)
ALIKE = Start(
    "three alike",
    (3, 4, 5),
    Fraction(119, 500),
    Fraction(1207, 500),
    (1461172565708265443, -2187140883292580387, 2205533489953400265, 2294856761562896951),
    47359,
    14,
    12,
    Fraction(69, 100),
    Fraction(29, 10),
)


def _gaps(state):
    """r, r', d, d': bodies 2 and 3 as seen from body 1."""
    r = [_sub(state[2 + n], state[n]) for n in range(2)]
    d = [_sub(state[4 + n], state[n]) for n in range(2)]
    rv = [_sub(state[8 + n], state[6 + n]) for n in range(2)]
    dv = [_sub(state[10 + n], state[6 + n]) for n in range(2)]
    return r, rv, d, dv


def _free(start, value, i, k):
    """A number of a box: `value` in units of 10^-places, and free by 2^-fine along slope i."""
    c, rest = divmod(value << _BITS, 10**start.places)
    eps = 1 << (_BITS - start.fine)
    return (c, tuple(eps if n == i else 0 for n in range(k)), 1 if rest else 0)


def _seen(start, stop):
    """r, r', d, d' of the box of starts (stop 0), or of the box at a later stop."""
    if stop == 0:
        r = (_whole(1, 4), _whole(0, 4))
        rv = (_fraction(start.lean, 4), _fraction(start.swing, 4))
        free = [_free(start, start.middle[i], i, 4) for i in range(4)]
        return r, rv, (free[0], free[1]), (free[2], free[3])
    free = [_free(start, start.stops[stop - 1][1][i], i, 8) for i in range(8)]
    return tuple(free[0:2]), tuple(free[2:4]), tuple(free[4:6]), tuple(free[6:8])


def _forms_of(start, stop):
    """The 15 forms of a box, with the centre at rest and each 1 / r as it is."""
    m1, m2, m3 = start.masses
    whole = m1 + m2 + m3
    r, rv, d, dv = _seen(start, stop)
    q1 = [_neg(_over(_add(_times(r[n], m2), _times(d[n], m3)), whole)) for n in range(2)]
    v1 = [_neg(_over(_add(_times(rv[n], m2), _times(dv[n], m3)), whole)) for n in range(2)]
    places = [q1, [_add(q1[n], r[n]) for n in range(2)], [_add(q1[n], d[n]) for n in range(2)]]
    paces = [v1, [_add(v1[n], rv[n]) for n in range(2)], [_add(v1[n], dv[n]) for n in range(2)]]
    side = [_sub(d[n], r[n]) for n in range(2)]
    nears = [_one_over_root(_dot(list(way), list(way))) for way in (r, d, side)]
    return [x for body in places for x in body] + [x for body in paces for x in body] + nears


def _leaning(state, lean):
    """h = r . r' - lean |r|^2. It is 0 at the start, where r = (1, 0) and r' = (lean, swing)."""
    r, rv, _, _ = _gaps(state)
    return _sub(_dot(r, rv), _by(_dot(r, r), lean))


def _leaning_rate(masses, box, lean):
    """The rate of h on a box: |r'|^2 + r . r'' - 2 lean r . r'."""
    r, rv, _, _ = _gaps(box)
    rates = _rates(masses, box)
    ra = [_sub(rates[8 + n], rates[6 + n]) for n in range(2)]
    return _sub(_add(_dot(rv, rv), _dot(r, ra)), _by(_dot(r, rv), 2 * lean))


def _along(masses, state):
    """p . u of `energy_and_spin_tell_the_third_body`."""
    m1, m2, _ = masses
    r, rv, d, dv = _gaps(state)
    p = [_sub(_times(d[n], m1 + m2), _times(r[n], m2)) for n in range(2)]
    u = [_sub(_times(dv[n], m1 + m2), _times(rv[n], m2)) for n in range(2)]
    return _dot(p, u)


def _return(start, state):
    """The state at the return, as forms, and the box round it. Step 1 of `closed`."""
    masses, lean = start.masses, start.lean
    d = (0, (0,) * len(state[0][1]), 0)
    rate = _leaning_rate(masses, [_ball(x) for x in state], lean)[0]
    for _ in range(6):
        there, box = _shifted(masses, state, d, start.last)
        h = _leaning(there, lean)
        slopes = tuple(p - (q << _BITS) // rate for p, q in zip(d[1], h[1], strict=True))
        d = (d[0] - (h[0] << _BITS) // rate, slopes, 0)
    there, box = _shifted(masses, state, d, start.last)
    slope = _leaning_rate(masses, box, lean)
    if abs(slope[0]) <= slope[2]:
        raise ChemError("h may be 0 twice near the return; choose another moment of the round")
    wait = (_top(_leaning(there, lean)) << _BITS) // (abs(slope[0]) - slope[2]) + 1
    if _top(d) + wait > 1 << (_BITS - start.last):
        raise ChemError("the moment of return is too far from the last tick of the clock")
    speeds = _rates(masses, box)
    there = [
        (x[0], x[1], x[2] + ((wait * _top(f)) >> _BITS) + 1)
        for x, f in zip(there, speeds, strict=True)
    ]
    return there, box


def _leg(start, stop, /):
    """One leg of the round, from a stop to the next, or from the last stop to the return.

    Gives the equations that end the leg, each as (c, slopes in the free numbers of this stop, e),
    the boxes that hold the motion on the leg, and p . u at its two ends.

    A leg that ends at a stop asks that r, r', d, d' there are those of the next box: 8 forms,
    less the 8 free numbers of that box, which `_system` takes off. The last leg asks for the
    four numbers of the return, which are to be 1, the swing, and a and b of the start.
    """
    masses = start.masses
    first = _forms_of(start, stop)
    last = stop == len(start.stops)
    ticks = start.ticks if last else start.stops[stop][0]
    state, boxes = _follow(masses, first, ticks, start.grain)
    if not last:
        r, rv, d, dv = _gaps(state)
        return [*r, *rv, *d, *dv], boxes, _along(masses, first), None
    there, box = _return(start, state)
    r, rv, gap, _ = _gaps(there)
    equations = [_dot(r, r), _cross(r, rv), _dot(r, gap), _cross(r, gap)]
    return equations, [*boxes, box], _along(masses, first), _along(masses, there)


def _offsets(start):
    """Where the free numbers of each stop begin, in the list of all of them, and how many."""
    return [0] + [4 + 8 * i for i in range(len(start.stops))], 4 + 8 * len(start.stops)


def _system(start, legs):
    """All equations of the round as c + A s + [-E, E], with s all free numbers of all boxes.

    To each equation of a leg, this takes off what it is to equal: a number of the next box, or
    of the box of starts. That number is its middle and 2^-fine times its own free number, so
    its slope is -2^-fine in one column, and its rounding adds to E.
    """
    begin, count = _offsets(start)
    eps = 1 << (_BITS - start.fine)
    middles, slopes, rests = [], [], []
    for stop, (equations, _, _, _) in enumerate(legs):
        if stop < len(start.stops):
            wanted = [_free(start, v, 0, 1) for v in start.stops[stop][1]]
            columns = [begin[stop + 1] + i for i in range(8)]
        else:
            swing = _fraction(start.swing, 1)
            wanted = [_whole(1, 1), swing, *(_free(start, start.middle[i], 0, 1) for i in (0, 1))]
            columns = [None, None, 0, 1]
        for one, want, column in zip(equations, wanted, columns, strict=True):
            row = [0] * count
            row[begin[stop] : begin[stop] + len(one[1])] = one[1]
            if column is not None:
                row[column] -= eps
            middles.append(one[0] - want[0])
            slopes.append(row)
            rests.append(one[2] + want[2])
    return middles, slopes, rests


_SPARE = 128  # Bits of the rough inverse.


def _rough_inverse(rows, shift):
    """About the inverse of rows / 2^shift, in units of 2^-_SPARE. Gauss and Jordan, rounded.

    Nothing rests on how good it is: `_room` asks what it needs of whatever matrix this gives,
    and a matrix that is far from the inverse fails that test.
    """
    n = len(rows)
    one = 1 << _SPARE
    grid = [
        [(x << _SPARE) >> shift for x in row] + [one if i == j else 0 for j in range(n)]
        for i, row in enumerate(rows)
    ]
    for col in range(n):
        pivot = max(range(col, n), key=lambda i: abs(grid[i][col]))
        if grid[pivot][col] == 0:
            raise ChemError("the slopes of the equations do not tell the free numbers apart")
        grid[col], grid[pivot] = grid[pivot], grid[col]
        head = grid[col][col]
        grid[col] = [(x << _SPARE) // head for x in grid[col]]
        for i in range(n):
            factor = grid[i][col]
            if i != col and factor:
                grid[i] = [
                    x - ((factor * y) >> _SPARE) for x, y in zip(grid[i], grid[col], strict=True)
                ]
    return [row[n:] for row in grid]


def _room(middles, slopes, rests, shift):
    """The largest row of |1 - C A| + |C c| + |C| E, for C from `_rough_inverse`. Exact.

    For G(s) within c + A s + [-E, E], s - C G(s) is (1 - C A) s - C c - C (rest). If each row of
    this sum is below 1, it maps the cube into itself, and a point that it leaves in place has
    C G(s) = 0. Below 1 also makes each row of |1 - C A| sum to less than 1, so C A can be turned
    back, and so can C: then G(s) = 0. At 1 exactly C could be all zeros, which says nothing.
    C is whole numbers in units of 2^-(_SPARE + shift), so the test is done in those units,
    with no rounding.
    """
    n = len(slopes)
    back = _rough_inverse(slopes, shift)
    unit = 1 << (_SPARE + shift)
    worst = Fraction(0)
    for i in range(n):
        row = back[i]
        used = sum(
            abs((unit if i == j else 0) - sum(row[m] * slopes[m][j] for m in range(n)))
            for j in range(n)
        )
        used += abs(sum(row[m] * middles[m] for m in range(n)))
        used += sum(abs(row[m]) * rests[m] for m in range(n))
        worst = max(worst, Fraction(used, unit))
    return worst


@dataclass(frozen=True)
class Closed:
    """What `closed` found for one round. Lengths squared are in units of 2**-_BITS."""

    room: Fraction  # Of `_room`. A closed motion is sure if it is below 1.
    same_side: bool  # p . u has one sign at the start and at the return.
    least2: int  # No distance squared is below this, on any box of the round.
    most2: int  # And none is above this.
    sense: int  # 1 or -1 if the triangle keeps that sense on every box, and 0 if not sure.
    no_mirror: bool  # On every box, the three are not in one line or some distance is not at rest.
    spin: int  # The sign of the spin at the start, or 0 if not sure.
    energy_below_0: bool
    sides_differ: bool  # r13 is surely not r12 at the start.
    steps: int


def _judged(start, legs):
    """`Closed`, from the legs of the round."""
    middles, slopes, rests = _system(start, legs)
    room = _room(middles, slopes, rests, _BITS - start.fine)
    sides = [legs[0][2], legs[-1][3]]
    same_side = all(_low(x) > 0 for x in sides) or all(_high(x) < 0 for x in sides)

    least2 = most2 = None
    senses, no_mirror, steps = set(), True, 0
    for _, boxes, _, _ in legs:
        steps += len(boxes)
        for one in boxes:
            r, rv, gap, gv = _gaps(one)
            side = [_sub(gap[n], r[n]) for n in range(2)]
            sv = [_sub(gv[n], rv[n]) for n in range(2)]
            moving = False
            for way, pace in ((r, rv), (gap, gv), (side, sv)):
                size = _dot(way, way)
                least2 = _low(size) if least2 is None else min(least2, _low(size))
                most2 = _high(size) if most2 is None else max(most2, _high(size))
                nearing = _dot(way, pace)
                moving = moving or _low(nearing) > 0 or _high(nearing) < 0
            area = _cross(r, gap)
            sense = 1 if _low(area) > 0 else -1 if _high(area) < 0 else 0
            senses.add(sense)
            no_mirror = no_mirror and (sense != 0 or moving)

    first = _forms_of(start, 0)
    m1, m2, m3 = start.masses
    whole = m1 + m2 + m3
    r0, rv0, gap0, gv0 = _gaps(first)
    side0 = [_sub(gap0[n], r0[n]) for n in range(2)]
    sv0 = [_sub(gv0[n], rv0[n]) for n in range(2)]
    # M times the spin, and 2 M times the energy: `seen_by_pairs`.
    spin = _add(
        _add(_times(_cross(r0, rv0), m1 * m2), _times(_cross(gap0, gv0), m1 * m3)),
        _times(_cross(side0, sv0), m2 * m3),
    )
    moving = _add(
        _add(_times(_dot(rv0, rv0), m1 * m2), _times(_dot(gv0, gv0), m1 * m3)),
        _times(_dot(sv0, sv0), m2 * m3),
    )
    held = _add(
        _add(_times(first[12], m1 * m2), _times(first[13], m1 * m3)), _times(first[14], m2 * m3)
    )
    energy = _sub(moving, _times(held, 2 * whole))
    apart = _sub(_dot(gap0, gap0), _whole(1, 4))
    return Closed(
        room,
        same_side,
        least2,
        most2,
        senses.pop() if len(senses) == 1 else 0,
        no_mirror,
        1 if _low(spin) > 0 else -1 if _high(spin) < 0 else 0,
        _high(energy) < 0,
        _low(apart) > 0 or _high(apart) < 0,
        steps,
    )


@_cache
def closed(start, /):
    """Follow the boxes for one round, and ask whether a start in the first comes back turned.

    1. `_follow` gives the state X(s) at the last tick. The moment of return is where h of
       `_leaning` is 0 again. Let d(s) be a form with no rest (found by Newton's rule; any such
       form would do), and Y(s) the state a time d(s) after the tick. On the box for 2^-last
       round the tick, the rate of h is surely not 0, at least `slope` in size. So h has one zero
       in that window, at most |h(Y)| / slope =: w from d(s), and that moment changes evenly
       with s. In a time w a number moves at most w |f|, with f on the box. So the state at the
       return is Y, with that much more in each bound.
    2. At the return, G = (|r|^2 - 1, r x r' - swing, r . d - a, r x d - b), four forms. With
       h = 0, G = 0 says that r, r', and d, as seen along r, are those of the start. With stops,
       G has 8 more for each: the state that the motion from one box reaches, less a state of
       the next box. Each box has the centre at 0 and at rest, and each 1 / r as it is, and
       the motion keeps both. So r, r', d, d' tell the whole state, and where all of G is 0,
       the motions of the legs are one motion.
    3. If `_room` is below 1, then s - C G(s) maps the cube of all free numbers into itself,
       and G = 0 at its fixed point s*.
    4. At s*, energy and spin are those of the start (`energy_spin_and_push_stay`), and so is the
       pull between them, as the places are. If p . u has one sign at the start and at the return
       for every s, d' is that of the start too (`energy_and_spin_tell_the_third_body`). So the
       state at the return is the start, turned, and the motion from there is the motion from
       the start, turned (`a_turn_takes_a_motion_to_a_motion`): every distance repeats.

    The boxes of `_follow` and the last one hold the motion from each s for the whole round.
    """
    return _judged(start, [_leg(start, stop) for stop in range(len(start.stops) + 1)])


def comes_back(got):
    """Steps 3 and 4 of `closed` hold."""
    return got.room < 1 and got.same_side


def stays_between(got, start):
    """Every distance of the round is between `least` and `most`: their squares are compared."""
    unit = 1 << _BITS
    return (
        got.least2 * start.least.denominator**2 >= start.least.numerator**2 * unit
        and got.most2 * start.most.denominator**2 <= start.most.numerator**2 * unit
    )


def shown(start, got):
    """The lines that `@main` prints for one motion."""
    a, b, c, d = (float(Fraction(x, 10**start.places)) for x in start.middle)
    most = float(Fraction(start.ticks + sum(t for t, _ in start.stops), 1 << start.grain))
    most += float(Fraction(1, 1 << start.last))
    return [
        f"{start.name}: masses {', '.join(str(m) for m in start.masses)}",
        f"  a start within {float(Fraction(1, 1 << start.fine)):.1e} of r = (1, 0),"
        f" r' = ({float(start.lean):.3f}, {float(start.swing):.3f}),",
        f"    d = ({a:.15f}, {b:.15f}), d' = ({c:.15f}, {d:.15f})",
        f"  comes back turned within {most:.6f} ({got.steps} steps);"
        f" room used: {float(got.room):.4f} of 1",
        f"  distances for all t: {_root(got.least2):.4f} to {_root(got.most2):.4f}",
        f"  never in one line: {'yes' if got.sense else 'not sure'};"
        f" never its own mirror image run backwards: {'yes' if got.no_mirror else 'not sure'}",
    ]


def _root(square):
    """The root of a square in units of 2**-_BITS, to print."""
    return float(Fraction(_isqrt(square << _BITS), 1 << _BITS))


# --- 5. The two motions. ---


@theorem
def a_motion_near_the_triangle_comes_back_turned():
    """Masses 100, 2, 1. Some start in the box `TRIANGLE` is back at itself, turned, after a time
    of at most 46144 / 65536. This is steps 1 to 4 of `closed`."""
    return (
        a_cube_that_is_mapped_into_itself_has_a_fixed_point()
        and a_motion_follows_its_start()
        and one_over_the_distance_needs_no_root()
        and energy_spin_and_push_stay()
        and energy_and_spin_tell_the_third_body()
        and a_turn_takes_a_motion_to_a_motion()
        and seen_by_pairs()
        and comes_back(closed(TRIANGLE))
    )


@theorem
def near_the_triangle_they_stay_and_never_hit():
    """STAY and NOHIT for that start: E < 0, and for all t the three distances are between 0.82
    and 1.17 times the first gap. They are so on every box of one round, and every round is the
    first one, turned."""
    got = closed(TRIANGLE)
    return (
        a_motion_near_the_triangle_comes_back_turned()
        and got.energy_below_0
        and stays_between(got, TRIANGLE)
    )


@theorem
def near_the_triangle_there_is_no_symmetry():
    """The masses differ, the spin is not 0, and the three are never in one line: the triangle
    keeps its sense on every box of the round. So the motion is not its own mirror image, not its
    own run backwards, and not both at once (see the top of this file). It is not Lagrange's
    motion either: at the start r13 is surely not r12."""
    got = closed(TRIANGLE)
    return (
        a_motion_near_the_triangle_comes_back_turned()
        and len(set(TRIANGLE.masses)) == 3
        and got.spin != 0
        and got.sense != 0
        and got.no_mirror
        and got.sides_differ
    )


@theorem
def three_alike_come_back_turned():
    """Masses 3, 4, 5. Some start in the box `ALIKE` is back at itself, turned, after a time of at
    most 47363 / 16384."""
    return (
        a_cube_that_is_mapped_into_itself_has_a_fixed_point()
        and a_motion_follows_its_start()
        and one_over_the_distance_needs_no_root()
        and energy_spin_and_push_stay()
        and energy_and_spin_tell_the_third_body()
        and a_turn_takes_a_motion_to_a_motion()
        and seen_by_pairs()
        and comes_back(closed(ALIKE))
    )


@theorem
def three_alike_stay_and_never_hit():
    """STAY and NOHIT for that start: E < 0, and for all t the three distances are between 0.69
    and 2.9 times the first gap."""
    got = closed(ALIKE)
    return three_alike_come_back_turned() and got.energy_below_0 and stays_between(got, ALIKE)


@theorem
def three_alike_have_no_symmetry_that_the_motion_keeps():
    """The masses differ and the spin is not 0. So no swap of two bodies, no mirror image, and no
    run backwards takes this motion to itself: the last two turn the spin round.

    This does not rule out the mirror image run backwards. The boxes do not say whether the three
    come into one line. The float search says that they do, with all three distances at rest
    then, and that is such a symmetry, at two moments of each round."""
    got = closed(ALIKE)
    return three_alike_come_back_turned() and len(set(ALIKE.masses)) == 3 and got.spin != 0


# --- 6. What this does for leaf B. ---


@theorem
def the_three_leaves_are_closed_for_one_closed_motion():
    """With J the states of one closed motion: B holds, as the motion carries J to itself, to
    each turn of the far body and to every other moment. C holds: on J no two are nearer than a
    named d, and none is farther than a named S, which is STAY. The margin of the pair at a turn
    then follows from `at_a_turn_the_pair_keeps_back` of `what_staying_rests_on`, and is not
    shown again here. A holds for the start x* of that motion.

    x* is not a start in fractions: four of its numbers are known to within 2^-48 only."""
    return (
        near_the_triangle_they_stay_and_never_hit()
        and near_the_triangle_there_is_no_symmetry()
        and three_alike_stay_and_never_hit()
        and three_alike_have_no_symmetry_that_the_motion_keeps()
    )


@theorem
def leaf_b_for_an_exact_start_without_symmetry():
    """What is still open, and it is all of leaf B as `the_end_state` asks it."""
    return the_three_leaves_are_closed_for_one_closed_motion() and sorry(
        "open: an exact start, in fractions, with E < 0 and no symmetry, and a set J for it as"
        " leaf B of the_end_state asks. A closed motion is such a J, but its start solves four"
        " equations that are not polynomials, and is known to any number of digits, not exactly"
    )


# Prints:
#
#     near Lagrange's triangle: masses 100, 2, 1
#       a start within 3.6e-15 of r = (1, 0), r' = (-0.176, 10.094),
#         d = (0.358366191155704, 0.895533263274680), d' = (-9.513398062674632, 4.204910388430309)
#       comes back turned within 0.704102 (367 steps); room used: 0.0023 of 1
#       distances for all t: 0.8290 to 1.1629
#       never in one line: yes; never its own mirror image run backwards: yes
#     three alike: masses 3, 4, 5
#       a start within 3.6e-15 of r = (1, 0), r' = (0.238, 2.414),
#         d = (1.461172565708265, -2.187140883292580), d' = (2.205533489953400, 2.294856761562897)
#       comes back turned within 2.890808 (461 steps); room used: 0.0393 of 1
#       distances for all t: 0.6942 to 2.8945
#       never in one line: not sure; never its own mirror image run backwards: not sure
@main
def show_the_closed_motions():
    """For each motion: the box of starts, the time of a round, and the distances for all t."""
    for start in (TRIANGLE, ALIKE):
        print("\n".join(shown(start, closed(start))))
