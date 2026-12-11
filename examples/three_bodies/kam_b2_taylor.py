"""Follow every start in a complex disc around a point of start B2's curve, and bound the return.

This is the missing step of note 9: a bound on the return map P of the mirror family, and on its
first two derivatives, over complex points near B2's curve. It is a validated integrator of its
own, with *Taylor models*, and it uses no floats in anything that it claims. (Floats only guess:
where the next nearest moment is, and the matrices of `absorb`; each guess is then checked.)

**A Taylor model** is a polynomial in two numbers xi1 and xi2, of degree up to `degree`, and a bound
`e` on the rest. The start is (x, Y) = centre + r (xi1, xi2) with complex |xi1|, |xi2| <= 1, so one
model holds every start of a complex disc of radius r in each coordinate at once. As the
polynomial keeps where in the disc a start was, a disc that is stretched and turned does not make
the bound grow. What the degree leaves out, what is rounded, and what the series in time leave out
go into `e`. Four more numbers eta_1 .. eta_4, also of size up to 1, carry those errors with their
directions (`absorb`, after Lohner): a bound that is only a size would grow by about 10^9 in a turn.

The coefficients are real, as the centres are real and the law has real coefficients. They are
whole numbers in units of 2^-BITS; each product is rounded down, and what that loses goes into `e`.
So a model is exact arithmetic on integers, and |p| <= sum |c| holds everywhere on the polydisc.

**The motion.** It is that of `for_ever_fence_named`, with the angle of the pair as the clock:

    W'' = 1 + k q - W,    y'' = -y + y (1 - q) / W,    q = (1/4 + y^2)^(-3/2),

with k = 1/20. A step is a series in time of `order` terms, each a model, found by the recursion of
`_motion_series` there. What the series leaves out is bounded as in `_disc` and `_left_out` there:
if every number stays within a room of where it is for all complex times up to `far` (shown by the
rates at the edge of the rooms, which are at most the room over `far`), then the coefficient n is
at most room / far^n (Cauchy), for every start of the disc.

**The section.** The start has W' = 0, y = (x / S) W and y' = Y S / W, with W solved from the
energy (`start`): Kantorovich's argument shows that for each start just one W is within `rho` of
the polynomial. The end is the next moment at which W' = 0 with W'' < 0, found in the same way
(`_event`). That it is the *next* such moment is shown for real starts, step by step
(`_next_check`): in each step W' has no zero, or W < 1 there (so W'' > 0, and a zero of W' is a
farthest moment), or W > 7/5 and W' <= 0 at the step's start (so W' falls and has no zero in the
step). In the last window W > 7/5, so W' falls there and its one zero is the one found. For a real
start the etas are real, so that zero is real. On complex starts P is then the analytic
continuation of the real map: each disc holds real points, and two discs meet in a convex set.

**What it gives.** `disc` gives, for one disc, models of P less the plain turn by w (in x - i Y,
x + i Y, and in J), and bounds on DP and D2P on the polydisc of a quarter of the radius, by the
terms of the polynomial and Cauchy on the rest. `point_return` is the same for a single real point,
as a ball. `kam_b2_fence` puts the discs together.

It is research: CI does not run it. Its tests are in `test_kam_b2_taylor.py` beside it:

    uv run pytest examples/three_bodies/test_kam_b2_taylor.py
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import isqrt

BITS = 160
ONE = 1 << BITS
_K_PART = 20  # k = 1 / 20, as M / (2 m) with M = 1/10 and m = 1.

# --- 1. Balls and models in whole numbers. ---


def _down(x: Fraction) -> int:
    """The largest whole number of units at most x."""
    return math.floor(x * ONE)


def _up(x: Fraction) -> int:
    """The smallest whole number of units at least x."""
    return math.ceil(x * ONE)


def ball(x: Fraction, radius: Fraction = Fraction(0)) -> tuple[int, int]:
    """A ball (m, e) of whole units that holds every number within `radius` of x."""
    low, high = _down(x - radius), _up(x + radius)
    middle = (low + high) // 2
    return middle, high - middle


def _ball_times(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    """|ab - m m'| <= |m| e' + |m'| e + e e'; the shifts lose less than 1 each."""
    (m1, e1), (m2, e2) = a, b
    return (m1 * m2) >> BITS, ((abs(m1) * e2 + abs(m2) * e1 + e1 * e2) >> BITS) + 2


def _ball_scaled(a: tuple[int, int], q: Fraction) -> tuple[int, int]:
    """A ball times an exact fraction."""
    m, e = a
    return m * q.numerator // q.denominator, abs(e * q.numerator) // q.denominator + 2


class Shape:
    """The monomials of a model, and the table for products.

    There are two kinds. xi1^i xi2^j with i + j <= `degree`, and xi1^i xi2^j eta_k with
    i + j <= `eta_degree` and k = 1 .. 4. The four etas are the errors of W, W', y, y', laid along
    the directions in which they grew (`absorb`). A product with two etas, or with more powers of xi
    than its kind keeps, goes into the rest.
    """

    def __init__(self, degree: int, eta_degree: int) -> None:
        """Monomials are (i, j, k), with k = 0 for none of the etas."""
        self.degree, self.eta_degree = degree, eta_degree
        plain = [(d - j, j) for d in range(degree + 1) for j in range(d + 1)]
        self.powers = [(i, j, 0) for i, j in plain]
        for k in range(1, 5):
            self.powers += [(i, j, k) for i, j in plain if i + j <= eta_degree]
        self.size = len(self.powers)
        self.place = {p: n for n, p in enumerate(self.powers)}
        self.of = [(i + j, 1 if k else 0) for i, j, k in self.powers]
        table = []
        for i, j, k in self.powers:
            row = []
            for b, (m, n, other) in enumerate(self.powers):
                if k and other:
                    continue
                kind = k or other
                if i + j + m + n > (eta_degree if kind else degree):
                    continue
                row.append((b, self.place[(i + m, j + n, kind)]))
            table.append(row)
        self.table = table


@cache
def shape(degree: int, eta_degree: int = -1) -> Shape:
    """The shape of models of this degree, made once. eta_degree is degree // 2 unless given."""
    return Shape(degree, degree // 2 if eta_degree < 0 else eta_degree)


@dataclass(frozen=True)
class Model:
    """A polynomial in xi1, xi2 (and the etas) with whole coefficients in units of 2^-BITS, and e.

    It stands for a set of values for each start xi: those within e / 2^BITS of p(xi, eta), for some
    eta with |eta_k| <= 1, the same eta for all numbers of one state. For real starts eta is real.
    So |value| <= sum |c| + e, the `norm`.
    """

    s: Shape
    c: tuple[int, ...]
    e: int

    def norm(self) -> int:
        """A bound on |f| over the whole polydisc."""
        return sum(map(abs, self.c)) + self.e

    def spread(self) -> int:
        """A bound on |f - c0| over the whole polydisc, where c0 is the constant coefficient."""
        return sum(map(abs, self.c[1:])) + self.e

    def folded(self) -> Model:
        """The same, with the etas moved into the rest: a bound on f less a polynomial in xi."""
        keep = tuple(c if k == 0 else 0 for c, (_, _, k) in zip(self.c, self.s.powers, strict=True))
        moved = sum(abs(c) for c, (_, _, k) in zip(self.c, self.s.powers, strict=True) if k)
        return Model(self.s, keep, self.e + moved)

    def at(self, xi: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        """The polynomial in xi at a point of the polydisc, with the etas folded into the bound."""
        m = self.folded()
        total = sum(
            (
                Fraction(c) * xi[0] ** i * xi[1] ** j
                for c, (i, j, _) in zip(m.c, m.s.powers, strict=True)
            ),
            Fraction(0),
        )
        return total / ONE, Fraction(m.e, ONE)


def constant(s: Shape, b: tuple[int, int]) -> Model:
    """A model that is a ball."""
    return Model(s, (b[0],) + (0,) * (s.size - 1), b[1])


def linear(s: Shape, centre: tuple[int, int], which: int, r: int) -> Model:
    """centre + r xi_which, with r in units."""
    c = [0] * s.size
    c[0] = centre[0]
    if s.degree:
        c[s.place[(1, 0, 0) if which == 0 else (0, 1, 0)]] = r
        return Model(s, tuple(c), centre[1])
    return Model(s, tuple(c), centre[1] + r)


def add(a: Model, b: Model) -> Model:
    """a + b."""
    return Model(a.s, tuple(x + y for x, y in zip(a.c, b.c, strict=True)), a.e + b.e)


def sub(a: Model, b: Model) -> Model:
    """a - b."""
    return Model(a.s, tuple(x - y for x, y in zip(a.c, b.c, strict=True)), a.e + b.e)


def times_int(a: Model, n: int) -> Model:
    """a times a whole number."""
    return Model(a.s, tuple(x * n for x in a.c), a.e * abs(n))


def over_int(a: Model, n: int) -> Model:
    """a over a whole number n > 0; each coefficient loses less than one unit."""
    return Model(a.s, tuple(x // n for x in a.c), -(-a.e // n) + a.s.size)


def plus_ball(a: Model, b: tuple[int, int]) -> Model:
    """a plus a ball."""
    return Model(a.s, (a.c[0] + b[0], *a.c[1:]), a.e + b[1])


def times_ball(a: Model, b: tuple[int, int]) -> Model:
    """a times a ball m +- r: |(p + R)(m + d) - p m| <= |p| r + e (|m| + r)."""
    m, r = b
    c = tuple((x * m) >> BITS for x in a.c)
    whole = sum(map(abs, a.c))
    return Model(a.s, c, ((whole * r + a.e * (abs(m) + r)) >> BITS) + 1 + a.s.size)


def _by_degree(s: Shape, c: tuple[int, ...]) -> tuple[list[int], list[int]]:
    plain, eta = [0] * (s.degree + 1), [0] * (s.degree + 1)
    for x, (d, k) in zip(c, s.of, strict=True):
        (eta if k else plain)[d] += abs(x)
    return plain, eta


def times(a: Model, b: Model) -> Model:
    """a times b. The terms that the shape does not keep are bounded by their sizes, into the rest.

    |p q + p R' + q R + R R' - kept(p q)| <= |dropped(p q)| + |p| e' + |q| e + e e', and |dropped|
    is at most the sum of |a_i| |b_j| over the pairs whose product is not kept.
    """
    s = a.s
    out = [0] * s.size
    bc = b.c
    for x, row in zip(a.c, s.table, strict=True):
        if x:
            for j, k in row:
                y = bc[j]
                if y:
                    out[k] += x * y
    (pa, ea), (pb, eb) = _by_degree(s, a.c), _by_degree(s, b.c)
    d, d1 = s.degree, s.eta_degree
    high = sum(ea) * sum(eb)
    for i in range(d + 1):
        for j in range(d + 1):
            if i + j > d:
                high += pa[i] * pb[j]
            if i + j > d1:
                high += pa[i] * eb[j] + ea[i] * pb[j]
    na, nb = sum(pa) + sum(ea), sum(pb) + sum(eb)
    rest = high + na * b.e + nb * a.e + a.e * b.e
    return Model(s, tuple(x >> BITS for x in out), (rest >> BITS) + 1 + s.size)


def times_units(a: Model, h: int) -> Model:
    """a times the exact number h / 2^BITS."""
    return Model(a.s, tuple((x * h) >> BITS for x in a.c), ((a.e * abs(h)) >> BITS) + 1 + a.s.size)


def _of_series(a: Model, coefficients: list[tuple[int, int]], tail: int) -> Model:
    """sum_n a_n (f - f(0))^n, n up to the degree, by Horner, plus a bound `tail` on the rest."""
    s = a.s
    u = Model(s, (0, *a.c[1:]), a.e)
    out = constant(s, coefficients[-1])
    for b in reversed(coefficients[:-1]):
        out = plus_ball(times(out, u), b)
    return Model(s, out.c, out.e + tail)


def _power(a: Model, half_steps: int) -> Model:
    """a^(-half_steps / 2) for half_steps 1, 2, or 3, for a model whose middle is above its spread.

    With t = |a - c0| / c0 < 1, the coefficients are binom(-p, n) c0^(-p - n), of size at most
    (n + 1) c0^(-p - n) for p <= 3/2. So the terms after the degree add up to at most
    c0^(-p) t^(D+1) ((D + 2) - (D + 1) t) / (1 - t)^2.
    """
    s = a.s
    c0, u = a.c[0], a.spread()
    if not 0 <= u < c0:
        raise ValueError("the model is too wide for its power: no bound")
    q = Fraction(c0, ONE)
    p = Fraction(half_steps, 2)
    # c0^(-p) as a ball, from isqrt.
    low = isqrt(ONE ** (2 + half_steps) // c0**half_steps)
    high = isqrt(-(-(ONE ** (2 + half_steps)) // c0**half_steps)) + 1
    base = ((low + high) // 2, (high - low) // 2 + 1)
    inverse = ball(1 / q)
    coefficients, binom, power = [], Fraction(1), base
    for n in range(s.degree + 1):
        coefficients.append(_ball_scaled(power, binom))
        binom = binom * (-p - n) / (n + 1)
        power = _ball_times(power, inverse)
    t = Fraction(u, c0)
    d = s.degree
    tail = Fraction(base[0] + base[1], ONE) * t ** (d + 1) * ((d + 2) - (d + 1) * t) / (1 - t) ** 2
    return _of_series(a, coefficients, _up(tail) + 1)


def inverse(a: Model) -> Model:
    """1 / a, for a model whose middle is further from 0 than its spread."""
    if a.c[0] < 0:
        return times_int(_power(times_int(a, -1), 2), -1)
    return _power(a, 2)


def inverse_sqrt(a: Model) -> Model:
    """a^(-1/2), on the branch that is positive for a positive c0."""
    return _power(a, 1)


def inverse_root_cubed(a: Model) -> Model:
    """a^(-3/2)."""
    return _power(a, 3)


def drop_rest(a: Model) -> Model:
    """The polynomial alone: a guess, which claims nothing."""
    return Model(a.s, a.c, 0)


# --- 2. The motion in time, as series of models. ---


@dataclass(frozen=True)
class Setting:
    """The energy H, the scale S of x = (y / W) S and Y = W y' / S, and what the steps do.

    `order` is how many powers of time a step keeps; `share` is the step over `far`.
    """

    energy: Fraction
    scale: Fraction
    order: int = 20
    share: Fraction = Fraction(1, 4)


_QUARTER = ONE // 4


def motion_series(state: list[Model], order: int) -> list[list[Model]]:
    """The series in time of W, W', y, y', with `order` terms each.

    This is `_motion_series` of `for_ever_fence_named`, with models for numbers:
    q x' = ... from x q' = -3/2 x' q with x = 1/4 + y^2, 1/W from W (1/W) = 1, and so on.
    """
    s = state[0].s
    w, dw, y, dy = ([x] for x in state)
    inner = [plus_ball(times(y[0], y[0]), (_QUARTER, 0))]
    q = [inverse_root_cubed(inner[0])]
    over_inner = inverse(inner[0])
    over = [inverse(w[0])]
    bent: list[Model] = []
    for n in range(order - 1):
        if n:
            # 1/4 + y^2, at power n.
            total = constant(s, (0, 0))
            for i in range(n // 2 + 1):
                term = times(y[i], y[n - i])
                total = add(total, term if 2 * i == n else times_int(term, 2))
            inner.append(total)
            # q_n = -(1 / (n x0)) sum_{j=1..n} (n + j / 2) x_j q_{n-j}.
            total = constant(s, (0, 0))
            for j in range(1, n + 1):
                total = add(total, times_int(times(inner[j], q[n - j]), 2 * n + j))
            q.append(times_int(over_int(times(total, over_inner), 2 * n), -1))
            # 1/W at power n: -(1/W0) sum_{j=1..n} W_j (1/W)_{n-j}.
            total = constant(s, (0, 0))
            for j in range(1, n + 1):
                total = add(total, times(w[j], over[n - j]))
            over.append(times_int(times(total, over[0]), -1))
        # (1 - q) / W at power n, then y times it.
        total = constant(s, (0, 0))
        for j in range(n + 1):
            part = sub(constant(s, (ONE if j == 0 else 0, 0)), q[j])
            total = add(total, times(part, over[n - j]))
        bent.append(total)
        pulled = constant(s, (0, 0))
        for j in range(n + 1):
            pulled = add(pulled, times(y[j], bent[n - j]))
        w.append(over_int(dw[n], n + 1))
        rate = add(sub(over_int(q[n], _K_PART), w[n]), constant(s, (ONE if n == 0 else 0, 0)))
        dw.append(over_int(rate, n + 1))
        y.append(over_int(dy[n], n + 1))
        dy.append(over_int(sub(pulled, y[n]), n + 1))
    return [w, dw, y, dy]


def _rates(middle: list[int], wide: list[int], rooms: list[int]) -> list[int] | None:
    """Bounds on the rates of W, W', y, y' anywhere within `rooms` of the balls (middle, wide).

    Complex numbers are allowed. |q| <= (1/4 - |y|^2)^(-3/2), and |W| >= its middle less the rest.
    """
    least = middle[0] - wide[0] - rooms[0]
    high = abs(middle[2]) + wide[2] + rooms[2]
    inner = _QUARTER - ((high * high) >> BITS) - 1
    if least <= 0 or inner <= 0:
        return None
    pull = isqrt(ONE**5 // inner**3) + 1
    return [
        abs(middle[1]) + wide[1] + rooms[1],
        abs(ONE - middle[0]) + wide[0] + rooms[0] + pull // _K_PART + 1,
        abs(middle[3]) + wide[3] + rooms[3],
        high + high * (ONE + pull) // least + 1,
    ]


def rooms_for(state: list[Model], far: int) -> list[int] | None:
    """Rooms that no start of the disc leaves for complex times up to `far`, or None.

    Each rate, with every number in its room, times `far`, is below the room. So there is no first
    moment, on any straight way out from here, at which a number leaves its room.
    """
    middle, wide = [x.c[0] for x in state], [x.spread() for x in state]
    rooms = [0] * 4
    for _ in range(80):
        rates = _rates(middle, wide, rooms)
        if rates is None:
            return None
        moved = [(rate * far >> BITS) + 1 for rate in rates]
        if all(go < room for go, room in zip(moved, rooms, strict=True)):
            return rooms
        rooms = [max(room, go * 33 // 32 + 1) for go, room in zip(moved, rooms, strict=True)]
    return None


def _widest(state: list[Model]) -> tuple[int, list[int]]:
    """A complex time up to which `rooms_for` finds rooms, the largest of 40/64 .. 3/64."""
    for parts in range(40, 2, -1):
        far = ONE * parts // 64
        rooms = rooms_for(state, far)
        if rooms is not None:
            return far, rooms
    raise ValueError("the motion changes too fast for these bounds")


def _geometric_tail(room: int, ratio: Fraction, order: int) -> int:
    """room * sum_{n >= order} ratio^n."""
    return _up(Fraction(room, ONE) * ratio**order / (1 - ratio)) + 1


def _evaluate(row: list[Model], h: int) -> Model:
    """sum_n row_n h^n at an exact time h (in units), by Horner."""
    out = row[-1]
    for c in reversed(row[:-1]):
        out = add(times_units(out, h), c)
    return out


def _evaluate_at(row: list[Model], t: Model) -> Model:
    """sum_n row_n t^n at a time that is a model."""
    out = row[-1]
    for c in reversed(row[:-1]):
        out = add(times(out, t), c)
    return out


def _slope(row: list[Model]) -> list[Model]:
    """The series of the rate."""
    return [times_int(c, n) for n, c in enumerate(row)][1:]


def absorb(state: list[Model]) -> list[Model]:
    """Lay the rests of W, W', y, y' along the etas, as Lohner did, so they turn with the motion.

    A rest that is only a size has to grow by the sizes of all the rates, which over a turn is a
    factor of about 10^9 here; one that keeps its direction grows only as the motion stretches it.

    The state is p(xi) + Q(xi) eta + r with |r_k| <= e_k. At first Q is 0: then eta_k = r_k / d_k
    and Q = diag(d), with d_k at least e_k and at least a sixteenth of the largest e. Later, with
    M(xi) a polynomial near the inverse of Q(xi) (its series in xi, found with floats and used
    exactly), let eta' = eta + M(xi) r, so that |eta'_i| <= 1 + sigma_i with
    sigma_i = sum_k sup |M_ik| e_k. The state is p + Q eta' + (I - Q M) r. Then eta' / (1 + sigma_i)
    is a new eta, and column i of Q grows by 1 + sigma_i. The rest is now (I - Q(xi) M(xi)) r,
    bounded term by term over the polydisc. Q(xi) changes a lot over a wide disc, so a constant M
    would leave most of r where it was. Q is the stretch of the motion, whose determinant does not
    change, so its inverse has no poles near the disc. For a real start r and M are real, so eta
    stays real.
    """
    s = state[0].s
    cols = [s.place[(0, 0, k)] for k in range(1, 5)]
    q0 = [[m.c[cols[i]] for i in range(4)] for m in state]
    if not any(any(row) for row in q0):
        # A column may be wider than its rest needs; one that is next to 0 would make M huge.
        floor = max(m.e for m in state) // 16 + 1
        out = []
        for k, m in enumerate(state):
            c = list(m.c)
            c[cols[k]] = max(m.e, floor)
            out.append(Model(s, tuple(c), 0))
        return out
    plain = [(a, b) for a, b, k in s.powers if k == 0 and a + b <= s.eta_degree]
    q = {
        p: [[m.c[s.place[(p[0], p[1], i + 1)]] / ONE for i in range(4)] for m in state]
        for p in plain
    }
    # M(xi) = Q(xi)^-1 as a series in xi, degree by degree: Q0 M_a = -sum_{0 < b <= a} Q_b M_(a-b).
    first = _float_inverse(q[(0, 0)])
    guess = {(0, 0): first}
    for p in plain[1:]:
        total = [[0.0] * 4 for _ in range(4)]
        for r in plain[1:]:
            if r[0] <= p[0] and r[1] <= p[1]:
                total = _plus(total, _product(q[r], guess[(p[0] - r[0], p[1] - r[1])]))
        guess[p] = [[-x for x in row] for row in _product(first, total)]
    big_m = {p: [[round(x * ONE) for x in row] for row in guess[p]] for p in plain}
    e = [m.e for m in state]
    most = [[sum(abs(big_m[p][i][k]) for p in plain) for k in range(4)] for i in range(4)]
    sigma = [-(-sum(most[i][k] * e[k] for k in range(4)) >> BITS) + 1 for i in range(4)]
    out = []
    for k, m in enumerate(state):
        rest = 0
        for j in range(4):
            terms: dict[tuple[int, int], int] = {(0, 0): -ONE * ONE if j == k else 0}
            for r in plain:
                row = [m.c[s.place[(r[0], r[1], i + 1)]] for i in range(4)]
                if not any(row):
                    continue
                for p in plain:
                    total = sum(row[i] * big_m[p][i][j] for i in range(4))
                    if total:
                        key = (r[0] + p[0], r[1] + p[1])
                        terms[key] = terms.get(key, 0) + total
            rest += sum(map(abs, terms.values())) * e[j]
        c = list(m.c)
        lost = 0
        for n, (_, _, i) in enumerate(s.powers):
            if i and c[n]:
                c[n] = (c[n] * (ONE + sigma[i - 1])) >> BITS
                lost += 1
        out.append(Model(s, tuple(c), (rest >> (2 * BITS)) + 1 + lost))
    return out


def _product(a: list[list[float]], b: list[list[float]]) -> list[list[float]]:
    return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def _plus(a: list[list[float]], b: list[list[float]]) -> list[list[float]]:
    return [[x + y for x, y in zip(r, t, strict=True)] for r, t in zip(a, b, strict=True)]


def _float_inverse(a: list[list[float]]) -> list[list[float]]:
    """The inverse of a 4 by 4 matrix by Gauss, in floats: a guess, used only as exact numbers.

    Its columns can differ in size by 10^30, so they are made of size 1 first, and the rows of the
    inverse are scaled back after.
    """
    n = len(a)
    scale = [max(abs(a[i][j]) for i in range(n)) or 1.0 for j in range(n)]
    m = [
        [a[i][j] / scale[j] for j in range(n)] + [1.0 if i == j else 0.0 for j in range(n)]
        for i in range(n)
    ]
    for i in range(n):
        pivot = max(range(i, n), key=lambda r: abs(m[r][i]))
        m[i], m[pivot] = m[pivot], m[i]
        if m[i][i] == 0:
            raise ValueError("the errors have lost a direction")
        f = m[i][i]
        m[i] = [x / f for x in m[i]]
        for r in range(n):
            if r != i:
                g = m[r][i]
                m[r] = [x - g * y for x, y in zip(m[r], m[i], strict=True)]
    return [[x / scale[i] for x in m[i][n:]] for i in range(n)]


@dataclass
class Step:
    """What one step shows about W and W' for real starts: their middle and spread over the step."""

    start: Fraction
    length: Fraction
    w: tuple[int, int]
    dw: tuple[int, int]
    dw_first: tuple[int, int]


def _ranges(rows: list[list[Model]], h: int, tails: list[int]) -> list[tuple[int, int]]:
    """For each number, its middle and a bound on how far it is from it, for all times up to h."""
    out = []
    for row, tail in zip(rows, tails, strict=True):
        spread = row[0].spread()
        power = ONE
        for c in row[1:]:
            power = (power * h >> BITS) + 1
            spread += (c.norm() * power >> BITS) + 1
        out.append((row[0].c[0], spread + tail))
    return out


def integrate(
    state: list[Model], until: Fraction, setting: Setting
) -> tuple[list[Model], list[Step]]:
    """Follow every start of the disc to the time `until`, and keep what `_next_check` needs."""
    now, steps = Fraction(0), []
    until = Fraction(_down(until), ONE)
    while now < until:
        far, rooms = _widest(state)
        h = min(Fraction(far, ONE) * setting.share, until - now)
        h = Fraction(_down(h), ONE) if h < until - now else h
        units = _down(h)
        if Fraction(units, ONE) != h:
            raise ValueError("a step must be a whole number of units")
        rows = motion_series(state, setting.order)
        ratio = h / Fraction(far, ONE)
        tails = [_geometric_tail(room, ratio, setting.order) for room in rooms]
        w, dw, _, _ = _ranges(rows, units, tails)
        steps.append(Step(now, h, w, dw, (rows[1][0].c[0], rows[1][0].spread())))
        state = absorb(
            [
                Model(x.s, x.c, x.e + tail)
                for x, tail in zip((_evaluate(row, units) for row in rows), tails, strict=True)
            ]
        )
        now += h
    return state, steps


# --- 3. The section: the start, and the next nearest moment. ---


def _kantorovich(eps: int, least: int, second: Fraction) -> int | None:
    """rho = 2 eps / m, if 2 L eps / m^2 < 1. Then f has one zero within rho of the guess.

    For |z - g| <= rho, the map z - f(z) / f'(g) takes that disc into itself, as
    (eps + L rho^2 / 2) / m <= rho, and moves points closer by at most L rho / m < 1.
    """
    if least <= 0:
        return None
    e, m = Fraction(eps, ONE), Fraction(least, ONE)
    if not 2 * second * e / m**2 < 1:
        return None
    return _up(2 * e / m) + 1


def start(
    centre: tuple[Fraction, Fraction],
    r: Fraction,
    setting: Setting,
    degree: int,
    eta_degree: int = -1,
) -> list[Model]:
    """W, W', y, y' at the start, for (x, Y) = centre + r xi, as models.

    W solves F(W) = W^2 - 2 W - 8 k W (1/4 + h^2 W^2)^(-1/2) + 4k/(1+k) (Y S)^2 - H = 0 with
    h = x / S. Its rates are F' = 2 W - 2 - 2 k (1/4 + h^2 W^2)^(-3/2) and
    F'' = 2 + 6 k h^2 W (1/4 + h^2 W^2)^(-5/2). Kantorovich's argument then gives W within rho.
    """
    s = shape(degree, eta_degree)
    k = Fraction(1, _K_PART)
    weight = 4 * k / (1 + k)
    radius = _up(r)
    x = linear(s, ball(centre[0]), 0, radius)
    big_y = linear(s, ball(centre[1]), 1, radius)
    over_scale = ball(1 / setting.scale)
    h = times_ball(x, over_scale)
    speed = times_ball(big_y, ball(setting.scale))
    h2 = times(h, h)
    kept = plus_ball(times_ball(times(speed, speed), ball(weight)), ball(-setting.energy))

    def f_and_slope(w: Model) -> tuple[Model, Model]:
        inner = plus_ball(times(h2, times(w, w)), (_QUARTER, 0))
        root = inverse_sqrt(inner)
        f = sub(times(w, w), times_int(w, 2))
        f = sub(f, over_int(times_int(times(w, root), 8), _K_PART))
        f = add(f, kept)
        slope = plus_ball(times_int(w, 2), (-2 * ONE, 0))
        slope = sub(slope, over_int(times_int(inverse_root_cubed(inner), 2), _K_PART))
        return f, slope

    w = constant(s, ball(Fraction(242, 100)))
    for _ in range(12):
        f, slope = f_and_slope(w)
        w = drop_rest(sub(w, times(drop_rest(f), drop_rest(inverse(drop_rest(slope))))))
    f, slope = f_and_slope(w)
    eps, least = f.norm(), slope.c[0] - slope.spread()
    # F'' within rho of the guess, for rho up to 1/100.
    big_h = Fraction(abs(h.c[0]) + h.spread(), ONE)
    big_w = Fraction(abs(w.c[0]) + w.spread(), ONE) + Fraction(1, 100)
    inner_low = Fraction(1, 4) - big_h**2 * big_w**2
    if inner_low <= 0:
        raise ValueError("the start is too far out for these bounds")
    # (inner_low)^(-5/2) <= 1 / (inner_low^2 * a lower bound on its root)
    root_low = Fraction(isqrt(_down(inner_low) * ONE), ONE)
    second = 2 + 6 * k * big_h**2 * big_w / (inner_low**2 * root_low)
    rho = _kantorovich(eps, least, second)
    if rho is None or rho > ONE // 100:
        raise ValueError("no W has this energy here")
    w = Model(s, w.c, rho)
    zero = constant(s, (0, 0))
    return absorb([w, zero, times(h, w), times(speed, inverse(w))])


def _next_check(steps: list[Step], window: Fraction, until: Fraction) -> None:
    """For real starts, no nearest moment comes before the one that `_event` finds.

    A step passes if W' is not 0 in it, or W < 1 in it (then W'' = 1 + k q - W > 0, and a zero of W'
    is a farthest moment), or W > 7/5 in it and W' <= 0 at its start (then W'' < 1 + 8 k - W < 0,
    so W' only falls from there). Steps inside the last window need none: `_event` covers it.
    """
    for step in steps:
        if step.start >= until - window:
            continue
        (wm, ws), (dm, ds) = step.w, step.dw
        no_zero = abs(dm) > ds
        farthest = wm + ws < ONE
        # W' = 0 at the start by the choice of the section, whatever its model says.
        at_most_0 = step.start == 0 or step.dw_first[0] + step.dw_first[1] <= 0
        falls = wm - ws > 7 * ONE // 5 and at_most_0
        if not (no_zero or farthest or falls):
            raise ValueError(f"a nearest moment may come sooner, near {float(step.start):.3f}")


def _event(state: list[Model], setting: Setting) -> tuple[list[Model], Fraction]:
    """The state at the zero of W' near here, as models, and the window in which it is the only one.

    Newton's method gives a polynomial s_p(xi). Then Kantorovich, with
    eps >= |W'(t1 + s_p)|, m <= |W''(t1 + s_p)|, and L >= |W'''| from Cauchy on the rooms.
    """
    far, rooms = _widest(state)
    rows = motion_series(state, setting.order)
    big = Fraction(far, ONE)
    s = state[0].s
    slope = _slope(rows[1])
    when = _guess_when(rows, slope)
    reach = Fraction(when.norm(), ONE)
    if not reach < big / 2:
        raise ValueError("the next nearest moment is too far from here")
    t = reach / big
    n = setting.order
    f = _evaluate_at(rows[1], when)
    eps = f.norm() + _geometric_tail(rooms[1], t, n)
    df = _evaluate_at(slope, when)
    tail = _up(Fraction(rooms[1], ONE) / big * (n * t ** (n - 1) - (n - 1) * t**n) / (1 - t) ** 2)
    least = -df.c[0] - df.spread() - tail - 1  # W'' < 0 here.
    most = Fraction(abs(rows[1][0].c[0]) + rows[1][0].spread() + rooms[1], ONE)
    second = 2 * most / (big / 2) ** 2  # |s| <= reach + rho <= big / 2 (checked below).
    rho = _kantorovich(eps, least, second)
    if rho is None or reach + Fraction(rho, ONE) > big / 2:
        raise ValueError("the next nearest moment was not found")
    # In the window |s| <= far, W stays above 7/5 for real starts, so W'' < 0 there.
    if not rows[0][0].c[0] - rows[0][0].spread() - rooms[0] > 7 * ONE // 5:
        raise ValueError("W may not fall in the last window")
    middle, wide = [x.c[0] for x in state], [x.spread() for x in state]
    rates = _rates(middle, wide, rooms)
    if rates is None:
        raise ValueError("no rates")
    out = []
    for row, room, rate in zip(rows, rooms, rates, strict=True):
        m = _evaluate_at(row, when)
        extra = _geometric_tail(room, t, n) + (rate * rho >> BITS) + 1
        out.append(Model(s, m.c, m.e + extra))
    return out, big


def _guess_when(rows: list[list[Model]], slope: list[Model]) -> Model:
    """Newton's method for the zero of W', on the polynomials alone: a guess that claims nothing."""
    when = constant(rows[0][0].s, (0, 0))
    for _ in range(10):
        f = drop_rest(_evaluate_at([drop_rest(c) for c in rows[1]], when))
        df = drop_rest(_evaluate_at([drop_rest(c) for c in slope], when))
        when = drop_rest(sub(when, times(f, inverse(df))))
    return when


def return_time(centre: tuple[Fraction, Fraction], setting: Setting) -> Fraction:
    """About when the start at `centre` is next nearest, a little early, in 1/256 of a unit.

    A guess for `disc`, which checks everything after it.
    """
    early = Fraction(6)
    state, _ = integrate(start(centre, Fraction(0), setting, 0), early, setting)
    rows = motion_series(state, setting.order)
    when = _guess_when(rows, _slope(rows[1]))
    return Fraction(math.floor((early + Fraction(when.c[0], ONE)) * 256) - 1, 256)


def point_return(
    centre: tuple[Fraction, Fraction], delta: Fraction, setting: Setting
) -> tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]:
    """P at every real start within `delta` of `centre` in x and Y: (middle, radius) of x' and Y'.

    A disc of degree 0, so a ball; it is checked as every disc is.
    """
    until = return_time(centre, setting)
    state = start(centre, delta, setting, 0)
    state, steps = integrate(state, until, setting)
    state, window = _event(state, setting)
    _next_check(steps, window, until)
    w, _, y, dy = state
    x_end = times_ball(times(y, inverse(w)), ball(setting.scale)).folded()
    y_end = times_ball(times(w, dy), ball(1 / setting.scale)).folded()
    return (
        (Fraction(x_end.c[0], ONE), Fraction(x_end.e, ONE)),
        (Fraction(y_end.c[0], ONE), Fraction(y_end.e, ONE)),
    )


def encloses(model: Model, xi: tuple[Fraction, Fraction], point: tuple[Fraction, Fraction]) -> bool:
    """Whether a model's set at a real xi meets a ball (middle, radius) found on its own.

    A check from outside: a point return does not share the polynomial or its rest. If they miss
    each other, one of the two bounds is wrong.
    """
    value, rest = model.folded().at(xi)
    return abs(value - point[0]) <= rest + point[1]


def _ball_of(q: object) -> tuple[int, int]:
    """A ball that holds a chemlean Quantity with bounds."""
    least, most = q.least, q.most  # type: ignore[attr-defined]
    return ball((least + most) / 2, (most - least) / 2)


def rotation() -> tuple[tuple[int, int], tuple[int, int]]:
    """Balls for cos and sin of 2 pi w, with w = (5 + sqrt(5)) / 10, from chemlean's bounds."""
    from chemlean import cos, digits, pi, quantity, sin, sqrt

    one = quantity("1")
    with digits(60):
        angle = 2 * pi * (5 + sqrt(5 * one)) / 10
        return _ball_of(cos(angle)), _ball_of(sin(angle))


@dataclass(frozen=True)
class Disc:
    """What one disc of starts shows. All bounds are in units of 2^-BITS of x and Y.

    `x`, `y` are the models of the return, and `u`, `v`, `growth` those of what the theorem asks
    about: a' - e^(2 pi i w) a = u - i v with a = x - i Y, b' - e^(-2 pi i w) b = u + i v with
    b = x + i Y, and growth = x'^2 + Y'^2 - x^2 - Y^2 = 2 unit (J' - J). All are folded: their
    rest bounds them less their polynomial in xi. `turn` and `size` bound |u| + |v| and |growth| over
    the whole polydisc. `first` and `second` bound DP and D2P, entry by entry, on the polydisc of a
    quarter of the radius.
    """

    centre: tuple[Fraction, Fraction]
    radius: Fraction
    x: Model
    y: Model
    u: Model
    v: Model
    growth: Model
    turn: int
    size: int
    first: int
    second: int
    steps: int


def _cauchy(m: Model, radius: Fraction, inner: Fraction) -> tuple[int, int]:
    """Bounds on the first and second derivatives of m on |xi| <= inner, in x and Y (not xi).

    The polynomial by its terms; the rest by Cauchy: a function of size e on the unit polydisc has
    derivatives at most e / (1 - inner) and 2 e / (1 - inner)^2 within inner.
    """
    m = m.folded()
    d1 = [Fraction(0), Fraction(0)]
    d2 = [Fraction(0), Fraction(0), Fraction(0)]
    for c, (i, j, _) in zip(m.c, m.s.powers, strict=True):
        a = abs(Fraction(c, ONE))
        lift = inner ** (i + j)
        if i:
            d1[0] += a * i * lift / inner
        if j:
            d1[1] += a * j * lift / inner
        if i > 1:
            d2[0] += a * i * (i - 1) * lift / inner**2
        if j > 1:
            d2[1] += a * j * (j - 1) * lift / inner**2
        if i and j:
            d2[2] += a * i * j * lift / inner**2
    rest = Fraction(m.e, ONE)
    one = max(d1) + rest / (1 - inner)
    two = max(d2) + 2 * rest / (1 - inner) ** 2
    return _up(one / radius), _up(two / radius**2)


def disc(
    centre: tuple[Fraction, Fraction],
    radius: Fraction,
    setting: Setting,
    degree: int,
    eta_degree: int,
    until: Fraction,
    rotation: tuple[tuple[int, int], tuple[int, int]],
) -> Disc:
    """Follow every start in the disc to its next nearest moment, and bound what the theorem needs.

    `until` is a time a little before the return, where `_event` takes over. `rotation` holds balls
    for cos and sin of 2 pi w.
    """
    state = start(centre, radius, setting, degree, eta_degree)
    state, steps = integrate(state, until, setting)
    state, window = _event(state, setting)
    _next_check(steps, window, until)
    w, _, y, dy = state
    over = inverse(w)
    x_end = times_ball(times(y, over), ball(setting.scale))
    y_end = times_ball(times(w, dy), ball(1 / setting.scale))
    s = w.s
    units = _up(radius)
    x = linear(s, ball(centre[0]), 0, units)
    big_y = linear(s, ball(centre[1]), 1, units)
    c, sn = rotation
    # a' - e a = u - i v, b' - e^-1 b = u + i v.
    u = sub(sub(x_end, times_ball(x, c)), times_ball(big_y, sn))
    v = sub(add(y_end, times_ball(x, sn)), times_ball(big_y, c))
    size = sub(add(times(x_end, x_end), times(y_end, y_end)), add(times(x, x), times(big_y, big_y)))
    first = second = 0
    if degree:
        for m in (x_end, y_end):
            a, b = _cauchy(m, radius, Fraction(1, 4))
            first, second = max(first, a), max(second, b)
    u, v, size = u.folded(), v.folded(), size.folded()
    return Disc(
        centre,
        radius,
        x_end.folded(),
        y_end.folded(),
        u,
        v,
        size,
        u.norm() + v.norm(),
        size.norm(),
        first,
        second,
        len(steps),
    )
