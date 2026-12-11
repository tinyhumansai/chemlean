"""Find B2's curve K to 30 digits, and bound how far P takes it from itself, for the KAM theorem.

K has the angle t + sum u_i sin(4 pi i t) and the size J = sum v_i cos(4 pi i t), with t in turns,
as in `for_ever_fence_named`, and x - i Y = sqrt(2 UNIT J) e^(2 pi i angle). Its share of a turn is
w = (5 + sqrt(5)) / 10.

**The search (`search`) proves nothing.** It is Newton's method on the waves, with the misses
P(K(t)) - K(t + w) in x and Y worked out by the integrator of `kam_b2_taylor` at about 10^-37, and
the matrix of their rates found once with floats (`kam_b2_map`). With a matrix that is off by a
part in 10^5 or so, each step still takes the miss down by about that much. Its waves are kept as
fractions in `data/kam_b2_curve.json`, and nothing below trusts how they were found.

**The miss (`miss_bound`)** is bounded on the strip |Im t| <= STRIP from samples, as in
`_farthest_miss` of `for_ever_fence_named`, with one change: the samples are taken apart into their
waves (a discrete Fourier transform, on balls), and each wave grows into the strip by its own
factor. The waves that the samples cannot tell apart are bounded by the size of E on a wider strip,
which `kam_b2_fence` bounds. At a sample, E in the angle and in J comes from the two points in x, Y:
with q = a' conj(a), a = x - i Y, E_J = (|a'|^2 - |a|^2) / (2 UNIT), and the angle is
atan(Im q / Re q) / (2 pi), which is within |z|^3 / 3 of z / (2 pi) for z = Im q / Re q.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import kam_b2_fence as fence  # noqa: E402
import kam_b2_taylor as tm  # noqa: E402

POINT_SETTING = tm.Setting(fence.ENERGY, fence.SCALE, order=48, share=Fraction(1, 6))
CURVE = fence.DATA / "kam_b2_curve.json"


def _bounds(q: object) -> tuple[Fraction, Fraction]:
    return q.least, q.most  # type: ignore[attr-defined]


def place(u: list[Fraction], v: list[Fraction], t: object) -> tuple[object, object]:
    """x and Y of K(t), as chemlean quantities with bounds; t may be a quantity too."""
    from chemlean import cos, pi, quantity, sin, sqrt

    one = quantity("1")
    turn = 4 * pi * t * one
    angle = t * one + sum((c * sin((i + 1) * turn) for i, c in enumerate(u)), 0 * one)
    size = sum((c * cos(i * turn) for i, c in enumerate(v)), 0 * one)
    out = sqrt(2 * fence.UNIT * size)
    return out * cos(2 * pi * angle), -out * sin(2 * pi * angle)


def share() -> object:
    """w = (5 + sqrt(5)) / 10, as a quantity."""
    from chemlean import quantity, sqrt

    return (5 + sqrt(5 * quantity("1"))) / 10


def _sample(job: tuple[list[str], list[str], Fraction]) -> dict[str, str]:
    """P(K(t)) and K(t + w), as balls (middle, radius) in x and Y, at one t."""
    from chemlean import digits

    u, v = [Fraction(x) for x in job[0]], [Fraction(x) for x in job[1]]
    t = job[2]
    with digits(60):
        here = place(u, v, t)
        there = place(u, v, t + share())
    middle, delta = [], Fraction(0)
    for q in here:
        low, high = _bounds(q)
        m = Fraction(math.floor((low + high) / 2 * 2**170), 2**170)
        middle.append(m)
        delta = max(delta, high - m, m - low)
    back = tm.point_return((middle[0], middle[1]), delta, POINT_SETTING)
    out = {"t": str(t)}
    for name, (m, r) in zip(("x", "y"), back, strict=True):
        out[f"p{name}"], out[f"p{name}e"] = str(m), str(r)
    for name, q in zip(("x", "y"), there, strict=True):
        low, high = _bounds(q)
        out[f"k{name}"], out[f"k{name}e"] = str((low + high) / 2), str((high - low) / 2)
    return out


def samples(u: list[Fraction], v: list[Fraction], ts: list[Fraction], workers: int) -> list[dict]:
    """`_sample` at each t, in parallel."""
    jobs = [([str(x) for x in u], [str(x) for x in v], t) for t in ts]
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(_sample, jobs))


# --- What the theorem asks of K: its spread, its miss, and its twist. ---


def _up(x: Fraction) -> Fraction:
    return Fraction(math.ceil(x * 2**200), 2**200)


def _exp_up(x: Fraction) -> Fraction:
    from chemlean import digits, exp, quantity

    with digits(60):
        return _up(exp(x * quantity("1")).most)


def _pi_bounds() -> tuple[Fraction, Fraction]:
    from chemlean import digits, pi, quantity

    with digits(60):
        return _bounds(pi * quantity("1"))


def spread(
    u: list[Fraction], v: list[Fraction], width: Fraction, rates: bool = False
) -> tuple[Fraction, Fraction]:
    """How far K(t) is from (t, 1) for |Im t| <= width, in the angle and in J; or so for its rates.

    As `_spread` of `for_ever_fence_named`: wave i grows by at most e^(4 pi i width) there.
    """
    pi_high = _pi_bounds()[1]
    waves = Fraction(0)
    sizes = Fraction(0) if rates else abs(v[0] - 1)
    for i in range(1, max(len(u), len(v) - 1) + 1):
        more = _exp_up(4 * pi_high * i * width) * (4 * pi_high * i if rates else 1)
        if i <= len(u):
            waves += abs(u[i - 1]) * more
        if i < len(v):
            sizes += abs(v[i]) * more
    return _up(waves), _up(sizes)


def _quantity(middle: Fraction, radius: Fraction) -> object:
    from chemlean.units import Quantity

    return Quantity.bounded(middle, (0,) * 7, radius)


def errors_at(sample: dict[str, str]) -> tuple[object, object]:
    """E in the angle (turns) and in J at one sample, as quantities with bounds.

    q = a' conj(a) with a' = x' - i Y' and a = x - i Y; z = Im q / Re q, and the angle is
    atan(z) / (2 pi), within |z|^3 / (6 pi) of z / (2 pi).
    """
    from chemlean import digits, pi

    px, py = (_quantity(Fraction(sample[k]), Fraction(sample[k + "e"])) for k in ("px", "py"))
    kx, ky = (_quantity(Fraction(sample[k]), Fraction(sample[k + "e"])) for k in ("kx", "ky"))
    with digits(60):
        real = px * kx + py * ky
        imag = px * ky - py * kx
        if not real.least > 0:  # type: ignore[attr-defined]
            raise ValueError("the sample is too far from the curve")
        z = imag / real
        big = abs(z).most  # type: ignore[attr-defined]
        angle = z / (2 * pi)
        angle = _quantity(
            (angle.least + angle.most) / 2,  # type: ignore[attr-defined]
            (angle.most - angle.least) / 2 + big**3 / 18,  # type: ignore[attr-defined]
        )
        size = (px * px + py * py - kx * kx - ky * ky) / (2 * fence.UNIT)
    return angle, size


def sampled_bound(
    values: list[object], strip: Fraction, wide: Fraction, most: Fraction
) -> Fraction:
    """A bound on |E| for |Im t| <= strip, from E at t_j = j / (2 n), j < n, n odd.

    E has period 1/2, so E = sum_k c_k e^(4 pi i k t). The discrete transform of the samples gives
    each c_k with |k| <= m = (n - 1) / 2, plus c_(k + l n) for l != 0; |c_k| <= most r^|k| with
    r = e^(-4 pi wide), where `most` bounds |E| for |Im t| <= wide (Cauchy). Then as `_beyond` of
    `for_ever_fence_named`, with x = e^(4 pi strip):

        |E| <= sum_|k|<=m |transform_k| x^|k| + 4 most r^(n-m) x^m / ((1 - r^n)(1 - r/x))
               + 2 most (r x)^(m + 1) / (1 - r x).
    """
    from chemlean import cos, digits, pi, quantity, sin

    one = quantity("1")
    n = len(values)
    m = (n - 1) // 2
    pi_low, pi_high = _pi_bounds()
    r = _exp_up(-4 * pi_low * wide)
    x = _exp_up(4 * pi_high * strip)
    total = Fraction(0)
    with digits(60):
        waves = [
            (cos(2 * pi * Fraction(step, n) * one), sin(2 * pi * Fraction(step, n) * one))
            for step in range(n)
        ]
        mids = [((q.least + q.most) / 2, (q.most - q.least) / 2) for q in values]  # type: ignore[attr-defined]
        rounding = [(_bounds(c), _bounds(s_)) for c, s_ in waves]
        for k in range(-m, m + 1):
            re = im = Fraction(0)
            err = Fraction(0)
            for j, (value, rad) in enumerate(mids):
                (cl, ch), (sl, sh) = rounding[(k * j) % n]
                c_mid, s_mid = (cl + ch) / 2, (sl + sh) / 2
                re += value * c_mid
                im -= value * s_mid
                err += rad * 2 + abs(value) * ((ch - cl) + (sh - sl)) / 2
            size = Fraction(math.isqrt(math.ceil((re * re + im * im) * 2**400)) + 1, 2**200)
            total += (size + err) / n * x ** abs(k)
    mixed = 4 * most * r ** (n - m) * x**m / ((1 - r**n) * (1 - r / x))
    unseen = 2 * most * (r * x) ** (m + 1) / (1 - r * x)
    return _up(total + mixed + unseen)


def _return_of(job: tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]) -> list[str]:
    """P of every point in the box of x and Y given by (least, most) pairs: middle and radius."""
    middle, delta = [], Fraction(0)
    for low, high in job:
        m = Fraction(math.floor((low + high) / 2 * 2**170), 2**170)
        middle.append(m)
        delta = max(delta, high - m, m - low)
    back = tm.point_return((middle[0], middle[1]), delta, POINT_SETTING)
    return [str(x) for pair in back for x in pair]


def twist_bound(
    u: list[Fraction], v: list[Fraction], rest_angle: Fraction, wide: Fraction, workers: int
) -> Fraction:
    """A lower bound on |<T>|, as `_second_number` of `for_ever_fence_named` does it.

    T(t) = s(t + w) s(t) d(t), with s = 1 / (rate of the angle of K) and d how fast the angle that P
    gives changes with J at K(t). d is taken from J -+ 10^-6: that misses at most
    10^-12 M / room^3 with M = rest_angle (Cauchy on the third rate), and the angle between the two
    images is within |sine|^3 of its sine. The average over n points of a function of period 1/2
    misses only the waves n, 2 n, ..., which are at most 2 M / room s^2 e^(-4 pi wide n) each.
    """
    from chemlean import cos, digits, pi, quantity, sqrt

    one = quantity("1")
    n, apart = 31, Fraction(1, 10**6)
    room = fence.BAND - spread(u, v, wide)[1] - apart
    off = apart**2 * rest_angle / room**3
    jobs = []
    with digits(60):
        for j in range(n):
            t = Fraction(j, 2 * n)
            turn = 4 * pi * t * one
            where = t * one + sum((c * _sin(i + 1, turn) for i, c in enumerate(u)), 0 * one)
            size = sum((c * cos(i * turn) for i, c in enumerate(v)), 0 * one)
            for x in (-apart, apart):
                out = sqrt(2 * fence.UNIT * (size + x))
                point = (out * cos(2 * pi * where), -out * _sin(1, 2 * pi * where))
                jobs.append(tuple(_bounds(q) for q in point))
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(_return_of, jobs))
    total = 0 * one
    with digits(60):
        w = share()

        def slow(t: object) -> object:
            turn = 4 * pi * t
            waves = sum((c * (i + 1) * cos((i + 1) * turn) for i, c in enumerate(u)), 0 * one)
            return 1 / (1 + 4 * pi * waves)

        for j in range(n):
            t = Fraction(j, 2 * n) * one
            a, b = (_quantity(Fraction(x), Fraction(y)) for x, y in _pairs(results[2 * j]))
            c, d = (_quantity(Fraction(x), Fraction(y)) for x, y in _pairs(results[2 * j + 1]))
            sine = (c * b - d * a) / sqrt((a * a + b * b) * (c * c + d * d))
            big = abs(sine).most  # type: ignore[attr-defined]
            sine = _quantity((sine.least + sine.most) / 2, (sine.most - sine.least) / 2 + big**3)  # type: ignore[attr-defined]
            bent = sine / (2 * pi) / (2 * apart)
            bent = _quantity((bent.least + bent.most) / 2, (bent.most - bent.least) / 2 + off)  # type: ignore[attr-defined]
            total += bent * slow(t) * slow(t + w)
    steep = 1 / (1 - spread(u, v, wide, rates=True)[0])
    mixed = _exp_up(-4 * _pi_bounds()[0] * wide) ** n
    average = abs(total / n).least  # type: ignore[attr-defined]
    return average - _up(2 * rest_angle / room * steep**2 * mixed / (1 - mixed))


def _sin(i: int, turn: object) -> object:
    from chemlean import sin

    return sin(i * turn)


def _pairs(flat: list[str]) -> list[tuple[str, str]]:
    return [(flat[0], flat[1]), (flat[2], flat[3])]


# --- The search: floats for the rates, the integrator for the misses. ---


def _float_misses(u: list[float], v: list[float], ts: list[float]) -> list[float]:
    import kam_b2_map as fl

    w = (5 + 5**0.5) / 10
    out = []
    for t in ts:

        def at(s: float) -> tuple[float, float]:
            angle = s + sum(c * math.sin(4 * math.pi * (i + 1) * s) for i, c in enumerate(u))
            size = sum(c * math.cos(4 * math.pi * i * s) for i, c in enumerate(v))
            r = math.sqrt(2 * float(fence.UNIT) * size)
            return r * math.cos(2 * math.pi * angle), -r * math.sin(2 * math.pi * angle)

        x, y = at(t)
        px, py = fl.back(x, y, steps=4000)
        kx, ky = at(t + w)
        out += [px.real - kx, py.real - ky]
    return out


def _column(job: tuple[list[float], list[float], list[float], int]) -> list[float]:
    u, v, ts, k = job
    h = 1e-6
    values = [*u, *v]
    up, down = list(values), list(values)
    up[k] += h
    down[k] -= h
    m = len(u)
    a = _float_misses(up[:m], up[m:], ts)
    b = _float_misses(down[:m], down[m:], ts)
    return [(x - y) / (2 * h) for x, y in zip(a, b, strict=True)]


def _least_squares(rows: list[list[float]], right: list[float]) -> list[float]:
    """By the normal equations and Gauss: a guess."""
    n = len(rows[0])
    a = [[sum(r[i] * r[j] for r in rows) for j in range(n)] for i in range(n)]
    b = [sum(r[i] * x for r, x in zip(rows, right, strict=True)) for i in range(n)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda k: abs(a[k][i]))
        a[i], a[pivot], b[i], b[pivot] = a[pivot], a[i], b[pivot], b[i]
        for k in range(i + 1, n):
            f = a[k][i] / a[i][i]
            a[k] = [x - f * y for x, y in zip(a[k], a[i], strict=True)]
            b[k] -= f * b[i]
    out = [0.0] * n
    for i in reversed(range(n)):
        out[i] = (b[i] - sum(a[i][j] * out[j] for j in range(i + 1, n))) / a[i][i]
    return out


def search(u: list[Fraction], v: list[Fraction], steps: int, workers: int) -> tuple[list, list]:
    """Newton's method with a fixed matrix of rates from floats; prints the largest miss."""
    m = len(u)
    n = 2 * m + 6
    ts = [Fraction(2 * j + 1, 4 * n) for j in range(n)]
    floats = [float(t) for t in ts]
    jobs = [([float(x) for x in u], [float(x) for x in v], floats, k) for k in range(2 * m + 1)]
    with ProcessPoolExecutor(workers) as pool:
        columns = list(pool.map(_column, jobs))
    rows = [list(r) for r in zip(*columns, strict=True)]
    for step in range(steps):
        got = samples(u, v, ts, workers)
        miss = []
        for g in got:
            miss += [
                Fraction(g["px"]) - Fraction(g["kx"]),
                Fraction(g["py"]) - Fraction(g["ky"]),
            ]
        largest = max(abs(x) for x in miss)
        width = max(Fraction(g[k]) for g in got for k in ("pxe", "pye"))
        print(
            f"  step {step}: largest miss {float(largest):.3e} (balls {float(width):.1e})",
            flush=True,
        )
        scale = float(largest) or 1.0
        change = _least_squares(rows, [float(x / Fraction(scale)) for x in miss])
        values = [*u, *v]
        values = [x - Fraction(c * scale) for x, c in zip(values, change, strict=True)]
        u, v = values[:m], values[m:]
        CURVE.write_text(json.dumps({"u": [str(x) for x in u], "v": [str(x) for x in v]}, indent=0))
    return u, v


WIDE = Fraction(38, 1000)  # The strip on which K stays in the region where P is bounded.
GAMMA = Fraction(1, 4)


def kam(points: int, workers: int) -> None:
    """Bound everything for the curve that is kept, and put it into the inequality of the theorem."""
    from chemlean import use

    rest = json.loads((fence.DATA / "kam_b2_rest.json").read_text())
    rest_angle, rest_size = Fraction(rest["rest_angle"]), Fraction(rest["rest_size"])
    kept = json.loads(CURVE.read_text())
    u, v = [Fraction(x) for x in kept["u"]], [Fraction(x) for x in kept["v"]]
    waves_wide, sizes_wide = spread(u, v, WIDE)
    if not (WIDE + waves_wide <= fence.FAR and sizes_wide <= fence.BAND):
        raise ValueError("K leaves the region where P is bounded")
    begun = time.time()
    ts = [Fraction(j, 2 * points) for j in range(points)]
    got = samples(u, v, ts, workers)
    angles, sizes = zip(*(errors_at(g) for g in got), strict=True)
    largest = max(max(abs(q).most for q in angles), max(abs(q).most for q in sizes))  # type: ignore[attr-defined]
    print(
        f"  {points} samples in {time.time() - begun:.0f} s; largest |E| there {float(largest):.2e}"
    )
    most_angle = rest_angle + 2 * waves_wide
    most_size = rest_size + 2 * sizes_wide
    miss = max(
        sampled_bound(list(angles), fence.STRIP, WIDE, most_angle),
        sampled_bound(list(sizes), fence.STRIP, WIDE, most_size),
    )
    print(f"  the miss on the strip is at most {float(miss):.3e}", flush=True)
    twist = twist_bound(u, v, rest_angle, WIDE, workers)
    print(f"  the average twist is at least {float(twist):.5f} in size", flush=True)
    waves, sizes_ = spread(u, v, fence.STRIP)
    steep, steeper = spread(u, v, fence.STRIP, rates=True)
    theorem = use("for_ever_fence_kam")
    numbers = theorem.KamNumbers(
        rest_angle=rest_angle,
        rest_size=rest_size,
        far=fence.FAR,
        band=fence.BAND,
        strip=fence.STRIP,
        waves=waves,
        sizes=sizes_,
        steep=steep,
        steeper=steeper,
        twist=twist,
        gamma=GAMMA,
        miss=miss,
    )
    answer = theorem.what_the_kam_theorem_asks(numbers)
    out = {k: str(getattr(numbers, k)) for k in numbers.__dataclass_fields__}
    out.update({f"answer_{k}": str(getattr(answer, k)) for k in answer.__dataclass_fields__})
    (fence.DATA / "kam_b2_answer.json").write_text(json.dumps(out, indent=1) + "\n")
    for k in numbers.__dataclass_fields__:
        print(f"  {k} = {float(getattr(numbers, k)):.6g}")
    print(f"K is {float(answer.dist):.4f} from the edge of the region (has to be above 0)")
    print(f"this has to be below 1: {float(answer.asked):.4g}")
    print(f"the largest miss that would do: {float(answer.allowed):.4g}")
    print(f"a true curve would be within {float(answer.near):.3g} of K")


def main() -> None:
    """Search, or bound the miss of the curve that is kept."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--search", type=int, default=0, help="Newton steps")
    parser.add_argument("--waves", type=int, default=20)
    parser.add_argument("--workers", type=int, default=60)
    parser.add_argument("--start", help="a JSON file with float waves u and v to start from")
    parser.add_argument("--kam", type=int, default=0, help="samples of the miss (odd), then all")
    asked = parser.parse_args()
    if asked.kam:
        kam(asked.kam, asked.workers)
        return
    if asked.search:
        if asked.start:
            begun = json.loads(Path(asked.start).read_text())
            u = [Fraction(x) for x in begun["u"]]
            v = [Fraction(x) for x in begun["v"]]
        else:
            kept = json.loads(CURVE.read_text())
            u, v = [Fraction(x) for x in kept["u"]], [Fraction(x) for x in kept["v"]]
        u = (u + [Fraction(0)] * asked.waves)[: asked.waves]
        v = (v + [Fraction(0)] * (asked.waves + 1))[: asked.waves + 1]
        begun_at = time.time()
        search(u, v, asked.search, asked.workers)
        print(f"  {time.time() - begun_at:.0f} s")


if __name__ == "__main__":
    main()
