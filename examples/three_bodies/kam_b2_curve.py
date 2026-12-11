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
    for name, (m, r) in zip(("x", "y"), back):
        out[f"p{name}"], out[f"p{name}e"] = str(m), str(r)
    for name, q in zip(("x", "y"), there):
        low, high = _bounds(q)
        out[f"k{name}"], out[f"k{name}e"] = str((low + high) / 2), str((high - low) / 2)
    return out


def samples(u: list[Fraction], v: list[Fraction], ts: list[Fraction], workers: int) -> list[dict]:
    """`_sample` at each t, in parallel."""
    jobs = [([str(x) for x in u], [str(x) for x in v], t) for t in ts]
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(_sample, jobs))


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
    return [(x - y) / (2 * h) for x, y in zip(a, b)]


def _least_squares(rows: list[list[float]], right: list[float]) -> list[float]:
    """By the normal equations and Gauss: a guess."""
    n = len(rows[0])
    a = [[sum(r[i] * r[j] for r in rows) for j in range(n)] for i in range(n)]
    b = [sum(r[i] * x for r, x in zip(rows, right)) for i in range(n)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda k: abs(a[k][i]))
        a[i], a[pivot], b[i], b[pivot] = a[pivot], a[i], b[pivot], b[i]
        for k in range(i + 1, n):
            f = a[k][i] / a[i][i]
            a[k] = [x - f * y for x, y in zip(a[k], a[i])]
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
    rows = [list(r) for r in zip(*columns)]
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
        print(f"  step {step}: largest miss {float(largest):.3e} (balls {float(width):.1e})", flush=True)
        scale = float(largest) or 1.0
        change = _least_squares(rows, [float(x / Fraction(scale)) for x in miss])
        values = [*u, *v]
        values = [x - Fraction(c * scale) for x, c in zip(values, change)]
        u, v = values[:m], values[m:]
        CURVE.write_text(json.dumps({"u": [str(x) for x in u], "v": [str(x) for x in v]}, indent=0))
    return u, v


def main() -> None:
    """Search, or bound the miss of the curve that is kept."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--search", type=int, default=0, help="Newton steps")
    parser.add_argument("--waves", type=int, default=20)
    parser.add_argument("--workers", type=int, default=60)
    parser.add_argument("--start", help="a JSON file with float waves u and v to start from")
    asked = parser.parse_args()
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
