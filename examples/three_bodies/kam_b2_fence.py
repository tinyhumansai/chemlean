"""Put the Taylor models of `kam_b2_taylor` together into the bounds the KAM theorem asks of B2.

This is the second half of note 9's missing step. `kam_b2_taylor` follows every start of a complex
disc; this file says which discs, why they hold the whole region of the theorem, and what bound on
P each gives there. Then it puts the bounds into `what_the_kam_theorem_asks`.

**The region.** As in `for_ever_fence_kam`, the coordinates are an angle theta in turns and a
size J,
with x - i Y = sqrt(2 unit J) e^(2 pi i theta). The theorem needs P for all theta with
|Im theta| <= FAR and all complex J with |J - 1| <= BAND. P(-z) = -P(z), as gravity does not know up
from down, and -z is theta + 1/2. So half a turn of theta is enough.

**The covering (`cover`).** Disc j has its centre at the real point theta_j = (j + 1/2) / (2 n),
J = 1, and radius r in x and in Y. For a point with |Re theta - theta_j| <= 1/(4 n),
|Im theta| <= FAR, |J - 1| <= BAND:

    |x - x_j| <= R0 (|sqrt J - 1| |cos 2 pi theta| + |cos 2 pi theta - cos 2 pi theta_j|)
              <= R0 (BAND / (1 + sqrt(1 - BAND)) + 2 pi sqrt(1/(16 n^2) + FAR^2)) cosh(2 pi FAR),

with R0 = sqrt(2 unit), and the same for Y with sin. For |cos(a + i b)| and |sin(a + i b)| are at
most
cosh b, the rate of cos is sin, and Re sqrt J >= sqrt(1 - BAND) when |J - 1| <= BAND. This rests on
nothing but these inequalities: no Lipschitz bound of P and no sampling. `needed_radius` computes it
with chemlean's bounds on cos, exp, and sqrt, and adds how far the rational centres are from the
true ones.

**The bound in each disc (`cells`).** A disc's model holds far more than the region. So the region's
part of it is cut into cells: theta in small rectangles, and s = sqrt(J) in 9 squares round 1. Each
cell lies in a small polydisc round a complex point xi_c (by the same inequalities), and there

    |p(xi) - p(xi_c)| <= sum_k |c_k| ((|xi_c| + rho)^k - |xi_c|^k),

term by term, as every power of (xi_c + d) is at most that. Then |c_a| <= |u - i v| / |a| with
|a| = R0 |s| e^(-2 pi Im theta), and the same for b with e^(+2 pi Im theta); and
|J' - J| = |growth| / (2 unit). As in `_rest` of `for_ever_fence_named`, the angle of P is then off
the plain turn by at most (L(s_a) + L(s_b)) / (4 pi), with L(s) = s + s^2 / (2 (1 - s)), which
is at least -ln(1 - s).

Run it from the root of the repository; `--help` lists what it can do. Results are written under
`examples/three_bodies/data/`.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import kam_b2_taylor as tm

DATA = Path(__file__).resolve().parent / "data"

# --- 1. B2, and the region of the theorem. ---

K = Fraction(1, 20)
_NEAREST = Fraction(242, 100)
_HIGH = _NEAREST * Fraction(1, 2) / Fraction(22, 10)
ENERGY = _NEAREST**2 - (2 + 16 * K) * _NEAREST + 4 * K / (1 + K) * _HIGH**2
SCALE = Fraction("3.413474485143941")  # Makes the linear part at the middle nearly a plain turn.
UNIT = Fraction("0.0158260258953528")  # J = 1 stands for (x^2 + Y^2) / 2 = UNIT: B2's curve.
FAR = Fraction(1, 20)
BAND = Fraction(3, 20)
STRIP = Fraction(1, 125)

DISC_SETTING = tm.Setting(ENERGY, SCALE, order=24, share=Fraction(1, 5))


def _bounds(q: object) -> tuple[Fraction, Fraction]:
    return q.least, q.most  # type: ignore[attr-defined]


def _upper_root(x: Fraction) -> Fraction:
    """A fraction at least sqrt(x)."""
    n = 2**200
    return Fraction(isqrt(math.ceil(x * n * n)) + 1, n)


def _lower_root(x: Fraction) -> Fraction:
    """A fraction at most sqrt(x)."""
    n = 2**200
    return Fraction(isqrt(math.floor(x * n * n)), n)


class Numbers:
    """Bounds, from chemlean, on the constants that the covering uses."""

    def __init__(self) -> None:
        """R0, 2 pi, and cosh(2 pi FAR), each as (least, most)."""
        from chemlean import digits, exp, pi, quantity, sqrt

        one = quantity("1")
        with digits(60):
            self.r0 = _bounds(sqrt(2 * UNIT * one))
            self.two_pi = _bounds(2 * pi * one)
            grow = exp(2 * pi * FAR * one)
            self.grow = _bounds(grow)  # e^(2 pi FAR)
            self.cosh = _bounds((grow + 1 / grow) / 2)


def centres(n: int) -> list[tuple[tuple[Fraction, Fraction], Fraction]]:
    """The rational centres of the n discs, and how far each may be from the true point."""
    from chemlean import cos, digits, pi, quantity, sin, sqrt

    one = quantity("1")
    out = []
    with digits(60):
        r0 = sqrt(2 * UNIT * one)
        for j in range(n):
            angle = 2 * pi * Fraction(2 * j + 1, 4 * n)
            x, y = r0 * cos(angle), -r0 * sin(angle)
            points, off = [], Fraction(0)
            for q in (x, y):
                low, high = _bounds(q)
                middle = Fraction(math.floor((low + high) / 2 * 2**80), 2**80)
                points.append(middle)
                off = max(off, high - middle, middle - low)
            out.append(((points[0], points[1]), off))
    return out


def needed_radius(n: int) -> Fraction:
    """A radius for which the n discs hold the whole region (see the module's docstring)."""
    c = Numbers()
    root = _lower_root(1 - BAND)
    inner = BAND / (1 + root)
    along = c.two_pi[1] * _upper_root(Fraction(1, 16 * n * n) + FAR**2)
    off = max(o for _, o in centres(n))
    return c.r0[1] * (inner + along) * c.cosh[1] + off


# --- 2. One disc, run in its own process. ---


def _model_json(m: tm.Model) -> dict[str, object]:
    return {"c": [str(x) for x in m.c], "e": str(m.e), "degree": m.s.degree, "eta": m.s.eta_degree}


def _model_from(d: dict[str, object]) -> tm.Model:
    s = tm.shape(int(d["degree"]), int(d["eta"]))  # type: ignore[arg-type]
    return tm.Model(s, tuple(int(x) for x in d["c"]), int(d["e"]))  # type: ignore[union-attr]


def run_disc(job: tuple[int, int, Fraction, int, int]) -> dict[str, object]:
    """Follow disc j of n with this radius and degree, and keep its models."""
    j, n, radius, degree, eta = job
    begun = time.time()
    centre, _ = centres(n)[j]
    until = tm.return_time(centre, DISC_SETTING)
    result = tm.disc(centre, radius, DISC_SETTING, degree, eta, until, tm.rotation())
    return {
        "j": j,
        "n": n,
        "bits": tm.BITS,
        "centre": [str(x) for x in centre],
        "radius": str(radius),
        "u": _model_json(result.u),
        "v": _model_json(result.v),
        "growth": _model_json(result.growth),
        "turn": str(Fraction(result.turn, tm.ONE)),
        "size": str(Fraction(result.size, tm.ONE)),
        "first": str(Fraction(result.first, tm.ONE)),
        "second": str(Fraction(result.second, tm.ONE)),
        "steps": result.steps,
        "seconds": round(time.time() - begun, 1),
    }


# --- 3. The region's part of a disc, cell by cell. ---


def _ball(q: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    """(middle, radius) of (least, most)."""
    return (q[0] + q[1]) / 2, (q[1] - q[0]) / 2


def _modulus_up(re: Fraction, im: Fraction) -> Fraction:
    return _upper_root(re * re + im * im)


def _spread_in_cell(
    m: tm.Model,
    xi: tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]],
    near: tuple[Fraction, Fraction],
    rho: Fraction,
) -> tuple[Fraction, Fraction, Fraction]:
    """p at the complex point xi_c, and a bound on |p(xi_c + d) - p(xi_c)| for |d_i| <= rho.

    The first and second rates at xi_c are summed exactly, and the terms of the third order and
    beyond are bounded by
    sum_k |c_k| sum_{a + b >= 3} C(i, a) C(j, b) |xi_c|^(k - (a, b)) rho^(a+b),
    with `near` at least |xi_c|. Returns the real and imaginary part of p(xi_c), and that bound
    (with the rest of m added).
    """
    degree = m.s.degree
    powers = []
    for re, im in xi:
        row = [(Fraction(1), Fraction(0))]
        for _ in range(degree):
            x, y = row[-1]
            row.append((x * re - y * im, x * im + y * re))
        powers.append(row)

    def power(which: int, n: int) -> tuple[Fraction, Fraction]:
        return powers[which][n] if n >= 0 else (Fraction(0), Fraction(0))

    # value, d1, d2, d11 / 2, d12, d22 / 2, each a complex sum.
    sums = [[Fraction(0), Fraction(0)] for _ in range(6)]
    tail = Fraction(0)
    for c, (i, j, k) in zip(m.c, m.s.powers, strict=True):
        if k or not c:
            continue
        for slot, (da, db, weight) in enumerate(
            (
                (0, 0, 1),
                (1, 0, i),
                (0, 1, j),
                (2, 0, i * (i - 1) // 2),
                (1, 1, i * j),
                (0, 2, j * (j - 1) // 2),
            )
        ):
            if weight == 0:
                continue
            x, y = power(0, i - da)
            p, q = power(1, j - db)
            sums[slot][0] += c * weight * (x * p - y * q)
            sums[slot][1] += c * weight * (x * q + y * p)
        if i + j >= 3:
            full = (near[0] + rho) ** i * (near[1] + rho) ** j
            low = sum(
                math.comb(i, a)
                * math.comb(j, b)
                * near[0] ** (i - a)
                * near[1] ** (j - b)
                * rho ** (a + b)
                for a in range(min(i, 2) + 1)
                for b in range(min(j, 2 - a) + 1)
            )
            tail += abs(c) * (full - low)
    size = [_modulus_up(re / tm.ONE, im / tm.ONE) for re, im in sums]
    spread = (size[1] + size[2]) * rho + (size[3] + size[4] + size[5]) * rho**2
    return sums[0][0] / tm.ONE, sums[0][1] / tm.ONE, spread + (tail + m.e) / tm.ONE


def cells(
    record: dict[str, object], numbers: Numbers, splits: tuple[int, int, int] = (4, 10, 3)
) -> dict[str, Fraction]:
    """The largest s_a, s_b, and |J' - J| over the region's part of this disc, cell by cell."""
    from chemlean import cos, digits, exp, pi, quantity, sin

    one = quantity("1")
    j, n = int(record["j"]), int(record["n"])  # type: ignore[call-overload]
    radius = Fraction(record["radius"])  # type: ignore[arg-type]
    centre = tuple(Fraction(x) for x in record["centre"])  # type: ignore[union-attr]
    u, v, growth = (_model_from(record[k]) for k in ("u", "v", "growth"))  # type: ignore[arg-type]
    r0_low, r0_high = numbers.r0
    two_pi = numbers.two_pi[1]
    wide = 1 / Fraction(2 * n)  # The width in theta of one disc.
    left = Fraction(2 * j + 1, 4 * n) - wide / 2
    along, across, squares = splits
    side = BAND / (1 + _lower_root(1 - BAND)) / squares  # Half the side of each square of s.
    half = squares // 2
    worst = {"a": Fraction(0), "b": Fraction(0), "size": Fraction(0)}
    with digits(50):
        for p in range(along):
            real = left + wide * Fraction(2 * p + 1, 2 * along)
            c_, s_ = (
                _ball(_bounds(cos(2 * pi * real * one))),
                _ball(_bounds(sin(2 * pi * real * one))),
            )
            for q in range(across):
                low = -FAR + 2 * FAR * Fraction(q, across)
                high = low + 2 * FAR / across
                imag = (low + high) / 2
                e = exp(2 * pi * imag * one)
                ch, sh = _ball(_bounds((e + 1 / e) / 2)), _ball(_bounds((e - 1 / e) / 2))
                top = max(abs(low), abs(high))
                cosh_top = _bounds((exp(2 * pi * top * one) + exp(-2 * pi * top * one)) / 2)[1]
                fall = _bounds(exp(-2 * pi * high * one))[0]  # |a| has e^(-2 pi Im theta).
                rise = _bounds(exp(2 * pi * low * one))[0]  # |b| has e^(+2 pi Im theta).
                reach = _upper_root((wide / (2 * along)) ** 2 + ((high - low) / 2) ** 2)
                # cos(2 pi theta_c) = C ch - i S sh, sin(2 pi theta_c) = S ch + i C sh.
                cos_c = (c_[0] * ch[0], -s_[0] * sh[0])
                sin_c = (s_[0] * ch[0], c_[0] * sh[0])
                error = 4 * (c_[1] + s_[1] + ch[1] + sh[1])  # all four are at most 2 in size
                for a in range(-half, half + 1):
                    for b in range(-half, half + 1):
                        s_re, s_im = 1 + 2 * side * a, 2 * side * b
                        s_size = _modulus_up(s_re, s_im)
                        r0_mid = (r0_low + r0_high) / 2
                        x_c = (
                            r0_mid * (s_re * cos_c[0] - s_im * cos_c[1]),
                            r0_mid * (s_re * cos_c[1] + s_im * cos_c[0]),
                        )
                        y_c = (
                            -r0_mid * (s_re * sin_c[0] - s_im * sin_c[1]),
                            -r0_mid * (s_re * sin_c[1] + s_im * sin_c[0]),
                        )
                        # Rounding of the centre, and of R0 and the waves.
                        slack = r0_high * s_size * error + (r0_high - r0_low) * s_size * 2
                        diagonal = _upper_root(2) * side
                        rho = r0_high * (diagonal * cosh_top + s_size * two_pi * reach * cosh_top)
                        rho = (rho + slack) / radius
                        xi = []
                        near = []
                        for (re, im), mid in ((x_c, centre[0]), (y_c, centre[1])):
                            re_xi = Fraction(math.floor((re - mid) / radius * 2**60), 2**60)
                            im_xi = Fraction(math.floor(im / radius * 2**60), 2**60)
                            rho_more = Fraction(2, 2**60)
                            xi.append((re_xi, im_xi))
                            near.append(_modulus_up(re_xi, im_xi))
                        rho += rho_more
                        if max(near) + rho > 1:
                            raise ValueError("a cell is not inside its disc")
                        at = (xi[0], xi[1])
                        close = (near[0], near[1])
                        ur, ui, more_u = _spread_in_cell(u, at, close, rho)
                        vr, vi, more_v = _spread_in_cell(v, at, close, rho)
                        gr, gi, more_g = _spread_in_cell(growth, at, close, rho)
                        more = more_u + more_v
                        s_low = s_re - _upper_root(2) * side
                        size_a = r0_low * s_low * fall
                        size_b = r0_low * s_low * rise
                        # u - i v and u + i v at the centre.
                        minus = _modulus_up(ur + vi, ui - vr)
                        plus = _modulus_up(ur - vi, ui + vr)
                        worst["a"] = max(worst["a"], (minus + more) / size_a)
                        worst["b"] = max(worst["b"], (plus + more) / size_b)
                        g = _modulus_up(gr, gi) + more_g
                        worst["size"] = max(worst["size"], g / (2 * UNIT))
    return worst


def _rounded_up(x: Fraction) -> Fraction:
    """A short fraction at least x: the exact bounds have numerators of thousands of digits."""
    return Fraction(math.ceil(x * 2**64), 2**64)


def _ln_bound(s: Fraction) -> Fraction:
    """s + s^2 / (2 (1 - s)), which is at least -ln(1 - s) for 0 <= s < 1."""
    if not 0 <= s < 1:
        raise ValueError("P is too far from the plain turn for these bounds")
    return s + s * s / (2 * (1 - s))


def rest_from(worst: dict[str, Fraction], numbers: Numbers) -> tuple[Fraction, Fraction]:
    """rest_angle and rest_size of `KamNumbers`, from the largest s_a, s_b, and |J' - J|."""
    angle = (_ln_bound(worst["a"]) + _ln_bound(worst["b"])) / (2 * numbers.two_pi[0])
    return _rounded_up(angle), _rounded_up(worst["size"])


def main() -> None:
    """Run the discs, or read them, and print the bounds."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--discs", type=int, default=20, help="discs over half a turn")
    parser.add_argument("--degree", type=int, default=14)
    parser.add_argument("--eta", type=int, default=4)
    parser.add_argument("--workers", type=int, default=20)
    parser.add_argument("--run", action="store_true", help="run the discs (minutes each)")
    parser.add_argument("--only", type=int, nargs="*", help="run only these discs")
    parser.add_argument(
        "--cells", type=int, nargs=3, default=[8, 20, 5], help="cells in Re theta, Im theta, sqrt J"
    )
    asked = parser.parse_args()
    n = asked.discs
    radius = needed_radius(n)
    radius = Fraction(math.ceil(radius * 10**6), 10**6)
    print(f"{n} discs over half a turn need radius {float(radius):.6f}", flush=True)
    path = DATA / f"kam_b2_discs_{n}_{asked.degree}_{asked.eta}.jsonl"
    if asked.run:
        jobs = [(j, n, radius, asked.degree, asked.eta) for j in (asked.only or range(n))]
        with ProcessPoolExecutor(asked.workers) as pool, path.open("a") as out:
            for record in pool.map(run_disc, jobs):
                out.write(json.dumps(record) + "\n")
                out.flush()
                print(f"  disc {record['j']}: {record['seconds']} s", flush=True)
    numbers = Numbers()
    records = {}
    for line in path.read_text().splitlines():
        record = json.loads(line)
        records[record["j"]] = record
    worst = {"a": Fraction(0), "b": Fraction(0), "size": Fraction(0)}
    first = second = Fraction(0)
    splits = tuple(asked.cells)
    with ProcessPoolExecutor(asked.workers) as pool:
        found = dict(
            zip(
                sorted(records),
                pool.map(
                    cells,
                    [records[j] for j in sorted(records)],
                    [numbers] * len(records),
                    [splits] * len(records),
                ),
                strict=True,
            )
        )
    for j in sorted(records):
        one = found[j]
        print(
            f"  disc {j}: s_a {float(one['a']):.4f}, s_b {float(one['b']):.4f},"
            f" |J' - J| {float(one['size']):.4f}, DP {float(Fraction(records[j]['first'])):.3f},"
            f" D2P {float(Fraction(records[j]['second'])):.2f}",
            flush=True,
        )
        worst = {k: max(worst[k], _rounded_up(one[k])) for k in worst}
        first = max(first, _rounded_up(Fraction(records[j]["first"])))
        second = max(second, _rounded_up(Fraction(records[j]["second"])))
    if len(records) < n:
        print(f"only {len(records)} of {n} discs are done")
        return
    angle, size = rest_from(worst, numbers)
    print(f"rest_angle <= {float(angle):.5f}, rest_size <= {float(size):.5f}")
    print(f"DP <= {float(first):.3f} and D2P <= {float(second):.2f} entry by entry (quarter discs)")
    (DATA / "kam_b2_rest.json").write_text(
        json.dumps(
            {
                "discs": n,
                "degree": asked.degree,
                "eta": asked.eta,
                "radius": str(radius),
                "cells": list(splits),
                "s_a": str(worst["a"]),
                "s_b": str(worst["b"]),
                "rest_angle": str(angle),
                "rest_size": str(size),
                "first": str(first),
                "second": str(second),
            },
            indent=1,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
