"""Measure, with floats, what a KAM fence around start B2 would need, and where the bounds stop.

Nothing here is a proof. It gives the numbers of note 9:

- `--rotation`: the share of a turn that the return map turns by, for starts at a few sizes.
- `--curve`: a curve that the map takes nearly to itself, turned by w = (5 + sqrt(5)) / 10, found
  by Newton's method on its Fourier waves. Floats stop it near 10^-12.
- `--rest`: how far the map is from the plain turn by w, over complex points near that curve, and
  the twist. These are the guesses in `_MEASURED_FOR_B2` of `for_ever_fence_kam`.
- `--square`: how far the map is from its linear part on complex discs round a point of the curve.
- `--tube`: how far out `bound_around_the_middle` of `for_ever_fence_named` gets, with exact
  numbers. This checks that program first, which takes about 10 minutes.

Run it from the root of the repository:

    uv run python examples/three_bodies/kam_b2_map.py --rotation --curve --rest --square --tube

The map is that of `for_ever_fence_named`: the motion is watched each time that the two are nearest,
by the angle of the pair as a clock, with x = (y / W) S and Y = W y' / S, where y is the height of
the third over the gap and W = l^2 / (2 G m r). Floats follow it with 2000 steps of Runge and Kutta
for each turn, and complex numbers are allowed.
"""

import argparse
import cmath
import math
import sys
from fractions import Fraction
from pathlib import Path

_K = 1 / 20  # M / (2 m)
_WEIGHT = 4 * _K / (1 + _K)
_NEAREST, _SPIN = 2.42, 2.2
_SCALE = 3.413474485143941  # Makes the linear part at the middle a plain turn, at B2's energy.
_SHARE = (5 + 5**0.5) / 10
_STEPS = 2000


def energy(push):
    """H, and W y' at the start, for the third moving at `push` from the middle."""
    high = _NEAREST * push / _SPIN
    return _NEAREST**2 - (2 + 16 * _K) * _NEAREST + _WEIGHT * high**2, high


_ENERGY, _START = energy(0.5)


def _rates(s):
    w, dw, y, dy = s
    q = (0.25 + y * y) ** -1.5
    return (dw, 1 + _K * q - w, dy, -y + y * (1 - q) / w)


def _rk4(s, h):
    k1 = _rates(s)
    k2 = _rates([a + h / 2 * b for a, b in zip(s, k1, strict=True)])
    k3 = _rates([a + h / 2 * b for a, b in zip(s, k2, strict=True)])
    k4 = _rates([a + h * b for a, b in zip(s, k3, strict=True)])
    parts = zip(s, k1, k2, k3, k4, strict=True)
    return [a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in parts]


def _first_state(x, y):
    """W, W', y, y' where W' = 0, from x and Y, at B2's energy."""
    high, speed, w = x / _SCALE, y * _SCALE, 2.42 + 0j
    for _ in range(60):
        inner = 0.25 + (high * w) ** 2
        s = inner**-0.5
        f = w * w - 2 * w - 8 * _K * w * s + _WEIGHT * speed**2 - _ENERGY
        w -= f / (2 * w - 2 - 8 * _K * (s - w * high**2 * w * inner**-1.5))
    return [w, 0j, high * w, speed / w]


def back(x, y, steps=_STEPS):
    """The return map, for real or complex x and Y."""
    s, h = _first_state(x, y), 2 * math.pi / steps
    for _ in range(steps):
        s = _rk4(s, h)
    for _ in range(6):  # To W' = 0, by Newton's method.
        late = -s[1] / _rates(s)[1]
        for _ in range(4):
            s = _rk4(s, late / 4)
    w, _, y_, dy = s
    return y_ / w * _SCALE, w * dy / _SCALE


def rotation(r, n=200):
    """The share of a turn per return, on average over n returns, from (r, 0)."""
    p, total = (r + 0j, 0j), 0.0
    for _ in range(n):
        q = back(*p)
        before, after = cmath.phase(p[0] - 1j * p[1]), cmath.phase(q[0] - 1j * q[1])
        total += ((after - before) / (2 * math.pi)) % 1
        p = q
    return total / n


def _solve(rows, right):
    """Least squares, by the normal equations and Gauss: enough for a guess."""
    n = len(rows[0])
    a = [[sum(r[i] * r[j] for r in rows) for j in range(n)] for i in range(n)]
    b = [sum(r[i] * v for r, v in zip(rows, right, strict=True)) for i in range(n)]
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


class Curve:
    """Angle t + sum u_i sin(4 pi i t), and J = sum v_i cos(4 pi i t), with J = 1 at radius r0."""

    def __init__(self, waves, r0=0.182):
        """A circle of radius r0, with room for this many waves in each part."""
        self.m, self.unit = waves, r0 * r0 / 2
        self.u, self.v = [0.0] * waves, [1.0] + [0.0] * waves

    def at(self, t, u=None, v=None):
        """The angle and J of K(t), with these waves or the curve's own."""
        u, v = u or self.u, v or self.v
        angle = t + sum(c * cmath.sin(4 * math.pi * (i + 1) * t) for i, c in enumerate(u))
        return angle, sum(c * cmath.cos(4 * math.pi * i * t) for i, c in enumerate(v))

    def place(self, angle, size):
        """x and Y, from the angle and J."""
        out = cmath.sqrt(2 * self.unit * size)
        return out * cmath.cos(2 * math.pi * angle), -out * cmath.sin(2 * math.pi * angle)

    def polar(self, x, y):
        """The angle and J of a point; for complex points too, by x - i Y and x + i Y."""
        a, b = x - 1j * y, x + 1j * y
        return (cmath.log(a) - cmath.log(b)) / (4j * math.pi), a * b / (2 * self.unit)

    def misses(self, u, v):
        """P(K(t)) - K(t + w) at the points of a half turn, in the angle and in J."""
        out, n = [], 2 * self.m + 6
        for j in range(n):
            t = (j + 0.5) / (2 * n)
            angle, size = self.polar(*back(*self.place(*self.at(t, u, v))))
            want, wanted = self.at(t + _SHARE, u, v)
            d = (angle - want).real
            out += [d - round(d), (size - wanted).real]
        return out

    def find(self):
        """Newton's method on the waves; J = 1 is then moved to the mean size of the curve."""
        for _ in range(6):
            values = [*self.u, *self.v]
            miss = self.misses(self.u, self.v)
            print(f"  largest miss {max(map(abs, miss)):.2e}", flush=True)
            if max(map(abs, miss)) < 1e-11:
                break
            columns = []
            for k in range(len(values)):
                moved = list(values)
                moved[k] += 1e-7
                there = self.misses(moved[: self.m], moved[self.m :])
                columns.append([(a - b) / 1e-7 for a, b in zip(there, miss, strict=True)])
            rows = [list(r) for r in zip(*columns, strict=True)]
            step = _solve(rows, miss)
            values = [a - b for a, b in zip(values, step, strict=True)]
            self.u, self.v = values[: self.m], values[self.m :]
        self.unit *= self.v[0]
        self.v = [c / self.v[0] for c in self.v]

    def spread(self, rho):
        """How far K is from (t, 1) on a strip of width rho, and its rates: as in `KamNumbers`."""
        grow = [math.exp(4 * math.pi * i * rho) for i in range(self.m + 1)]
        waves = sum(abs(c) * grow[i + 1] for i, c in enumerate(self.u))
        sizes = sum(abs(c) * grow[i] for i, c in enumerate(self.v) if i)
        steep = sum(abs(c) * 4 * math.pi * (i + 1) * grow[i + 1] for i, c in enumerate(self.u))
        steeper = sum(abs(c) * 4 * math.pi * i * grow[i] for i, c in enumerate(self.v))
        return waves, sizes, steep, steeper

    def twist(self, n=40, h=1e-5):
        """The average of T = (d angle' / d J) / (K'(t) K'(t + w)) along the curve."""

        def rate(t):
            parts = enumerate(self.u)
            return 1 + sum(
                c * 4 * math.pi * (i + 1) * math.cos(4 * math.pi * (i + 1) * t) for i, c in parts
            )

        total = 0.0
        for j in range(n):
            t = j / (2 * n)
            angle, size = self.at(t)
            a = self.polar(*back(*self.place(angle.real, size.real - h)))[0]
            b = self.polar(*back(*self.place(angle.real, size.real + h)))[0]
            total += (b - a).real / (2 * h) / (rate(t) * rate(t + _SHARE))
        return total / n

    def rest(self, far, band):
        """The largest distance of P from the plain turn by w, on the edge of the region.

        A function with no poles there is largest on that edge: Im angle = +-far, |J - 1| = band.
        """
        angle = size = 0.0
        for i in range(40):
            for sign in (1, -1):
                t = i / 80 + sign * 1j * far
                for k in range(16):
                    j = 1 + band * cmath.exp(2j * math.pi * k / 16)
                    a, b = self.polar(*back(*self.place(t, j), steps=1000))
                    d = a - t - _SHARE
                    d -= round(2 * d.real) / 2  # P and the turn are known up to half a turn.
                    angle, size = max(angle, abs(d)), max(size, abs(b - j))
        return angle, size


def _square():
    """|P(z0 + d) - P(z0) - DP d| / |d|^2 on complex discs of radius eps round z0 = (0.182, 0)."""
    z0, h = (0.182 + 0j, 0j), 1e-6
    p0 = back(*z0, steps=3000)
    cols = []
    for d in ((h, 0), (0, h)):
        p = back(z0[0] + d[0], z0[1] + d[1], steps=3000)
        cols.append(((p[0] - p0[0]) / h, (p[1] - p0[1]) / h))
    for eps in (0.001, 0.01, 0.03, 0.06):
        worst = 0.0
        for k in range(16):
            turn = cmath.exp(2j * math.pi * k / 16)
            for c in ((1, 0), (0, 1), (1, 1j), (1j, 1)):
                dx, dy = eps * turn * c[0], eps * turn * c[1]
                p = back(z0[0] + dx, z0[1] + dy, steps=3000)
                line = (
                    p0[0] + cols[0][0] * dx + cols[1][0] * dy,
                    p0[1] + cols[0][1] * dx + cols[1][1] * dy,
                )
                worst = max(worst, abs(p[0] - line[0]), abs(p[1] - line[1]))
        print(f"  eps {eps}: off its linear part by {worst:.2e}, or {worst / eps**2:.2f} eps^2")


def _tube():
    """How far `bound_around_the_middle` gets, at the energy of `for_ever_fence_named`."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
    from chemlean import ChemError, use

    named = use("for_ever_fence_named")
    unit = Fraction("0.000579825293100344")  # J = 1 there stands for (x^2 + y^2) / 2 = unit.
    for j in (1, 2, 3, 4):
        size = Fraction(math.isqrt(int(2 * unit * j * 10**36)) + 1, 10**18)
        try:
            rest = named.bound_around_the_middle(size)
            print(
                f"  J = {j}: P is off the plain turn by {float(rest / size):.3f} times the size, at most"
            )
        except ChemError as error:  # The bound stops here.
            print(f"  J = {j}: no bound ({error})")


def main():
    """Print what the options ask for."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for name in ("rotation", "curve", "rest", "square", "tube"):
        parser.add_argument(f"--{name}", action="store_true")
    asked = parser.parse_args()
    print(f"H = {_ENERGY:.10f}; the start is at radius {_START / _SCALE:.5f}")
    if asked.rotation:
        for r in (0.05, 0.1, 0.15, 0.163, 0.18, 0.2, 0.25):
            print(f"  from radius {r}: {rotation(r):.5f} of a turn each return")
    if asked.curve or asked.rest:
        curve = Curve(12)
        curve.find()
        print("  u:", " ".join(f"{c:.1e}" for c in curve.u))
        print("  v:", " ".join(f"{c:.1e}" for c in curve.v))
        print(f"  the start has J = {(_START / _SCALE) ** 2 / (2 * curve.unit):.4f}")
        for rho in (0, 1 / 125):
            print(f"  spread at {rho:.3f}:", " ".join(f"{x:.4f}" for x in curve.spread(rho)))
        if asked.rest:
            print(f"  twist {curve.twist():.4f}")
            for far, band in ((1 / 20, 1 / 10), (1 / 20, 3 / 20)):
                angle, size = curve.rest(far, band)
                print(f"  far {far}, band {band}: rest {angle:.4f} in the angle, {size:.4f} in J")
    if asked.square:
        _square()
    if asked.tube:
        _tube()


if __name__ == "__main__":
    main()
