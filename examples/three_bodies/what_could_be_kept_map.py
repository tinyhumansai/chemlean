"""Follow starts with the exact steps, and write down the near pair at each turn of the far body.

`what_could_be_kept.chem.py` asks which statement J could be kept from one turn to the next. This
script gives it the numbers. For each start it follows the motion with the steps of `settled_by`
(the solver of `three_body_ellipsoid`, whose bounds hold the true motion), and writes a row for each
turn of the far body that it can place. A row has bounds, as exact fractions, on

- `u`: (E of the pair - E) / W, with W = -E. Leaf B asks for u >= e > 0 at every turn.
- `v`: s^2 / s*^2 - 1, with s the spin of the pair and s*^2 = n (G m1 m2)^2 / (2 W). Reason 7 of
  `what_staying_rests_on` asks for v > 0 for ever.
- `R`: how far the far body is from the middle of the pair, at the turn of the window where R is
  greatest, and `r`, how far apart the pair is at any time of the window.

**What a turn is here, and why its numbers hold.** Call the two nearest bodies the pair, and the
third the far body, if the bounds say which two are nearest. R R' = (R-vector) . (its rate). A turn
lies between the end of a step where R R' > 0 surely, and the end of a later one where R R' < 0
surely, with the same pair at the end of every step between (the window). There is at least one turn
there, as R R' is continuous, and the moment where R is greatest in the window is one.
Between the two ends u and v move by at most what their rates allow:

- |d E_pair / dt| <= n |v12| G m3 (1 / r13^2 + 1 / r23^2), as only the third body changes the pair's
  energy, and its pull on each of the two is G m3 / r^2 at most;
- |d s / dt| <= n r12 G m3 (1 / r13^2 + 1 / r23^2), for the same reason, and |s| <= n r12 |v12|;
- in a step, each distance is at least what `_no_nearer_than` of `settled_by` gives, which holds at
  every moment of the step, so the pulls are bounded; the energy of motion about the centre is
  T = E + U <= E + sum of G mi mj / (least rij), and n |v12|^2 / 2 <= T; and r12 grows by at most
  |v12| times the length of the step.
- R at that greatest moment is at least R at both ends. It is at most R at the end of a step plus
  |R'| times its length, with mu |R'|^2 / 2 <= T for mu = m3 (m1 + m2) / M.

So the bounds on u and v in a row hold for **every** turn in its window, and those on R and r for
the turn where R is greatest. Floats are used only to print.

Run it from the root of the repository (each start alone, as it can take long):

    nice uv run python examples/three_bodies/what_could_be_kept_map.py --start 71 --time 3000

`--seconds 1800` stops it after that long on the clock, as was done for the runs of note 8.

`--start` is a number of `any_start_map.draw("litmas", n)`, or `mirror` for `MIRROR`, a start
that is proved to stay. Rows go to `data/what_could_be_kept/<start>.csv`. Then

    uv run python examples/three_bodies/what_could_be_kept_map.py --scales mirror 100 101 ...

writes `starts.csv`, with E and rho0 = G P / W of each start.
"""

import argparse
import csv
import time
from fractions import Fraction
from math import isqrt
from pathlib import Path

import any_start_map

from chemlean import exact, quantity

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "what_could_be_kept"
PAIRS = ((0, 1), (0, 2), (1, 2))
FINE = 200  # Bounds are rounded outward to whole numbers of 2^-FINE.
# A pair that spins, and a third on its axis, 4 away and at rest. `any_start` says `stay` of it,
# from the start, by the wall of energy and spin of a mirror (reason 1a of `what_staying_rests_on`).
MIRROR = [
    (1, (Fraction(1, 2), 0, 0), (0, Fraction(3, 4), 0)),
    (1, (Fraction(-1, 2), 0, 0), (0, Fraction(-3, 4), 0)),
    (Fraction(1, 2), (0, 0, 4), (0, 0, 0)),
]


def _down(x):
    return Fraction((x.numerator << FINE) // x.denominator, 1 << FINE)


def _up(x):
    return -_down(-x)


class _Iv:
    """A closed interval of fractions, rounded outward, that holds a true number."""

    __slots__ = ("hi", "lo")

    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        if lo > hi:
            raise ValueError("an interval whose ends are the wrong way round")
        self.lo, self.hi = _down(Fraction(lo)), _up(Fraction(hi))

    def __add__(self, o):
        o = _iv(o)
        return _Iv(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return _Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + -_iv(o)

    def __rsub__(self, o):
        return _iv(o) - self

    def __mul__(self, o):
        o = _iv(o)
        ends = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return _Iv(min(ends), max(ends))

    __rmul__ = __mul__

    def inverse(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("an interval that holds 0 has no inverse")
        return _Iv(1 / self.hi, 1 / self.lo)

    def __truediv__(self, o):
        return self * _iv(o).inverse()

    def __rtruediv__(self, o):
        return _iv(o) * self.inverse()

    def square(self):
        if self.lo >= 0:
            return _Iv(self.lo**2, self.hi**2)
        if self.hi <= 0:
            return _Iv(self.hi**2, self.lo**2)
        return _Iv(0, max(self.lo**2, self.hi**2))

    def root(self):
        lo, hi = max(self.lo, Fraction(0)), self.hi
        if hi < 0:
            raise ValueError("no root of a number below 0")
        scale = 1 << (2 * FINE)
        low = Fraction(isqrt(lo.numerator * scale // lo.denominator), 1 << FINE)
        high = Fraction(isqrt(-(-hi.numerator * scale // hi.denominator)) + 1, 1 << FINE)
        return _Iv(low, high)

    def hull(self, o):
        return _Iv(min(self.lo, o.lo), max(self.hi, o.hi))

    def widen(self, by):
        return _Iv(self.lo - by, self.hi + by)

    def meet(self, o):
        return _Iv(max(self.lo, o.lo), min(self.hi, o.hi))


def _iv(x):
    return x if isinstance(x, _Iv) else _Iv(x)


def _dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), _Iv(0))


def _cross_square(a, b):
    """|a x b|^2 as |a|^2 |b|^2 - (a . b)^2, which holds in one, two, or three directions."""
    return _dot(a, a) * _dot(b, b) - _dot(a, b).square()


def energy(rows):
    """E of an exact start, with G = 1, as an interval."""
    masses = [Fraction(m) for m, _, _ in rows]
    total = sum(masses)
    moving, pull = Fraction(0), _Iv(0)
    for i, j in PAIRS:
        both = masses[i] * masses[j]
        way = [Fraction(b) - Fraction(a) for a, b in zip(rows[i][1], rows[j][1], strict=True)]
        pace = [Fraction(b) - Fraction(a) for a, b in zip(rows[i][2], rows[j][2], strict=True)]
        moving += both * sum(x * x for x in pace) / (2 * total)
        pull = pull + both / _Iv(sum(x * x for x in way)).root()
    return moving - pull


def _state(bodies, masses, total_energy):
    """What a row needs at one moment, from the bounds of `now()`. `None` if the pair is unclear."""
    places = [[_Iv(x.least, x.most) for x in b.place] for b in bodies]
    speeds = [[_Iv(x.least, x.most) for x in b.velocity] for b in bodies]
    squares = [
        _dot(*(2 * [[b - a for a, b in zip(places[i], places[j], strict=True)]])) for i, j in PAIRS
    ]
    order = sorted(range(3), key=lambda k: squares[k].lo)
    near = order[0]
    if not squares[near].hi < min(squares[k].lo for k in order[1:]):
        return None
    i, j = PAIRS[near]
    k = 3 - i - j
    mi, mj, mk = masses[i], masses[j], masses[k]
    n = mi * mj / (mi + mj)
    way = [b - a for a, b in zip(places[i], places[j], strict=True)]
    pace = [b - a for a, b in zip(speeds[i], speeds[j], strict=True)]
    r2 = _dot(way, way)
    pair_energy = n * _dot(pace, pace) / 2 - mi * mj / r2.root()
    spin2 = n * n * _cross_square(way, pace)
    middle = [(mi * a + mj * b) / (mi + mj) for a, b in zip(places[i], places[j], strict=True)]
    drift = [(mi * a + mj * b) / (mi + mj) for a, b in zip(speeds[i], speeds[j], strict=True)]
    out = [c - m for c, m in zip(places[k], middle, strict=True)]
    rate = [c - m for c, m in zip(speeds[k], drift, strict=True)]
    w = -total_energy
    star2 = n * (mi * mj) ** 2 / (2 * w)
    return {
        "pair": (i, j),
        "far": k,
        "lean": _dot(out, rate),
        "R": _dot(out, out).root(),
        "r": r2.root(),
        "pair energy": pair_energy,
        "spin2": spin2,
        "u": (pair_energy - total_energy) / w,
        "v": spin2 / star2 - 1,
        "n": n,
        "masses": (mi, mj, mk),
    }


def _rates(state, least, span, total_energy, all_masses):
    """Bounds on what can change during a step of length `span` that ends at `state`.

    `least` is, for each pair of `PAIRS`, a length that its distance is never below in the step.
    It gives how far E of the pair and s^2 can move, and the most that r and R can be in the step.
    """
    i, j = state["pair"]
    k = state["far"]
    mi, mj, mk = state["masses"]
    n = state["n"]
    stored = sum(
        (
            all_masses[a] * all_masses[b] / Fraction(d)
            for (a, b), d in zip(PAIRS, least, strict=True)
        ),
        Fraction(0),
    )
    moving = total_energy + stored  # T = E + U, and U is at most this in the step.
    pace = (2 * moving / n).root()
    # T is also at least what the far body has about the middle of the pair.
    away = (2 * moving * (mi + mj + mk) / (mk * (mi + mj))).root()
    near = least[PAIRS.index((min(i, k), max(i, k)))], least[PAIRS.index((min(j, k), max(j, k)))]
    tide = mk * (Fraction(1) / Fraction(near[0]) ** 2 + Fraction(1) / Fraction(near[1]) ** 2)
    wide = state["r"] + pace * span
    energy_rate = n * pace * tide
    spin_rate = 2 * (n * wide * pace) * (n * wide * tide)
    return {
        "energy": (energy_rate * span).hi,
        "spin": (spin_rate * span).hi,
        "r": wide.hi,
        "r least": Fraction(least[PAIRS.index((i, j))]),
        "R": (state["R"] + away * span).hi,
    }


def follow(rows, until, near="1/1000", bits=160, seconds=None):
    """The turns of the far body up to `until`, as rows, and how the run ended.

    It starts over with more bits when the solver asks for them, as `any_start` does.
    """
    any_start_map.load()
    loaded = any_start_map.LOADED["any"]
    settled, ell = loaded._settled, loaded._ell
    start = loaded._tree.start(rows)
    masses = [Fraction(m) for m, _, _ in rows]
    total = energy(rows)
    small = exact(near) * quantity("1 m")
    stop = None if seconds is None else time.time() + seconds
    while True:
        try:
            return _turns(settled, ell, start, masses, total, until, small, bits, stop)
        except ell._Lost:
            bits = bits * 3 // 2


def _turns(settled, ell, start, masses, total, until, small, bits, stop):
    found, window, ending = [], None, "time"
    with ell._keep(bits):
        run = settled._Watched(start.bodies, start.strength, bits)
        close = (small / run.length).value
        horizon = settled._horizon(run, until * quantity("1 s"))
        unit_time, unit_length = run.time.value, run.length.value
        while run.passed < horizon:
            if stop is not None and time.time() > stop:
                ending = f"seconds, at {float(run.passed * unit_time):.6g} s"
                break
            before = run.passed
            run, hit = settled._advance(run, horizon, close, small, lambda: None)
            if hit is not None:
                ending = f"hit {hit[0]}"
                break
            span = (run.passed - before) * unit_time
            least = [x * unit_length for x in settled._no_nearer_than(run)]
            state = _state(run.now(), masses, total)
            now = run.passed * unit_time
            if state is None:
                window = None
                continue
            move = _rates(state, least, span, total, masses)
            if window is not None and window["pair"] != state["pair"]:
                window = None
            if state["lean"].lo > 0:
                window = {"pair": state["pair"], "from": state, "at": now, "energy": 0, "spin": 0}
                window["r"], window["R"] = state["r"].hi, state["R"].hi
                window["r least"] = state["r"].lo
            elif window is not None:
                window["energy"] += move["energy"]
                window["spin"] += move["spin"]
                window["r"] = max(window["r"], move["r"])
                window["r least"] = min(window["r least"], move["r least"])
                window["R"] = max(window["R"], move["R"])
                if state["lean"].hi < 0:
                    found.append(_row(window, state, now, total))
                    window = None
    return found, ending, bits


def _row(window, end, now, total):
    """One turn: what holds at every turn between the two ends of the window."""
    first = window["from"]
    de, ds = window["energy"], window["spin"]
    w = -total
    pair_energy = first["pair energy"].widen(de).meet(end["pair energy"].widen(de))
    spin2 = first["spin2"].widen(ds).meet(end["spin2"].widen(ds))
    mi, mj, _ = first["masses"]
    star2 = first["n"] * (mi * mj) ** 2 / (2 * w)
    u = (pair_energy - total) / w
    v = spin2 / star2 - 1
    return {
        "after": window["at"],
        "before": now,
        "pair": f"{first['pair'][0]}{first['pair'][1]}",
        "far": first["far"],
        "R": _Iv(max(first["R"].lo, end["R"].lo), window["R"]),
        "r": _Iv(window["r least"], window["r"]),
        "u": u,
        "v": v,
    }


def _bounds(x):
    return f"{x.lo.numerator}/{x.lo.denominator}", f"{x.hi.numerator}/{x.hi.denominator}"


def _rows(name):
    return MIRROR if name == "mirror" else any_start_map.draw("litmas", int(name))


def scales(names):
    """Write `starts.csv`: for each start, E and rho0 = G P / W, the most that the nearest two are
    ever apart (`the_nearest_pair_is_at_most_this_far` in `fact_what_is_left`), as bounds."""
    with (DATA / "starts.csv").open("w", newline="") as file:
        table = csv.writer(file, lineterminator="\n")
        table.writerow(["start", "E least", "E most", "rho0 least", "rho0 most"])
        for name in names:
            rows = _rows(name)
            masses = [Fraction(m) for m, _, _ in rows]
            products = sum(masses[i] * masses[j] for i, j in PAIRS)
            total = energy(rows)
            table.writerow([name, *_bounds(total), *_bounds(products / -total)])


def main():
    """Follow one start and save its turns."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--start")
    parser.add_argument("--scales", nargs="+", help="write starts.csv for these starts, and stop")
    parser.add_argument("--time", type=Fraction, default=Fraction(100))
    parser.add_argument("--seconds", type=int, help="the longest the run may take, on the clock")
    given = parser.parse_args()
    if given.scales:
        scales(given.scales)
        return
    rows = _rows(given.start)
    began = time.time()
    turns, ending, bits = follow(rows, given.time, seconds=given.seconds)
    DATA.mkdir(parents=True, exist_ok=True)
    columns = ["after", "before", "pair", "far"]
    for name in ("R", "r", "u", "v"):
        columns += [f"{name} least", f"{name} most"]
    with (DATA / f"{given.start}.csv").open("w", newline="") as file:
        table = csv.writer(file, lineterminator="\n")
        table.writerow(columns)
        for t in turns:
            cells = [str(t["after"]), str(t["before"]), t["pair"], t["far"]]
            for name in ("R", "r", "u", "v"):
                cells += _bounds(t[name])
            table.writerow(cells)
    print(
        f"start {given.start}: {len(turns)} turns to {float(given.time)} s, ended by {ending},"
        f" {bits} bits, {time.time() - began:.0f} s"
    )
    for t in turns[:5] + turns[-3:]:
        print(
            f"  t {float(t['after']):9.3f}  pair {t['pair']}"
            f"  R/r {float(t['R'].lo / t['r'].hi):6.2f}"
            f"  u [{float(t['u'].lo):.4f}, {float(t['u'].hi):.4f}]"
            f"  v [{float(t['v'].lo):.4f}, {float(t['v'].hi):.4f}]"
        )


if __name__ == "__main__":
    main()
