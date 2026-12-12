"""Where each of the 195 starts that are left sits, as seen by the KAM theorems of note 9.

Every KAM theorem for three bodies starts from a motion that splits into two Kepler motions: a pair
i, j, and the third body k going round the middle of the pair. It perturbs from there. So for each
start of `data/what_staying_needs.csv` (drawn again by `any_start_map.draw("litmas", n)`), and for
each of its three pairings, this writes bounds, in exact fractions, on

- `E in` and `E out`, the Kepler energies of the pair and of the third about the pair's middle,
  with reduced masses n = mi mj / (mi + mj) and N = mk (mi + mj) / M:
  E in = n |v|^2 / 2 - G mi mj / r and E out = N |V|^2 / 2 - G mk (mi + mj) / R;
- if both are below 0: a in = G mi mj / (2 |E in|), a out = G mk (mi + mj) / (2 |E out|),
  e^2 = 1 + 2 E c^2 / (reduced mass (G m m')^2) for each, with c the Kepler spin, the ratio
  alpha = a in / a out, and q = a in (1 + e in) / (a out (1 - e out)), the farthest reach of the
  pair over the nearest reach of the third. q < 1 says that the two Kepler ellipses do not cross.

The masses and the ratio mu = (sum of the two lighter) / heaviest are exact. So is r^2 / R^2, and
c^2. `plane` says whether every place and velocity, seen from the centre, lies in one plane, which
is asked in fractions. The class of a start is that of its best pairing:

- `no split`: no pairing has both Kepler energies below 0 now. No KAM theorem of note 9 is about a
  motion near this one.
- `split, ellipses cross`: some pairing splits, but in each that splits q >= 1 is possible.
- `nested`: some pairing has q < 1 surely. Theorems for any masses (Fejoz 2002 in the plane; Zhao
  2015 in space) are about motions near such ones, with alpha "small enough": no number is given.
  `heaviest inside` says whether the heaviest body is in the inner pair, as for a star and its
  inner planet; mu says how far the masses are from planetary ones.

`settled` is the answer of `data/any_start_longer.csv` (two hours each): `leaves` and `hit` are
final, `late` and `waiting` are not.

The best pairing is the one with q < 1 and the least alpha, or if none has q < 1, the one that
splits with the least alpha, or else the one with the least r^2 / R^2. Floats are used only to
print. Run it from the root of the repository:

    uv run python examples/three_bodies/kam_map.py

`--follow N --time T --seconds S` follows start N with the steps of `settled_by` to T s, or for
S s on the clock. It writes bounds on E in, E out, alpha, e in, e out, and q of the pairing that is
best at the start, at the end of each step, joined over blocks of 1000 steps, to
`data/kam_follow_N.csv`. Those rows are **measured, and prove nothing** about what comes after T.
"""

import argparse
import csv
import time
from fractions import Fraction
from pathlib import Path

import any_start_map
from what_could_be_kept_map import _cross_square, _dot, _Iv

from chemlean import exact, quantity

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
TABLE = DATA / "kam_for_the_195.csv"
PAIRS = ((0, 1), (0, 2), (1, 2))
STORE = 64  # Bounds are kept to whole numbers of 2^-STORE, rounded outward.


def _down(x):
    return Fraction((x.numerator << STORE) // x.denominator, 1 << STORE)


def _cell(x):
    """An interval as two fractions, rounded outward to 2^-STORE, so that it still holds."""
    lo, hi = _down(x.lo), -_down(-x.hi)
    return f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"


def _rank(vectors):
    """The rank of a list of vectors of fractions, by elimination."""
    rows = [list(v) for v in vectors if any(v)]
    rank, columns = 0, len(rows[0]) if rows else 0
    for col in range(columns):
        pivot = next((r for r in range(rank, len(rows)) if rows[r][col] != 0), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for r in range(len(rows)):
            if r != rank and rows[r][col] != 0:
                f = rows[r][col] / rows[rank][col]
                rows[r] = [a - f * b for a, b in zip(rows[r], rows[rank], strict=True)]
        rank += 1
    return rank


def centred(rows):
    """Masses, and places and velocities seen from the common centre, all exact."""
    masses = [Fraction(m) for m, _, _ in rows]
    total, seen = sum(masses), []
    for column in (1, 2):
        arrows = [[Fraction(x) for x in row[column]] for row in rows]
        middle = [
            sum(m * a[k] for m, a in zip(masses, arrows, strict=True)) / total
            for k in range(len(arrows[0]))
        ]
        seen.append([[x - c for x, c in zip(a, middle, strict=True)] for a in arrows])
    return masses, seen[0], seen[1]


def kepler(masses, places, speeds, i, j):
    """The two Kepler motions of the pairing (i, j | k), as intervals, with G = 1."""
    k = 3 - i - j
    mi, mj, mk = masses[i], masses[j], masses[k]
    total = mi + mj + mk
    n, big = mi * mj / (mi + mj), mk * (mi + mj) / total
    way = [b - a for a, b in zip(places[i], places[j], strict=True)]
    pace = [b - a for a, b in zip(speeds[i], speeds[j], strict=True)]
    middle = [(mi * a + mj * b) / (mi + mj) for a, b in zip(places[i], places[j], strict=True)]
    drift = [(mi * a + mj * b) / (mi + mj) for a, b in zip(speeds[i], speeds[j], strict=True)]
    out = [c - m for c, m in zip(places[k], middle, strict=True)]
    rate = [c - m for c, m in zip(speeds[k], drift, strict=True)]
    r2, big_r2 = sum(x * x for x in way), sum(x * x for x in out)
    inner_pull, outer_pull = mi * mj, mk * (mi + mj)
    e_in = n * sum(x * x for x in pace) / 2 - inner_pull / _Iv(r2).root()
    e_out = big * sum(x * x for x in rate) / 2 - outer_pull / _Iv(big_r2).root()
    c_in = n * n * _cross_square([_Iv(x) for x in way], [_Iv(x) for x in pace])
    c_out = big * big * _cross_square([_Iv(x) for x in out], [_Iv(x) for x in rate])
    found = {"pair": (i, j), "far": k, "E in": e_in, "E out": e_out, "r2/R2": r2 / big_r2}
    if not (e_in.hi < 0 and e_out.hi < 0):
        found["split"] = "no" if (e_in.lo >= 0 or e_out.lo >= 0) else "unclear"
        return found
    found["split"] = "yes"
    a_in, a_out = inner_pull / (-2 * e_in), outer_pull / (-2 * e_out)
    ecc_in = (1 + 2 * e_in * c_in / (n * inner_pull**2)).meet(_Iv(0, 1)).root()
    ecc_out = (1 + 2 * e_out * c_out / (big * outer_pull**2)).meet(_Iv(0, 1)).root()
    found |= {"a in": a_in, "a out": a_out, "e in": ecc_in, "e out": ecc_out}
    found["alpha"] = a_in / a_out
    if ecc_out.hi < 1:
        found["q"] = a_in * (1 + ecc_in) / (a_out * (1 - ecc_out))
    return found


def best(pairings):
    """The pairing that is most nearly two Kepler motions, one inside the other."""
    apart = [p for p in pairings if "q" in p and p["q"].hi < 1]
    if apart:
        return min(apart, key=lambda p: p["alpha"].hi), "nested"
    split = [p for p in pairings if p["split"] == "yes"]
    if split:
        return min(split, key=lambda p: p["alpha"].hi), "split, ellipses cross"
    return min(pairings, key=lambda p: p["r2/R2"]), "no split"


def measure(number, settled):
    """One row of the table, for start `number`."""
    rows = any_start_map.draw("litmas", number)
    masses, places, speeds = centred(rows)
    flat = [x + [Fraction(0)] * (3 - len(x)) for x in places + speeds]
    plane = _rank(flat) <= 2
    spin = [Fraction(0)] * 3
    for m, q, v in zip(masses, places, speeds, strict=True):
        q, v = q + [Fraction(0)] * (3 - len(q)), v + [Fraction(0)] * (3 - len(v))
        for a in range(3):
            b, c = (a + 1) % 3, (a + 2) % 3
            spin[a] += m * (q[b] * v[c] - q[c] * v[b])
    pairings = [kepler(masses, places, speeds, i, j) for i, j in PAIRS]
    chosen, kind = best(pairings)
    heavy = max(range(3), key=lambda k: masses[k])
    light = sorted(masses)
    row = {
        "number": number,
        "settled": settled,
        "plane": "yes" if plane else "no",
        "degrees of freedom": 3 if plane else 4,
        "masses": " ".join(str(m) for m in masses),
        "mu": str((light[0] + light[1]) / light[2]),
        "least over most mass": str(light[0] / light[2]),
        "c^2": str(sum(x * x for x in spin)),
        "class": kind,
        "heaviest inside": "yes" if kind == "nested" and heavy in chosen["pair"] else "no",
        "pair": f"{chosen['pair'][0]}{chosen['pair'][1]}",
        "far": chosen["far"],
        "r2/R2": str(chosen["r2/R2"]),
    }
    for key in ("E in", "E out", "alpha", "e in", "e out", "q"):
        lo, hi = _cell(chosen[key]) if key in chosen else ("", "")
        row[f"{key} least"], row[f"{key} most"] = lo, hi
    return row


def table():
    """Measure every start of `what_staying_needs.csv`, and write the table."""
    with (DATA / "any_start_longer.csv").open(newline="") as file:
        longer = {r["number"]: r["answer"] for r in csv.DictReader(file)}
    with (DATA / "what_staying_needs.csv").open(newline="") as file:
        starts = [(int(r["number"]), longer[r["number"]]) for r in csv.DictReader(file)]
    rows = [measure(n, s) for n, s in starts]
    with TABLE.open("w", newline="") as file:
        out = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print(f"least mu: {min(Fraction(r['mu']) for r in rows)}")
    for kind in ("no split", "split, ellipses cross", "nested"):
        mine = [r for r in rows if r["class"] == kind]
        open_ = [r for r in mine if r["settled"] not in ("leaves", "hit")]
        print(f"{kind}: {len(mine)}, of which not settled {len(open_)}")
        for r in sorted(open_, key=lambda r: Fraction(r["q most"] or 10**9))[:6]:
            if r["alpha most"]:
                print(
                    f"  {r['number']:>5}  alpha <= {float(Fraction(r['alpha most'])):.4g}"
                    f"  q <= {float(Fraction(r['q most'])) if r['q most'] else float('nan'):.4g}"
                    f"  e out <= {float(Fraction(r['e out most'])):.3f}"
                    f"  mu {float(Fraction(r['mu'])):.3g}  plane {r['plane']}"
                )


def follow(number, until, seconds, near="1/1000", bits=160):
    """Bounds on the Kepler elements of the start's best pairing after each step, to `until` s."""
    any_start_map.load()
    loaded = any_start_map.LOADED["any"]
    settled, ell = loaded._settled, loaded._ell
    drawn = any_start_map.draw("litmas", number)
    masses, places, speeds = centred(drawn)
    chosen, _ = best([kepler(masses, places, speeds, i, j) for i, j in PAIRS])
    i, j = chosen["pair"]
    start = loaded._tree.start(drawn)
    small = exact(near) * quantity("1 m")
    stop = time.time() + seconds
    while True:
        try:
            return _elements(settled, ell, start, masses, (i, j), until, small, bits, stop)
        except ell._Lost:
            bits = bits * 3 // 2


def _elements(settled, ell, start, masses, pair, until, small, bits, stop):
    found, ending = [], "time"
    with ell._keep(bits):
        run = settled._Watched(start.bodies, start.strength, bits)
        close = (small / run.length).value
        horizon = settled._horizon(run, until * quantity("1 s"))
        unit_time = run.time.value
        while run.passed < horizon:
            if time.time() > stop:
                ending = f"seconds, at {float(run.passed * unit_time):.6g} s"
                break
            run, hit = settled._advance(run, horizon, close, small, lambda: None)
            if hit is not None:
                ending = f"hit {hit[0]}"
                break
            bodies = run.now()
            places = [[_Iv(x.least, x.most) for x in b.place] for b in bodies]
            speeds = [[_Iv(x.least, x.most) for x in b.velocity] for b in bodies]
            row = _kepler_now(masses, places, speeds, *pair)
            row["time"] = run.passed * unit_time
            found.append(row)
    return found, ending, bits


def _kepler_now(masses, places, speeds, i, j):
    """`kepler`, for places and velocities that are intervals."""
    k = 3 - i - j
    mi, mj, mk = masses[i], masses[j], masses[k]
    total = mi + mj + mk
    n, big = mi * mj / (mi + mj), mk * (mi + mj) / total
    way = [b - a for a, b in zip(places[i], places[j], strict=True)]
    pace = [b - a for a, b in zip(speeds[i], speeds[j], strict=True)]
    middle = [(mi * a + mj * b) / (mi + mj) for a, b in zip(places[i], places[j], strict=True)]
    drift = [(mi * a + mj * b) / (mi + mj) for a, b in zip(speeds[i], speeds[j], strict=True)]
    out = [c - m for c, m in zip(places[k], middle, strict=True)]
    rate = [c - m for c, m in zip(speeds[k], drift, strict=True)]
    inner_pull, outer_pull = mi * mj, mk * (mi + mj)
    e_in = n * _dot(pace, pace) / 2 - inner_pull / _dot(way, way).root()
    e_out = big * _dot(rate, rate) / 2 - outer_pull / _dot(out, out).root()
    row = {"E in": e_in, "E out": e_out}
    if e_in.hi < 0 and e_out.hi < 0:
        c_in, c_out = n * n * _cross_square(way, pace), big * big * _cross_square(out, rate)
        a_in, a_out = inner_pull / (-2 * e_in), outer_pull / (-2 * e_out)
        ecc_in = (1 + 2 * e_in * c_in / (n * inner_pull**2)).meet(_Iv(0, 1)).root()
        ecc_out = (1 + 2 * e_out * c_out / (big * outer_pull**2)).meet(_Iv(0, 1)).root()
        row |= {"alpha": a_in / a_out, "e in": ecc_in, "e out": ecc_out}
        if ecc_out.hi < 1:
            row["q"] = a_in * (1 + ecc_in) / (a_out * (1 - ecc_out))
    return row


KEYS = ("E in", "E out", "alpha", "e in", "e out", "q")
BLOCK = 1000  # Steps whose bounds are joined into one row of `kam_follow_N.csv`.


def blocks(found):
    """Join the bounds of each BLOCK steps that follow each other into one: least and most of all.

    A row then says that at the end of each of those steps the number lay within its bounds. It says
    nothing of the moments inside a step. An empty cell: some step of the block had no such number.
    """
    joined = []
    for first in range(0, len(found), BLOCK):
        part = found[first : first + BLOCK]
        row = {"from": part[0]["time"], "to": part[-1]["time"], "steps": len(part)}
        for key in KEYS:
            if all(key in r for r in part):
                row[key] = _Iv(min(r[key].lo for r in part), max(r[key].hi for r in part))
        joined.append(row)
    return joined


def save(number, found):
    """Write the joined bounds of a run to `data/kam_follow_N.csv`."""
    with (DATA / f"kam_follow_{number}.csv").open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(
            ["from", "to", "steps"] + [f"{k} {w}" for k in KEYS for w in ("least", "most")]
        )
        for row in blocks(found):
            cells = [str(row["from"]), str(row["to"]), row["steps"]]
            for key in KEYS:
                cells += _cell(row[key]) if key in row else ["", ""]
            out.writerow(cells)


def main():
    """Write the table, or follow one start."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--follow", type=int, help="the number of a start to follow")
    parser.add_argument("--time", type=Fraction, default=Fraction(100))
    parser.add_argument("--seconds", type=int, default=1800)
    given = parser.parse_args()
    if given.follow is None:
        table()
        return
    began = time.time()
    found, ending, bits = follow(given.follow, given.time, given.seconds)
    save(given.follow, found)
    print(
        f"start {given.follow}: {len(found)} steps to {float(found[-1]['time']):.6g} s,"
        f" ended by {ending}, {bits} bits, {time.time() - began:.0f} s"
    )
    for key in ("alpha", "e in", "e out", "q"):
        have = [r[key] for r in found if key in r]
        if have:
            print(
                f"  {key}: from {float(min(x.lo for x in have)):.4g}"
                f" to {float(max(x.hi for x in have)):.4g} over {len(have)} of the steps"
            )


if __name__ == "__main__":
    main()
