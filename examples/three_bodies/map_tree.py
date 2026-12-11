"""Count how many starts of some simple families end at each leaf of the tree in `the_tree.chem.py`.

Four families, all of masses and gravity that are exact numbers, each on a grid of cell middles
(so each start stands for the same area). `n` is the number of cells along each side:

- `plane`: the family of `map_fates.py`: masses 1 at (-1, 0), (1, 0), (0, 0); the first two move
  with (a, b) and the third with (-2a, -2b), for 0 < a, b < 1. It has no spin of its own.
- `triangle`: masses 1 at (-1, 0), (1, 0), (0, 3/2), turning and breathing as a whole. With c the
  middle of the three, the velocity of each is k J (x - c) + s (x - c), where J turns by a quarter.
  The spin is k, with 0 < k < 1, and the breathing is s, with -1/2 < s < 1/2.
- `mirror`: masses 1 at (1, 0, 0) and (-1, 0, 0) with velocities (0, w, 0) and (0, -w, 0), and a
  third body of mass 1 at (0, 0, h), at rest, in three directions. It has a spin w, with
  0 < w < 1, and the height h is between 0 and 3. Question 4 is about this case.
- `far`: a pair of masses 1 at (-1/2, 0) and (1/2, 0) with velocities (0, -7/10) and (0, 7/10),
  which is almost a circle, and a third body of mass 1 at (d, 0) with velocity (0, u). The distance
  d is between 2 and 18, and u is between 0 and 1. Question 9 is about this case.

Every start goes down `the_tree.chem.py` with `walk`. Question 6 runs `fate` for `--steps` steps,
and gives up on a start after `--seconds` seconds, which is counted apart as "open, out of time".
What is counted is the leaf, and so what a leaf means is only as good as its theorem: "open" says
nothing about the start. Run it from the root of the repository:

    nice -n 10 uv run python examples/three_bodies/map_tree.py --grid 6 --steps 300

Loading takes about two minutes, as the programs that it needs are checked once first.
"""

import argparse
import csv
import signal
import sys
import time
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
TABLE = HERE / "data" / "leaves_of_the_tree.csv"
CUT = "# --- What was checked. ---"
LOADED = {}  # What the tree defines. Set before the pool forks, so every process has it.


def load():
    """Check `three_body_fates` once, and load the other two without running their theorems."""
    import chemlean.checker as checker
    from chemlean.library import check_once

    fates = check_once(HERE / "three_body_fates.chem.py")
    if fates.problems:
        raise SystemExit(f"three_body_fates has problems: {fates.problems}")
    shapes = check_once(HERE / "tree_shapes_that_stay.chem.py")
    if shapes.problems:
        raise SystemExit(f"tree_shapes_that_stay has problems: {shapes.problems}")
    names = {
        "three_body_fates": SimpleNamespace(**fates.names),
        "tree_shapes_that_stay": SimpleNamespace(**shapes.names),
    }
    for name in ("three_body_ellipsoid", "the_tree"):
        path = HERE / f"{name}.chem.py"
        result = checker.check(path.read_text().split(CUT)[0], str(path))
        if result.problems:
            raise SystemExit(f"{path} has problems: {result.problems}")
        names[name] = SimpleNamespace(**result.names)
    LOADED["tree"] = names["the_tree"]
    names["the_tree"]._PROGRAMS.update({k: v for k, v in names.items() if k != "the_tree"})


# --- The families. ---


def cells(grid):
    """The middles of the `grid` cells of 0 < x < 1."""
    return [Fraction(2 * n + 1, 2 * grid) for n in range(grid)]


def plane(a, b):
    """The start of `map_fates.py`."""
    return LOADED["tree"].plane(a, b)


def triangle(k, s):
    """Three of mass 1 at the corners of a triangle, with spin k and breathing s."""
    places = [
        (Fraction(-1), Fraction(0)),
        (Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(3, 2)),
    ]
    centre = tuple(sum(p[i] for p in places) / 3 for i in range(2))
    rows = []
    for x, y in places:
        dx, dy = x - centre[0], y - centre[1]
        rows.append((1, (x, y), (-k * dy + s * dx, k * dx + s * dy)))
    return LOADED["tree"].start(rows)


def mirror(w, h):
    """A pair that mirrors itself through the vertical axis, and a body of the same mass on it."""
    zero = Fraction(0)
    rows = [
        (1, (1, 0, 0), (zero, w, zero)),
        (1, (-1, 0, 0), (zero, -w, zero)),
        (1, (zero, zero, h), (zero, zero, zero)),
    ]
    return LOADED["tree"].start(rows)


def far(d, u):
    """A close pair that turns, and a third body of the same mass at a distance d."""
    half, speed = Fraction(1, 2), Fraction(7, 10)
    rows = [(1, (-half, 0), (0, -speed)), (1, (half, 0), (0, speed)), (1, (d, 0), (0, u))]
    return LOADED["tree"].start(rows)


def starts(grid):
    """Every start: its family, its two numbers, and a function that builds it."""
    half = [Fraction(2 * n + 1, 2 * grid) - Fraction(1, 2) for n in range(grid)]
    for a in cells(grid):
        for b in cells(grid):
            yield "plane", a, b
    for k in cells(grid):
        for s in half:
            yield "triangle", k, s
    for w in cells(grid):
        for h in (3 * x for x in cells(grid)):
            yield "mirror", w, h
    for d in (2 + 16 * x for x in cells(grid)):
        for u in cells(grid):
            yield "far", d, u


BUILD = {"plane": plane, "triangle": triangle, "mirror": mirror, "far": far}


class Late(Exception):
    """A start took longer than allowed."""


def _alarm(signum, frame):
    raise Late


def job(args):
    """One row: the family, the two numbers, the leaf, the ids asked, and the seconds taken."""
    family, p, q, steps, seconds = args
    began = time.time()
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(seconds)
    try:
        got = LOADED["tree"].walk(BUILD[family](p, q), steps)
        leaf, asked, note = got.leaf.title, got.path[-1][0], got.path[-1][3]
    except Late:
        leaf, asked, note = "open, out of time", "", f"more than {seconds} s"
    finally:
        signal.alarm(0)
    return {
        "family": family,
        "p": p,
        "q": q,
        "leaf": leaf,
        "last question": asked,
        "note": note,
        "seconds": round(time.time() - began),
    }


def main():
    """Walk the grid on several processes, print the counts, and save the rows."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--grid", type=int, default=6, help="cells along each side")
    parser.add_argument("--steps", type=int, default=300, help="steps of `fate` at question 6")
    parser.add_argument("--seconds", type=int, default=150, help="longest time for one start")
    parser.add_argument("--processes", type=int, default=8)
    given = parser.parse_args()
    began = time.time()
    load()
    print(f"loaded in {time.time() - began:.0f} s", flush=True)
    jobs = [(*s, given.steps, given.seconds) for s in starts(given.grid)]
    rows = []
    with Pool(given.processes) as pool:
        for row in pool.imap_unordered(job, jobs, chunksize=1):
            rows.append(row)
            print(
                f"{len(rows)}/{len(jobs)}",
                row["family"],
                row["p"],
                row["q"],
                row["leaf"],
                flush=True,
            )
    TABLE.parent.mkdir(exist_ok=True)
    with TABLE.open("w", newline="") as file:
        table = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(sorted(rows, key=lambda r: (r["family"], r["p"], r["q"])))
    print(
        f"\n{len(rows)} starts, grid {given.grid}, {given.steps} steps, {time.strftime('%Y-%m-%d')}"
    )
    for family in BUILD:
        count = Counter(r["leaf"] for r in rows if r["family"] == family)
        total = sum(count.values())
        print(f"\n{family} ({total} starts)")
        for leaf, n in count.most_common():
            print(f"  {n:4} {n / total:6.1%}  {leaf}")
    print(f"\ntotal time {time.time() - began:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
