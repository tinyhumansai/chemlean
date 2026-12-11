"""Ask `any_start.chem.py` about starts drawn at random, with nothing special about them.

The families of `map_tree.py` are tidy: masses that are mostly alike, and places in rows. Here each
number is drawn. A start has

- one, two, or three directions (one in 1 of 10 starts, two in 3, three in 6),
- three masses from 1/1000 to 1 that are spread evenly in powers of ten, divided by their sum,
- places between -1 and 1 in each direction, in whole 1/1000,
- velocities that are drawn in the same way, and scaled so that the energy of motion about the
  centre is close to a share of the pull that holds them, drawn from 0 to 3/2.

G is 1, so a body takes a time of about 1 to fall to the others. All numbers are exact fractions,
and `--seed` gives the same starts again. Run it from the root of the repository:

    nice -n 10 uv run python examples/three_bodies/any_start_map.py --starts 2000 --processes 40

Without `--time` each start is followed until its answer is for ever, or until `--seconds` are over.
With it, the answer is for that time, and the places then are found to 1e-6 m as well. Rows go to
`data/any_start.csv`. A start that takes longer than `--seconds` is counted as late. Its row has
its number, which with the seed gives the start again.
"""

import argparse
import csv
import math
import random
import signal
import time
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path
from types import SimpleNamespace

import settled_map

HERE = Path(__file__).resolve().parent
TABLE = HERE / "data" / "any_start.csv"
LOADED = {}


def load():
    """Load `any_start` and what it needs, without the theorems, which their own files show."""
    settled_map.load()
    settled_map._load("tree_shapes_that_stay", "\n@theorem")
    settled_map._load("for_ever_parting", "# --- 1. All three")
    LOADED["any"] = SimpleNamespace(**settled_map._load("any_start", settled_map.CUT).names)


def draw(seed, number):
    """The start with this number, as rows of mass, place, and velocity. It is always the same."""
    luck = random.Random(f"{seed}/{number}")
    wide = luck.choice([1] + [2] * 3 + [3] * 6)
    some = [Fraction(round(10 ** luck.uniform(0, 3)), 1000) for _ in range(3)]
    masses = [x / sum(some) for x in some]

    def arrow():
        return [Fraction(luck.randint(-1000, 1000), 1000) for _ in range(wide)]

    places, speeds = [arrow() for _ in range(3)], [arrow() for _ in range(3)]
    moving = pull = 0.0  # Only to choose a scale. The start that comes out is exact.
    for i, j in ((0, 1), (0, 2), (1, 2)):
        both = float(masses[i] * masses[j])
        pull += both / math.dist(places[i], places[j])
        moving += both * math.dist(speeds[i], speeds[j]) ** 2 / 2
    scale = Fraction(round(1000 * math.sqrt(luck.uniform(0, 1.5) * pull / moving)), 1000)
    return [(m, p, [scale * x for x in v]) for m, p, v in zip(masses, places, speeds, strict=True)]


class Late(Exception):
    """A start took longer than allowed."""


def _alarm(signum, frame):
    raise Late


def job(args):
    """One row: what was drawn, the answer, and the seconds for it and for the places."""
    seed, number, span, size, seconds = args
    signal.signal(signal.SIGALRM, _alarm)
    rows = draw(seed, number)
    row = {"number": number, "directions": len(rows[0][1]), "energy": "", "answer": ""}
    row |= {
        "final": "",
        "time": "",
        "steps": "",
        "bits": "",
        "then": "",
        "seconds": "",
        "places": "",
        "seconds for places": "",
    }
    sign = LOADED["any"]._tree.start(rows).energy_sign
    row["energy"] = {-1: "below 0", 0: "0", 1: "above 0"}[sign]
    for kind in ("answer", "places") if span else ("answer",):
        began = time.time()
        signal.alarm(seconds)
        try:
            if kind == "answer":
                got = LOADED["any"].what_happens_to(rows, size, span)
                row.update(
                    answer=got.kind, final=got.final, steps=got.steps, bits=got.bits, then=got.then
                )
                row["time"] = "" if got.time is None else f"{float(got.time.value):.6g}"
            else:
                state = LOADED["any"].places_at(rows, size, span, Fraction(1, 10**6))
                row["places"] = "hit" if state.pair else "found"
        except Late:
            row[kind] = "late"
        except Exception as problem:  # A start without an answer is what this looks for.
            row[kind] = f"error: {type(problem).__name__}: {problem}"[:200]
        finally:
            signal.alarm(0)
        row["seconds" if kind == "answer" else "seconds for places"] = round(time.time() - began, 1)
    return row


def main():
    """Run the starts on several processes, save the rows, and print the counts."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--starts", type=int, default=1000)
    parser.add_argument("--seed", default="litmas")
    parser.add_argument("--time", help="the time, in s, or no limit on it")
    parser.add_argument("--size", default="1/1000", help="how near is a hit, in m")
    parser.add_argument("--seconds", type=int, default=300, help="longest time for one start")
    parser.add_argument("--table", type=Path, default=TABLE, help="where the rows go")
    parser.add_argument("--processes", type=int, default=8)
    given = parser.parse_args()
    began = time.time()
    load()
    jobs = [(given.seed, n, given.time, given.size, given.seconds) for n in range(given.starts)]
    with Pool(given.processes) as pool:
        rows = list(pool.imap_unordered(job, jobs, chunksize=1))
    rows.sort(key=lambda r: r["number"])
    with given.table.open("w", newline="") as file:
        table = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
    print(f"{len(rows)} starts, seed {given.seed}, T = {given.time} s, size {given.size} m")
    for sign in ("above 0", "0", "below 0"):
        mine = Counter((r["answer"], r["final"]) for r in rows if r["energy"] == sign)
        print(f"energy {sign}: {dict(mine.most_common())}")
    for column in ("answer", "places") if given.time else ("answer",):
        print(f"{column}: {dict(Counter(r[column] for r in rows).most_common())}")
        spent = sorted(r["seconds" if column == "answer" else "seconds for places"] for r in rows)
        print(f"  seconds: middle {spent[len(spent) // 2]}, longest {spent[-1]}")
    print(f"whole run: {time.time() - began:.0f} s")


if __name__ == "__main__":
    main()
