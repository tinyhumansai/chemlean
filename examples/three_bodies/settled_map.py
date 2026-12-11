"""Count how many starts of the families of `map_tree.py` end at A, B, and C of `settled_by`.

It takes the families `plane`, `triangle`, and `far` of `map_tree.py`, each on a grid of cell
middles, with a size d (`--near`, in m) and a time T (`--time`, in s), and runs `settled_by` on
each. It counts the answers, whether any start got none (an error, or the end of `--seconds`), and
the seconds of each. The rows go to `data/settled_by.csv`. Run it from the root of the repository:

    nice -n 10 uv run python examples/three_bodies/settled_map.py --grid 8 --near 1/100 --time 100

The programs that it needs are loaded without their theorems, which their own files show (so
loading takes seconds and not minutes). A start is built as `map_tree.py` builds it. What is
counted is what `settled_by` says, with no other check of it.
"""

import argparse
import csv
import signal
import sys
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path
from types import SimpleNamespace

import map_tree

from chemlean import checker, exact, library, quantity

HERE = Path(__file__).resolve().parent
TABLE = HERE / "data" / "settled_by.csv"
CUT = "# --- What was checked. ---"
LOADED = {}
FAMILIES = ("plane", "triangle", "far")


def _load(name, cut):
    """Check the part of a program before its theorems, and keep it for `use`."""
    path = (HERE / f"{name}.chem.py").resolve()
    result = checker.check(path.read_text().split(cut)[0], str(path))
    if result.problems:
        raise SystemExit(f"{name} has problems: {result.problems}")
    library._checked[path] = result
    return result


def load():
    """Load `settled_by` and the starts of `map_tree.py`."""
    fates = _load("three_body_fates", CUT)
    _load("tree_escapes_sooner", "\n@theorem")
    _load("three_body_ellipsoid", CUT)
    settled = _load("settled_by", CUT)
    tree = _load("the_tree", CUT)
    names = SimpleNamespace(**tree.names)
    names._PROGRAMS["three_body_fates"] = SimpleNamespace(**fates.names)
    map_tree.LOADED["tree"] = names
    LOADED["settled_by"] = settled.names["settled_by"]


class Late(Exception):
    """A start took longer than allowed."""


def _alarm(signum, frame):
    raise Late


def job(args):
    """One row: the family, the two numbers, the answer, and the seconds that it took."""
    family, p, q, near, span, seconds = args
    began = time.time()
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(seconds)
    row = {"family": family, "p": p, "q": q, "answer": "", "time": "", "steps": "", "bits": ""}
    row["note"] = ""
    try:
        bodies = map_tree.BUILD[family](p, q).bodies
        got = LOADED["settled_by"](
            bodies,
            quantity("1 m^3 kg^-1 s^-2"),
            exact(span) * quantity("1 s"),
            exact(near) * quantity("1 m"),
        )
        row.update(answer=got.answer, time=str(got.time), steps=got.steps, bits=got.bits)
        row["note"] = {"A": f"bodies {got.pair}", "B": f"body {got.leaver}"}.get(got.answer, "")
    except Late:
        row["answer"], row["note"] = "none", f"more than {seconds} s"
    except Exception as problem:  # What is counted is a start that got no answer, with its error.
        row["answer"], row["note"] = "none", f"{type(problem).__name__}: {problem}"[:200]
    finally:
        signal.alarm(0)
    row["seconds"] = round(time.time() - began, 1)
    return row


def main():
    """Run every start on several processes, print the counts, and save the rows."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--grid", type=int, default=8, help="cells along each side")
    parser.add_argument("--near", default="1/100", help="the size d, in m")
    parser.add_argument("--time", default="100", help="the time T, in s")
    parser.add_argument("--seconds", type=int, default=600, help="longest time for one start")
    parser.add_argument("--processes", type=int, default=8)
    given = parser.parse_args()
    began = time.time()
    load()
    print(f"loaded in {time.time() - began:.0f} s", flush=True)
    jobs = [
        (f, p, q, given.near, given.time, given.seconds)
        for f, p, q in map_tree.starts(given.grid)
        if f in FAMILIES
    ]
    rows = []
    with Pool(given.processes) as pool:
        for row in pool.imap_unordered(job, jobs, chunksize=1):
            rows.append(row)
            print(
                f"{len(rows)}/{len(jobs)}",
                row["family"],
                row["p"],
                row["q"],
                row["answer"],
                row["seconds"],
                flush=True,
            )
    TABLE.parent.mkdir(exist_ok=True)
    with TABLE.open("w", newline="") as file:
        table = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(sorted(rows, key=lambda r: (r["family"], r["p"], r["q"])))
    print(
        f"\n{len(rows)} starts, grid {given.grid}, d = {given.near} m, T = {given.time} s, "
        f"{time.strftime('%Y-%m-%d')}"
    )
    for family in FAMILIES:
        mine = [r for r in rows if r["family"] == family]
        count = Counter(r["answer"] for r in mine)
        seconds = sum(r["seconds"] for r in mine)
        print(
            f"{family}: {dict(sorted(count.items()))}, {seconds:.0f} s in all, "
            f"longest {max(r['seconds'] for r in mine):.1f} s"
        )
    print(f"\ntotal time {time.time() - began:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
