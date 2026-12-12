"""Look near a start that is not settled for an exact start that leaves or hits, and prove it.

The starts are those that two hours did not settle (`data/any_start_longer.csv`).

Leaf B of `the_end_state.chem.py` asks for a set J of states, with the start in it, that the motion
never leaves. One way to have one is a region round the start. This asks how large such a region
could be: if an exact start within `delta` of the drawn one leaves or hits, no J holds the whole
box of half-width `delta` round the drawn start.

A neighbour of a start is the same three masses, with each number of each place and each velocity
moved by -delta, 0, or +delta. Which of the three is drawn, and `near(number, delta, k)` gives the
same neighbour again. The centre of a neighbour need not be at rest, and its energy and spin are
not those of the start.

It works in two parts, and only the second proves anything.

1. `--guess`: each neighbour is followed **in floats**, by a Runge-Kutta rule (Dormand and Prince,
   orders 4 and 5) with a step that keeps its error below `TOLERANCE`. It notes the first time at
   which two are within the size of a hit, or at which one body is `FAR` times as far from the
   middle of the other two as the size of their ellipse, moving away, with energy above 0 for the
   two-body motion of it and the pair. This is a guess, and nothing more. Rows go to
   `data/who_leaves_nearby/guesses.csv`.
2. `--prove`: the neighbours that were guessed to end soonest are asked of
   `any_start.what_happens_to(rows, size, first=True)`, which follows them with exact bounds. Its
   `leaves` and `hit` are proved, up to what `any_start.chem.py` and `general_theorem.chem.py` say
   they rest on. With `first` a `leaves` says who leaves, unless two hit later, and either way the
   neighbour does not stay with no hit. Rows go to `data/who_leaves_nearby.csv`, and the exact
   numbers of each neighbour that was proved to `data/who_leaves_nearby/witnesses.csv`.

With `--itself` the second part asks about the starts that a float run guessed to end themselves,
and not about their neighbours. Give it a `--table` of its own.

Run it from the root of the repository:

    nice -n 10 uv run python examples/three_bodies/who_leaves_nearby_map.py --guess --processes 30
    nice -n 10 uv run python examples/three_bodies/who_leaves_nearby_map.py --prove --processes 30

`--guesses` names another table of guesses, and `--add` keeps the proofs that the table has.
"""

import argparse
import csv
import math
import random
import signal
import time
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

import any_start_map

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "who_leaves_nearby"
GUESSES = DATA / "guesses.csv"
TABLE = HERE / "data" / "who_leaves_nearby.csv"
WITNESSES = DATA / "witnesses.csv"
SEED = "litmas"
SIZE = Fraction(1, 1000)
DELTAS = (Fraction(1, 10**3), Fraction(1, 10**6), Fraction(1, 10**9))
FAR = 30.0
TOLERANCE = 1e-11
STEPS = 1_500_000
PAIRS = ((0, 1, 2), (0, 2, 1), (1, 2, 0))


def open_starts():
    """The numbers of the starts that two hours did not settle."""
    with (HERE / "data" / "any_start_longer.csv").open(newline="") as file:
        return [
            int(r["number"]) for r in csv.DictReader(file) if r["answer"] in ("late", "waiting")
        ]


def near(number, delta, k):
    """Neighbour `k` of the start `number`: each place and velocity moved by -delta, 0, or delta.

    `k = 0` is the start itself. The numbers stay exact fractions.
    """
    rows = any_start_map.draw(SEED, number)
    if k == 0:
        return rows
    luck = random.Random(f"near/{number}/{delta}/{k}")

    def moved(arrow):
        return [x + delta * luck.choice((-1, 0, 1)) for x in arrow]

    return [(m, moved(p), moved(v)) for m, p, v in rows]


# --- 1. A guess, in floats. Nothing below this line and above part 2 proves anything. ---

_C = (0.0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1.0, 1.0)
_A = (
    (),
    (1 / 5,),
    (3 / 40, 9 / 40),
    (44 / 45, -56 / 15, 32 / 9),
    (19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729),
    (9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656),
    (35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84),
)
_E = (71 / 57600, 0.0, -71 / 16695, 71 / 1920, -17253 / 339200, 22 / 525, -1 / 40)


def _rate(y, masses, wide):
    """The rate of change of places and velocities, as one list."""
    n = 3 * wide
    out = y[n:] + [0.0] * n
    for i, j, _ in PAIRS:
        gap = [y[j * wide + a] - y[i * wide + a] for a in range(wide)]
        cube = math.sqrt(sum(g * g for g in gap)) ** 3
        for a in range(wide):
            pull = gap[a] / cube
            out[n + i * wide + a] += masses[j] * pull
            out[n + j * wide + a] -= masses[i] * pull
    return out


def _seen(y, masses, wide):
    """The least distance, and the body that looks as if it leaves, or `None`."""
    n = 3 * wide
    apart = {}
    for i, j, _ in PAIRS:
        apart[i, j] = math.dist(y[i * wide : (i + 1) * wide], y[j * wide : (j + 1) * wide])
    (i, j), least = min(apart.items(), key=lambda item: item[1])
    k = 3 - i - j
    both = masses[i] + masses[j]
    place = [
        y[k * wide + a] - (masses[i] * y[i * wide + a] + masses[j] * y[j * wide + a]) / both
        for a in range(wide)
    ]
    speed = [
        y[n + k * wide + a]
        - (masses[i] * y[n + i * wide + a] + masses[j] * y[n + j * wide + a]) / both
        for a in range(wide)
    ]
    reach = math.sqrt(sum(x * x for x in place))
    out = sum(x * v for x, v in zip(place, speed, strict=True))
    spare = sum(v * v for v in speed) / 2 - sum(masses) / reach
    swing = sum((y[n + i * wide + a] - y[n + j * wide + a]) ** 2 for a in range(wide)) / 2
    bound = both / least - swing  # Above 0 if the pair is bound: both / (2 bound) is its size.
    leaves = bound > 0 and reach * 2 * bound > FAR * both and out > 0 and spare > 0
    return least, k if leaves else None


def guess(rows, until):
    """What a float run sees first: ("hit", "leaves", "none", or "slow", the time, the steps).

    "none" is the end of the time with neither, and "slow" is `STEPS` steps before that.
    """
    masses = [float(m) for m, _, _ in rows]
    wide = len(rows[0][1])
    y = [float(x) for _, p, _ in rows for x in p] + [float(x) for _, _, v in rows for x in v]
    size = float(SIZE) * 1.01
    now, step, steps = 0.0, 1e-4, 0
    first = _rate(y, masses, wide)
    while now < until:
        if steps >= STEPS:
            return "slow", now, steps
        stages = [first]
        for s in range(1, 7):
            point = [
                value + step * sum(a * k[n] for a, k in zip(_A[s], stages, strict=True))
                for n, value in enumerate(y)
            ]
            stages.append(_rate(point, masses, wide))
        error = max(
            abs(step * sum(e * k[n] for e, k in zip(_E, stages, strict=True)))
            for n in range(len(y))
        )
        if error <= TOLERANCE:
            now, y, first, steps = now + step, point, stages[6], steps + 1
            least, leaver = _seen(y, masses, wide)
            if least <= size:
                return "hit", now, steps
            if leaver is not None:
                return "leaves", now, steps
        step *= min(4.0, max(0.2, 0.9 * (TOLERANCE / max(error, 1e-300)) ** 0.2))
        if step < 1e-13:
            return "hit", now, steps
    return "none", now, steps


def _guessed(args):
    number, delta, k, until = args
    kind, when, steps = guess(near(number, delta, k), until)
    return [number, str(delta), k, kind, f"{when:.3f}", steps]


# --- 2. The proof, with exact bounds. ---


class _Late(Exception):
    """A neighbour took longer than allowed."""


def _alarm(signum, frame):
    raise _Late


def _proved(args):
    number, delta, k, guessed, seconds = args
    signal.signal(signal.SIGALRM, _alarm)
    began = time.time()
    row = [number, str(delta), k, guessed]
    signal.alarm(seconds)
    try:
        got = any_start_map.LOADED["any"].what_happens_to(near(number, delta, k), SIZE, first=True)
        who = got.leaver if got.kind == "leaves" else " ".join(map(str, got.pair or ()))
        row += [got.kind, who, f"{float(got.time.value):.6g}", got.steps, got.bits]
    except _Late:
        row += ["late", "", "", "", ""]
    finally:
        signal.alarm(0)
    return [*row, round(time.time() - began)]


def themselves(guesses=GUESSES):
    """The starts that a float run guessed to end themselves, as `soonest` gives neighbours."""
    with guesses.open(newline="") as file:
        return {
            (int(row["number"]), "1"): [(float(row["time"]), 0, row["guess"])]
            for row in csv.DictReader(file)
            if row["guess"] in ("leaves", "hit") and row["k"] == "0"
        }


def soonest(each, guesses=GUESSES):
    """For each start and delta, the `each` neighbours that a float run guessed to end soonest."""
    found = {}
    with guesses.open(newline="") as file:
        for row in csv.DictReader(file):
            if row["guess"] in ("leaves", "hit") and row["k"] != "0":
                key = int(row["number"]), row["delta"]
                found.setdefault(key, []).append((float(row["time"]), int(row["k"]), row["guess"]))
    return {key: sorted(some)[:each] for key, some in found.items()}


def write_witnesses(rows, table):
    """The exact numbers of each start and of its neighbours that were proved to leave or hit."""
    where = WITNESSES if table == TABLE else table.with_name(f"witnesses of {table.name}")
    with where.open("w", newline="") as file:
        table = csv.writer(file, lineterminator="\n")
        names = ["number", "delta", "k", "body", "mass", "place", "velocity"]
        table.writerow([*names, "place of the neighbour", "velocity of the neighbour"])
        for number, delta, k, _, answer, *_ in sorted(rows, key=lambda r: (r[0], Fraction(r[1]))):
            if answer not in ("leaves", "hit"):
                continue
            pairs = zip(near(number, 0, 0), near(number, Fraction(delta), k), strict=True)
            for body, ((mass, place, speed), (_, moved, faster)) in enumerate(pairs):
                cells = [" ".join(map(str, arrow)) for arrow in (place, speed, moved, faster)]
                table.writerow([number, delta, k, body, mass, *cells])


def main():
    """Guess in floats, or prove what was guessed with exact bounds."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--guess", action="store_true")
    parser.add_argument("--prove", action="store_true")
    parser.add_argument("--neighbours", type=int, default=12, help="how many for each delta")
    parser.add_argument("--until", type=float, default=600.0, help="how long a float run goes")
    parser.add_argument("--each", type=int, default=1, help="how many to prove for each delta")
    parser.add_argument("--seconds", type=int, default=1800, help="longest time for one proof")
    parser.add_argument("--starts", type=int, nargs="+", help="only these starts")
    parser.add_argument("--add", action="store_true", help="keep the rows that the table has")
    parser.add_argument("--itself", action="store_true", help="prove the starts, not neighbours")
    parser.add_argument("--processes", type=int, default=8)
    parser.add_argument("--guesses", type=Path, default=GUESSES, help="the table of guesses")
    parser.add_argument("--table", type=Path, default=TABLE, help="where the proofs go")
    given = parser.parse_args()
    numbers = given.starts or open_starts()
    DATA.mkdir(parents=True, exist_ok=True)
    if given.guess:
        jobs = [(n, Fraction(1), 0, given.until) for n in numbers]
        jobs += [
            (n, delta, k, given.until)
            for n in numbers
            for delta in DELTAS
            for k in range(1, given.neighbours + 1)
        ]
        rows = []
        with Pool(given.processes) as pool:
            for row in pool.imap_unordered(_guessed, jobs, chunksize=1):
                rows.append(row)
                print(f"{len(rows)}/{len(jobs)}", *row, flush=True)
        with given.guesses.open("w", newline="") as file:
            table = csv.writer(file, lineterminator="\n")
            table.writerow(["number", "delta", "k", "guess", "time", "steps"])
            table.writerows(sorted(rows, key=lambda r: (r[0], Fraction(r[1]), r[2])))
        print(f"{len(rows)} float runs to {given.until} s")
    if given.prove:
        any_start_map.load()
        asked = themselves(given.guesses) if given.itself else soonest(given.each, given.guesses)
        jobs = [
            (number, Fraction(delta), k, kind, given.seconds)
            for (number, delta), some in asked.items()
            if number in numbers
            for _, k, kind in some
        ]
        rows = []
        with Pool(given.processes) as pool:
            for row in pool.imap_unordered(_proved, jobs, chunksize=1):
                rows.append(row)
                print(f"{len(rows)}/{len(jobs)}", *row, flush=True)
        if given.add:
            with given.table.open(newline="") as file:
                old = [[int(r[0]), r[1], int(r[2]), *r[3:]] for r in list(csv.reader(file))[1:]]
            rows = old + [row for row in rows if row[:3] not in [one[:3] for one in old]]
        with given.table.open("w", newline="") as file:
            table = csv.writer(file, lineterminator="\n")
            names = ["number", "delta", "k", "guess", "answer", "who", "sure at (s)", "steps"]
            table.writerow([*names, "bits", "seconds"])
            table.writerows(sorted(rows, key=lambda r: (r[0], Fraction(r[1]), r[2])))
        if not given.itself:
            write_witnesses(rows, given.table)


if __name__ == "__main__":
    main()
