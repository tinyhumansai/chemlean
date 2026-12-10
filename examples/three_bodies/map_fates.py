"""Measure how many starts `fate` settles, on a well-known plane of starts of three equal bodies.

Every mass is 1 and gravity has strength 1. The bodies start in a line, at (-1, 0), (1, 0), and
(0, 0). The first two move with velocity (a, b), and the third with (-2a, -2b). The starts are the
middles of the cells of a square grid, with a and b between 0 and 1, so each start stands for the
same area and no start lies on an edge, where bodies are sure to collide. `a` and `b` are fractions.

For each start there are two answers:

- the *proposal* is from an ordinary method with rounded numbers (Dormand and Prince, 1980), which
  proves nothing. It also guesses how many steps `fate` would need;
- the *answer* is from `fate` in `three_body_fates.chem.py`, which comes with a proof.

Run it from the root of the repository. It first gives every start the same number of steps:

    nice -n 10 uv run python examples/three_bodies/map_fates.py run --grid 40 --steps 2000

Then it can give more steps to the starts that the proposal says need no more than that, and report:

    nice -n 10 uv run python examples/three_bodies/map_fates.py deepen --steps 4000
    nice -n 10 uv run python examples/three_bodies/map_fates.py deepen --steps 6000
    uv run python examples/three_bodies/map_fates.py control
    uv run python examples/three_bodies/map_fates.py report

Each answer is saved as soon as it is there, and a run that is started again goes on from there.
Starts are taken in a random order (the same one each time), so a run that is cut short is still a
fair sample. The columns of the table are explained in `notes/6-how-many-starts-are-settled.md`.
"""

import argparse
import csv
import math
import random
import time
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
PROGRAM = HERE / "three_body_fates.chem.py"
TABLE = HERE / "data" / "fates_of_equal_masses.csv"
COLUMNS = (
    "a",
    "b",
    "verdict",
    "leaver",
    "steps",
    "bits",
    "time",
    "speed",
    "reason",
    "budget",
    "seconds",
    "guess_leaver",
    "guess_steps",
    "guess_time",
    "closest",
)
ENDLESS = "restarted without end"
MOST_BITS = 3  # No run may have more digits than this many times the first.
PAIRS = ((0, 1), (0, 2), (1, 2))
FAR = 20000  # How many steps of `fate` the proposal looks ahead.


# --- The proposal, with rounded numbers. ---


def _rates(state):
    """How fast the places and velocities change: x, y of each body, then its velocity."""
    pulls = [0.0] * 6
    for i, j in PAIRS:
        x, y = state[2 * j] - state[2 * i], state[2 * j + 1] - state[2 * i + 1]
        square = x * x + y * y
        cube = square * math.sqrt(square)
        x, y = x / cube, y / cube
        pulls[2 * i] += x
        pulls[2 * i + 1] += y
        pulls[2 * j] -= x
        pulls[2 * j + 1] -= y
    return state[6:] + pulls


_STAGES = (
    (1 / 5,),
    (3 / 40, 9 / 40),
    (44 / 45, -56 / 15, 32 / 9),
    (19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729),
    (9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656),
    (35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84),
)
_DOUBT = (71 / 57600, 0.0, -71 / 16695, 71 / 1920, -17253 / 339200, 22 / 525, -1 / 40)


def _move(state, first, step):
    """One step of Dormand and Prince: the new state, its rates, and a guess at the error."""
    slopes, new = [first], state
    for row in _STAGES:
        new = [
            s + step * sum(c * k[n] for c, k in zip(row, slopes, strict=True) if c)
            for n, s in enumerate(state)
        ]
        slopes.append(_rates(new))
    doubt = max(
        abs(step * sum(c * k[n] for c, k in zip(_DOUBT, slopes, strict=True))) for n in range(12)
    )
    return new, slopes[-1], doubt


def _plan(state):
    """The length of the step that `fate` would take here, and the shortest distance."""
    far, pace, pull = {}, {}, [0.0] * 3
    for i, j in PAIRS:
        far[i, j] = math.hypot(*(state[2 * j + k] - state[2 * i + k] for k in (0, 1)))
        pace[i, j] = math.hypot(*(state[6 + 2 * j + k] - state[6 + 2 * i + k] for k in (0, 1)))
        pull[i] += 4.32 / far[i, j] ** 2
        pull[j] += 4.32 / far[i, j] ** 2
    reach = min(
        far[i, j]
        / (2 * (pace[i, j] + math.sqrt(pace[i, j] ** 2 + (pull[i] + pull[j]) * far[i, j] / 2)))
        for i, j in PAIRS
    )
    return reach / 4, min(far.values())


def _leaver(state, energy):
    """The body that `least_speed` would call thrown out, for masses of 1, or `None`."""
    sizes = {
        3 - i - j: math.hypot(*(state[2 * j + k] - state[2 * i + k] for k in (0, 1)))
        for i, j in PAIRS
    }
    third = min(sizes, key=lambda i: sizes[i])
    near = sizes[third]
    one, other = (i for i in range(3) if i != third)
    if not 2 * near < min(sizes[one], sizes[other]):
        return None
    away = [
        state[n + 2 * third + k] - (state[n + 2 * one + k] + state[n + 2 * other + k]) / 2
        for n in (0, 6)
        for k in (0, 1)
    ]
    far = math.hypot(away[0], away[1])
    leaving = (away[0] * away[2] + away[1] * away[3]) / far
    if not leaving > 0:
        return None
    for part in (8, 4, 2):
        reach = far / part
        kept = leaving**2 - 6 / (far - reach)
        if near < reach and kept > 0:
            bound = kept / 3 - 2 / (far - reach) - energy
            if bound > 0 and 1 / bound < reach:
                return third
    return None


def propose(a, b, steps=FAR, fine=1e-12):
    """Follow a start with rounded numbers: who leaves, after how many steps of `fate`, and when.

    It gives up after about as many steps as `fate` would take in `steps`.
    """
    a, b = float(a), float(b)
    state = [-1.0, 0.0, 1.0, 0.0, 0.0, 0.0, a, b, a, b, -2 * a, -2 * b]
    energy = 3 * (a * a + b * b) - 2.5
    rates, passed, count, closest, step = _rates(state), 0.0, 0.0, 1.0, 1e-3
    while count < steps and step > 1e-15:
        planned, near = _plan(state)
        closest = min(closest, near)
        new, slope, doubt = _move(state, rates, step)
        if doubt <= fine:
            passed, count, state, rates = passed + step, count + step / planned, new, slope
            leaver = _leaver(state, energy)
            if leaver is not None:
                return leaver, math.ceil(count), passed, closest
        step *= min(4.0, max(0.2, 0.9 * (fine / (doubt + 1e-30)) ** 0.2))
    return None, math.ceil(count), passed, closest


# --- The answer, with a proof. ---

_LOADED = {}


def _program():
    """What `three_body_fates.chem.py` defines, without running its theorems."""
    if not _LOADED:
        import chemlean.checker as checker

        source = PROGRAM.read_text().split("# --- What was checked. ---")[0]
        result = checker.check(source, str(PROGRAM))
        if result.problems:
            raise SystemExit(f"{PROGRAM} has problems: {result.problems}")
        _LOADED.update(result.names)
    return _LOADED


def plane(a, b):
    """The places and velocities of the three bodies, as exact numbers."""
    return (((-1, 0), (a, b)), ((1, 0), (a, b)), ((0, 0), (-2 * a, -2 * b)))


def _watched():
    """`fate`, and the list of the runs it has started.

    `fate` starts over with more digits whenever its bounds grow too wide. In a very close approach
    that can happen at the same step however many digits it has, and then it would never end. So
    this refuses to start over once more digits got it less than 8 steps further, or once it asks
    for more than `MOST_BITS` times the digits it began with. That can only turn an answer
    into "undecided", and never changes what is proved.
    """
    names = _program()
    scope, runs = names["fate"].__globals__, []
    whole = _LOADED.setdefault(" run", scope["_Run"])

    class Watched(whole):
        def __init__(self, bodies, strength, bits):
            stuck = len(runs) > 1 and runs[-1].steps < runs[-2].steps + 8
            if stuck or (runs and bits > MOST_BITS * runs[0].unit):
                raise NoHelp
            super().__init__(bodies, strength, bits)
            runs.append(self)

    scope["_Run"] = Watched
    return names["fate"], runs


class NoHelp(Exception):
    """More digits did not get `fate` any further."""


def certify(rows, steps):
    """Ask `fate` about three bodies of mass 1, given as places and velocities."""
    from chemlean import quantity

    body, (fate, runs) = _program()["body"], _watched()
    length, speed, mass = quantity("1 m"), quantity("1 m/s"), quantity("1 kg")
    bodies = [
        body(mass, [Fraction(x) * length for x in place], [Fraction(v) * speed for v in go])
        for place, go in rows
    ]
    strength = quantity("1 m^3 kg^-1 s^-2")
    try:
        answer = fate(bodies, strength, steps, bits=150 + steps // 10)
    except NoHelp:
        last = runs[-1]
        return SimpleNamespace(
            verdict="undecided",
            reason=ENDLESS,
            leaver=None,
            speed=None,
            steps=last.steps,
            bits=runs[0].unit,
            time=last.clock(),
        )
    return answer


def _job(job):
    """One row of the table."""
    a, b, steps = job
    began = time.time()
    answer = certify(plane(a, b), steps)
    row = {
        "a": a,
        "b": b,
        "verdict": answer.verdict,
        "leaver": "" if answer.leaver is None else answer.leaver,
        "steps": answer.steps,
        "bits": answer.bits,
        "time": f"{float(answer.time.value):.4f}",
        # Rounded down, so that it is still a speed that the body never goes below.
        "speed": "" if answer.speed is None else math.floor(answer.speed.least * 1000) / 1000,
        "reason": "" if answer.verdict != "undecided" else answer.reason,
        "budget": steps,
        "seconds": round(time.time() - began),
    }
    if answer.verdict == "flies apart":
        return row
    leaver, count, passed, closest = propose(a, b)
    return row | {
        "guess_leaver": "" if leaver is None else leaver,
        "guess_steps": count,
        "guess_time": f"{passed:.4f}",
        "closest": f"{closest:.1e}",
    }


# --- The table. ---


def read(path=TABLE):
    """The rows of the table, by start."""
    if not path.exists():
        return {}
    with path.open() as file:
        return {(Fraction(r["a"]), Fraction(r["b"])): r for r in csv.DictReader(file)}


def write(rows, path=TABLE):
    """Write the whole table, in order."""
    path.parent.mkdir(exist_ok=True)
    new = path.with_suffix(".new")
    with new.open("w", newline="") as file:
        table = csv.DictWriter(file, COLUMNS, lineterminator="\n")
        table.writeheader()
        table.writerows(rows[key] for key in sorted(rows))
    new.replace(path)


def work(jobs, processes, minutes):
    """Do these jobs, save each answer at once, and start no new one when the time is up."""
    rows, stop = read(), time.time() + 60 * minutes
    random.Random(6).shuffle(jobs)

    def until():
        for job in jobs:
            if time.time() > stop:
                return
            yield job

    # `imap` would take all the jobs at once, so each process asks for one when it is free.
    with Pool(processes) as pool:
        waiting, source = [], until()
        while True:
            while len(waiting) < processes and (job := next(source, None)):
                waiting.append(pool.apply_async(_job, (job,)))
            if not waiting:
                break
            ready = [w for w in waiting if w.ready()]
            waiting = [w for w in waiting if w not in ready]
            for done in ready:
                row = done.get()
                rows[Fraction(row["a"]), Fraction(row["b"])] = row
            if ready:
                write(rows)
            else:
                time.sleep(0.2)
    print(f"{len(rows)} starts in {TABLE}")


def cells(grid):
    """The middles of the cells of the grid."""
    middles = [Fraction(2 * n + 1, 2 * grid) for n in range(grid)]
    return [(a, b) for a in middles for b in middles]


def control(processes, steps, count=12):
    """Check that a start that is moved, turned, or renamed gets the same answer.

    A mirror takes (a, b) to (-a, b) with the first two bodies renamed, or to (a, -b). The last one
    turns the plane by the angle of a 3-4-5 triangle, moves it, and renames every body. Its numbers
    are rounded differently, so only the error bounds, and not the digits, are the same.
    """
    rows = read()
    known = [
        k
        for k in sorted(rows)
        if rows[k]["verdict"] != "flies apart" and int(rows[k]["budget"]) <= steps
    ]
    settled = [k for k in known if rows[k]["verdict"] == "thrown out"]
    rest = [k for k in known if rows[k]["verdict"] == "undecided"]
    chosen = random.Random(1).sample(settled, count) + random.Random(2).sample(rest, count // 3)
    c, s = Fraction(3, 5), Fraction(4, 5)

    def turned(a, b):
        one, two, three = (
            (
                (c * x - s * y + 7, s * x + c * y - 2),
                (c * u - s * v + Fraction(1, 3), s * u + c * v),
            )
            for (x, y), (u, v) in plane(a, b)
        )
        return three, one, two

    changes = (
        ("left for right", lambda a, b: plane(-a, b), (1, 0, 2)),
        ("up for down", lambda a, b: plane(a, -b), (0, 1, 2)),
        ("turned and renamed", turned, (1, 2, 0)),
    )
    jobs = [(change[1](*k), int(rows[k]["budget"])) for k in chosen for change in changes]
    with Pool(processes) as pool:
        answers = iter(pool.starmap(certify, jobs, chunksize=1))
    wrong = 0
    for key in chosen:
        row = rows[key]
        for name, _, renamed in changes:
            got = next(answers)
            leaver = None if row["leaver"] == "" else renamed[int(row["leaver"])]
            # The step rule rounds its lengths, so the clock can differ in its far digits.
            same = (got.verdict, got.leaver, got.steps) == (
                row["verdict"],
                leaver,
                int(row["steps"]),
            )
            wrong += not same
            print(*key, name, got.verdict, got.leaver, got.steps, "same" if same else f"NOT {row}")
    print(f"{len(jobs)} controls, {wrong} differ")


def report():
    """Print the shares, and where the proposal and the answer differ."""
    rows = list(read().values())
    count = len(rows)
    bound = [r for r in rows if r["verdict"] != "flies apart"]
    thrown = [r for r in bound if r["verdict"] == "thrown out"]
    print(f"{count} starts, {count - len(bound)} fly apart, {len(bound)} bound")
    print("budget  flies apart  thrown out  undecided  thrown out of the bound  proposal says")
    for budget in (250, 500, 750, 1000, 1500, 2000, 3000, 4000, 6000, 8000, 12000, 20000):
        done = sum(int(r["steps"]) <= budget for r in thrown)
        guessed = sum(r["guess_leaver"] != "" and int(r["guess_steps"]) <= budget for r in bound)
        shares = (count - len(bound), done, len(bound) - done)
        print(
            f"{budget:6}",
            *(f"{n / count:11.1%}" for n in shares),
            f"{done / len(bound):11.1%} ({done}) {guessed / len(bound):11.1%} ({guessed})",
        )
    print("budgets used", Counter(r["budget"] for r in bound))
    print("who leaves", Counter(r["leaver"] for r in thrown))
    print("why undecided", Counter(r["reason"] for r in bound if r["reason"]))
    print("bits", Counter((r["budget"], r["bits"], r["verdict"]) for r in bound))
    for name in ("time", "steps", "speed", "seconds"):
        values = sorted(float(r[name]) for r in thrown)
        if values:
            parts = [values[int(q * (len(values) - 1))] for q in (0, 0.25, 0.5, 0.75, 1)]
            print(f"{name} of those thrown out: least, quarters, most", parts)
    print("processor hours", sum(int(r["seconds"]) for r in rows) / 3600)
    kinds = Counter()
    for r in bound:
        kind = compare(r)
        kinds[r["verdict"] + (" (endless)" if r["reason"] == ENDLESS else ""), kind] += 1
        if kind == "differs":
            print("differs:", *(f"{k}={r[k]}" for k in COLUMNS if k not in ("reason", "seconds")))
    print("the proposal next to the answer, after the same steps", kinds)


def compare(row):
    """Whether the proposal says the same as the answer, after the same number of steps.

    `fate` looks for a fate after every 8 steps only, and the proposal always, so up to 8 steps of
    delay are not a difference.
    """
    guess, steps = row["guess_leaver"], int(row["steps"])
    if row["verdict"] == "thrown out":
        same = guess == row["leaver"] and abs(int(row["guess_steps"]) - steps) <= 8
    else:
        same = guess == "" or int(row["guess_steps"]) > steps - 8
    return "same" if same else "differs"


def main():
    """Read the command line."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("what", choices=("run", "deepen", "control", "report"))
    parser.add_argument("--grid", type=int, default=40, help="cells along each side")
    parser.add_argument("--steps", type=int, default=2000, help="the budget for each start")
    parser.add_argument("--processes", type=int, default=40)
    parser.add_argument("--minutes", type=float, default=60, help="start nothing new after this")
    given = parser.parse_args()
    rows = read()
    if given.what == "run":
        jobs = [(a, b, given.steps) for a, b in cells(given.grid) if (a, b) not in rows]
        work(jobs, given.processes, given.minutes)
    elif given.what == "deepen":
        jobs = [
            (a, b, given.steps)
            for (a, b), r in rows.items()
            if r["verdict"] == "undecided"
            and r["reason"] != ENDLESS
            and r["guess_leaver"] != ""
            and int(r["budget"]) < given.steps
            and int(r["guess_steps"]) <= given.steps
        ]
        work(jobs, given.processes, given.minutes)
    elif given.what == "control":
        control(given.processes, given.steps)
    else:
        report()


if __name__ == "__main__":
    main()
