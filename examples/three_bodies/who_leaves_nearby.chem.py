"""How wide could J be? Near a start that is not settled, exact starts that leave or hit.

Leaf B of `the_end_state.chem.py` asks for a set J of states with the start x0 in it, which the
motion never leaves, and in which the three stay within a size and no two come within d. That file
says what J can be: a region round x0 on which some number is kept, or a surface of motions that
x0 lies on exactly. This file tests the first, for the starts that two hours did not settle.

**The step.** Every state of J stays, with no hit. So a start that leaves, or in which two come
within d, is not in J. If such a start y lies within delta of x0, in each place and each velocity,
then J does not hold the box of half-width delta round x0. A J for x0 has to leave y out.

**What is shown.** `who_leaves_nearby_map.py` moves each number of the places and velocities of a
start by -delta, 0, or +delta, for delta = 1/1000, 1/10^6, and 1/10^9, and keeps the masses. A
float run guesses which of these neighbours end soonest, and `any_start.what_happens_to` then
follows those with exact bounds. Its `leaves` and `hit` are proved, up to what `any_start` and
`general_theorem` say they rest on. They are in
[`data/who_leaves_nearby.csv`](data/who_leaves_nearby.csv), and the exact numbers of each such
neighbour, beside those of its start, in
[`data/who_leaves_nearby/witnesses.csv`](data/who_leaves_nearby/witnesses.csv).

- `each_neighbour_is_within_its_delta`: exact, from the numbers in the table.
- `the_quickest_are_proved_again_here`: the neighbours that took the fewest steps are followed
  again by this file. The others are read from the table and not run again, as that takes hours.
- `how_wide_j_could_be`: for each start, the least delta at which a neighbour was proved to leave
  or hit. No J for that start holds the box of that half-width round it.
- `some_of_the_starts_end_themselves`: a float run guessed that some of the starts end themselves,
  and the exact run agreed for those in [`themselves.csv`](data/who_leaves_nearby/themselves.csv)
  that say `leaves` or `hit`. Those starts are settled, and are no longer open at B.

**What this does not show.** Nothing here says that a start of the 195 leaves, or that it stays. A
neighbour has an energy and a spin of its own, so it is not on the level of energy and spin of its
start: a J that lies in that level alone is not judged. A surface of motions that x0 lies on
exactly, such as a torus, has no box in it and is not judged either. A start with no neighbour in
the table had none that was proved in the time given, which says nothing about the others.

**What a reader has to check.** That the rows are what the map wrote. That a start in the table is
`any_start_map.draw("litmas", number)`: the map writes both the start and its neighbour, and
`near` there makes one from the other. That `leaves` with `first` is enough: it says that the one
named leaves for good unless two of the three hit later, and both refute "stays with no hit".
"""

import csv
from collections import Counter
from fractions import Fraction
from pathlib import Path

from chemlean import *

_HERE = Path(__file__).resolve().parent
_any = use("any_start")

SIZE = Fraction(1, 1000)
DELTAS = (Fraction(1, 10**3), Fraction(1, 10**6), Fraction(1, 10**9))
AGAIN = 3  # How many neighbours this file follows again.


def _arrow(cell):
    return [Fraction(x) for x in cell.split()]


def proved():
    """The neighbours that were proved to leave or to hit, by (number, delta, k)."""
    with (_HERE / "data" / "who_leaves_nearby.csv").open(newline="") as file:
        return {
            (int(r["number"]), Fraction(r["delta"]), int(r["k"])): r
            for r in csv.DictReader(file)
            if r["answer"] in ("leaves", "hit")
        }


def tried():
    """How many neighbours were followed with exact bounds, and how many ran out of time."""
    with (_HERE / "data" / "who_leaves_nearby.csv").open(newline="") as file:
        rows = list(csv.DictReader(file))
    return len(rows), sum(r["answer"] == "late" for r in rows)


def witnesses():
    """For each (number, delta, k): the rows of the start, and those of the neighbour."""
    found = {}
    with (_HERE / "data" / "who_leaves_nearby" / "witnesses.csv").open(newline="") as file:
        for r in csv.DictReader(file):
            key = int(r["number"]), Fraction(r["delta"]), int(r["k"])
            start, moved = found.setdefault(key, ([], []))
            mass = Fraction(r["mass"])
            start.append((mass, _arrow(r["place"]), _arrow(r["velocity"])))
            moved.append(
                (mass, _arrow(r["place of the neighbour"]), _arrow(r["velocity of the neighbour"]))
            )
    return found


def open_starts():
    """The numbers of the starts that two hours had not settled when the neighbours were followed.

    Read from `data/who_leaves_nearby/open_when_run.csv`, which is the `late` and `waiting` rows of
    `any_start_longer.csv` as it was then (94). That file has been updated since, so it is not read
    for this: the neighbours were followed for these 94, and no others.
    """
    with (_HERE / "data" / "who_leaves_nearby" / "open_when_run.csv").open(newline="") as file:
        return [int(r["number"]) for r in csv.DictReader(file)]


def open_now():
    """The numbers of the starts that `any_start_longer.csv` has not settled now."""
    with (_HERE / "data" / "any_start_longer.csv").open(newline="") as file:
        return [
            int(r["number"]) for r in csv.DictReader(file) if r["answer"] in ("late", "waiting")
        ]


@theorem
def each_neighbour_is_within_its_delta():
    """Each neighbour that was proved has the masses of its start, and each number of its places
    and velocities is within delta of that of the start. Each has three bodies, and is not the
    start itself."""

    def close(start, moved, delta):
        return len(start) == len(moved) == 3 and all(
            abs(x - y) <= delta
            for (_, p, v), (_, q, w) in zip(start, moved, strict=True)
            for x, y in zip(p + v, q + w, strict=True)
        )

    found, rows = witnesses(), proved()
    return (
        len(rows) > 0
        and set(found) == set(rows)
        and all(key[1] in DELTAS for key in found)
        and all(close(start, moved, key[1]) for key, (start, moved) in found.items())
        and all(start != moved for start, moved in found.values())
    )


def quickest():
    """The `AGAIN` proved neighbours that took the fewest steps."""
    rows = proved()
    return sorted(rows, key=lambda key: (int(rows[key]["steps"]), key))[:AGAIN]


@theorem
def the_quickest_are_proved_again_here():
    """The neighbours that took the fewest steps, followed again: the same answer as in the table,
    with the same body that leaves, or the same two that hit."""
    rows, found = proved(), witnesses()

    def same(key):
        got = _any.what_happens_to(found[key][1], SIZE, first=True)
        who = str(got.leaver) if got.kind == "leaves" else " ".join(map(str, got.pair))
        return got.kind == rows[key]["answer"] and who == rows[key]["who"]

    return all(same(key) for key in quickest())


def least_delta(kinds=("leaves", "hit")):
    """For each start that has a proved neighbour of these kinds, the least delta of one."""
    least = {}
    for (number, delta, _), row in proved().items():
        if row["answer"] in kinds:
            least[number] = min(delta, least.get(number, delta))
    return least


def themselves():
    """The starts that were followed themselves, after a float run guessed that they end."""
    with (_HERE / "data" / "who_leaves_nearby" / "themselves.csv").open(newline="") as file:
        return {int(r["number"]): r for r in csv.DictReader(file)}


@theorem
def how_wide_j_could_be():
    """Each start with a proved neighbour is one that two hours did not settle. No J for it holds
    the box round it whose half-width is the least delta of such a neighbour.

    Joined by reading: a state of J stays with no hit, and the neighbour does not.
    """
    least, still = least_delta(), set(open_starts())
    return (
        len(still) == 94
        and len(least) > 0
        and set(least) <= still
        and set(least_delta(("leaves",))) <= set(least)
        and all(a <= b for n, b in least_delta(("leaves",)).items() for a in [least[n]])
    )


@theorem
def some_of_the_starts_end_themselves():
    """Each start that was followed itself is one of the 94, and for at least one the run ended
    with `leaves` or `hit`. Such a start is settled: it is refuted, as the 101 before it were.

    Read from the table, and not run again here: the shortest of these runs took over 40 minutes.
    """
    rows, still = themselves(), set(open_starts())
    return set(rows) <= still and any(r["answer"] in ("leaves", "hit") for r in rows.values())


def table():
    """The counts, and the starts for each least delta."""
    least, still, rows = least_delta(), open_starts(), proved()
    runs, late = tried()
    kinds = Counter(r["answer"] for r in rows.values())
    lines = [
        f"{len(still)} starts not settled; {runs} neighbours followed with exact bounds:",
        f"    {kinds['leaves']} leave, {kinds['hit']} hit, {late} ran out of time",
    ]
    for delta in DELTAS:
        some = sorted(n for n in still if n in least and least[n] == delta)
        reached = sum(1 for n in still if any(key[0] == n and key[1] == delta for key in rows))
        lines.append(
            f"delta {delta}: a neighbour proved for {reached} starts; the least delta of"
            f" {len(some)}"
        )
        for at in range(0, len(some), 18):
            lines.append("    " + " ".join(map(str, some[at : at + 18])))
    gone = least_delta(("leaves",))
    lines.append(
        f"by a neighbour that leaves alone, which needs no size of a hit: {len(gone)} starts;"
        f" at delta 1/10^9: {sum(1 for d in gone.values() if d == DELTAS[2])}"
    )
    since = sorted(set(still) - set(open_now()))
    lines.append(
        f"of these, {len(since)} are settled in the newest `any_start_longer.csv`: "
        + " ".join(map(str, since))
    )
    ended = {n: r["answer"] for n, r in themselves().items() if r["answer"] in ("leaves", "hit")}
    lines.append(
        "the start itself was proved to end: "
        + ", ".join(f"{n} ({kind})" for n, kind in sorted(ended.items()))
    )
    none = sorted(n for n in still if n not in least)
    lines.append(f"no neighbour proved: {len(none)}")
    for at in range(0, len(none), 18):
        lines.append("    " + " ".join(map(str, none[at : at + 18])))
    return "\n".join(lines)


# Prints:
#
#     94 starts not settled; 160 neighbours followed with exact bounds:
#         67 leave, 56 hit, 37 ran out of time
#     delta 1/1000: a neighbour proved for 31 starts; the least delta of 9
#         98 100 292 300 306 1149 1769 1799 1965
#     delta 1/1000000: a neighbour proved for 28 starts; the least delta of 9
#         341 379 422 882 1288 1652 1665 1867 1922
#     delta 1/1000000000: a neighbour proved for 24 starts; the least delta of 24
#         101 317 350 470 554 663 722 829 893 1072 1129 1181 1296 1390 1452 1484 1625 1749
#         1790 1835 1925 1949 1967 1991
#     by a neighbour that leaves alone, which needs no size of a hit: 30 starts; at delta 1/10^9: 14
#     of these, 5 are settled in the newest `any_start_longer.csv`: 1917 1925 1944 1949 1967
#     the start itself was proved to end: 1917 (hit), 1949 (leaves), 1991 (leaves)
#     no neighbour proved: 52
#         71 89 124 179 192 220 237 262 376 380 386 460 530 646 707 726 785 837
#         1059 1098 1101 1102 1126 1147 1185 1265 1306 1320 1329 1492 1502 1505 1522 1532 1544 1557
#         1564 1609 1614 1639 1641 1680 1739 1743 1772 1916 1917 1944 1947 1955 1987 1996
@main
def show_how_wide_j_could_be():
    """For each delta, the starts with a neighbour within it that leaves or hits."""
    print(table())
