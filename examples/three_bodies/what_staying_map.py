"""Send the starts of `data/what_is_left.csv` to the claims of `what_staying_rests_on.chem.py`.

Writes `data/what_staying_needs.csv`, a row for each start that five minutes did not settle:

- `least S` is the larger of G P / (2 W) and the root of M c^2 / (2 P W). No smaller size holds
  them for ever. `most d` is G P / (2 W): the nearest two come this near. Rounded to print.
- `symmetry` is what `kept_by` finds, and `held by spin now` is what `spin_holds` finds.
- `what is left` and `claim` come from `what_is_left_to_show`. It says nothing about what happens.
- `settled` is the answer of `--settled`, a table of longer runs, if it is final.

Run it from the root of the repository:

    nice -n 10 uv run python examples/three_bodies/what_staying_map.py
"""

import argparse
import csv
import math
from collections import Counter
from pathlib import Path

import any_start_map

from chemlean.library import check_once

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
PAIRS = ((0, 1), (0, 2), (1, 2))


def bounds(rows):
    """G P / (2 W) and the root of M c^2 / (2 P W), as floats to print. G is 1."""
    masses = [float(m) for m, _, _ in rows]
    total, deep, products = sum(masses), 0.0, 0.0
    spin = [0.0, 0.0, 0.0]
    for i, j in PAIRS:
        both = masses[i] * masses[j]
        way = [float(b - a) for a, b in zip(rows[i][1], rows[j][1], strict=True)]
        pace = [float(b - a) for a, b in zip(rows[i][2], rows[j][2], strict=True)]
        way, pace = (x + [0.0] * (3 - len(x)) for x in (way, pace))
        products += both
        deep += both / math.hypot(*way) - both * sum(x * x for x in pace) / (2 * total)
        for k in range(3):
            a, b = (k + 1) % 3, (k + 2) % 3
            spin[k] += both / total * (way[a] * pace[b] - way[b] * pace[a])
    return products / (2 * deep), math.hypot(*spin) * math.sqrt(total / (2 * products * deep))


def main():
    """Ask about each start, save the rows, and print the counts."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--settled", type=Path, default=DATA / "any_start_longer.csv")
    parser.add_argument("--table", type=Path, default=DATA / "what_staying_needs.csv")
    given = parser.parse_args()
    asked = check_once(HERE / "what_staying_rests_on.chem.py").names
    with given.settled.open(newline="") as file:
        settled = {row["number"]: row["answer"] for row in csv.DictReader(file)}
    rows = []
    with (DATA / "what_is_left.csv").open(newline="") as file:
        for left in csv.DictReader(file):
            drawn = any_start_map.draw("litmas", int(left["number"]))
            start = asked["start"](drawn)
            found = asked["what_is_left_to_show"](start)
            pull, turn = bounds(drawn)
            answer = settled.get(left["number"], "")
            rows.append(
                {
                    "number": left["number"],
                    "directions": len(drawn[0][1]),
                    "leaf": left["leaf"],
                    "least S": f"{max(pull, turn):.4g}",
                    "most d": f"{pull:.4g}",
                    "symmetry": " ".join(map(str, found.kept)) or "none",
                    "held by spin now": " ".join(map(str, asked["spin_holds"](start))) or "none",
                    "what is left": found.reason,
                    "claim": found.claim,
                    "settled": answer if answer in ("hit", "leaves", "part", "stay") else "",
                }
            )
    with given.table.open("w", newline="") as file:
        table = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
    print(f"symmetry: {dict(Counter(row['symmetry'] for row in rows))}")
    for (reason, answer), count in sorted(
        Counter((row["what is left"], row["settled"] or "not settled") for row in rows).items()
    ):
        print(f"{reason}: {answer}: {count}")


if __name__ == "__main__":
    main()
