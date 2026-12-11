"""Can KAM show that one of the 195 starts that are left stays together? Where each one sits.

Note 9 asks this. KAM theorems for three bodies perturb from two Kepler motions, one inside the
other: a pair, and the third going round the pair's middle. `kam_map.py` measures, for each of the
195 starts of `data/what_staying_needs.csv`, how near its start is to that, in exact fractions,
and writes `data/kam_for_the_195.csv`. Here those rows are judged with fractions only.

```text
What a KAM theorem asks                    The 195
a small mass ratio mu, below a number      mu >= 3/880 for all. The only number known for the
(planetary: Arnold, Fejoz, Chierchia and   full problem is near 1e-85 (Castan 2017). The others
Pinzari; one heavy body)                   say "small enough", with no number
two nested Kepler ellipses, with a small   nested now (q < 1): 65, of which 46 are not settled.
ratio alpha of their sizes (hierarchical:  "Small enough" has no number in any theorem read
Fejoz 2002, Zhao 2015; any masses)         (note 9), so it can be checked for no start
a start ON a torus                         no finite calculation decides it (note 9, part 3)
```

So **no start of the 195 has a KAM route whose hypotheses can be checked**, and 130 of them are
not even near two nested Kepler motions now. This proves no start to stay or to leave.

**What a reader has to check.** That the rows are what `kam_map.py` wrote, and its formulas for the
Kepler elements (in its docstring). The degrees of freedom and the bound on mu are shown here.
"""

import csv
from fractions import Fraction
from pathlib import Path

from chemlean import *

_HERE = Path(__file__).resolve().parent
_TABLE = _HERE / "data" / "kam_for_the_195.csv"
CASTAN = Fraction(1, 10**85)  # Castan 2017, abstract: a mass ratio "close to 10-85".


# --- 1. How many free numbers, and why a torus fences only with two. ---


def free_numbers(directions):
    """Degrees of freedom of three bodies in the plane (2) or in space (3), reduced.

    3 d places, less d for the centre at rest, less the turns that the spin lets one divide out
    when it is not 0: 1 in the plane, 2 in space (Jacobi's elimination of the nodes; Chierchia and
    Pinzari 2011 count 3n - 2 for n = 2 planets in space after the total reduction).
    """
    turns = {2: 1, 3: 2}[directions]
    return 3 * directions - directions - turns


@theorem
def a_torus_cuts_an_energy_level_in_two_only_with_two_free_numbers():
    """With d free numbers a level of energy has 2 d - 1 dimensions and a KAM torus has d.

    A surface cuts a space in two only if it has one dimension less, so only if d = 2. The plane
    problem has d = 3 and the space problem d = 4, so no torus fences in either. (The geometry is
    textbook; Cheng and Xue 2024 say it so: "codimension n - 1 > 1 ... the complement of the union
    of the KAM tori is connected".)
    """
    fences = [d for d in range(1, 10) if 2 * d - 1 - d == 1]
    return fences == [2] and free_numbers(2) == 3 and free_numbers(3) == 4


_low, _mid, _high = unknown("lightest", above=0), unknown("middle", above=0), unknown("heaviest")


@theorem
def a_drawn_start_has_mu_at_least_one_in_500():
    """mu = (two lighter masses) / heaviest >= 1/500 for every start that `any_start_map` draws.

    It draws each mass as a whole number of 1/1000 from 1/1000 to 1, and then divides all three by
    their sum, which leaves mu as it is. So mu is at least (1/1000 + 1/1000) / 1.
    """
    with given(_low >= Fraction(1, 1000), _mid >= Fraction(1, 1000), _high <= 1, _high > 0):
        return show(500 * (_low + _mid) >= _high)


# --- 2. The table. ---


class _Bounds:
    """Two fractions with the true number between them, or none if the cell is empty."""

    def __init__(self, least, most):
        self.least = Fraction(least) if least else None
        self.most = Fraction(most) if most else None


def rows():
    """The rows of `data/kam_for_the_195.csv`, with bounds made of fractions."""
    found = []
    with _TABLE.open(newline="") as file:
        for row in csv.DictReader(file):
            for key in ("E in", "E out", "alpha", "e in", "e out", "q"):
                row[key] = _Bounds(row[f"{key} least"], row[f"{key} most"])
            row["mu"] = Fraction(row["mu"])
            found.append(row)
    return found


def judged(row):
    """The class of a row, from its bounds alone, as `kam_map.best` names it."""
    if row["q"].most is not None and row["q"].most < 1:
        return "nested"
    if row["E in"].most < 0 and row["E out"].most < 0:
        return "split, ellipses cross"
    return "no split"


def settled(row):
    """Whether the two-hour runs settled the start for ever: one leaves, or two hit."""
    return row["settled"] in ("leaves", "hit")


@theorem
def every_class_follows_from_its_bounds():
    """The class that the map wrote is the one that its own bounds give, for all 195."""
    table = rows()
    return len(table) == 195 and all(judged(row) == row["class"] for row in table)


@theorem
def no_start_has_a_mass_ratio_that_a_known_number_covers():
    """mu >= 3/880 for every one of the 195; Castan's 1e-85 is smaller by more than 80 powers of 10.

    Arnold, Fejoz, and Chierchia and Pinzari give no number; Henon put what Arnold's proof gives at
    about 1e-333 (as Celletti and Chierchia 2006 report). So the planetary theorems are of no use
    here, whatever the shape of the start.
    """
    table = rows()
    least = min(row["mu"] for row in table)
    return (
        least == Fraction(3, 880)
        and least > CASTAN * 10**80
        and a_drawn_start_has_mu_at_least_one_in_500()
    )


@theorem
def most_starts_are_not_near_two_nested_kepler_motions():
    """130 of the 195 are not two nested Kepler ellipses now: no pairing has q < 1 surely.

    1 has no pairing where both Kepler energies are below 0; 129 have one, but the ellipses may
    cross. Of the 65 that are nested now, 19 were settled by the two-hour runs (they leave or hit),
    and 46 are not.
    """
    table = rows()
    count = {k: sum(judged(r) == k for r in table) for k in ("no split", "split, ellipses cross")}
    nested = [r for r in table if judged(r) == "nested"]
    return (
        count == {"no split": 1, "split, ellipses cross": 129}
        and len(nested) == 65
        and sum(not settled(r) for r in nested) == 46
    )


def candidates():
    """The nested starts that are not settled and lie in a plane, by q, the least first."""
    table = [r for r in rows() if judged(r) == "nested" and not settled(r) and r["plane"] == "yes"]
    return sorted(table, key=lambda r: r["q"].most)


def followed(number):
    """The joined bounds of `data/kam_follow_N.csv`: one row for each block of 1000 steps."""
    found = []
    with (_HERE / "data" / f"kam_follow_{number}.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            for key in ("alpha", "e in", "e out", "q"):
                row[key] = _Bounds(row[f"{key} least"], row[f"{key} most"])
            row["to"] = Fraction(row["to"])
            found.append(row)
    return found


@theorem
def the_ellipses_of_376_stayed_nested_while_they_were_followed():
    """Measured, and no proof of anything after: to 199.8 s, q < 1/6 and 0.055 < alpha < 0.056.

    `kam_map.py --follow 376` took 53,321 steps of `settled_by` to 199.886 s, about 23 turns of the
    outer Kepler ellipse and 1,580 of the inner one. At the end of every step q, the farthest reach
    of the pair over the nearest reach of the third, was between 0.1486 and 0.1506, and alpha
    between 0.0550 and 0.0557. Inside a step nothing is said. This says that 376 looks
    hierarchical for that long, which a KAM theorem would need, and not that any is met.
    """
    run = followed(376)
    return (
        len(run) == 54
        and run[-1]["to"] > 199
        and all(r["q"].most < Fraction(1, 6) for r in run)
        and all(Fraction(55, 1000) < r["alpha"].least for r in run)
        and all(r["alpha"].most < Fraction(56, 1000) for r in run)
    )


def _line(row):
    return (
        f"{row['number']:>5}  alpha {float(row['alpha'].most):.4f}  q {float(row['q'].most):.3f}"
        f"  e in {float(row['e in'].most):.3f}  e out {float(row['e out'].most):.3f}"
        f"  mu {float(row['mu']):.3f}  {row['settled']}"
    )


# Prints:
# Classes of the 195, and how many the two-hour runs left open:
#   no split                  1 (open 0)
#   split, ellipses cross   129 (open 48)
#   nested                   65 (open 46)
# least mu: 3/880; the least for which a KAM proof gives a number: 1e-85
# Nested, open, in a plane (3 free numbers), by q (upper bounds):
#     376  alpha 0.0555  q 0.150  e in 0.736  e out 0.358  mu 0.909  late
#    1101  alpha 0.0142  q 0.152  e in 0.925  e out 0.820  mu 0.303  late
#    1098  alpha 0.0230  q 0.157  e in 0.836  e out 0.731  mu 0.291  late
@main
def where_the_195_sit():
    table = rows()
    print("Classes of the 195, and how many the two-hour runs left open:")
    for kind in ("no split", "split, ellipses cross", "nested"):
        mine = [r for r in table if judged(r) == kind]
        print(f"  {kind:<22} {len(mine):>4} (open {sum(not settled(r) for r in mine)})")
    least = min(r["mu"] for r in table)
    print(f"least mu: {least}; the least for which a KAM proof gives a number: 1e-85")
    print("Nested, open, in a plane (3 free numbers), by q (upper bounds):")
    for row in candidates()[:3]:
        print("  " + _line(row))
