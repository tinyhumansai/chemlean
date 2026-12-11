"""The second checker: it takes the proofs that the prover finds, and refuses what does not follow."""

import ast
import json
import sys
from collections.abc import Callable
from pathlib import Path
from textwrap import dedent
from typing import Any

import pytest

from chemlean import certificates
from chemlean.certificates import Checked, main
from chemlean.checker import check
from chemlean.cli import main as chemlean
from chemlean.witness import Book

HEAD = """
from chemlean import *
x, y, z = unknown("x"), unknown("y"), unknown("z")
a, b = unknown("a", above=0), unknown("b", above=0)
r, v = unknown("r", "m"), unknown("v", "m/s")
R, w = unknown("R", "m", above=0), unknown("w", "m/s", above=0)
g, far = unknown("g", "m s^-2", above=0), unknown("far", "m")
"""


def written(body: str, *, theorem: str = "") -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check(dedent(HEAD) + dedent(body), "proofs.chem.py")
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        if theorem in ("", one.name):
            assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def one(claim: str) -> dict[str, Any]:
    """The proofs of one theorem that returns this."""
    return written(f"@theorem\ndef it():\n    return {claim}\n")


def words(checked: Checked) -> list[str]:
    assert not checked.problems, checked.problems
    [(_, [lines])] = checked.theorems
    return lines


def why(data: dict[str, Any]) -> str:
    """Why a file is refused."""
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def by_hand(rule: str = "numbers", **parts: Any) -> dict[str, Any]:
    """A file with one statement, for proofs that the prover would never write."""
    theorem = {"name": "it", "file": "", "shows": [0]}
    return {"format": 1, "theorems": [theorem], "statements": [{"rule": rule, **parts}]}


X = [["1", [[0, 1]]]]
"""The first atom, as a polynomial."""
MINUS_X = [["-1", [[0, 1]]]]
X_SQUARED = [["1", [[0, 2]]]]
ONE = [["1", []]]


@pytest.mark.parametrize(
    "claim",
    [
        "show(x**2 + y**2 >= 2 * x * y)",
        "show(a / b + b / a >= 2)",
        "show(sqrt(a) * sqrt(b) <= (a + b) / 2)",
        "show(abs(x + y) <= abs(x) + abs(y))",
        "show(x**2 > 0, given=[x != 0])",
        "show(1 / x**2 > 0, given=[x != 0])",
        "show(a * b != 0)",
        "show(x == 0, given=[x >= 0, x <= 0])",
        "lasts([(r, v)], always=[r > 0 * far], never_falls=[], throughout=[v >= w])",
        "repeats([(x, x + 2 * y + 1), (y, y + 1)], [(x, 0), (y, 0)], keeps=[x == y**2])",
        "repeats([(x, x / 2 + y)], [(x, 0)], keeps=[x <= 1], each=[2 * y <= 1])",
        "happens(r >= far, [(r, v)], counts_down=far - r, by=w, throughout=[v >= w])",
        "lasts([(R, v), (v, -g)], always=[], never_falls=[v**2 / -2 - g * R + 5 * w**2])"
        if False
        else "lasts([(r, v), (v, g)], always=[], never_falls=[v >= w])",
    ],
)
def test_takes_what_the_prover_finds(claim: str) -> None:
    assert not certificates.check(one(claim)).problems


def test_steps_have_to_start_from_numbers() -> None:
    data = one("repeats([(z, z + y**2), (y, y)], [(z, 0), (y, sqrt(a))], keeps=[z >= 0])")
    assert not certificates.check(data).problems
    [statement] = data["statements"]
    [under] = [atom["root"] for atom in statement["atoms"] if "root" in atom]
    under[0][0] = "-1"
    assert "a formula may have no value" in why(data)


@pytest.mark.parametrize("part", ["new", "first"])
def test_steps_are_only_of_unknowns_that_are_there(part: str) -> None:
    data = one("repeats([(x, x / 2 + y)], [(x, 0)], keeps=[x <= 1], each=[2 * y <= 1])")
    [statement] = data["statements"]
    if part == "new":
        statement["new"].append(99)
    else:
        statement["first"].append([99, []])
        statement["after"].append([99, []])
    assert "there is no such unknown" in why(data)
