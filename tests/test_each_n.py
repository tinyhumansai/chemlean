"""`for_each_n`: what holds for each n in a row, and one n that is large enough."""

import json
from textwrap import dedent
from typing import Any

import pytest

from chemlean import certificates
from chemlean.checker import check
from chemlean.witness import Book

HEAD = """
from chemlean import *
G, c = unknown("G"), unknown("c")
N = unknown("2^n", above=0)
"""

# G N <= c for each N in the row 1, 2, 4, ...: then G is not above 0.
SMALL = """
@theorem
def what_is_below_each_margin_is_not_above_zero():
    if G > 0:
        return for_each_n(N, G <= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])
    return show(G <= 0)
"""


def theorem(body: str) -> Any:
    """The result of checking a program that begins with the usual names."""
    return check(dedent(HEAD) + dedent(body), "each_n.chem.py")


def problem(body: str) -> str:
    """Why a program is refused."""
    result = theorem(body)
    assert not result.ok, "it was accepted"
    return result.problems[0].message


def written(body: str = SMALL) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = theorem(body)
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def the_statement(data: dict[str, Any]) -> dict[str, Any]:
    [one] = [s for s in data["statements"] if s["rule"] == "each_n"]
    return one


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def test_something_below_each_margin_is_not_above_zero() -> None:
    assert theorem(SMALL).ok


def test_the_checker_accepts_what_the_prover_wrote() -> None:
    assert not certificates.check(written()).problems


def test_the_checker_says_what_it_checked_in_words() -> None:
    shown = [lines for _, many in certificates.check(written()).theorems for lines in many]
    [lines] = [one for one in shown if any("grows" in line for line in one)]
    assert "for each n: - c + G * 2^n <= 0" in " ".join(lines).replace("-c", "- c") or any(
        line.startswith("for each n:") for line in lines
    )
    assert any("2^n grows past every number" in line for line in lines)


# --- What the prover refuses. ---


def test_refuses_a_claim_that_does_not_follow() -> None:
    """G N >= c for each N says nothing against c above 0, as G may be large."""
    text = problem(
        """
@theorem
def it():
    if G > 0:
        return for_each_n(N, c >= 1, each=[G * N >= c], large=[G * N - 2 * c >= 0])
    return True
"""
    )
    assert "does not hold in every case" in text


def test_refuses_a_row_without_a_sign_for_what_multiplies_n() -> None:
    """With G of any sign, there may be no n that makes G N large: for G = -1 there is none."""
    text = problem(
        """
@theorem
def it():
    return for_each_n(N, c >= 1, each=[G * N <= c], large=[G * N - 2 * c >= 0])
"""
    )
    assert "what multiplies" in text


def test_refuses_a_large_claim_that_is_not_of_the_first_degree_in_n() -> None:
    text = problem(
        """
@theorem
def it():
    return for_each_n(N, G <= 0, each=[G * N <= c], large=[N * N - c >= 0])
"""
    )
    assert "first degree" in text


def test_refuses_a_large_claim_that_is_an_equation() -> None:
    text = problem(
        """
@theorem
def it():
    return for_each_n(N, G <= 0, each=[G * N <= c], large=[N - c == 0])
"""
    )
    assert "`large` takes" in text


def test_refuses_a_large_claim_that_falls_as_n_grows() -> None:
    """N <= c is true for small N, and is no help for a large one."""
    text = problem(
        """
@theorem
def it():
    return for_each_n(N, G <= 0, each=[G * N <= c], large=[N - c <= 0])
"""
    )
    assert "has to be given above 0" in text


def test_refuses_a_large_claim_about_a_number_that_changes_with_n() -> None:
    """If the number to pass changes with n, it can grow as fast as n does."""
    text = problem(
        """
K = unknown("K")
@theorem
def it():
    return for_each_n(N, c >= 1, each=[K >= N, K <= c], large=[N - K >= 0], varying=[K])
"""
    )
    assert "changes with n" in text


def test_refuses_what_is_given_about_a_number_that_changes_with_n() -> None:
    text = problem(
        """
@theorem
def it():
    with given(N > 1):
        return for_each_n(N, G <= 0, each=[G * N <= c], large=[N - c >= 0])
"""
    )
    assert "changes with n" in text


def test_refuses_a_claim_about_a_number_that_changes_with_n() -> None:
    text = problem(
        """
@theorem
def it():
    with given(G > 0):
        return for_each_n(N, N >= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])
"""
    )
    assert "changes with n" in text


def test_refuses_a_row_that_cannot_be_met_by_any_n() -> None:
    text = problem(
        """
@theorem
def it():
    with given(G > 0):
        return for_each_n(N, G <= 0, each=[N < 0], large=[G * N - c >= 0])
"""
    )
    assert "no case" in text


def test_refuses_to_take_a_count_that_is_not_one_unknown() -> None:
    text = problem(
        """
@theorem
def it():
    with given(G > 0):
        return for_each_n(N + 1, G <= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])
"""
    )
    assert "single unknown" in text


def test_refuses_a_count_with_a_unit() -> None:
    text = problem(
        """
M = unknown("M", "m", above=0)
@theorem
def it():
    with given(G > 0):
        return for_each_n(M, G <= 0, each=[M >= quantity("0 m")], large=[M - quantity("1 m") >= 0])
"""
    )
    assert "without a unit" in text


def test_refuses_to_say_nothing_of_each_n_or_of_largeness() -> None:
    assert "each" in problem(
        "@theorem\ndef it():\n    return for_each_n(N, G <= 0, each=[], large=[N >= 1])\n"
    )
    assert "large" in problem(
        "@theorem\ndef it():\n    return for_each_n(N, G <= 0, each=[N >= 1], large=[])\n"
    )


def test_a_theorem_built_on_it_is_told_why_it_cannot_be_used_as_numbers() -> None:
    text = problem(
        """
@theorem
def once():
    with given(G > 0):
        return for_each_n(N, G <= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])

@theorem
def after():
    return show(G <= 0, using=[once])
"""
    )
    assert "shown for each n" in text


# --- What the checker refuses, in a file that was broken on purpose. ---


def test_refuses_a_proof_without_a_sign_for_what_multiplies_n() -> None:
    data = written()
    s = the_statement(data)
    s["given"] = [claim for claim in s["given"] if claim[0] != ">"]
    assert "a number that grows needs" in why(data)


def test_refuses_a_sign_that_may_be_zero() -> None:
    data = written()
    s = the_statement(data)
    s["given"] = [[">=" if kind == ">" else kind, of] for kind, of in s["given"]]
    assert "a number that grows needs" in why(data)


def test_refuses_a_large_claim_of_the_second_degree() -> None:
    data = written()
    s = the_statement(data)
    n = s["grows"]
    s["large"] = [[">=", [["1", [[n, 2]]]]]]
    assert "first degree" in why(data)


def test_refuses_a_checked_large_claim_that_is_an_equation() -> None:
    data = written()
    s = the_statement(data)
    s["large"] = [["==", of] for _, of in s["large"]]
    assert "`large` takes" in why(data)


def test_refuses_a_row_that_does_not_name_its_growing_number() -> None:
    data = written()
    s = the_statement(data)
    s["grows"] = (s["grows"] + 1) % len(s["atoms"])
    assert why(data)


def test_refuses_a_claim_about_what_changes_with_n() -> None:
    data = written()
    s = the_statement(data)
    s["varies"] = sorted({*s["varies"], *range(len(s["atoms"]))})
    assert "changes with n" in why(data)


def test_refuses_a_proof_that_takes_a_large_claim_that_is_not_listed() -> None:
    data = written()
    the_statement(data)["large"] = []
    assert "a proof assumes what it may not" in why(data)


def test_refuses_a_proof_that_takes_what_holds_for_each_n_but_is_not_listed() -> None:
    data = written()
    the_statement(data)["each"] = []
    assert "a proof assumes what it may not" in why(data)


def test_refuses_a_proof_with_a_step_dropped() -> None:
    data = written()
    proofs = the_statement(data)["proofs"]
    proofs[0] = [*proofs[0][:-2], proofs[0][-1]]  # The step that finds the contradiction.
    assert why(data)


def test_refuses_a_claim_with_no_proof() -> None:
    data = written()
    the_statement(data)["proofs"] = []
    assert "each claim needs a proof" in why(data)


def test_refuses_a_row_that_is_said_to_be_a_motion() -> None:
    data = written()
    s = the_statement(data)
    s["rates"] = [[s["grows"], [["1", []]]]]
    assert "not about a motion" in why(data)


def test_refuses_each_and_large_in_any_other_rule() -> None:
    data = written()
    the_statement(data)["rule"] = "numbers"
    assert "only a proof for each n" in why(data)


def test_refuses_a_growing_number_with_no_unknown_at_that_place() -> None:
    data = written()
    the_statement(data)["grows"] = 999
    assert why(data)


def test_other_theorems_cannot_use_it_as_a_statement_about_numbers() -> None:
    data = written()
    first = the_statement(data)
    number = data["statements"].index(first)
    data["statements"].append(
        {
            "rule": "numbers",
            "atoms": first["atoms"],
            "given": [],
            "always": first["always"],
            "proofs": [[["use", number, 0, [None] * len(first["atoms"]), [], []]]],
        }
    )
    data["theorems"].append({"name": "later", "file": "", "shows": [len(data["statements"]) - 1]})
    assert "only what is about numbers" in why(data)
