"""What a claim rests on, gathered while the claim is checked.

A claim that passes may hold only if some measurements are as good as they say, or may show
only that two numbers were not found to differ, or may use a formula in place of the raw physics.
Otherwise it follows from the numbers written
in the program, though nothing here can tell whether those are right.
"""

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass


@dataclass
class Evidence:
    """What the checks behind one claim relied on."""

    claim: str
    measured: bool = False
    """A measured number was looked at, so the claim holds only if its bound does."""
    agreement: bool = False
    """`agrees` found two inexact numbers consistent, which does not show they are equal."""

    reduction: bool = False
    """A formula stood in for raw physics that it was compared with in a few cases only."""

    def __str__(self) -> str:
        relied = ["measurements"] * self.measured + ["agreement"] * self.agreement
        relied += ["reductions"] * self.reduction
        return f"{self.claim}: rests on {_listed(relied) or 'nothing but its own numbers'}"


def _listed(words: list[str]) -> str:
    return " and ".join(filter(None, [", ".join(words[:-1]), *words[-1:]]))


_open: list[Evidence] = []


@contextmanager
def gather(claim: str) -> Iterator[Evidence]:
    """Collect what is noted inside the `with` block as the evidence for a claim."""
    evidence = Evidence(claim)
    _open.append(evidence)
    try:
        yield evidence
    finally:
        _open.pop()


def note(*, measured: bool = False, agreement: bool = False, reduction: bool = False) -> None:
    """Record what a step relied on, if a claim is being checked."""
    # Only the innermost claim is credited: an outer one does not rest on what an inner one tried.
    if _open:
        _open[-1].measured |= measured
        _open[-1].agreement |= agreement
        _open[-1].reduction |= reduction
