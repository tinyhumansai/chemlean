"""What a claim rests on, gathered while the claim is checked.

A claim that passes may hold only if some measurements are as good as they say, or may show
only that two numbers were not found to differ. Otherwise it follows from the numbers written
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

    def __str__(self) -> str:
        relied = ["measurements"] * self.measured + ["agreement"] * self.agreement
        return f"{self.claim}: rests on {' and '.join(relied) or 'nothing but its own numbers'}"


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


def note(*, measured: bool = False, agreement: bool = False) -> None:
    """Record what a step relied on, if a claim is being checked."""
    if _open:
        _open[-1].measured |= measured
        _open[-1].agreement |= agreement
