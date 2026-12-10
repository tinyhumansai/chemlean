"""What a claim rests on, gathered while the claim is checked.

A claim that passes may hold only if some measurements are as good as they say, or may show
only that two numbers were not found to differ. It may use a formula in place of the raw physics,
or follow a world in steps of time that are only so small. It may have a step that nobody has shown
yet, or use another claim that has one. Otherwise it follows from the numbers
written in the program, though nothing here can tell whether those are right.
"""

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field

from chemlean.errors import ChemError


@dataclass(frozen=True)
class Sorry:
    """A step of a proof that is still missing."""

    why: str
    """What is still to be shown, in the words of whoever left it open."""
    claim: str
    file: str
    line: int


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

    steps: bool = False
    """A world was followed in steps of time, whose error has no bound."""

    sorry: list[Sorry] = field(default_factory=list)
    """Steps that were left out, here or in a theorem that this claim uses."""

    def __str__(self) -> str:
        relied = ["measurements"] * self.measured + ["agreement"] * self.agreement
        relied += ["reductions"] * self.reduction
        relied += ["steps in time"] * self.steps
        relied += ["sorry"] * bool(self.sorry)
        return f"{self.claim}: rests on {_listed(relied) or 'nothing but its own numbers'}"


def _listed(words: list[str]) -> str:
    return " and ".join(filter(None, [", ".join(words[:-1]), *words[-1:]]))


_open: list[Evidence] = []
_left_out: list[list[Sorry]] = []


@contextmanager
def gather(claim: str) -> Iterator[Evidence]:
    """Collect what is noted inside the `with` block as the evidence for a claim."""
    evidence = Evidence(claim)
    _open.append(evidence)
    try:
        yield evidence
    finally:
        _open.pop()


def note(
    *,
    measured: bool = False,
    agreement: bool = False,
    reduction: bool = False,
    steps: bool = False,
) -> None:
    """Record what a step relied on, if a claim is being checked."""
    # Only the innermost claim is credited: an outer one does not rest on what an inner one tried.
    if _open:
        _open[-1].measured |= measured
        _open[-1].agreement |= agreement
        _open[-1].reduction |= reduction
        _open[-1].steps |= steps


@contextmanager
def left_out() -> Iterator[list[Sorry]]:
    """Collect every step left out inside the `with` block, whatever becomes of the claim around it.

    A theorem that was replaced, or made inside another, is not among the claims of a program.
    """
    _left_out.append([])
    try:
        yield _left_out[-1]
    finally:
        _left_out.pop()


def leave_out(why: str, file: str, line: int) -> None:
    """Record that the claim being checked has a step that is still missing."""
    if not isinstance(why, str) or not why.strip():
        raise ChemError('say what is still to be shown, as in sorry("the orbit never closes")')
    if not _open:
        raise ChemError(
            "sorry stands in for a missing step of a proof, "
            "so write it inside a theorem or an assert"
        )
    gap = Sorry(" ".join(why.split()), _open[-1].claim, file, line)
    for gaps in (_open[-1].sorry, *_left_out[-1:]):
        if gap not in gaps:
            gaps.append(gap)


def rest_on(other: Evidence) -> bool:
    """Let the claim being checked rest on all that another rests on, if one is being checked."""
    note(
        measured=other.measured,
        agreement=other.agreement,
        reduction=other.reduction,
        steps=other.steps,
    )
    if _open:
        _open[-1].sorry += [gap for gap in other.sorry if gap not in _open[-1].sorry]
    return bool(_open)
