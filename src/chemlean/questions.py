"""Questions: what a search is about, and the judge that decides on each of its claims.

A question lists cases, with the same numbers for each. A claim is tried on all of them, and the
first that breaks it is its reason. Before it judges anything, a question must show that it can
tell true from false: it names claims that are known to hold, and claims that are known to fail.
"""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field

from chemlean.claims import Claim, read_claim
from chemlean.errors import ChemError
from chemlean.evidence import Evidence, gather
from chemlean.units import Quantity, as_quantity

REJECTED, UNDECIDED, HOLDS = "rejected", "undecided", "holds"
"""What can become of a claim. There is no word for `new`, which no program can know."""


@dataclass(frozen=True)
class Verdict:
    """What became of a claim, and the case that decided it."""

    claim: Claim
    fate: str
    case: str | None
    """The case that broke the claim, or that could not be decided. `None` if it holds."""
    why: str
    measured: bool = False
    """Whether measured numbers were looked at, so that it stands only if their bounds do."""

    def __str__(self) -> str:
        return f"{self.claim}: {self.fate} {self.why}"


@dataclass(frozen=True)
class Question:
    """Cases to try claims on. Call `judge` with a claim to learn what becomes of it."""

    name: str
    statement: str
    cases: Mapping[str, Mapping[str, Quantity]]
    evidence: Evidence
    """What the numbers in the cases rest on, and so whatever is found with them."""
    known: frozenset[Claim] = field(default=frozenset())
    """Claims that were known to hold before any search began."""

    @property
    def names(self) -> tuple[str, ...]:
        """The numbers that a claim may speak of."""
        return tuple(next(iter(self.cases.values())))

    def judge(self, claim: str | Claim) -> Verdict:
        """Try a claim on every case.

        One case that breaks it is enough to reject it. If none does, but the bounds of some case
        are too wide to tell, it is undecided. To hold in every case is not a proof for others.
        """
        claim = read_claim(claim) if isinstance(claim, str) else claim
        if unknown := sorted(claim.names - set(self.names)):
            raise ChemError(
                f"question '{self.name}' has no {', '.join(unknown)}; "
                f"a claim can speak of {', '.join(self.names)}"
            )
        open_case, open_why, measured = None, "", False
        for case, numbers in self.cases.items():
            try:
                difference = claim.difference(numbers)
            except ChemError as error:
                # Every case has the same units, so this is the first case, and the claim is at fault.
                return Verdict(claim, REJECTED, case, f"by its units: {error}")
            measured |= difference.measured
            holds = claim.holds(difference)
            if holds is False:
                shown = ", ".join(f"{name} = {numbers[name]}" for name in sorted(claim.names))
                return Verdict(claim, REJECTED, case, f"by {case}, where {shown}", measured)
            if holds is None and open_case is None:
                open_case = case
                open_why = f"at {case}, where the sides differ by {difference}"
        if open_case is not None:
            return Verdict(claim, UNDECIDED, open_case, open_why, measured)
        count = len(self.cases)
        return Verdict(claim, HOLDS, None, f"in all {count} cases", measured)


Cases = Callable[[], Mapping[str, Mapping[str, object]]]


def question(*, holds: Iterable[str], fails: Iterable[str]) -> Callable[[Cases], Question]:
    """State a question for a search, by listing cases to try its claims on.

    The function gives a name to each case, and the same numbers for each. Its docstring is the
    question. `holds` and `fails` are claims whose answer is known, and at least one of each must
    come out right.

        @question(holds=["sum <= count**2"], fails=["sum >= count**2"])
        def sums():
            "How large is the sum of the first whole numbers?"
            return {f"up to {n}": {"count": n, "sum": sum(range(n + 1))} for n in range(1, 20)}
    """
    right, wrong = list(holds), list(fails)

    def state(cases: Cases) -> Question:
        """Work out the cases, try the known claims on them, and return the `Question`."""
        name = cases.__name__
        statement = (cases.__doc__ or "").strip()
        if not statement:
            raise ChemError(f"question '{name}' needs a docstring that asks it")
        if not right or not wrong:
            raise ChemError(
                f"question '{name}' needs a claim that is known to hold and one that is known to "
                "fail, to show that it can tell them apart"
            )
        with gather(f"question '{name}'") as evidence:
            table = _table(name, cases())
        result = Question(name, statement, table, evidence, frozenset(map(read_claim, right)))
        for claims, fate in (right, HOLDS), (wrong, REJECTED):
            for claim in claims:
                verdict = result.judge(claim)
                if verdict.fate != fate:
                    raise ChemError(
                        f"question '{name}' cannot be trusted: {claim!r} should be "
                        f"{'found to hold' if fate == HOLDS else fate}, but is {verdict.fate} "
                        f"{verdict.why}"
                    )
        return result

    return state


def _table(name: str, cases: object) -> dict[str, dict[str, Quantity]]:
    """Check that every case has the same numbers, with the same units."""
    if not isinstance(cases, Mapping) or not cases:
        raise ChemError(f"question '{name}' needs cases: {{'a name': {{'a number': 1}}, ...}}")
    table: dict[str, dict[str, Quantity]] = {}
    first: dict[str, Quantity] = {}
    for case, numbers in cases.items():
        if not isinstance(case, str) or not case.strip() or not isinstance(numbers, Mapping):
            raise ChemError(f"question '{name}' needs a name and numbers for each case: {case!r}")
        row = {}
        for word, value in numbers.items():
            number = as_quantity(value)
            if number is None:
                raise ChemError(
                    f"{word!r} of {case} in question '{name}' is not an exact number or quantity: "
                    f"{value!r}"
                )
            if not isinstance(word, str) or not word.isidentifier():
                raise ChemError(f"{word!r} in question '{name}' is not a name that a claim can use")
            row[word] = number
        first = first or row
        if row.keys() != first.keys() or not row:
            raise ChemError(f"{case} in question '{name}' has other numbers than the first case")
        for word, number in row.items():
            if number.dimension != first[word].dimension:
                raise ChemError(
                    f"{word!r} of {case} in question '{name}' has another unit than in the first case"
                )
        table[case] = row
    return table
