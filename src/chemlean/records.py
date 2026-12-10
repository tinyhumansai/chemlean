"""Records: every claim that a search tried, and what became of it, in one shared file.

One success says little without the number of tries, and a reason that was thrown away is found
again at full cost. So a record keeps all of them. It is plain text with one entry on each line, so
many machines can write to one, and two records are joined by joining their files.

**A record is not believed.** It says what was found once, perhaps by a program with a mistake, or
by someone who wanted a claim to pass. So each claim in it is judged again when it is read, and
where the two differ, the record is wrong.

It never says that something is new. It says who was asked, and when.
"""

import json
from collections.abc import Iterator
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path

from chemlean.claims import Claim, read_claim
from chemlean.errors import ChemError
from chemlean.questions import HOLDS, REJECTED, UNDECIDED, Question, Verdict

_NOTES = {
    "known": ("where",),
    "not found": ("where", "on"),
    "survived": ("attempt",),
    "confirmed": ("by", "how"),
}
"""What can be said about a claim that holds, and what must be told with it."""


@dataclass(frozen=True)
class Note:
    """What someone found out about a claim, other than whether it holds."""

    kind: str
    told: tuple[tuple[str, str], ...]

    def __str__(self) -> str:
        told = dict(self.told)
        match self.kind:
            case "known":
                return f"known already, from {told['where']}"
            case "not found":
                return f"not found in {told['where']} on {told['on']}"
            case "survived":
                return f"survived an attempt to break it: {told['attempt']}"
        return f"confirmed by {told['by']}: {told['how']}"


@dataclass
class Entry:
    """One claim of a record."""

    verdict: Verdict
    """What becomes of the claim now. This is worked out, and not read."""
    recorded: tuple[str, str | None] | None = None
    """What the file says last: the fate, and the case that decided it."""
    notes: list[Note] = field(default_factory=list)

    def __str__(self) -> str:
        return "; ".join([str(self.verdict), *map(str, self.notes)])

    @property
    def problem(self) -> str | None:
        """Where the file and the judge disagree, if they do."""
        claim, now = self.verdict.claim, f"{self.verdict.fate} {self.verdict.why}"
        if self.recorded is None:
            return f"{claim} has a note, but the record does not say what became of it"
        fate, case = self.recorded
        if (fate, case) != (self.verdict.fate, self.verdict.case):
            said = fate if case is None else f"{fate} by {case}"
            return f"{claim} is recorded as {said}, but it is {now}; try it again to correct this"
        if self.notes and fate != HOLDS:
            return f"{claim} has a note as if it held, but it is {now}"
        return None


class Record:
    """What was tried for one question, kept in a file."""

    def __init__(self, question: Question, path: Path) -> None:
        """Read the file, if there is one, and judge every claim in it again."""
        self.question, self.path = question, path
        self._entries: dict[Claim, Entry] = {}
        text = _read_text(path)
        # A line is only whole with its end, as another program may be writing the last one.
        for number, line in enumerate(text.splitlines(), 1):
            if line.strip():
                try:
                    self._take(line)
                except ChemError as error:
                    raise ChemError(f"{path}:{number}: {error}") from error
        self._ends_well = not text or text.endswith("\n")

    def __len__(self) -> int:
        """How many different claims were tried."""
        return len(self._entries)

    def __iter__(self) -> Iterator[Entry]:
        return iter(self._entries.values())

    def __getitem__(self, claim: str | Claim) -> Entry:
        found = read_claim(claim) if isinstance(claim, str) else claim
        if found not in self._entries:
            raise ChemError(f"{found} was not tried yet")
        return self._entries[found]

    @property
    def problems(self) -> list[str]:
        """Every place where the file says something that does not hold up."""
        return [entry.problem for entry in self if entry.problem]

    def try_claim(self, claim: str | Claim) -> Entry:
        """Judge a claim and write down what became of it, unless the file says so already."""
        verdict = self.question.judge(claim)
        entry = self._entries.get(verdict.claim)
        now = verdict.fate, verdict.case
        if entry is None or entry.recorded != now:
            self._write({"claim": str(verdict.claim), "fate": verdict.fate, "case": verdict.case})
            if entry is None:
                entry = self._entries[verdict.claim] = Entry(verdict)
                self._mark_known(entry)
            entry.recorded = now
        return entry

    def note(self, claim: str | Claim, kind: str, **told: str) -> Entry:
        """Say more about a claim that holds, and write it down.

        record.note(claim, "known", where="Huckel 1931")
        record.note(claim, "not found", where="OEIS, House of Graphs", on="2026-12-10")
        record.note(claim, "survived", attempt="all 10,000 graphs with 12 atoms")
        record.note(claim, "confirmed", by="another group", how="a proof")
        """
        entry = self[claim]
        if entry.verdict.fate != HOLDS:
            raise ChemError(f"there is nothing to say about {entry.verdict}")
        note = _note(kind, told)
        if note not in entry.notes:
            self._write({"claim": str(entry.verdict.claim), "note": kind, **dict(note.told)})
            entry.notes.append(note)
        return entry

    def __str__(self) -> str:
        fates = [entry.verdict.fate for entry in self]
        counts = [f"{fates.count(fate)} {fate}" for fate in (REJECTED, UNDECIDED)]
        counts.append(f"{fates.count(HOLDS)} {'holds' if fates.count(HOLDS) == 1 else 'hold'}")
        tries = f"{len(self)} {'claim' if len(self) == 1 else 'claims'} tried"
        return f"{tries}: {', '.join(counts)}"

    def _mark_known(self, entry: Entry) -> None:
        if entry.verdict.claim in self.question.known:
            entry.notes.append(Note("known", (("where", "the question itself"),)))

    def _take(self, line: str) -> None:
        """Read one line. It may come from anyone, so nothing in it is taken on trust."""
        try:
            entry = json.loads(line)
        except (ValueError, RecursionError) as error:
            raise ChemError("this line is not an entry of a record") from error
        if not isinstance(entry, dict):
            raise ChemError("this line is not an entry of a record")
        asked, claim = entry.pop("question", None), entry.pop("claim", None)
        if asked != self.question.name:
            raise ChemError(f"this is about question {asked!r}, and not '{self.question.name}'")
        if not isinstance(claim, str):
            raise ChemError("this line has no claim")
        read = read_claim(claim)
        if read not in self._entries:
            self._entries[read] = Entry(self.question.judge(read))
            self._mark_known(self._entries[read])
        found = self._entries[read]
        if "note" in entry:
            note = _note(entry.pop("note"), entry)
            if note not in found.notes:
                found.notes.append(note)
            return
        fate, case = entry.pop("fate", None), entry.pop("case", None)
        if entry or fate not in (REJECTED, UNDECIDED, HOLDS) or not isinstance(case, str | None):
            raise ChemError("an entry says what became of a claim, or has a note about it")
        found.recorded = fate, case

    def _write(self, entry: dict[str, str | None]) -> None:
        line = json.dumps({"question": self.question.name, **entry}, ensure_ascii=False) + "\n"
        try:
            # One write at the end of the file, so that lines of two programs do not mix.
            with self.path.open("a", encoding="utf-8") as file:
                file.write(line if self._ends_well else "\n" + line)
        except OSError as error:
            raise ChemError(f"cannot write the record {self.path}: {error}") from error
        self._ends_well = True


def _read_text(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8") if path.exists() else ""
    except (OSError, UnicodeDecodeError) as error:
        raise ChemError(f"cannot read the record {path}: {error}") from error


def _note(kind: object, told: dict[str, str]) -> Note:
    """Check that a note tells what it must."""
    if not isinstance(kind, str) or kind not in _NOTES:
        raise ChemError(f"a note is one of {', '.join(map(repr, _NOTES))}, and not {kind!r}")
    needed = _NOTES[kind]
    if told.keys() != set(needed) or not all(
        isinstance(text, str) and text.strip() for text in told.values()
    ):
        raise ChemError(f"a note {kind!r} needs {' and '.join(needed)}, in words")
    if "on" in told:
        try:
            date.fromisoformat(told["on"])
        except ValueError as error:
            raise ChemError(f"{told['on']!r} is not a date such as 2026-12-10") from error
    return Note(kind, tuple((name, told[name]) for name in needed))
