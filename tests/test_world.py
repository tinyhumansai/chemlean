"""The map in `docs/specs/world.md` and the library must tell the same story."""

import re
from graphlib import TopologicalSorter
from pathlib import Path

from chemlean.library import LIBRARY

EXPERIMENT_PROGRAMS = Path(__file__).parent.parent / "examples/experiments"
MAP = (Path(__file__).parent.parent / "docs/specs/world.md").read_text(encoding="utf-8")
NAME = re.compile(r"`(\w+)`")
USE = re.compile(r'use\("(\w+)"\)')


def table_rows(text: str) -> list[list[str]]:
    """The cells of every table row, without headings and rulers."""
    lines = [line for line in text.splitlines() if line.startswith("| ")]
    rows = [[cell.strip() for cell in line.strip("|").split("|")] for line in lines]
    return [row for row in rows if row[0] not in {"Program", "Experiment", "---"}]


THEORIES, EXPERIMENTS = (table_rows(part) for part in MAP.split("## Experiments"))
STATUS = {row[0].strip("`"): row[-1] for row in THEORIES}


def test_each_program_has_one_complete_row() -> None:
    assert len(STATUS) == len(THEORIES)
    for row in THEORIES:
        assert len(row) == 6, row[0]
        assert all(row), row[0]
        assert row[-1] in {"defined", "partial", "planned"}, row[0]


def test_the_map_and_the_library_hold_the_same_programs() -> None:
    written = [path.name.removesuffix(".chem.py") for path in LIBRARY.rglob("*.chem.py")]
    assert len(written) == len(set(written)), "library names must be unique"
    assert set(written) == {name for name, status in STATUS.items() if status != "planned"}


def test_deeper_theories_are_on_the_map_and_never_circular() -> None:
    deeper = {row[0].strip("`"): NAME.findall(row[4]) for row in THEORIES}
    assert {name for names in deeper.values() for name in names} <= set(STATUS)
    TopologicalSorter(deeper).prepare()


def test_each_theory_is_tied_to_its_deeper_theory() -> None:
    """Either program may hold the comparison, so one of the two must use the other."""
    used = {
        path.name.removesuffix(".chem.py"): set(USE.findall(path.read_text(encoding="utf-8")))
        for path in LIBRARY.rglob("*.chem.py")
    }
    pairs = [(row[0].strip("`"), name) for row in THEORIES for name in NAME.findall(row[4])]
    untied = [
        (name, deeper)
        for name, deeper in pairs
        if {name, deeper} <= used.keys() and deeper not in used[name] and name not in used[deeper]
    ]
    assert not untied


def test_the_whole_world_is_defined() -> None:
    """No experiment may be written until this holds."""
    assert {name for name, status in STATUS.items() if status != "defined"} == set()


def test_experiments_need_only_programs_on_the_map() -> None:
    assert EXPERIMENTS
    for experiment, needs in EXPERIMENTS:
        assert NAME.findall(needs), experiment
        assert set(NAME.findall(needs)) <= set(STATUS), experiment


def test_each_experiment_is_a_program_that_uses_what_the_map_says() -> None:
    planned = {re.sub(r"\W", "_", name.lower()): needs for name, needs in EXPERIMENTS}
    written = {
        path.name.removesuffix(".chem.py"): path.read_text(encoding="utf-8")
        for path in EXPERIMENT_PROGRAMS.glob("*.chem.py")
    }
    assert planned.keys() == written.keys()
    for name, needs in planned.items():
        assert set(NAME.findall(needs)) <= set(USE.findall(written[name])), name
