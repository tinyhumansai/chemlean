from pathlib import Path

import pytest

from chemlean.checker import check
from chemlean.cli import main

EXAMPLES = Path(__file__).parent.parent / "examples"
HEADER = "from chemlean import *\n"


def problems(body: str) -> list[tuple[int, str]]:
    return [(p.line, p.message) for p in check(HEADER + body).problems]


def test_the_examples_check(capsys: pytest.CaptureFixture[str]) -> None:
    assert main([str(EXAMPLES)]) == 0
    output = capsys.readouterr().out
    assert "combustion.chem.py: ok (3 assertions, 2 theorems)" in output
    assert "C3H8 + 5 O2 -> 3 CO2 + 4 H2O" in output
    assert "redox.chem.py: ok (2 assertions, 1 theorems)" in output


def test_reports_every_false_theorem() -> None:
    claim = "@theorem\ndef {}():\n    return {}\n"
    body = claim.format("a", False) + claim.format("b", True) + claim.format("c", False)
    result = check(HEADER + body)
    assert [p.message for p in result.problems] == ["theorem 'a' is false", "theorem 'c' is false"]
    assert [t.name for t in result.theorems] == ["b"]


def test_reports_every_false_assertion() -> None:
    result = check(HEADER + "assert mass(O) == 16, 'weigh it'\nassert 1 +  1 == 2\nassert H == O\n")
    assert [(p.line, p.message) for p in result.problems] == [
        (2, "this is false: mass(O) == 16 (weigh it)"),
        (4, "this is false: H == O"),
    ]
    assert len(result.assertions) == 1


def test_an_assertion_must_be_true_or_false() -> None:
    """Python would accept these, because a number or a pair in brackets counts as true."""
    [(_, number), (_, pair)] = problems("assert mass(O)\nassert (H == O, 'message')\n")
    assert number == "'assert mass(O)' must be True or False, not Fraction(15999, 1000)"
    assert "must be True or False, not (False, 'message')" in pair


def test_an_unbalanced_reaction_stops_the_check_at_its_line() -> None:
    [(line, message)] = problems(
        "x = 1\nbad = reaction(molecule(H * 2) >> molecule(H * 2 + O))\nundefined"
    )
    assert line == 3
    assert message == "not balanced: H2 -> H2O\n  O: 0 on the left, 1 on the right"


def test_reports_python_errors() -> None:
    assert problems("missing") == [(2, "NameError: name 'missing' is not defined")]
    [(line, message)] = problems("def (")
    assert line == 2
    assert message.startswith("invalid syntax")


def test_rejects_floats_before_running_anything() -> None:
    [(line, message)] = problems("undefined\nmass(H * 2 + O) == 18.015")
    assert line == 3
    assert message == '18.015 is a rounded float; write exact("18.015") instead'


def test_command_reports_location_and_fails(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program = tmp_path / "bad.chem.py"
    program.write_text(HEADER + "Xx\n")
    assert main([str(program)]) == 1
    assert f"{program}:2: error: NameError: name 'Xx' is not defined" in capsys.readouterr().err


def test_command_rejects_wrong_names_missing_files_and_empty_folders(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    (tmp_path / "plain.py").write_text("raise SystemExit('this must not run')")
    assert main([str(tmp_path / "plain.py"), str(tmp_path / "no.chem.py"), str(tmp_path)]) == 1
    errors = capsys.readouterr().err
    assert "must end in '.chem.py'" in errors
    assert "cannot read this file" in errors
    assert "no *.chem.py programs here" in errors


def test_the_documented_unit_test_reports_what_the_docs_say(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    guide = (EXAMPLES.parent / "docs/specs/language.md").read_text(encoding="utf-8")
    section = guide.split("## Unit tests")[1].split("\n## ")[0]
    program = section.split("```python\n")[1].split("```")[0]
    expected = section.split("```text\n")[1].split("```")[0]
    (tmp_path / "water.chem.py").write_text(program, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    assert main(["water.chem.py"]) == 1
    assert capsys.readouterr().err == expected
