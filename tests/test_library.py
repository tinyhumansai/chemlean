from pathlib import Path

import pytest

from chemlean import ChemError, exact, law, use
from chemlean.checker import check_file
from chemlean.cli import main
from chemlean.library import LIBRARY

HEADER = "from chemlean import *\n"


def test_the_whole_library_checks(capsys: pytest.CaptureFixture[str]) -> None:
    assert main([str(LIBRARY)]) == 0
    assert "conservation.chem.py: ok (3 laws, " in capsys.readouterr().out


def test_every_library_program_is_tested_by_theorems() -> None:
    programs = sorted(LIBRARY.rglob("*.chem.py"))
    assert programs
    for path in programs:
        assert check_file(path).theorems, path.name


def test_use_shares_what_a_program_defines() -> None:
    conservation = use("conservation")
    assert "atoms_are_conserved" in vars(conservation)
    assert not any(name.startswith("_") for name in vars(conservation))
    assert use("conservation") is conservation


def test_a_program_beside_the_caller_comes_first(tmp_path: Path) -> None:
    (tmp_path / "gases.chem.py").write_text("answer = 42\n")
    program = tmp_path / "main.chem.py"
    program.write_text(
        HEADER + "g = use('gases')\n\n@theorem\ndef local():\n    return g.answer == 42\n"
    )
    assert check_file(program).ok


def test_one_run_checks_each_program_once(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    (tmp_path / "shared.chem.py").write_text("print('checking')\nanswer = 42\n")
    for name in ("a", "z"):
        (tmp_path / f"{name}.chem.py").write_text(
            HEADER + "shared = use('shared')\nassert shared.answer == 42\n"
        )
    assert main([str(tmp_path)]) == 0
    assert capsys.readouterr().out.count("checking") == 1


def test_each_run_looks_at_every_program_afresh(tmp_path: Path) -> None:
    """Fixing a program must also fix the programs that use it, even if they did not change."""
    (tmp_path / "dep.chem.py").write_text("assert 1 == 2\n")
    (tmp_path / "top.chem.py").write_text(HEADER + "use('dep')\n")
    assert main([str(tmp_path / "top.chem.py")]) == 1
    (tmp_path / "dep.chem.py").write_text("assert 1 == 1\n")
    assert main([str(tmp_path / "top.chem.py")]) == 0


def test_a_program_that_cannot_be_read_does_not_stop_the_others(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    for name in ("a", "b"):
        (tmp_path / f"{name}.chem.py").write_text("assert 1 == 1\n")
    read_text, read_bytes = Path.read_text, Path.read_bytes

    def locked(path: Path) -> None:
        if path.name == "a.chem.py":
            raise PermissionError("locked")

    monkeypatch.setattr(Path, "read_text", lambda p, **k: locked(p) or read_text(p, **k))
    monkeypatch.setattr(Path, "read_bytes", lambda p: locked(p) or read_bytes(p))
    assert main([str(tmp_path)]) == 1
    shown = capsys.readouterr()
    assert "a.chem.py:1: error: cannot read this file: locked" in shown.err
    assert "b.chem.py: ok" in shown.out


def test_use_explains_failure(tmp_path: Path) -> None:
    (tmp_path / "bad.chem.py").write_text(HEADER + "Xx\n")
    (tmp_path / "a.chem.py").write_text(HEADER + "use('b')\n")
    (tmp_path / "b.chem.py").write_text(HEADER + "use('a')\n")
    program = tmp_path / "main.chem.py"

    program.write_text(HEADER + "use('bad')\n")
    [problem] = check_file(program).problems
    assert problem.line == 2
    assert "bad.chem.py:2: NameError: name 'Xx' is not defined" in problem.message

    program.write_text(HEADER + "use('a')\n")
    [problem] = check_file(program).problems
    assert "in a circle: a.chem.py -> b.chem.py -> a.chem.py" in problem.message

    with pytest.raises(ChemError, match=r"cannot find 'nowhere\.chem\.py'"):
        use("nowhere")


def test_a_law_refuses_cases_outside_its_range() -> None:
    def small(x: int) -> bool:
        """x is below ten."""
        return x < 10

    @law(when=small)
    def even(x: int) -> bool:
        """Small numbers are even."""
        return x % 2 == 0

    assert even(4)
    assert not even(5)
    assert not even.applies(12)
    with pytest.raises(ChemError, match=r"'even' does not cover this case; .*: x is below ten"):
        even(12)
    with pytest.raises(ChemError, match="the range of law 'even' needs a docstring"):

        @law(when=lambda x: True)
        def even(x: int) -> bool:
            """Small numbers are even."""
            return True


def test_a_law_needs_a_statement_and_a_yes_or_no_answer() -> None:
    with pytest.raises(ChemError, match="needs a docstring"):

        @law
        def silent(x: int) -> bool:
            return x > 0

    @law
    def vague(x: int) -> bool:
        """Something about numbers."""
        return x  # type: ignore[return-value]

    assert vague.statement == "Something about numbers."
    with pytest.raises(ChemError, match="must return True or False"):
        vague(1)


def test_whole_numbers_in_a_series_never_turn_into_floats() -> None:
    calculus = use("calculus")
    (x,) = calculus.variables(0, order=2)
    terms = sorted((1 / (3 - x) / 7).terms.values())
    assert terms == [exact("1/189"), exact("1/63"), exact("1/21")]
    assert not any(isinstance(term, float) for term in terms)
