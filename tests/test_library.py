from pathlib import Path

import pytest

from chemlean import ChemError, law, use
from chemlean.checker import check_file
from chemlean.cli import main
from chemlean.library import LIBRARY

ROOT = Path(__file__).parent.parent
HEADER = "from chemlean import *\n"


def test_the_whole_library_checks(capsys: pytest.CaptureFixture[str]) -> None:
    assert main([str(LIBRARY)]) == 0
    assert "conservation.chem.py: ok (3 laws, 3 theorems)" in capsys.readouterr().out


def test_every_library_program_is_documented_and_tested_by_theorems() -> None:
    reference = (ROOT / "docs/specs/language.md").read_text(encoding="utf-8")
    programs = sorted(LIBRARY.glob("*.chem.py"))
    assert programs
    for path in programs:
        name = path.name.removesuffix(".chem.py")
        assert f"`{name}`" in reference, name
        assert check_file(path).theorems, name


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


def test_use_explains_failure(tmp_path: Path) -> None:
    (tmp_path / "bad.chem.py").write_text(HEADER + "species('Xx')\n")
    (tmp_path / "a.chem.py").write_text(HEADER + "use('b')\n")
    (tmp_path / "b.chem.py").write_text(HEADER + "use('a')\n")
    program = tmp_path / "main.chem.py"

    program.write_text(HEADER + "use('bad')\n")
    [problem] = check_file(program).problems
    assert problem.line == 2
    assert "bad.chem.py:2: unknown element 'Xx'" in problem.message

    program.write_text(HEADER + "use('a')\n")
    [problem] = check_file(program).problems
    assert "in a circle: a.chem.py -> b.chem.py -> a.chem.py" in problem.message

    with pytest.raises(ChemError, match=r"cannot find 'nowhere\.chem\.py'"):
        use("nowhere")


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
