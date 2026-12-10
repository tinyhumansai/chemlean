"""Checking a `*.chem.py` program by running it.

A program is ordinary Python and is executed with full privileges, so only check
programs you trust.
"""

import ast
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from chemlean.errors import ChemError, TheoremError
from chemlean.language import Law, Theorem

SUFFIX = ".chem.py"
"""What the name of every program ends with."""


@dataclass(frozen=True)
class Problem:
    """Something wrong with a program, and the line it is on."""

    line: int
    message: str


@dataclass
class Result:
    """The outcome of checking a program."""

    theorems: list[Theorem] = field(default_factory=list)
    laws: list[Law] = field(default_factory=list)
    problems: list[Problem] = field(default_factory=list)
    names: dict[str, Any] = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        """Whether the program had no problems."""
        return not self.problems


def check_file(path: Path) -> Result:
    """Check the program in a file."""
    if not path.name.endswith(SUFFIX):
        return Result(problems=[Problem(1, f"the name of a program must end in '{SUFFIX}'")])
    try:
        source = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as error:
        return Result(problems=[Problem(1, f"cannot read this file: {error}")])
    return check(source, str(path))


def check(source: str, filename: str = "<chem>") -> Result:
    """Check a program. Every false theorem is reported; any other error stops the check."""
    result = Result()
    try:
        tree = ast.parse(source, filename)
    except (SyntaxError, ValueError) as error:
        line = getattr(error, "lineno", None) or 1
        result.problems.append(Problem(line, f"invalid syntax: {error}"))
        return result

    # A float such as 18.015 is not exactly 18.015, so a true theorem would look false.
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            text = ast.get_source_segment(source, node)
            message = f'{text} is a rounded float; write exact("{text}") instead'
            result.problems.append(Problem(node.lineno, message))
    if result.problems:
        return result

    namespace = result.names = {"__name__": "__main__", "__file__": filename}
    for statement in tree.body:
        code = compile(ast.Module([statement], type_ignores=[]), filename, "exec")
        try:
            exec(code, namespace)
        except TheoremError as error:
            result.problems.append(Problem(statement.lineno, str(error)))
        except Exception as error:
            text = (
                str(error) if isinstance(error, ChemError) else f"{type(error).__name__}: {error}"
            )
            result.problems.append(Problem(_line_of(error, filename), text))
            break
    result.theorems = [value for value in namespace.values() if isinstance(value, Theorem)]
    result.laws = [value for value in namespace.values() if isinstance(value, Law)]
    return result


def _line_of(error: Exception, filename: str) -> int:
    """The innermost line of the program that an error passed through."""
    line = 1
    trace = error.__traceback__
    while trace is not None:
        if trace.tb_frame.f_code.co_filename == filename:
            line = trace.tb_lineno
        trace = trace.tb_next
    return line
