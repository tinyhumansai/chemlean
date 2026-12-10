"""Checking a `*.chem.py` program by running it.

A program is ordinary Python and is executed with full privileges, so only check
programs you trust.
"""

import ast
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path
from types import SimpleNamespace
from typing import Any

from chemlean.errors import ChemError, TheoremError
from chemlean.evidence import Evidence, gather
from chemlean.exactness import FUNCTIONS, without_floats
from chemlean.language import Law, Theorem
from chemlean.reductions import Reduction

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
    reductions: list[Reduction] = field(default_factory=list)
    assertions: list[Evidence] = field(default_factory=list)
    problems: list[Problem] = field(default_factory=list)
    names: dict[str, Any] = field(default_factory=dict)

    @cached_property
    def public(self) -> SimpleNamespace:
        """What the program defines for others to use: every name that has no leading `_`."""
        shown = {name: value for name, value in self.names.items() if not name.startswith("_")}
        return SimpleNamespace(**shown)

    @property
    def evidence(self) -> list[Evidence]:
        """What each assertion and theorem that passed rests on."""
        return [*self.assertions, *(theorem.evidence for theorem in self.theorems)]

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
    """Check a program. Every false theorem or assertion is reported; other errors stop it."""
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
        elif isinstance(node, ast.Constant) and isinstance(node.value, complex):
            text = ast.get_source_segment(source, node)
            message = f"{text} is a rounded complex number; write amplitude(0, ...) instead"
            result.problems.append(Problem(node.lineno, message))
    if result.problems:
        return result
    try:
        tree.body = [without_floats(statement) for statement in tree.body]
    except SyntaxError as error:
        result.problems.append(Problem(error.lineno or 1, error.msg))
        return result

    namespace = result.names = {"__name__": "__main__", "__file__": filename, **FUNCTIONS}
    for statement in tree.body:
        try:
            if isinstance(statement, ast.Assert):
                result.assertions.append(_check_assertion(statement, source, filename, namespace))
            else:
                code = compile(ast.Module([statement], type_ignores=[]), filename, "exec")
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
    # Programs give the reductions of others names of their own, and those were tried there.
    result.reductions = [
        value
        for value in namespace.values()
        if isinstance(value, Reduction) and value.made_in == filename
    ]
    return result


def _check_assertion(
    statement: ast.Assert, source: str, filename: str, namespace: dict[str, Any]
) -> Evidence:
    """Hold an `assert` to the same standard as a theorem: it must be `True`, not just truthy."""
    claim = " ".join((ast.get_source_segment(source, statement.test) or "").split())
    with gather(f"assert {claim}") as evidence:
        answer = eval(compile(ast.Expression(statement.test), filename, "eval"), namespace)
    if not isinstance(answer, bool):
        raise TheoremError(f"'assert {claim}' must be True or False, not {answer!r}")
    if not answer:
        reason = ""
        if statement.msg is not None:
            message = eval(compile(ast.Expression(statement.msg), filename, "eval"), namespace)
            reason = f" ({message})"
        raise TheoremError(f"this is false: {claim}{reason}")
    return evidence


def _line_of(error: Exception, filename: str) -> int:
    """The innermost line of the program that an error passed through."""
    line = 1
    trace = error.__traceback__
    while trace is not None:
        if trace.tb_frame.f_code.co_filename == filename:
            line = trace.tb_lineno
        trace = trace.tb_next
    return line
