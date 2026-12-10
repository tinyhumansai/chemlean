"""Checks one program for the website, as the `chemlean` command would, and reports as JSON."""

import json
import sys
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO

sys.path.insert(0, "/chemlean/src")

from chemlean import checker

FILENAME = "/programs/program.chem.py"


def _claim(kind, name, about="", evidence=None):
    rests = [
        word
        for word in ("measured", "agreement", "reduction")
        if evidence is not None and getattr(evidence, word)
    ]
    return {"kind": kind, "name": name, "about": about, "rests": rests}


def check_program(source):
    """Library programs stay checked between runs, so only the first use of one is slow."""
    output = StringIO()
    with redirect_stdout(output), redirect_stderr(output):
        try:
            result = checker.check(source, FILENAME)
            problems = result.problems or checker.run(result)
        except BaseException as error:  # A program may call `exit()`, which must not end the page.
            result = checker.Result()
            problems = [checker.Problem(1, f"{type(error).__name__}: {error}")]
    claims = [
        *(_claim("assert", e.claim.removeprefix("assert "), "", e) for e in result.assertions),
        *(_claim("law", law.name) for law in result.laws),
        *(_claim("reduction", reduction.name) for reduction in result.reductions),
        *(_claim("theorem", t.name, t.statement, t.evidence) for t in result.theorems),
    ]
    return json.dumps(
        {
            "problems": [{"line": p.line, "message": p.message} for p in problems],
            "claims": claims,
            "output": output.getvalue(),
        }
    )
