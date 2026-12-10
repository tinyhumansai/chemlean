"""The `chemlean` command."""

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from chemlean.checker import SUFFIX, Result, run
from chemlean.library import check_once, forget


def main(arguments: Sequence[str] | None = None) -> int:
    """Check programs, print what is wrong with them, and return 1 if anything is."""
    parser = argparse.ArgumentParser(
        prog="chemlean",
        description=f"Check *{SUFFIX} programs, and start each from its @main. "
        "Checking a program runs it.",
    )
    parser.add_argument("paths", nargs="+", type=Path, help="programs, or folders of them")
    parser.add_argument(
        "--evidence", action="store_true", help="say what each assertion and theorem rests on"
    )
    options = parser.parse_args(arguments)
    forget()
    failed = False
    for path in options.paths:
        files = sorted(path.rglob(f"*{SUFFIX}")) if path.is_dir() else [path]
        if not files:
            print(f"{path}: error: no *{SUFFIX} programs here", file=sys.stderr)
            failed = True
        for file in files:
            result = check_once(file)
            problems = result.problems or run(result)
            for problem in problems:
                print(f"{file}:{problem.line}: error: {problem.message}", file=sys.stderr)
            if not problems:
                laws = f"{len(result.laws)} laws, " if result.laws else ""
                n = len(result.assertions)
                assertions = f"{n} assertions, " if n else ""
                theorems = f"{len(result.theorems)} theorems"
                print(f"{file}: ok ({laws}{assertions}{theorems}{_rests_on(result)})")
                if options.evidence:
                    for evidence in result.evidence:
                        print(f"  {evidence}")
            failed = failed or bool(problems)
    return int(failed)


def _rests_on(result: Result) -> str:
    """How many claims rest on more than the numbers in the program, and on what."""
    measured = sum(evidence.measured for evidence in result.evidence)
    agreement = sum(evidence.agreement for evidence in result.evidence)
    counts = [f"{measured} on measurements"] * bool(measured)
    counts += [f"{agreement} on agreement"] * bool(agreement)
    return f"; resting {', '.join(counts)}" if counts else ""
