"""The `chemlean` command."""

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from chemlean.checker import SUFFIX
from chemlean.library import check_once


def main(arguments: Sequence[str] | None = None) -> int:
    """Check programs, print what is wrong with them, and return 1 if anything is."""
    parser = argparse.ArgumentParser(
        prog="chemlean",
        description=f"Check *{SUFFIX} programs. Checking a program runs it.",
    )
    parser.add_argument("paths", nargs="+", type=Path, help="programs, or folders of them")
    # A program may have changed since this was last called, so check everything afresh.
    forget()
    failed = False
    for path in parser.parse_args(arguments).paths:
        files = sorted(path.rglob(f"*{SUFFIX}")) if path.is_dir() else [path]
        if not files:
            print(f"{path}: error: no *{SUFFIX} programs here", file=sys.stderr)
            failed = True
        for file in files:
            result = check_once(file)
            for problem in result.problems:
                print(f"{file}:{problem.line}: error: {problem.message}", file=sys.stderr)
            if result.ok:
                laws = f"{len(result.laws)} laws, " if result.laws else ""
                assertions = f"{result.assertions} assertions, " if result.assertions else ""
                print(f"{file}: ok ({laws}{assertions}{len(result.theorems)} theorems)")
            failed = failed or not result.ok
    return int(failed)
