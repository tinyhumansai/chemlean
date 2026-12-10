"""The `chemlean` command."""

import argparse
import sys
from collections.abc import Sequence
from contextlib import nullcontext
from pathlib import Path

from chemlean.checker import SUFFIX, Result, run
from chemlean.library import check_once, forget
from chemlean.questions import REJECTED
from chemlean.records import Record, frozen, take_written
from chemlean.reductions import Reduction
from chemlean.units import printed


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
    parser.add_argument(
        "--reductions", action="store_true", help="say how each formula compares with raw physics"
    )
    parser.add_argument(
        "--records", action="store_true", help="say which claims of a search were not rejected"
    )
    parser.add_argument(
        "--frozen", action="store_true", help="fail if a search would change its record"
    )
    options = parser.parse_args(arguments)
    with frozen() if options.frozen else nullcontext():
        return _check(options)


def _check(options: argparse.Namespace) -> int:
    forget()
    take_written()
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
                n = len(result.reductions)
                reductions = f"{n} reductions, " if n else ""
                n = len(result.questions)
                questions = f"{n} question{'s' * (n > 1)}, " if n else ""
                n = len(result.assertions)
                assertions = f"{n} assertions, " if n else ""
                theorems = f"{len(result.theorems)} theorems"
                counts = f"{laws}{reductions}{questions}{assertions}{theorems}"
                print(f"{file}: ok ({counts}{_rests_on(result)})")
                if options.evidence:
                    for evidence in result.evidence:
                        print(f"  {evidence}")
                if options.records:
                    for record in result.records:
                        print(_kept(record))
                if options.reductions:
                    for reduction in result.reductions:
                        print(f"  {_compared(reduction)}")
            for name, n in take_written().items():
                print(f"  {n} {'entry' if n == 1 else 'entries'} written to {name}")
            failed = failed or bool(problems)
    return int(failed)


def _kept(record: Record) -> str:
    """What a record holds, with every claim that no case broke. The rest are in its file."""
    lines = [f"record '{record.question.name}': {record}"]
    lines += [f"  {entry}" for entry in record if entry.verdict.fate != REJECTED]
    lines += [f"  known, but never tried: {claim}" for claim in record.missed]
    return "\n".join(f"  {line}" for line in lines)


def _compared(reduction: Reduction) -> str:
    """How far a formula was from the raw physics at worst, and how much work it saves."""
    worst = max(trial.gap.most for trial in reduction.trials)
    # Round up, so that "at most" stays true.
    shown = printed(worst, 2, up=True)
    return (
        f"reduction '{reduction.name}': {len(reduction.trials)} cases tried, off by at most "
        f"{shown}, about {float(f'{reduction.speedup:.1g}'):,.0f} times faster"
    )


def _rests_on(result: Result) -> str:
    """How many claims rest on more than the numbers in the program, and on what."""
    measured = sum(evidence.measured for evidence in result.evidence)
    agreement = sum(evidence.agreement for evidence in result.evidence)
    reduced = sum(evidence.reduction for evidence in result.evidence)
    steps = sum(evidence.steps for evidence in result.evidence)
    counts = [f"{measured} on measurements"] * bool(measured)
    counts += [f"{agreement} on agreement"] * bool(agreement)
    counts += [f"{reduced} on reductions"] * bool(reduced)
    counts += [f"{steps} on steps in time"] * bool(steps)
    return f"; resting {', '.join(counts)}" if counts else ""
