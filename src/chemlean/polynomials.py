"""Exact polynomials with rational coefficients, and the linear programs that search for proofs.

A polynomial maps each product of powers to its coefficient. The names in it are whole numbers, and
what those stand for is the business of `prover.py`.
"""

from collections.abc import Mapping
from fractions import Fraction

Monomial = tuple[tuple[int, int], ...]
"""The power of each name, in the order of the names. No power is zero."""

Polynomial = Mapping[Monomial, Fraction]
ONE: Monomial = ()


def constant(number: Fraction | int) -> Polynomial:
    """A polynomial that is one number."""
    return {ONE: Fraction(number)} if number else {}


def times(a: Monomial, b: Monomial) -> Monomial:
    """The product of two products of powers."""
    powers = dict(a)
    for name, power in b:
        powers[name] = powers.get(name, 0) + power
    return tuple(sorted(powers.items()))


def over(a: Monomial, b: Monomial) -> Monomial | None:
    """`a` divided by `b`, or `None` if that leaves a power below zero."""
    powers = dict(a)
    for name, power in b:
        powers[name] = powers.get(name, 0) - power
    if any(power < 0 for power in powers.values()):
        return None
    return tuple(sorted((name, power) for name, power in powers.items() if power))


def take_out(a: Monomial, part: Monomial) -> Monomial:
    """`a` divided by a part that it is known to have."""
    rest = over(a, part)
    if rest is None:
        raise ArithmeticError(f"{part} is not a part of {a}")
    return rest


def add(a: Polynomial, b: Polynomial, scale: Fraction | int = 1) -> Polynomial:
    """`a + scale * b`."""
    total = dict(a)
    for monomial, number in b.items():
        found = total.get(monomial, Fraction(0)) + scale * number
        if found:
            total[monomial] = found
        else:
            total.pop(monomial, None)
    return total


def divided(a: Polynomial, by: Polynomial) -> tuple[Polynomial, Polynomial]:
    """What `a` is in terms of `by`: `a = first * by + second`.

    No term of the second can be divided by the largest term of `by`, in the order of a dictionary.
    """
    names = sorted({name for part in (a, by) for monomial in part for name, _ in monomial})

    def size(monomial: Monomial) -> tuple[int, ...]:
        powers = dict(monomial)
        return tuple(powers.get(name, 0) for name in names)

    largest = max(by, key=size)
    first: Polynomial = {}
    second: Polynomial = {}
    while a:
        top = max(a, key=size)
        share = over(top, largest)
        if share is None:
            second = add(second, {top: a[top]})
            a = add(a, {top: a[top]}, -1)
            continue
        number = a[top] / by[largest]
        first = add(first, {share: number})
        a = add(a, {times(share, monomial): number * n for monomial, n in by.items()}, -1)
    return first, second


def solve_nonnegative(
    columns: list[Polynomial], target: Polynomial, preferred: list[bool]
) -> list[Fraction] | None:
    """Numbers, none below zero, with which the columns add up to the target, or `None`.

    If it can, it gives a share to a `preferred` column. This is the simplex method in fractions,
    with the rule of Bland, which never goes in circles. Nobody has to trust it: whoever asks can
    add up the columns.
    """
    rows = sorted(set(target).union(*columns))
    if set(target) - set().union(*columns):
        return None
    table = []
    for row in rows:
        goal = target.get(row, Fraction(0))
        sign = -1 if goal < 0 else 1
        line = [sign * column.get(row, Fraction(0)) for column in columns]
        table.append([*line, sign * goal])
    width = len(columns)
    basis = [width + i for i in range(len(rows))]

    def pivot(at: int, entering: int) -> None:
        share = table[at][entering]
        table[at] = [x / share for x in table[at]]
        for i, line in enumerate(table):
            if i != at and line[entering]:
                by = line[entering]
                table[i] = [x - by * y if y else x for x, y in zip(line, table[at], strict=True)]
        basis[at] = entering

    def improve(gain: list[Fraction]) -> None:
        """Raise the total gain as far as it goes. `gain` is for each column, outside ones first."""
        while True:
            prices = [gain[b] if b < width else Fraction(-1) for b in basis]
            entering = next(
                (
                    j
                    for j in range(width)
                    if j not in basis
                    and gain[j]
                    - sum(p * line[j] for p, line in zip(prices, table, strict=True) if p)
                    > 0
                ),
                None,
            )
            if entering is None:
                return
            ratios = [
                (line[-1] / line[entering], basis[i], i)
                for i, line in enumerate(table)
                if line[entering] > 0
            ]
            if not ratios:
                return
            pivot(min(ratios)[2], entering)

    improve([Fraction(0)] * width)
    if any(b >= width and line[-1] for b, line in zip(basis, table, strict=True)):
        return None
    for i in range(len(basis)):
        if basis[i] >= width:
            entering = next((j for j in range(width) if table[i][j] and j not in basis), None)
            if entering is not None:
                pivot(i, entering)
    kept = [i for i, b in enumerate(basis) if b < width]  # The rest say that nothing is nothing.
    table[:], basis[:] = [table[i] for i in kept], [basis[i] for i in kept]
    if any(preferred):
        improve([Fraction(int(p)) for p in preferred])
    found = [Fraction(0)] * width
    for b, line in zip(basis, table, strict=True):
        found[b] = line[-1]
    return found
