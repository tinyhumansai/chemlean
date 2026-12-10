"""Claims about every case at once: unknown numbers, and proofs of what holds for all of them.

`unknown("x", "m")` is a length that nobody has chosen. The laws of the library take it like any
other quantity, and give back a formula. Comparing two formulas asks for a proof that covers every
case, and not for a test of some.

**What has to be trusted.** A proof of `N > 0` is a list of parts that add up to N, each a product
of things known to be above or at zero. A search finds the list, and `_adds_up` multiplies it out
and compares. So a fault in the search can lose a proof, but not make a false one. What is left to
trust is the arithmetic of formulas here and in `polynomials.py`, `_Formula.change`, and the rule
in `lasts`.
"""

import itertools
import random
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt

from chemlean.errors import ChemError
from chemlean.polynomials import (
    ONE,
    Monomial,
    Polynomial,
    add,
    constant,
    over,
    solve_nonnegative,
    times,
)
from chemlean.units import Dimension, OwnArithmetic, Quantity, as_quantity, parse_unit

_PLAIN: Dimension = parse_unit("").dimension
_COLUMNS = 600
"""The most products that one search looks at. More would take minutes and seldom help."""


@dataclass(frozen=True, eq=False)
class _Name:
    """A number in a formula: one that nobody has chosen, or the root of a polynomial."""

    number: int
    text: str
    dimension: Dimension
    above: Fraction | None = None
    square: Polynomial | None = None
    sure: bool = False
    """For a root: that its square is a sum of squares, so that it is there in every case."""


_names: list[_Name] = []
_roots: dict[frozenset[tuple[Monomial, Fraction]], _Name] = {}
_given: list["Claim"] = []


def _new(text: str, dimension: Dimension, **more: object) -> _Name:
    name = _Name(len(_names), text, dimension, **more)  # type: ignore[arg-type]
    _names.append(name)
    return name


def _multiply(a: Polynomial, b: Polynomial) -> Polynomial:
    """The product, with the square of each root written out."""
    total: dict[Monomial, Fraction] = {}
    squares: list[tuple[Monomial, Fraction]] = []
    for (one, p), (two, q) in itertools.product(a.items(), b.items()):
        monomial = times(one, two)
        into = squares if any(n > 1 and _names[x].square for x, n in monomial) else None
        if into is not None:
            into.append((monomial, p * q))
        elif found := total.get(monomial, Fraction(0)) + p * q:
            total[monomial] = found
        else:
            total.pop(monomial, None)
    result: Polynomial = total
    for monomial, number in squares:
        result = add(result, _without_squares(monomial), number)
    return result


def _without_squares(monomial: Monomial) -> Polynomial:
    kept = [(x, n % 2 if _names[x].square else n) for x, n in monomial]
    result: Polynomial = {tuple((x, n) for x, n in kept if n): Fraction(1)}
    for x, n in monomial:
        square = _names[x].square
        for _ in range(n // 2 if square else 0):
            assert square is not None
            result = _multiply(result, square)
    return result


def _power(a: Polynomial, power: int) -> Polynomial:
    result = constant(1)
    for _ in range(power):
        result = _multiply(result, a)
    return result


_Key = frozenset[tuple[Monomial, Fraction]]


class Unknown(OwnArithmetic):
    """A formula in unknown numbers: one polynomial over a product of others.

    What it is divided by was shown to be above zero, or not zero if its power is even.
    """

    __slots__ = ("below", "dimension", "square", "top")

    def __init__(
        self,
        top: Polynomial,
        below: Mapping[_Key, int],
        dimension: Dimension,
        square: bool = False,
    ) -> None:
        """Make a formula. `square` says that it was built as a sum of squares."""
        self.top, self.below, self.dimension, self.square = top, below, dimension, square

    def as_quantity(self) -> Quantity | None:
        """There is no one number to give."""
        return None

    def agrees(self, other: object) -> bool | None:
        """Whether the two are the same in every case."""
        return bool(self == other)

    # --- Arithmetic. ---

    def _with(self, other: object, action: str) -> "Unknown":
        value = _formula(other)
        if value is None:
            raise ChemError(f"cannot {action} {other!r} and an unknown: it is not an exact number")
        if not value.top and not value.below and value.dimension == _PLAIN:
            return Unknown({}, {}, self.dimension, True)  # A plain 0, from which `sum` starts.
        if value.dimension != self.dimension:
            if not self.top and not self.below and self.dimension == _PLAIN:
                return value
            kinds = " and ".join(str(Quantity(Fraction(1), x.dimension)) for x in (self, value))
            raise ChemError(f"cannot {action}: the units are those of {kinds}")
        return value

    def __add__(self, other: object) -> "Unknown":
        value = self._with(other, "add")
        below = dict(self.below)
        for key, power in value.below.items():
            below[key] = max(below.get(key, 0), power)
        tops = []
        for one in (self, value):
            top = one.top
            for key, power in below.items():
                top = _multiply(top, _power(dict(key), power - one.below.get(key, 0)))
            tops.append(top)
        return Unknown(add(*tops), below, value.dimension, self.square and value.square)

    __radd__ = __add__

    def __neg__(self) -> "Unknown":
        return Unknown(add({}, self.top, -1), self.below, self.dimension, not self.top)

    def __sub__(self, other: object) -> "Unknown":
        return self + -self._with(other, "subtract")

    def __rsub__(self, other: object) -> "Unknown":
        return -self + other

    def __mul__(self, other: object) -> "Unknown":
        value = _formula(other)
        if value is None:
            raise ChemError(f"cannot multiply an unknown by {other!r}: it is not an exact number")
        below = dict(self.below)
        for key, power in value.below.items():
            below[key] = below.get(key, 0) + power
        dimension = tuple(a + b for a, b in zip(self.dimension, value.dimension, strict=True))
        return Unknown(
            _multiply(self.top, value.top), below, dimension, self.square and value.square
        )

    __rmul__ = __mul__

    def __pow__(self, power: int) -> "Unknown":
        if not isinstance(power, int):
            raise ChemError("the power of an unknown has to be a whole number")
        if power < 0:
            return 1 / self**-power
        below = {key: n * power for key, n in self.below.items()} if power else {}
        dimension = tuple(d * power for d in self.dimension)
        return Unknown(_power(self.top, power), below, dimension, self.square or power % 2 == 0)

    def __truediv__(self, other: object) -> "Unknown":
        value = _formula(other)
        if value is None:
            raise ChemError(f"cannot divide an unknown by {other!r}: it is not an exact number")
        return self * value._inverse()

    def __rtruediv__(self, other: object) -> "Unknown":
        value = _formula(other)
        if value is None:
            raise ChemError(f"cannot divide {other!r} by an unknown: it is not an exact number")
        return value * self._inverse()

    def _inverse(self) -> "Unknown":
        top = constant(1)
        for key, power in self.below.items():
            top = _multiply(top, _power(dict(key), power))
        dimension = tuple(-d for d in self.dimension)
        if set(self.top) == {ONE}:
            return Unknown(_multiply(top, constant(1 / self.top[ONE])), {}, dimension)
        sign = _sign(self.top)
        if sign:
            base = self.top if sign > 0 else add({}, self.top, -1)
            return Unknown(add({}, top, sign), {_key(base): 1}, dimension)
        if not _is_not_zero(self.top):
            raise ChemError(
                f"division by {self}, which could be zero; say when it is not, "
                "as in `with given(x > 0):`"
            )
        return Unknown(_multiply(top, self.top), {_key(self.top): 2}, dimension)

    def __abs__(self) -> "Unknown":
        return (self**2).square_root()

    def square_root(self) -> "Unknown":
        """The root, which is a new number whose square is this."""
        if any(power % 2 for power in self.dimension):
            raise ChemError(f"cannot take sqrt of {self}: its unit is not the square of a unit")
        if not self.square and not self >= self * 0:
            raise ChemError(f"cannot take sqrt of {self}: it is below zero")
        half = tuple(power // 2 for power in self.dimension)
        # sqrt(N / D) = sqrt(N D) / D, with D above zero. Even powers of D come out of the root.
        top, below = self.top, {key: -(-power // 2) for key, power in self.below.items()}
        for key, power in self.below.items():
            if power % 2:
                top = _multiply(top, dict(key))
                if not self.square and not _sign(dict(key)) > 0:
                    raise ChemError(f"cannot take sqrt of {self}: what it is divided by is unclear")
        if set(top) <= {ONE}:
            number = top.get(ONE, Fraction(0))
            exact = Fraction(isqrt(number.numerator), isqrt(number.denominator))
            if exact**2 == number:
                return Unknown(constant(exact), below, half, True)
        inside = half
        for key, power in below.items():
            for _ in range(power):
                inside = tuple(
                    a + b for a, b in zip(inside, _dimension(dict(key)), strict=True)
                )
        root = _roots.get(_key(top))
        if root is None or (self.square and not root.sure):
            root = _new(f"sqrt({_text(top)})", inside, square=top, sure=self.square)
            _roots[_key(top)] = root
        return Unknown({((root.number, 1),): Fraction(1)}, below, half, False)

    # --- Change with time. ---

    def change(self, rates: Mapping[int, "Unknown"]) -> "Unknown":
        """How fast this changes if each name in it changes at the rate given, or not at all."""
        total = _change(self.top, rates, self.dimension)
        for key, power in self.below.items():
            base = dict(key)
            unit = _dimension(base)
            whole = Unknown(base, {}, unit)
            # (N / D^n)' = (N' - n N D' / D) / D^n, by the rule for products.
            part = Unknown(self.top, {}, _dimension(self.top) if self.top else _PLAIN)
            total = total - power * part * _change(base, rates, unit) / whole
        time = _time(rates)
        return Unknown(
            _multiply(total.top, constant(1)),
            _merged(total.below, self.below),
            tuple(a - b for a, b in zip(self.dimension, time, strict=True)),
        )

    # --- Comparisons, which are claims about every case. ---

    def __eq__(self, other: object) -> "Claim":  # type: ignore[override]
        return Claim(self - self._with(other, "compare"), "==")

    def __ne__(self, other: object) -> "Claim":  # type: ignore[override]
        return Claim(self - self._with(other, "compare"), "!=")

    def __gt__(self, other: object) -> "Claim":
        return Claim(self - self._with(other, "compare"), ">")

    def __ge__(self, other: object) -> "Claim":
        return Claim(self - self._with(other, "compare"), ">=")

    def __lt__(self, other: object) -> "Claim":
        return Claim(-(self - self._with(other, "compare")), ">")

    def __le__(self, other: object) -> "Claim":
        return Claim(-(self - self._with(other, "compare")), ">=")

    __hash__ = None  # type: ignore[assignment]

    def __str__(self) -> str:
        below = "".join(
            f" / ({_text(dict(key))}){f'^{power}' if power > 1 else ''}"
            for key, power in self.below.items()
        )
        return f"({_text(self.top)}){below}" if below else _text(self.top)

    __repr__ = __str__


