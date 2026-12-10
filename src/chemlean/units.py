"""Quantities with units, and a bound on the error of any that are not exact.

A quantity is held in SI base units. Adding or comparing quantities of different kinds
raises `ChemError`, so a law applied to the wrong inputs fails instead of misleading.

Most quantities are exact. A measured number, a root, or a wave is not, so it carries an
`error`: the true value is never further than that from `value`. Arithmetic widens the
error to keep this true. A comparison that the error leaves open raises `ChemError`.
"""

import re
from dataclasses import dataclass
from decimal import ROUND_CEILING, Context, Decimal
from fractions import Fraction

from chemlean.errors import ChemError

_BASE = ("kg", "m", "s", "A", "K", "mol", "cd")
Dimension = tuple[int, ...]
_NONE: Dimension = (0,) * len(_BASE)

# Each unit as its size in base units, followed by the base units themselves.
_DEFINITIONS = {
    "g": ("1/1000", "kg"),
    "m": ("1", "m"),
    "s": ("1", "s"),
    "A": ("1", "A"),
    "K": ("1", "K"),
    "mol": ("1", "mol"),
    "cd": ("1", "cd"),
    "Hz": ("1", "s^-1"),
    "N": ("1", "kg m s^-2"),
    "Pa": ("1", "kg m^-1 s^-2"),
    "J": ("1", "kg m^2 s^-2"),
    "W": ("1", "kg m^2 s^-3"),
    "C": ("1", "A s"),
    "V": ("1", "kg m^2 s^-3 A^-1"),
    "L": ("1/1000", "m^3"),
    "bar": ("100000", "kg m^-1 s^-2"),
    "atm": ("101325", "kg m^-1 s^-2"),
    "cal": ("4.184", "kg m^2 s^-2"),
    "eV": ("1.602176634e-19", "kg m^2 s^-2"),
    "T": ("1", "kg s^-2 A^-1"),
    "Wb": ("1", "kg m^2 s^-2 A^-1"),
    "F": ("1", "kg^-1 m^-2 s^4 A^2"),
    "H": ("1", "kg m^2 s^-2 A^-2"),
    "ohm": ("1", "kg m^2 s^-3 A^-2"),
    "Bq": ("1", "s^-1"),
    "min": ("60", "s"),
    "h": ("3600", "s"),
    "day": ("86400", "s"),
    "yr": ("31557600", "s"),
    "au": ("149597870700", "m"),
    "ly": ("9460730472580800", "m"),
}
_PREFIXES = {
    "T": "1e12",
    "G": "1e9",
    "M": "1e6",
    "k": "1e3",
    "d": "1e-1",
    "c": "1e-2",
    "m": "1e-3",
    "u": "1e-6",
    "µ": "1e-6",
    "n": "1e-9",
    "p": "1e-12",
    "f": "1e-15",
    "a": "1e-18",
}
_UNPREFIXED = {"min", "h", "day", "yr", "au", "ly", "atm"}
_FACTOR = re.compile(r"([A-Za-zµ]+)(?:\^(-?\d+))?", re.ASCII)
_QUANTITY = re.compile(r"\s*([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)\s*(.*?)\s*", re.ASCII)
_MEASURED = re.compile(r"\s*([+-]?\d+(?:\.(\d+))?)\((\d+)\)(?:e([+-]?\d+))?\s*(.*?)\s*", re.ASCII)

PRECISION = 160
"""How many significant bits an inexact value keeps. Exact values keep every digit."""

_COVERAGE = 3
"""How many standard uncertainties the bound on a measured value spans."""


def _base_dimension(text: str) -> Dimension:
    powers = dict.fromkeys(_BASE, 0)
    for part in text.split():
        unit, _, power = part.partition("^")
        powers[unit] = int(power or 1)
    return tuple(powers.values())


_UNITS = {
    name: (Fraction(size), _base_dimension(base)) for name, (size, base) in _DEFINITIONS.items()
}


def _round(value: Fraction, bits: int) -> Fraction:
    """The nearest number to `value` with about `bits` significant bits."""
    if not value:
        return value
    shift = bits - abs(value.numerator).bit_length() + value.denominator.bit_length()
    scale = Fraction(2) ** shift
    return round(value * scale) / scale


@dataclass(frozen=True, eq=False)
class Quantity:
    """A number of SI base units. `dimension` holds the power of each base unit.

    The true value lies within `error` of `value`. An exact quantity has no error.
    """

    value: Fraction
    dimension: Dimension = _NONE
    error: Fraction = Fraction(0)

    @classmethod
    def bounded(cls, value: Fraction, dimension: Dimension, error: Fraction) -> "Quantity":
        """Build a quantity, rounding it if it is inexact and counting that as error."""
        if not error:
            return cls(value, dimension)
        kept = _round(value, PRECISION)
        error += abs(value - kept)
        # Rounding to 32 bits moves the error by less than one part in 2**31.
        return cls(kept, dimension, _round(error * (1 + Fraction(1, 2**31)), 32))

    @property
    def least(self) -> Fraction:
        """The lowest the true value can be, in SI base units."""
        return self.value - self.error

    @property
    def most(self) -> Fraction:
        """The highest the true value can be, in SI base units."""
        return self.value + self.error

    def to(self, unit: str) -> Fraction:
        """The exact number of `unit` in this quantity, such as `energy.to("kJ/mol")`."""
        size = self._matching(parse_unit(unit), f"express in '{unit}'")
        if self.error:
            raise ChemError(
                f"{self} is not exact, so it is not one number of '{unit}'; "
                f'print it with .show("{unit}"), or divide it by quantity("1 {unit}")'
            )
        return self.value / size.value

    def show(self, unit: str) -> str:
        """Print this quantity in `unit`, with its error if it has one."""
        size = self._matching(parse_unit(unit), f"express in '{unit}'").value
        return f"{_number(self.value / size, self.error / size)} {unit}".rstrip()

    def _matching(self, other: object, action: str) -> "Quantity":
        """Read `other` as a quantity of the same kind as this one."""
        value = as_quantity(other)
        if value is None:
            raise ChemError(f"cannot {action}: {other!r} is not an exact number or quantity")
        if value.dimension != self.dimension:
            kinds = f"{_unit_name(self.dimension)} and {_unit_name(value.dimension)}"
            raise ChemError(f"cannot {action}: the units are {kinds}")
        return value

    def __add__(self, other: object) -> "Quantity":
        if _has_own_sum(other):
            return NotImplemented
        value = self._matching(other, "add")
        return Quantity.bounded(self.value + value.value, self.dimension, self.error + value.error)

    def __radd__(self, other: object) -> "Quantity":
        # `sum` starts from a plain 0, which adds nothing to any kind of quantity.
        return self if isinstance(other, int) and other == 0 else self + other

    def __sub__(self, other: object) -> "Quantity":
        if _has_own_sum(other):
            return NotImplemented
        return self + -self._matching(other, "subtract")

    def __rsub__(self, other: object) -> "Quantity":
        return -self + other

    def __neg__(self) -> "Quantity":
        return Quantity(-self.value, self.dimension, self.error)

    def __abs__(self) -> "Quantity":
        return Quantity(abs(self.value), self.dimension, self.error)

    def __mul__(self, other: object) -> "Quantity":
        value = as_quantity(other)
        if value is None:
            return NotImplemented
        powers = zip(self.dimension, value.dimension, strict=True)
        error = abs(self.value) * value.error + (abs(value.value) + value.error) * self.error
        return Quantity.bounded(self.value * value.value, tuple(a + b for a, b in powers), error)

    __rmul__ = __mul__

    def __pow__(self, power: int) -> "Quantity":
        if not isinstance(power, int):
            return NotImplemented
        if power < 0:
            return self._inverse() ** -power
        size = abs(self.value)
        error = (size + self.error) ** power - size**power
        return Quantity.bounded(self.value**power, tuple(d * power for d in self.dimension), error)

    def _inverse(self) -> "Quantity":
        size = abs(self.value)
        if size <= self.error:
            raise ChemError(
                f"division by {self}, which could be zero"
                if size or self.error
                else "division by zero"
            )
        error = self.error / (size * (size - self.error))
        return Quantity.bounded(1 / self.value, tuple(-d for d in self.dimension), error)

    def __truediv__(self, other: object) -> "Quantity":
        value = as_quantity(other)
        return NotImplemented if value is None else self * value._inverse()

    def __rtruediv__(self, other: object) -> "Quantity":
        value = as_quantity(other)
        return NotImplemented if value is None else value * self._inverse()

    def _undecided(self, other: "Quantity") -> ChemError:
        return ChemError(
            f"cannot tell {self} from {other}: their bounds overlap; "
            "use agrees(a, b) to ask whether they are consistent"
        )

    def __eq__(self, other: object) -> bool:
        value = self._matching(other, "compare")
        if self.most < value.least or self.least > value.most:
            return False
        if self.error or value.error:
            raise self._undecided(value)
        return True

    def __hash__(self) -> int:
        if self.error:
            return hash((self.value, self.error, self.dimension))
        return hash(self.value) if self.dimension == _NONE else hash((self.value, self.dimension))

    def __lt__(self, other: object) -> bool:
        value = self._matching(other, "compare")
        if self.most < value.least:
            return True
        if self.least >= value.most:
            return False
        raise self._undecided(value)

    def __le__(self, other: object) -> bool:
        value = self._matching(other, "compare")
        if self.most <= value.least:
            return True
        if self.least > value.most:
            return False
        raise self._undecided(value)

    def __gt__(self, other: object) -> bool:
        return not self <= other

    def __ge__(self, other: object) -> bool:
        return not self < other

    def __str__(self) -> str:
        number = _number(self.value, self.error)
        return number if self.dimension == _NONE else f"{number} {_unit_name(self.dimension)}"


def _number(value: Fraction, error: Fraction) -> str:
    """Print a number to ten digits. A printed error also covers the digits left out."""
    text = f"{float(value):.10g}"
    if not error:
        return text
    error += abs(value - Fraction(text))
    up = Context(prec=2, rounding=ROUND_CEILING)
    return f"{text} ± {float(up.divide(Decimal(error.numerator), Decimal(error.denominator))):.2g}"


def as_quantity(value: object) -> Quantity | None:
    """Read a whole number, fraction, or quantity as a quantity, or return `None`."""
    if isinstance(value, Quantity):
        return value
    if isinstance(value, int | Fraction) and not isinstance(value, bool):
        return Quantity(Fraction(value))
    return None


def _has_own_sum(value: object) -> bool:
    """Whether `value` is of a kind, such as an amplitude, that knows how to add a quantity."""
    known = as_quantity(value) is not None or isinstance(value, float | complex)
    return not known and hasattr(value, "__radd__")


def _unit_name(dimension: Dimension) -> str:
    parts = zip(_BASE, dimension, strict=True)
    names = [unit if power == 1 else f"{unit}^{power}" for unit, power in parts if power]
    return " ".join(names) or "a plain number"


def _lookup(name: str) -> Quantity:
    if name in _UNITS:
        return Quantity(*_UNITS[name])
    prefix, unit = name[0], name[1:]
    if prefix in _PREFIXES and unit in _UNITS and unit not in _UNPREFIXED:
        size, dimension = _UNITS[unit]
        return Quantity(Fraction(_PREFIXES[prefix]) * size, dimension)
    raise ChemError(f"unknown unit '{name}'")


def parse_unit(text: str) -> Quantity:
    """Read a unit such as `kJ/mol` or `J mol^-1 K^-1`. Each `/` divides by one unit."""
    result = Quantity(Fraction(1))
    for i, group in enumerate(text.split("/")):
        factors = group.split()
        if not factors and text.strip():
            raise ChemError(f"cannot read the unit '{text}'")
        for j, factor in enumerate(factors):
            match = _FACTOR.fullmatch(factor)
            if match is None:
                raise ChemError(f"cannot read '{factor}' in the unit '{text}'")
            power = int(match[2] or 1)
            # In `J/mol K` the K is ambiguous, so only a single unit may follow a slash.
            if i and j:
                raise ChemError(f"write '{text}' with one unit after each '/', as in 'J/mol/K'")
            result *= _lookup(match[1]) ** (-power if i else power)
    return result


def quantity(text: str) -> Quantity:
    """Write an exact number with its unit, such as `quantity("8.314 J/mol/K")`."""
    match = _QUANTITY.fullmatch(text)
    if match is None:
        raise ChemError(f"cannot read '{text}' as a number with a unit")
    return Fraction(match[1]) * parse_unit(match[2])


def measured(text: str, source: str) -> Quantity:
    """Write a measured number, such as `measured("9.1093837139(28)e-31 kg", "CODATA 2022")`.

    The digits in brackets are the standard uncertainty in the last digits before them.
    The error allows for three times that, so a result is sound only if the true value is
    no further off. `source` says where the number comes from, and is required.
    """
    if not source.strip():
        raise ChemError(f"say where '{text}' was measured, as in measured(..., \"CODATA 2022\")")
    match = _MEASURED.fullmatch(text)
    if match is None:
        raise ChemError(f"cannot read '{text}' as a measured number, such as '1.234(5) kg'")
    number, decimals, uncertainty, exponent, unit = match.groups()
    scale = parse_unit(unit) * Fraction(10) ** int(exponent or 0)
    last_digit = Fraction(1, 10 ** len(decimals or ""))
    error = _COVERAGE * int(uncertainty) * last_digit
    return Quantity.bounded(Fraction(number), _NONE, error) * scale


def agrees(a: object, b: object) -> bool:
    """Whether two quantities could be equal, given their errors.

    This is weaker than equality: it says the difference is not established, so a large
    error makes it easy to pass. Exact quantities agree only if they are equal.
    """
    left = as_quantity(a)
    if left is None:
        raise ChemError(f"cannot compare: {a!r} is not an exact number or quantity")
    right = left._matching(b, "compare")
    return left.least <= right.most and right.least <= left.most
