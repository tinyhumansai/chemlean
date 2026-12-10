"""Exact quantities with units.

A quantity is held in SI base units. Adding or comparing quantities of different kinds
raises `ChemError`, so a law applied to the wrong inputs fails instead of misleading.
"""

import re
from dataclasses import dataclass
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
    "min": ("60", "s"),
    "h": ("3600", "s"),
}
_PREFIXES = {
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
}
_UNPREFIXED = {"min", "h", "atm"}
_FACTOR = re.compile(r"([A-Za-zµ]+)(?:\^(-?\d+))?", re.ASCII)
_QUANTITY = re.compile(r"\s*([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)\s*(.*?)\s*", re.ASCII)


def _base_dimension(text: str) -> Dimension:
    powers = dict.fromkeys(_BASE, 0)
    for part in text.split():
        unit, _, power = part.partition("^")
        powers[unit] = int(power or 1)
    return tuple(powers.values())


_UNITS = {
    name: (Fraction(size), _base_dimension(base)) for name, (size, base) in _DEFINITIONS.items()
}


@dataclass(frozen=True, eq=False)
class Quantity:
    """An exact number of SI base units. `dimension` holds the power of each base unit."""

    value: Fraction
    dimension: Dimension = _NONE

    def to(self, unit: str) -> Fraction:
        """The number of `unit` in this quantity, such as `energy.to("kJ/mol")`."""
        size = parse_unit(unit)
        return self.value / self._matching(size, f"express in '{unit}'").value

    def _matching(self, other: object, action: str) -> "Quantity":
        """Read `other` as a quantity of the same kind as this one."""
        value = _as_quantity(other)
        if value is None:
            raise ChemError(f"cannot {action}: {other!r} is not an exact number or quantity")
        if value.dimension != self.dimension:
            kinds = f"{_unit_name(self.dimension)} and {_unit_name(value.dimension)}"
            raise ChemError(f"cannot {action}: the units are {kinds}")
        return value

    def __add__(self, other: object) -> "Quantity":
        return Quantity(self.value + self._matching(other, "add").value, self.dimension)

    def __radd__(self, other: object) -> "Quantity":
        # `sum` starts from a plain 0, which adds nothing to any kind of quantity.
        return self if isinstance(other, int) and other == 0 else self + other

    def __sub__(self, other: object) -> "Quantity":
        return Quantity(self.value - self._matching(other, "subtract").value, self.dimension)

    def __rsub__(self, other: object) -> "Quantity":
        return -self + other

    def __neg__(self) -> "Quantity":
        return Quantity(-self.value, self.dimension)

    def __abs__(self) -> "Quantity":
        return Quantity(abs(self.value), self.dimension)

    def __mul__(self, other: object) -> "Quantity":
        value = _as_quantity(other)
        if value is None:
            return NotImplemented
        powers = zip(self.dimension, value.dimension, strict=True)
        return Quantity(self.value * value.value, tuple(a + b for a, b in powers))

    __rmul__ = __mul__

    def __pow__(self, power: int) -> "Quantity":
        if not isinstance(power, int):
            return NotImplemented
        if power < 0 and self.value == 0:
            raise ChemError("division by zero")
        return Quantity(self.value**power, tuple(d * power for d in self.dimension))

    def __truediv__(self, other: object) -> "Quantity":
        value = _as_quantity(other)
        return NotImplemented if value is None else self * value**-1

    def __rtruediv__(self, other: object) -> "Quantity":
        value = _as_quantity(other)
        return NotImplemented if value is None else value * self**-1

    def __eq__(self, other: object) -> bool:
        return self.value == self._matching(other, "compare").value

    def __hash__(self) -> int:
        return hash(self.value) if self.dimension == _NONE else hash((self.value, self.dimension))

    def __lt__(self, other: object) -> bool:
        return self.value < self._matching(other, "compare").value

    def __le__(self, other: object) -> bool:
        return self.value <= self._matching(other, "compare").value

    def __gt__(self, other: object) -> bool:
        return self.value > self._matching(other, "compare").value

    def __ge__(self, other: object) -> bool:
        return self.value >= self._matching(other, "compare").value

    def __str__(self) -> str:
        number = f"{float(self.value):.10g}"
        return number if self.dimension == _NONE else f"{number} {_unit_name(self.dimension)}"


def _as_quantity(value: object) -> Quantity | None:
    if isinstance(value, Quantity):
        return value
    if isinstance(value, int | Fraction) and not isinstance(value, bool):
        return Quantity(Fraction(value))
    return None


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
