"""The chemical objects the language talks about: species, mixtures, and reactions."""

import re
from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from fractions import Fraction

from chemlean.elements import ELEMENTS, Element
from chemlean.errors import ChemError

_PART = re.compile(r"(?P<symbol>[A-Z][a-z]*)(?P<count>\d*)|(?P<open>\()|\)(?P<repeat>\d*)")


def _parse_count(digits: str) -> int:
    if digits.startswith("0"):
        raise ChemError(f"'{digits}' is not a valid count in a formula")
    return int(digits or 1)


def parse_formula(text: str) -> Counter[Element]:
    """Count the atoms in a formula such as `Ca(OH)2`."""
    groups: list[Counter[Element]] = [Counter()]
    position = 0
    while position < len(text):
        part = _PART.match(text, position)
        if part is None:
            raise ChemError(f"cannot read formula '{text}' at '{text[position:]}'")
        position = part.end()
        if symbol := part["symbol"]:
            if symbol not in ELEMENTS:
                raise ChemError(f"unknown element '{symbol}' in '{text}'")
            groups[-1][ELEMENTS[symbol]] += _parse_count(part["count"])
        elif part["open"]:
            groups.append(Counter())
        else:
            if len(groups) == 1 or not groups[-1]:
                raise ChemError(f"misplaced ')' in formula '{text}'")
            group, repeat = groups.pop(), _parse_count(part["repeat"])
            for element, count in group.items():
                groups[-1][element] += count * repeat
    if len(groups) > 1 or not groups[0]:
        raise ChemError(f"incomplete formula '{text}'")
    return groups[0]


@dataclass(frozen=True)
class Species:
    """A molecule, atom, ion, or electron.

    Two species are equal when their formulas are written the same way and their
    charges agree, so the isomers `CH3CH2OH` and `CH3OCH3` are different species.
    """

    formula: str
    charge: int = 0
    atoms: Mapping[Element, int] = field(init=False, compare=False, repr=False)

    def __post_init__(self) -> None:
        """Read the formula, rejecting it if it is malformed."""
        is_electron = self.formula == "e" and self.charge == -1
        object.__setattr__(self, "atoms", {} if is_electron else parse_formula(self.formula))

    @property
    def mass(self) -> Fraction:
        """Molar mass in g/mol. The electrons an ion gains or loses are neglected."""
        total = Fraction(0)
        for element, count in self.atoms.items():
            if element.weight is None:
                raise ChemError(f"{element} has no standard atomic weight")
            total += element.weight * count
        return total

    def __str__(self) -> str:
        if self.charge == 0:
            return self.formula
        size = "" if abs(self.charge) == 1 else abs(self.charge)
        return f"{self.formula}^{size}{'+' if self.charge > 0 else '-'}"

    def __add__(self, other: "Species | Mixture") -> "Mixture":
        return _as_mixture(self) + other

    def __rmul__(self, amount: int) -> "Mixture":
        return amount * _as_mixture(self)

    def __rshift__(self, products: "Species | Mixture") -> "Reaction":
        return _as_mixture(self) >> products


ELECTRON = Species("e", -1)


@dataclass(frozen=True)
class Mixture:
    """Whole, positive amounts of species. The order they are listed in is irrelevant."""

    amounts: Mapping[Species, int]

    @classmethod
    def of(cls, entries: Iterable[tuple[Species, int]]) -> "Mixture":
        """Build a mixture, merging repeated species and dropping zero amounts."""
        amounts: dict[Species, int] = {}
        for species, amount in entries:
            amounts[species] = amounts.get(species, 0) + amount
        if any(amount < 0 for amount in amounts.values()):
            raise ValueError("a mixture cannot hold a negative amount")
        return cls({species: amount for species, amount in amounts.items() if amount})

    @property
    def atoms(self) -> Counter[Element]:
        """The number of atoms of each element."""
        atoms: Counter[Element] = Counter()
        for species, amount in self.amounts.items():
            for element, count in species.atoms.items():
                atoms[element] += amount * count
        return atoms

    @property
    def charge(self) -> int:
        """The net charge."""
        return sum(amount * species.charge for species, amount in self.amounts.items())

    @property
    def mass(self) -> Fraction:
        """The mass in grams, reading amounts as moles."""
        return sum((amount * s.mass for s, amount in self.amounts.items()), Fraction(0))

    def __add__(self, other: "Species | Mixture") -> "Mixture":
        if not isinstance(other, Species | Mixture):
            return NotImplemented
        return Mixture.of([*self.amounts.items(), *_as_mixture(other).amounts.items()])

    def __rmul__(self, amount: int) -> "Mixture":
        if not isinstance(amount, int):
            return NotImplemented
        if amount <= 0:
            raise ChemError(f"a coefficient must be positive, not {amount}")
        return Mixture({species: amount * n for species, n in self.amounts.items()})

    def __rshift__(self, products: "Species | Mixture") -> "Reaction":
        if not isinstance(products, Species | Mixture):
            return NotImplemented
        return Reaction(self, _as_mixture(products))

    def __str__(self) -> str:
        terms = (f"{n} {s}" if n > 1 else str(s) for s, n in self.amounts.items())
        return " + ".join(terms) or "nothing"


def _as_mixture(value: Species | Mixture) -> Mixture:
    return value if isinstance(value, Mixture) else Mixture({value: 1})


def differences(left: Mixture, right: Mixture) -> list[str]:
    """Describe each element, and the charge, that differs between two mixtures."""
    a, b = left.atoms, right.atoms
    found = [f"{e}: {a[e]} on the left, {b[e]} on the right" for e in a | b if a[e] != b[e]]
    if left.charge != right.charge:
        found.append(f"charge: {left.charge} on the left, {right.charge} on the right")
    return found


@dataclass(frozen=True)
class Reaction:
    """A reaction with whole coefficients. It need not be balanced."""

    reactants: Mixture
    products: Mixture

    @property
    def imbalances(self) -> list[str]:
        """What the reaction fails to conserve. Empty exactly when it is balanced."""
        return differences(self.reactants, self.products)

    def reverse(self) -> "Reaction":
        """Swap the two sides."""
        return Reaction(self.products, self.reactants)

    def fire(self, mixture: Mixture) -> Mixture | None:
        """Run the reaction once, or return `None` if a reactant is short."""
        needed = self.reactants.amounts
        if any(mixture.amounts.get(species, 0) < n for species, n in needed.items()):
            return None
        used = ((species, -n) for species, n in needed.items())
        return Mixture.of([*mixture.amounts.items(), *used, *self.products.amounts.items()])

    def __str__(self) -> str:
        return f"{self.reactants} -> {self.products}"
