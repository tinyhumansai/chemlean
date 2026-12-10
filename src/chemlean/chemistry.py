"""The chemical objects the language talks about: species, mixtures, and reactions."""

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property

from chemlean.elements import ELEMENTS, Element
from chemlean.errors import ChemError


def _whole(count: int, what: str) -> int:
    if count <= 0:
        raise ChemError(f"{what} must be positive, not {count}")
    return count


@dataclass(frozen=True, eq=False)
class Structure:
    """Atoms joined into one particle, such as `H * 2 + O`.

    Adding joins more atoms on, and multiplying repeats a group, so calcium hydroxide is
    `Ca + (O + H) * 2`. Each part is an element or a group, with how often it appears.

    A structure is not yet a substance: `molecule` or `ion` makes it one. Until then it
    cannot react, because `H * 2 + O * 2` could not be told from hydrogen and oxygen.
    """

    parts: tuple[tuple["Element | Structure", int], ...]

    @cached_property
    def atoms(self) -> Mapping[Element, int]:
        """The number of atoms of each element."""
        atoms: Counter[Element] = Counter()
        for part, count in self.parts:
            inside = {part: 1} if isinstance(part, Element) else part.atoms
            for element, n in inside.items():
                atoms[element] += n * count
        return atoms

    def __add__(self, other: "Structure") -> "Structure":
        if isinstance(other, Species | Mixture):
            raise _unfinished(self)
        if not isinstance(other, Structure):
            return NotImplemented
        left, right = self.parts, other.parts
        if left and right and left[-1][0] == right[0][0]:
            joined = (left[-1][0], left[-1][1] + right[0][1])
            return Structure((*left[:-1], joined, *right[1:]))
        return Structure(left + right)

    def __mul__(self, count: int) -> "Structure":
        if not isinstance(count, int):
            return NotImplemented
        _whole(count, "the number of atoms")
        if len(self.parts) == 1 and self.parts[0][1] == 1:
            return Structure(((self.parts[0][0], count),))
        return self if count == 1 else Structure(((self, count),))

    __rmul__ = __mul__

    def __rshift__(self, products: object) -> "Reaction":
        raise _unfinished(self)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Species):
            return other.charge == 0 and self.parts == other.structure.parts
        return isinstance(other, Structure) and self.parts == other.parts

    def __hash__(self) -> int:
        return hash(self.parts)

    def __str__(self) -> str:
        return "".join(
            (f"({part})" if isinstance(part, Structure) else str(part))
            + (str(count) if count > 1 else "")
            for part, count in self.parts
        )


def _unfinished(structure: Structure) -> ChemError:
    return ChemError(
        f"{structure} is a group of atoms, not a substance yet; "
        "wrap it in molecule(...) or ion(...) before it reacts"
    )


def atom(symbol: str) -> Structure:
    """One atom of an element, ready to build with."""
    return Structure(((ELEMENTS[symbol], 1),))


@dataclass(frozen=True, eq=False)
class Species:
    """A molecule, atom, ion, or electron.

    Two species are equal when their atoms are joined in the same order and their charges
    agree, so ethanol and dimethyl ether, which have the same atoms, are different species.
    """

    structure: Structure
    charge: int = 0

    @property
    def atoms(self) -> Mapping[Element, int]:
        """The number of atoms of each element."""
        return self.structure.atoms

    @property
    def mass(self) -> Fraction:
        """Molar mass in g/mol. The electrons an ion gains or loses are neglected."""
        total = Fraction(0)
        for element, count in self.atoms.items():
            if element.weight is None:
                raise ChemError(f"{element} has no standard atomic weight")
            total += element.weight * count
        return total

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Structure):
            return other == self
        return (
            isinstance(other, Species)
            and self.structure == other.structure
            and self.charge == other.charge
        )

    def __hash__(self) -> int:
        # A neutral species equals its own structure, so the two must hash alike.
        return hash((self.structure, self.charge)) if self.charge else hash(self.structure)

    def __str__(self) -> str:
        formula = str(self.structure) or "e"
        if self.charge == 0:
            return formula
        size = "" if abs(self.charge) == 1 else abs(self.charge)
        return f"{formula}^{size}{'+' if self.charge > 0 else '-'}"

    def __add__(self, other: "Species | Mixture") -> "Mixture":
        return _as_mixture(self) + other

    def __mul__(self, amount: int) -> "Mixture":
        return _as_mixture(self) * amount

    __rmul__ = __mul__

    def __rshift__(self, products: "Species | Mixture") -> "Reaction":
        return _as_mixture(self) >> products


electron = Species(Structure(()), -1)
"""The electron, as it appears in half-reactions."""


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
        if isinstance(other, Structure):
            raise _unfinished(other)
        if not isinstance(other, Species | Mixture):
            return NotImplemented
        return Mixture.of([*self.amounts.items(), *_as_mixture(other).amounts.items()])

    def __mul__(self, amount: int) -> "Mixture":
        if not isinstance(amount, int):
            return NotImplemented
        _whole(amount, "a coefficient")
        return Mixture({species: amount * n for species, n in self.amounts.items()})

    __rmul__ = __mul__

    def __rshift__(self, products: "Species | Mixture") -> "Reaction":
        if isinstance(products, Structure):
            raise _unfinished(products)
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
