"""The vocabulary of the language: what a `*.chem.py` program is written with.

Chemistry is built from variables. `H * 2 + O` joins atoms, `molecule(H * 2 + O)` makes a
substance of them, and substances combine into mixtures and reactions with `+` and `>>`.
Where a substance is expected, joined atoms will do, so `mass(H * 2 + O)` works.
"""

from collections.abc import Callable, Iterable
from dataclasses import dataclass
from fractions import Fraction

from chemlean.chemistry import Mixture, Reaction, Species, Structure, differences
from chemlean.errors import ChemError, TheoremError
from chemlean.solver import solve

Matter = Structure | Species | Mixture
"""Anything made of atoms. Joined atoms count as one neutral molecule."""


def _not_text(value: object, example: str) -> ChemError:
    return ChemError(f"cannot use {value!r} here; build it from variables, such as {example}")


def molecule(atoms: Structure) -> Species:
    """Make a neutral substance from joined atoms, such as `molecule(H * 2 + O)`."""
    if not isinstance(atoms, Structure):
        raise _not_text(atoms, "molecule(H * 2 + O)")
    return Species(atoms)


def ion(atoms: Structure, charge: int) -> Species:
    """Make a charged substance from joined atoms, such as `ion(S + O * 4, -2)`."""
    if not isinstance(atoms, Structure) or not isinstance(charge, int):
        raise _not_text((atoms, charge), "ion(S + O * 4, -2)")
    if charge == 0:
        raise ChemError(f"an ion has a charge; use molecule(...) for neutral {atoms}")
    return Species(atoms, charge)


def _species(value: Structure | Species) -> Species:
    return value if isinstance(value, Species) else molecule(value)


def _mixture(value: Matter) -> Mixture:
    return value if isinstance(value, Mixture) else Mixture({_species(value): 1})


def _reaction(value: Reaction) -> Reaction:
    if not isinstance(value, Reaction):
        raise _not_text(value, "2 * hydrogen + oxygen >> 2 * water")
    return value


def reaction(value: Reaction) -> Reaction:
    """State a reaction, raising `ChemError` unless it conserves every element and charge."""
    result = _reaction(value)
    if problems := result.imbalances:
        raise ChemError("\n  ".join([f"not balanced: {result}", *problems]))
    return result


def balanced(value: Reaction) -> bool:
    """Whether a reaction conserves every element and the charge."""
    return not _reaction(value).imbalances


def balance(value: Reaction) -> Reaction:
    """Find the smallest coefficients that balance a reaction, ignoring any it has."""
    return solve(_reaction(value))


def exact(text: str | int) -> Fraction:
    """Write an exact number, such as `exact("18.015")`."""
    if not isinstance(text, str | int):
        raise ChemError(f'write exact("{text}") with quotes, so that no digits are lost')
    try:
        return Fraction(text)
    except (ValueError, ZeroDivisionError) as error:
        raise ChemError(f"'{text}' is not a number") from error


def mass(value: Matter) -> Fraction:
    """Molar mass in g/mol, or the mass of a mixture in grams if its amounts are moles."""
    return _mixture(value).mass


def charge(value: Matter) -> int:
    """Net charge."""
    return _mixture(value).charge


def count(element: Structure, value: Matter) -> int:
    """Count the atoms of an element, such as `count(O, water)`."""
    if not isinstance(element, Structure) or list(element.atoms.values()) != [1]:
        raise ChemError(f"cannot count '{element}': name one element, such as count(O, water)")
    return _mixture(value).atoms[next(iter(element.atoms))]


def amount(of: Structure | Species, within: Matter) -> int:
    """How much of a species a mixture holds."""
    return _mixture(within).amounts.get(_species(of), 0)


def conserved(before: Matter, after: Matter) -> bool:
    """Whether two mixtures have the same atoms and the same charge."""
    return not differences(_mixture(before), _mixture(after))


def simulate(reactions: Iterable[Reaction], start: Matter, steps: int) -> Mixture:
    """Fire balanced reactions up to `steps` times, always the first one that can fire.

    This is stoichiometry only: there are no rates, temperatures, or equilibria. It
    stops early once no reaction has all its reactants.
    """
    if steps < 0:
        raise ChemError("the number of steps cannot be negative")
    checked = [reaction(r) for r in reactions]
    current = _mixture(start)
    for _ in range(steps):
        fired = (r.fire(current) for r in checked)
        after = next((result for result in fired if result is not None), None)
        if after is None:
            break
        current = after
    return current


def describe(value: Matter) -> str:
    """Summarize the atoms, charge, and mass of a species or mixture."""
    subject = _mixture(value)
    atoms = ", ".join(f"{element}: {n}" for element, n in subject.atoms.items())
    try:
        # Standard weights have at most four decimal places, so this loses nothing.
        weight = f"{float(subject.mass):.4f}".rstrip("0").rstrip(".") + " g/mol"
    except ChemError as error:
        weight = f"unknown ({error})"
    return f"{subject}\n  atoms: {atoms or 'none'}\n  charge: {subject.charge}\n  mass: {weight}"


@dataclass(frozen=True)
class Theorem:
    """A statement that was checked and holds."""

    name: str
    statement: str


def theorem(claim: Callable[[], bool]) -> Theorem:
    """Check a claim, raising `TheoremError` unless it returns `True`.

    Use it as a decorator. The claim is checked by computing it, once, on the spot:

        @theorem
        def water_is_neutral():
            return charge(H * 2 + O) == 0
    """
    name = claim.__name__
    result = claim()
    if not isinstance(result, bool):
        raise TheoremError(f"theorem '{name}' must return True or False, not {result!r}")
    if not result:
        raise TheoremError(f"theorem '{name}' is false")
    return Theorem(name, (claim.__doc__ or "").strip())


@dataclass(frozen=True)
class Law:
    """A rule of nature, stated as a test that a concrete case passes or fails."""

    name: str
    statement: str
    test: Callable[..., bool]

    def __call__(self, *case: object) -> bool:
        """Whether a concrete case obeys this law."""
        result = self.test(*case)
        if not isinstance(result, bool):
            raise ChemError(f"law '{self.name}' must return True or False, not {result!r}")
        return result


def law(test: Callable[..., bool]) -> Law:
    """State a law of nature. Its docstring says what it claims and when it applies.

    Chemlean takes a law as given: defining one does not show that nature obeys it.

        @law
        def charge_is_conserved(r):
            "A reaction neither creates nor destroys net charge."
            return charge(r.reactants) == charge(r.products)
    """
    statement = (test.__doc__ or "").strip()
    if not statement:
        raise ChemError(f"law '{test.__name__}' needs a docstring saying what it claims")
    return Law(test.__name__, statement, test)
