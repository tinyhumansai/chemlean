"""The vocabulary of the language: what a `*.chem.py` program is written with.

Anywhere a species, mixture, or reaction is expected, its notation works too, so
`mass("H2O")` and `mass(species("H2O"))` are the same. Quantities are exact integers
and fractions, never floating point.
"""

from collections.abc import Callable, Iterable
from dataclasses import dataclass
from fractions import Fraction

from chemlean.chemistry import Mixture, Reaction, Species, differences
from chemlean.errors import ChemError, TheoremError
from chemlean.notation import parse_mixture, parse_reaction, parse_species
from chemlean.solver import solve


def species(value: str | Species) -> Species:
    """Read a molecule, atom, ion, or electron, such as `species("SO4^2-")`."""
    return parse_species(value) if isinstance(value, str) else value


def mixture(value: str | Species | Mixture) -> Mixture:
    """Read amounts of species, such as `mixture("5 CH4 + 6 O2")`."""
    if isinstance(value, str):
        return parse_mixture(value)
    return Mixture({value: 1}) if isinstance(value, Species) else value


def _any_reaction(value: str | Reaction) -> Reaction:
    return parse_reaction(value) if isinstance(value, str) else value


def reaction(value: str | Reaction) -> Reaction:
    """State a reaction, raising `ChemError` unless it conserves every element and charge."""
    result = _any_reaction(value)
    if problems := result.imbalances:
        raise ChemError("\n  ".join([f"not balanced: {result}", *problems]))
    return result


def balanced(value: str | Reaction) -> bool:
    """Whether a reaction conserves every element and the charge."""
    return not _any_reaction(value).imbalances


def balance(value: str | Reaction) -> Reaction:
    """Find the smallest coefficients that balance a reaction, ignoring any it has."""
    return solve(_any_reaction(value))


def exact(text: str | int) -> Fraction:
    """Write an exact number, such as `exact("18.015")`."""
    if not isinstance(text, str | int):
        raise ChemError(f'write exact("{text}") with quotes, so that no digits are lost')
    try:
        return Fraction(text)
    except (ValueError, ZeroDivisionError) as error:
        raise ChemError(f"'{text}' is not a number") from error


def mass(value: str | Species | Mixture) -> Fraction:
    """Molar mass in g/mol, or the mass of a mixture in grams if its amounts are moles."""
    return mixture(value).mass


def charge(value: str | Species | Mixture) -> int:
    """Net charge."""
    return mixture(value).charge


def count(element: str, value: str | Species | Mixture) -> int:
    """Count the atoms of an element, such as `count("O", "H2SO4")`."""
    atom = parse_species(element)
    if atom.charge or list(atom.atoms.values()) != [1]:
        raise ChemError(f"'{element}' is not an element")
    return mixture(value).atoms[next(iter(atom.atoms))]


def amount(of: str | Species, within: str | Species | Mixture) -> int:
    """How much of a species a mixture holds."""
    return mixture(within).amounts.get(species(of), 0)


def conserved(before: str | Species | Mixture, after: str | Species | Mixture) -> bool:
    """Whether two mixtures have the same atoms and the same charge."""
    return not differences(mixture(before), mixture(after))


def simulate(
    reactions: Iterable[str | Reaction], start: str | Species | Mixture, steps: int
) -> Mixture:
    """Fire balanced reactions up to `steps` times, always the first one that can fire.

    This is stoichiometry only: there are no rates, temperatures, or equilibria. It
    stops early once no reaction has all its reactants.
    """
    if steps < 0:
        raise ChemError("the number of steps cannot be negative")
    checked = [reaction(r) for r in reactions]
    current = mixture(start)
    for _ in range(steps):
        fired = (r.fire(current) for r in checked)
        after = next((result for result in fired if result is not None), None)
        if after is None:
            break
        current = after
    return current


def describe(value: str | Species | Mixture) -> str:
    """Summarize the atoms, charge, and mass of a species or mixture."""
    subject = mixture(value)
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
            return charge("H2O") == 0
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
