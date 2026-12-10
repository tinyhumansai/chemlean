"""Reading chemical notation, such as `MnO4^- + 8 H^+ + 5 e^- -> Mn^2+ + 4 H2O`."""

import re

from chemlean.chemistry import Mixture, Reaction, Species
from chemlean.errors import ChemError

_TERM = re.compile(
    r"(?P<amount>\d+)?\s*(?P<formula>[A-Za-z(][A-Za-z0-9()]*)(?:\^(?P<size>\d*)(?P<sign>[+-]))?",
    re.ASCII,
)


def parse_term(text: str) -> tuple[Species, int]:
    """Read a species and its coefficient, such as `2 SO4^2-`."""
    match = _TERM.fullmatch(text.strip())
    if match is None:
        hint = "; put spaces around the '+' between species" if "+" in text else ""
        raise ChemError(f"cannot read '{text.strip()}' as a species{hint}")
    amount, size = match["amount"] or "1", match["size"] or "1"
    if amount.startswith("0") or size.startswith("0"):
        raise ChemError(f"coefficients and charges in '{text.strip()}' must be positive")
    charge = {"+": int(size), "-": -int(size), None: 0}[match["sign"]]
    return Species(match["formula"], charge), int(amount)


def parse_species(text: str) -> Species:
    """Read one species, such as `SO4^2-`. The electron is `e^-`."""
    species, amount = parse_term(text)
    if amount != 1:
        raise ChemError(f"expected one species, but '{text}' has a coefficient")
    return species


def parse_mixture(text: str) -> Mixture:
    """Read amounts of species, such as `2 H2 + O2`."""
    return Mixture.of(parse_term(term) for term in re.split(r"\s\+\s", text))


def parse_reaction(text: str) -> Reaction:
    """Read a reaction, such as `2 H2 + O2 -> 2 H2O`. It need not be balanced."""
    sides = re.split(r"->|→", text)
    if len(sides) != 2:
        raise ChemError(f"expected one '->' in the reaction '{text}'")
    return Reaction(parse_mixture(sides[0]), parse_mixture(sides[1]))
