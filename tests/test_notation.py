import pytest

from chemlean.chemistry import ELECTRON, Species
from chemlean.errors import ChemError
from chemlean.notation import parse_mixture, parse_reaction, parse_species


def atoms(text: str) -> dict[str, int]:
    return {e.symbol: n for e, n in parse_species(text).atoms.items()}


def test_reads_nested_groups() -> None:
    assert atoms("Ca(OH)2") == {"Ca": 1, "O": 2, "H": 2}
    assert atoms("((CH3)2N)3P") == {"C": 6, "H": 18, "N": 3, "P": 1}


def test_case_separates_carbon_monoxide_from_cobalt() -> None:
    assert atoms("CO") == {"C": 1, "O": 1}
    assert atoms("Co") == {"Co": 1}


def test_reads_charges() -> None:
    assert parse_species("SO4^2-").charge == -2
    assert parse_species("Na^+").charge == 1
    assert parse_species("e^-") == ELECTRON


@pytest.mark.parametrize("text", ["2 (NH4)2SO4 + Cl^-", "Fe^3+ + 5 e^-", "H2O"])
def test_printing_a_mixture_round_trips(text: str) -> None:
    assert str(parse_mixture(text)) == text


def test_repeated_species_merge_and_order_is_irrelevant() -> None:
    assert parse_mixture("H2 + O2 + H2") == parse_mixture("O2 + 2 H2")


def test_accepts_either_arrow() -> None:
    assert parse_reaction("Na^+ + Cl^--> NaCl") == parse_reaction("Na^+ + Cl^- → NaCl")


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("Xx2", "unknown element 'Xx'"),
        ("", "cannot read ''"),
        ("e", "cannot read formula 'e'"),
        ("H0", "not a valid count"),
        ("H02", "not a valid count"),
        ("(OH)0", "not a valid count"),
        ("(OH", "incomplete formula"),
        ("OH)2", "misplaced"),
        ("O()", "misplaced"),
        ("2 H2O", "has a coefficient"),
        ("0 H2O", "must be positive"),
        ("Na^0+", "must be positive"),
        ("Na^", "cannot read 'Na\\^'"),
        ("H2+O2", "put spaces around"),
    ],
)
def test_rejects_malformed_species(text: str, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        parse_species(text)


@pytest.mark.parametrize("text", ["H2 + O2", "H2 -> O2 -> H2O"])
def test_a_reaction_needs_exactly_one_arrow(text: str) -> None:
    with pytest.raises(ChemError, match="expected one '->'"):
        parse_reaction(text)


def test_a_species_checks_its_own_formula() -> None:
    with pytest.raises(ChemError, match="unknown element"):
        Species("Zz")
