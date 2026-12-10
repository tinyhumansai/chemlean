from fractions import Fraction

import pytest

from chemlean import (
    ChemError,
    TheoremError,
    amount,
    balance,
    balanced,
    charge,
    conserved,
    count,
    describe,
    exact,
    mass,
    mixture,
    reaction,
    simulate,
    species,
    theorem,
)
from chemlean.elements import ELEMENTS

BURN = "CH4 + 2 O2 -> CO2 + 2 H2O"


def test_the_element_table_is_complete() -> None:
    assert len(ELEMENTS) == 118
    known = {"H": 1, "Fe": 26, "Ag": 47, "Nd": 60, "Au": 79, "U": 92, "Og": 118}
    assert {symbol: ELEMENTS[symbol].number for symbol in known} == known
    weights = {"Cl": "35.45", "Ag": "107.87", "Au": "196.97", "U": "238.03"}
    assert {symbol: ELEMENTS[symbol].weight for symbol in weights} == {
        symbol: Fraction(weight) for symbol, weight in weights.items()
    }


def test_mass_is_exact() -> None:
    assert mass("H2SO4") == exact("98.072")
    assert mass("2 H2O") == 2 * mass("H2O")


def test_mass_needs_a_standard_weight() -> None:
    with pytest.raises(ChemError, match="Tc has no standard atomic weight"):
        mass("TcO2")
    assert "unknown (Tc has no standard atomic weight)" in describe("TcO2")


def test_counts_atoms_charge_and_amounts() -> None:
    assert count("O", "2 H2SO4") == 8
    assert count("N", "H2O") == 0
    assert charge("2 Na^+ + SO4^2-") == 0
    assert amount("O2", "2 H2 + 3 O2") == 3
    assert amount("N2", "O2") == 0


@pytest.mark.parametrize("text", ["O2", "OH", "O^2-"])
def test_count_needs_an_element(text: str) -> None:
    with pytest.raises(ChemError, match="is not an element"):
        count(text, "H2O")


def test_describe() -> None:
    expected = "SO4^2-\n  atoms: S: 1, O: 4\n  charge: -2\n  mass: 96.056 g/mol"
    assert describe("SO4^2-") == expected
    assert "atoms: none" in describe("e^-")


def test_rejects_unbalanced_atoms_and_charge() -> None:
    with pytest.raises(ChemError, match="H: 4 on the left, 2 on the right"):
        reaction("CH4 + O2 -> CO2 + H2O")
    with pytest.raises(ChemError, match="charge: 2 on the left, 3 on the right"):
        reaction("Fe^2+ -> Fe^3+")
    assert not balanced("Fe^2+ -> Fe^3+")


def test_operators_match_the_notation() -> None:
    h2, o2, water = species("H2"), species("O2"), species("H2O")
    assert reaction(2 * h2 + o2 >> 2 * water) == reaction("2 H2 + O2 -> 2 H2O")
    assert water >> water == reaction("H2O -> H2O")
    assert 2 * (h2 + o2) == mixture("2 H2 + 2 O2")


def test_operators_reject_nonsense() -> None:
    water = species("H2O")
    with pytest.raises(ChemError, match="must be positive"):
        0 * water
    with pytest.raises(TypeError):
        0.5 * water  # type: ignore[operator]
    with pytest.raises(TypeError):
        water + 1  # type: ignore[operator]
    with pytest.raises(TypeError):
        water >> 1  # type: ignore[operator]


@pytest.mark.parametrize(
    "answer",
    [
        "C3H8 + 5 O2 -> 3 CO2 + 4 H2O",
        "2 C2H6 + 7 O2 -> 4 CO2 + 6 H2O",
        "MnO4^- + 5 Fe^2+ + 8 H^+ -> Mn^2+ + 5 Fe^3+ + 4 H2O",
        "Fe^2+ -> Fe^3+ + e^-",
    ],
)
def test_balance_recovers_the_coefficients(answer: str) -> None:
    terms = (term for term in answer.split() if not term.isdigit())
    assert str(balance(" ".join(terms))) == answer


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("H2 -> O2", "no coefficients"),
        ("H2O + H2 -> O2", "no positive coefficients"),
        ("C + O2 -> CO + CO2", "not unique"),
    ],
)
def test_balance_explains_failure(text: str, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        balance(text)


def test_simulation_stops_when_a_reactant_runs_out() -> None:
    after = simulate([BURN], "5 CH4 + 6 O2", steps=100)
    assert after == mixture("2 CH4 + 3 CO2 + 6 H2O")
    assert conserved("5 CH4 + 6 O2", after)


def test_simulation_respects_the_step_limit_and_order() -> None:
    assert simulate([BURN], "5 CH4 + 6 O2", steps=0) == mixture("5 CH4 + 6 O2")
    forward = reaction("N2O4 -> 2 NO2")
    assert simulate([forward, forward.reverse()], "N2O4", steps=2) == mixture("N2O4")


def test_simulation_rejects_bad_input() -> None:
    with pytest.raises(ChemError, match="not balanced"):
        simulate(["H2 -> H2O"], "H2", steps=1)
    with pytest.raises(ChemError, match="negative"):
        simulate([BURN], "CH4", steps=-1)


@pytest.mark.parametrize("value", ["ten", "1/0", 18.015])
def test_exact_rejects_what_it_cannot_represent(value: str) -> None:
    with pytest.raises(ChemError):
        exact(value)


def test_theorem_keeps_its_name_and_statement() -> None:
    @theorem
    def neutral() -> bool:
        """Water is neutral."""
        return charge("H2O") == 0

    assert (neutral.name, neutral.statement) == ("neutral", "Water is neutral.")


def test_theorem_rejects_false_and_non_boolean_claims() -> None:
    with pytest.raises(TheoremError, match="is false"):
        theorem(lambda: False)
    with pytest.raises(TheoremError, match="must return True or False"):
        theorem(lambda: 1)  # type: ignore[arg-type, return-value]
