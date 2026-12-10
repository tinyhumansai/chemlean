"""What the programs on qubits and mixed states refuse, and drawing from them."""

import re
from fractions import Fraction
from typing import Any

import pytest

from chemlean import ChemError, agrees, amplitude, exact, phase, pi, sample, turn, use
from chemlean.checker import check
from chemlean.library import LIBRARY

HALF = exact("1/2")


@pytest.fixture
def q() -> Any:
    return use("qubits")


def test_the_circuit_in_the_readme_runs() -> None:
    text = (LIBRARY / "information/README.md").read_text(encoding="utf-8")
    found = re.search(r"```python\n(.*?)```", text, re.S)
    assert found
    assert not check(found[1]).problems


def test_a_pair_is_drawn_as_a_pair(q: Any) -> None:
    pair = q.run(q.start(2), q.hadamard(0), q.controlled_not(0, 1))
    results = sample(q.chances(pair), 1000, seed=1)
    assert set(results) == {(0, 0), (1, 1)}
    assert 440 < results.count((0, 0)) < 560


def test_rejects_gates_that_make_no_sense(q: Any) -> None:
    m = use("matrices")
    with pytest.raises(ChemError, match="keep the chances"):
        q.gate("lossy", m.diagonal(1, HALF), 0)
    with pytest.raises(ChemError, match="needs a matrix of 4 rows"):
        q.gate("small", m.identity(2), 0, 1)
    with pytest.raises(ChemError, match="uses one qubit twice"):
        q.controlled_not(1, 1)
    with pytest.raises(ChemError, match="turns around 'x', 'y', or 'z'"):
        q.turned(0, HALF, "up")


@pytest.mark.parametrize("place", [-1, 2])
def test_rejects_qubits_that_are_not_there(q: Any, place: int) -> None:
    """Python would read -1 as the last one, which nobody means here."""
    with pytest.raises(ChemError, match="of 2"):
        q.apply(q.start(2), q.flip(place))
    with pytest.raises(ChemError, match="of 2"):
        q.measure(q.start(2), place)


def test_rejects_states_that_are_none(q: Any) -> None:
    for bits in ((), (0, 2)):
        with pytest.raises(ChemError, match="names no state"):
            q.basis(*bits)
    with pytest.raises(ChemError, match="do not add up to 1"):
        q.measure({(0,): amplitude(2)}, 0)


def test_says_how_many_outcomes_it_can_follow(q: Any) -> None:
    full = [q.hadamard(k) for k in range(12)]
    assert len(q.run(q.start(13), *full)) == 4096
    with pytest.raises(ChemError, match="at most 4096"):
        q.run(q.start(13), *full, q.hadamard(12))


def test_a_gate_with_an_error_gives_chances_with_a_bound(q: Any) -> None:
    """An angle in radians has pi in it, so nothing after it is exact."""
    m = use("matrices")
    tilt = q.gate("tilt", m.diagonal(amplitude(1), phase(1)), 0)
    found = q.chances(q.run(q.start(1), q.hadamard(0), tilt, q.hadamard(0)))
    assert found[(0,)].error > 0
    assert abs(found[(0,)] + found[(1,)] - 1) < exact("1e-30")
    results = q.measure(q.run(q.start(1), q.hadamard(0), tilt, q.hadamard(0)), 0)
    assert set(results) == {(0,), (1,)}


def test_a_mixture_is_checked_before_it_is_used() -> None:
    mixed, m = use("mixed_states"), use("matrices")
    up = m.column(turn(0), 0)
    with pytest.raises(ChemError, match="add up to 1/2, not 1"):
        mixed.mixture((HALF, up))
    with pytest.raises(ChemError, match="need 4 rows, not 2"):
        mixed.part(m.identity(2) / 2, (2, 2), (0,))
    with pytest.raises(ChemError, match="no parts"):
        mixed.part(m.identity(4) / 4, (2, 2), (2,))
    raising = m.Matrix([[0, 1], [0, 0]])
    with pytest.raises(ChemError, match="can be measured"):
        mixed.average(raising, m.identity(2) / 2)
    with pytest.raises(ChemError, match="real eigenvalues"):
        mixed.none_negative(raising)


def test_a_measurement_is_checked_before_it_is_used() -> None:
    measurement, m = use("measurement"), use("matrices")
    up, down = m.column(turn(0), 0), m.column(0, turn(0))
    with pytest.raises(ChemError, match="do not add up to certainty"):
        measurement.sharp(up)
    ways, rho = measurement.sharp(up, down), up @ up.dagger
    with pytest.raises(ChemError, match="never found"):
        measurement.after(ways, rho, 1)
    with pytest.raises(ChemError, match="not a state"):
        measurement.chances(ways, m.identity(2))


def test_entanglement_is_judged_only_where_the_rule_holds() -> None:
    entanglement, m = use("entanglement"), use("matrices")
    with pytest.raises(ChemError, match="for two qubits"):
        entanglement.are_entangled(m.identity(8) / 8)
    with pytest.raises(ChemError, match="not a state"):
        entanglement.are_entangled(m.identity(4))
    with pytest.raises(ChemError, match="more than two states"):
        entanglement.pair_tangle(m.identity(4) / 4)
    with pytest.raises(ChemError, match="leave the far qubit alone"):
        use("nonlocality").no_message(entanglement.singlet, use("qubits").flip(1), 1)


def test_an_outcome_that_surely_cannot_happen_is_dropped_whatever_its_number(q: Any) -> None:
    """With a gate that has an error, the zeros are ordinary amplitudes and not exact ones."""
    m = use("matrices")
    tilt = q.gate("tilt", m.diagonal(amplitude(1), phase(1)), 0)
    state = q.run(q.basis(1), tilt, tilt)
    assert set(state) == {(1,)}
    assert set(q.measure(state, 0)) == {(1,)}


def test_refuses_to_say_what_follows_a_result_that_may_be_impossible(q: Any) -> None:
    """The error of a whole turn in radians hides whether 1 can be found at all."""
    m = use("matrices")
    whole = q.gate("whole", m.diagonal(amplitude(1), phase(2 * pi)), 0)
    state = q.run(q.start(1), q.hadamard(0), whole, q.hadamard(0))
    assert set(state) == {(0,), (1,)}
    with pytest.raises(ChemError, match="may be impossible"):
        q.measure(state, 0)


def test_entropy_does_not_depend_on_where_the_search_for_levels_looks() -> None:
    """This chance is the middle of the range that the search starts from."""
    mixed, m = use("mixed_states"), use("matrices")
    middle = exact("1004973/1994000")
    found = mixed.entropy(m.diagonal(middle, 1 - middle))
    assert abs(found - 1) < exact("0.001")


@pytest.mark.parametrize("places", [(-1,), (2,), (0, 0)])
def test_a_part_is_named_by_qubits_that_are_there(places: tuple[int, ...]) -> None:
    entanglement = use("entanglement")
    for look in (entanglement.seen_from, entanglement.shared_bits, entanglement.stands_alone):
        with pytest.raises(ChemError, match="no part made of qubits"):
            look(entanglement.singlet, *places)


def test_a_state_must_be_complete_before_its_parts_are_judged() -> None:
    entanglement = use("entanglement")
    twice = {(0, 0): turn(0) * 2}
    with pytest.raises(ChemError, match="do not add up to 1"):
        entanglement.tangle(twice, 0)
    with pytest.raises(ChemError, match="do not add up to 1"):
        entanglement.density(twice)


def test_rejects_chances_that_are_none_and_states_that_are_none() -> None:
    mixed, entanglement, m = use("mixed_states"), use("entanglement"), use("matrices")
    up, down = m.column(turn(0), 0), m.column(0, turn(0))
    with pytest.raises(ChemError, match="chance below zero"):
        mixed.mixture((exact(2), up), (exact(-1), down))
    with pytest.raises(ChemError, match="not a state"):
        mixed.mixture((exact(1), up * 2))
    with pytest.raises(ChemError, match="not a state"):
        mixed.entropy(m.diagonal(HALF, 0))
    with pytest.raises(ChemError, match="not a state"):
        entanglement.pair_tangle(m.identity(4))


def test_a_result_is_named_by_its_place_in_the_list() -> None:
    """Python would read -1 as the last one."""
    measurement, m = use("measurement"), use("matrices")
    up, down = m.column(turn(0), 0), m.column(0, turn(0))
    for result in (-1, 2):
        with pytest.raises(ChemError, match="has no result"):
            measurement.after(measurement.sharp(up, down), down @ down.dagger, result)
    with pytest.raises(ChemError, match="at least once"):
        measurement.chance_to_stay(HALF, 0)


def test_refuses_matrices_and_states_that_are_too_large(q: Any) -> None:
    entanglement = use("entanglement")
    with pytest.raises(ChemError, match="at most 8 qubits"):
        q.as_matrix(9, q.flip(0))
    with pytest.raises(ChemError, match="at most 8 qubits"):
        entanglement.density(entanglement.cat(9))
    with pytest.raises(ChemError, match="at most 16 can be checked"):
        use("mixed_states").entropy(entanglement.density(entanglement.cat(5)))
    full = q.run(q.start(7), *[q.hadamard(k) for k in range(7)])
    with pytest.raises(ChemError, match="at most 4096"):
        q.beside(full, full)
    # One qubit of a large state is still a small matrix.
    assert entanglement.tangle(entanglement.cat(40), 39) == 1


@pytest.mark.parametrize("number", [10**18 + 9, Fraction(10**18 + 9, 2)])
def test_the_best_root_of_a_large_prime_has_a_bound(number: int | Fraction) -> None:
    root = use("matrices").best_root(number)
    assert root.error > 0
    assert agrees(root**2, number)
