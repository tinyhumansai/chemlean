"""What the programs on computing with qubits refuse, and checks that share no code with them."""

from collections.abc import Callable
from typing import Any

import pytest

from chemlean import ChemError, exact, turn, use

HALF = exact("1/2")


@pytest.fixture
def q() -> Any:
    return use("qubits")


@pytest.fixture
def tables() -> Any:
    return use("stabilizers")


@pytest.fixture
def mending() -> Any:
    return use("error_correction")


def test_only_bits_are_packed_and_only_one_qubit_is_copied(q: Any) -> None:
    info = use("quantum_information")
    for bits in ((2, 0), (0, -1), (HALF, 0)):
        with pytest.raises(ChemError, match="a bit is 0 or 1"):
            info.packed(*bits)
    with pytest.raises(ChemError, match="state of one qubit"):
        info.copied((), q.start(2))


def test_a_guess_and_a_key_need_shares() -> None:
    info = use("quantum_information")
    with pytest.raises(ChemError, match="from 0 to 1"):
        info.best_guess(exact(2))
    with pytest.raises(ChemError, match="from 0 to 1/2"):
        info.secret_share(exact("3/4"))
    with pytest.raises(ChemError, match="does not cover this case"):
        info.errors_in_the_key(exact(-1))


def test_teleporting_needs_a_whole_state() -> None:
    with pytest.raises(ChemError, match="do not add up to 1"):
        use("quantum_information").teleported({(0,): turn(0) * 2})


def test_numbers_must_fit_into_their_bits(q: Any) -> None:
    algorithms = use("quantum_algorithms")
    assert algorithms.as_bits(5, 4) == (0, 1, 0, 1)
    assert algorithms.as_number((0, 1, 0, 1)) == 5
    for number in (8, -1, HALF):
        with pytest.raises(ChemError, match="does not fit into 3 bits"):
            algorithms.as_bits(number, 3)
    with pytest.raises(ChemError, match="9 does not fit into 2 bits"):
        algorithms.added_into(q.start(3), 1, lambda _: 9)


def test_a_function_needs_bits_to_read_and_bits_to_write(q: Any) -> None:
    """With no bits on one side, nothing would be asked or the answer would be lost."""
    algorithms = use("quantum_algorithms")
    for inputs in (-1, 0, 3):
        with pytest.raises(ChemError, match="from 1 to 2 of the 3 qubits"):
            algorithms.added_into(q.start(3), inputs, lambda _: 0)


def test_rounds_are_found_only_for_bases_that_come_back() -> None:
    algorithms = use("quantum_algorithms")
    with pytest.raises(ChemError, match="share a factor"):
        algorithms.rounds_found(5, 15)
    for number in (1, 2, -15):
        with pytest.raises(ChemError, match="from 3 up"):
            algorithms.rounds_found(2, number)
        with pytest.raises(ChemError, match="from 3 up"):
            algorithms.factors(2, number, 0)
    with pytest.raises(ChemError, match="a result is from 0 to 15"):
        algorithms.factors(7, 15, 99)


def test_too_few_qubits_give_no_factors_rather_than_wrong_ones() -> None:
    """The powers of 2 repeat after 6 steps when divided by 21, and 6 does not divide 2^5."""
    algorithms = use("quantum_algorithms")
    chances = algorithms.rounds_found(2, 21, 5)
    assert sum(chances.values()) == 1
    answers = {found: algorithms.factors(2, 21, found, 5) for found in chances}
    assert set(answers.values()) == {None, (3, 7)}
    assert answers[5] is None  # The most likely one. 5/32 is closer to 3/19 than to 1/6.


def test_words_are_read_and_written_the_same(tables: Any) -> None:
    for word in ("XZI", "-YY", "IYXZ", "-Y"):
        assert tables.pauli(word).word == word
    for word in ("", "-", "--X", "iX", "xz", "X Z"):
        with pytest.raises(ChemError, match="letters I, X, Y, and Z"):
            tables.pauli(word)


def test_a_table_follows_only_its_own_gates(tables: Any) -> None:
    table = tables.start(2)
    for step, message in (
        (("eighth", 0), "use `qubits` for others"),
        (("hadamard", -1), "cannot act on qubits"),
        (("hadamard", 2), "cannot act on qubits"),
        (("controlled_not", 0, 0), "cannot act on qubits"),
        (("controlled_not", 0), "acts on 2 qubits"),
        (("flip", 0, 1), "acts on 1 qubit"),
    ):
        with pytest.raises(ChemError, match=message):
            tables.run(table, step)
    with pytest.raises(ChemError, match="at least one qubit"):
        tables.start(0)


def test_a_table_must_fix_one_state(q: Any, tables: Any) -> None:
    """Too few checks, the same one twice, or two that clash describe no state at all."""
    for words in ((), ("ZI",), ("ZI", "ZI"), ("ZI", "-ZI"), ("ZI", "XI"), ("Z", "Z")):
        table = tuple(tables.pauli(word) for word in words)
        with pytest.raises(ChemError, match="do not fix a state"):
            tables.describes(table, q.start(2))
        with pytest.raises(ChemError, match=r"do not fix a state|numbers of qubits"):
            tables.measure(table, tables.pauli("ZI"))
    with pytest.raises(ChemError, match="numbers of qubits"):
        tables.measure(tables.start(2), tables.pauli("Z"))
    with pytest.raises(ChemError, match="cannot be measured"):
        tables.measure(tables.start(1), tables.pauli("X") @ tables.pauli("Z"))


def test_a_code_needs_enough_checks_that_do_not_repeat(mending: Any) -> None:
    for checks, message in (
        (("ZZ",), "same number of qubits"),
        (("ZZI",), "2 checks"),
        (("ZZI", "ZZI"), "follows from the others"),
        (("ZZI", "-ZZI"), "follows from the others"),
        (("ZZI", "XII"), "must commute"),
    ):
        with pytest.raises(ChemError, match=message):
            mending.Code(checks, "XXX", "ZII")
    with pytest.raises(ChemError, match="must not commute"):
        mending.Code(("ZZI", "IZZ"), "XXX", "ZZI")


def test_errors_belong_to_the_code_they_are_asked_about(mending: Any) -> None:
    with pytest.raises(ChemError, match="numbers of qubits"):
        mending.can_mend(mending.steane, mending.errors_on(3, 1))
    with pytest.raises(ChemError, match="errors on from 0 to 3 qubits"):
        list(mending.errors_on(3, 4))
    with pytest.raises(ChemError, match="errors on from 0 to 3 qubits"):
        list(mending.errors_on(3, -1))


def test_three_copies_hold_one_qubit(q: Any, mending: Any) -> None:
    calls: list[Callable[[], Any]] = [
        lambda: mending.spread(q.start(2)),
        lambda: mending.looked_after(q.start(2)),
        lambda: mending.looked_after(q.start(4)),
    ]
    for call in calls:
        with pytest.raises(ChemError, match="this needs a state of"):
            call()


def test_the_small_surface_code_mends_only_one_kind_of_pair(mending: Any) -> None:
    """Two flips can be one too many, but a flip and a sign flip are mended side by side."""
    surface = mending.surface
    flips, signs = (list(mending.errors_on(9, 1, letter)) for letter in "XZ")
    assert mending.can_mend(surface, [a @ b for a in flips for b in signs])
    assert not mending.can_mend(surface, mending.errors_on(9, 2, "X"))
