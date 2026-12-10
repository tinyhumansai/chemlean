"""What the programs on quantum states that change in time refuse, and the bounds they promise."""

from typing import Any

import pytest

from chemlean import ChemError, amplitude, cos, exact, measured, phase, quantity, sin, turn, use

HALF = exact("1/2")


@pytest.fixture
def m() -> Any:
    return use("matrices")


@pytest.fixture
def evolution() -> Any:
    return use("time_evolution")


@pytest.mark.parametrize("time", ["1/7", "3", "40", "-40", "390"])
def test_the_true_state_lies_within_the_stated_error(m: Any, evolution: Any, time: str) -> None:
    """The answer for one Pauli matrix is a cosine and a sine, which share no code with it.

    The error must also stay small for long times. Bounds on each entry would grow without end.
    """
    (x,), (y,) = evolution.evolved(m.column(1, 0), m.pauli_x, exact(time)).rows
    for found, right in ((x.re, cos(exact(time))), (y.im, -sin(exact(time)))):
        assert 0 < found.error < exact("1e-20")
        assert abs(found - right).least <= 0


def test_a_measured_energy_leaves_its_mark(m: Any, evolution: Any) -> None:
    gap = measured("2.00(1)", "a test")
    (x,), _ = evolution.evolved(m.column(1, 0), m.diagonal(gap, -gap), exact(1)).rows
    assert x.re.measured and x.re.error > exact("0.001")


def test_rejects_energies_and_states_that_do_not_fit(m: Any, evolution: Any) -> None:
    up = m.column(1, 0)
    with pytest.raises(ChemError, match="can be an energy"):
        evolution.evolved(up, m.Matrix([[0, 1], [0, 0]]), exact(1))
    with pytest.raises(ChemError, match="a column of 3 rows"):
        evolution.evolved(up, m.identity(3), exact(1))
    with pytest.raises(ChemError, match="at most 400 can be followed"):
        evolution.evolved(up, m.pauli_z, exact(401))


def test_units_must_cancel_in_energy_times_time(m: Any, evolution: Any) -> None:
    energy = m.diagonal(quantity("1 eV"), quantity("-1 eV"))
    with pytest.raises(ChemError):
        evolution.evolved(m.column(1, 0), energy, quantity("1 fs"))


def test_ladder_states_refuse_what_they_cannot_hold() -> None:
    ladder = use("ladder_states")
    with pytest.raises(ChemError, match="no states with -1 quanta"):
        ladder.quanta(-1)
    with pytest.raises(ChemError, match="over 100 quanta"):
        ladder.steady(exact(11))
    for share in (exact(-1), exact("9/10")):
        with pytest.raises(ChemError, match="from 0 to below 9/10"):
            ladder.squeezed(share)
    assert ladder.lowered(ladder.quanta(0)) == {}


def test_a_steady_state_keeps_nearly_all_of_its_chance() -> None:
    ladder = use("ladder_states")
    for size in (exact(0), turn(exact("1/3")) * 3, amplitude(6, 8)):
        total = sum(x.probability for x in ladder.steady(size).values())
        assert abs(total - 1) < exact("1e-28")


def test_a_steady_state_takes_a_size_with_an_error() -> None:
    state = use("ladder_states").steady(phase(1) * 2)
    assert abs(sum(x.probability for x in state.values()) - 1) < exact("1e-20")


def test_leaks_take_shares_from_0_to_1() -> None:
    open_systems = use("open_systems")
    for make in (open_systems.loss, open_systems.blur, open_systems.scramble):
        for share in (exact("-1/10"), exact("11/10")):
            with pytest.raises(ChemError, match="from 0 to 1"):
                make(share)


def test_a_phase_cannot_outlast_twice_the_energy() -> None:
    open_systems, mixed = use("open_systems"), use("mixed_states")
    rho = mixed.from_arrow(exact(1), exact(0), exact(0))
    with pytest.raises(ChemError, match="twice as long as its energy"):
        open_systems.relaxed(rho, exact(1), exact(1), exact(3))
    last = open_systems.relaxed(rho, exact(1), exact(1), exact(2))
    assert mixed.is_state(last)


def test_half_a_turn_is_not_read_as_a_small_phase() -> None:
    with pytest.raises(ChemError, match="does not cover this case"):
        use("geometric_phase").phase_of_a_round_trip(exact("1/4"))


def test_the_golden_rule_is_refused_outside_its_range(evolution: Any) -> None:
    for case in (("1/2", "1", "4"), ("1/2", "1", "1/10"), ("9/8", "1", "1/2")):
        with pytest.raises(ChemError, match="does not cover this case"):
            evolution.chance_to_stay(*(exact(x) for x in case))
