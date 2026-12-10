"""What `errors` and `decoherence` refuse, because the question has no answer."""

import pytest

from chemlean import ChemError, amplitude, exact, use

ERRORS, DECOHERENCE = use("errors"), use("decoherence")


@pytest.mark.parametrize("coherence", ["-0.1", "1.1"])
def test_a_coherence_outside_0_to_1_is_refused(coherence: str) -> None:
    with pytest.raises(ChemError, match="a coherence is a number from 0 to 1"):
        DECOHERENCE.chance([amplitude(1), amplitude(1)], exact(coherence))


@pytest.mark.parametrize("alike", [{(1, 0): 1}, {(0, 0): 1}, {(0, 2): 1}, {(0, 1): 2}])
def test_errors_cannot_be_alike_in_a_way_that_makes_no_sense(
    alike: dict[tuple[int, int], int],
) -> None:
    with pytest.raises(ChemError, match="`alike` needs two places in order and a number"):
        ERRORS.spread_through(lambda x, y: x - y, (exact(3), exact(2)), (1, 1), alike)


def test_one_reading_is_not_called_consistent() -> None:
    with pytest.raises(ChemError, match="one reading has nothing to be consistent with"):
        ERRORS.readings_are_consistent([(exact(1), exact(1))])


def test_a_formula_that_bends_too_much_for_its_error_is_refused() -> None:
    with pytest.raises(ChemError, match="reduction 'spread_after' does not cover this case"):
        ERRORS.spread_after(lambda x: x**2, exact(1), exact(1))
