"""What shrinks in proportion to itself never reaches zero, and what reaches zero is refused."""

from collections.abc import Iterator

import pytest

from chemlean import ChemError, given, lasts, sqrt, unknown
from chemlean.checker import check
from chemlean.evidence import gather
from chemlean.prover import nothing_given


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    """`lasts` is refused outside a claim, so each test is the body of one."""
    with gather("a test", request.function.__code__), nothing_given():
        yield


def test_no_reactant_of_a_reaction_runs_out() -> None:
    """A + B -> C by mass action, for every rate constant and every amount at the start."""
    a, b, c = unknown("a", "mol/L"), unknown("b", "mol/L"), unknown("c", "mol/L")
    k = unknown("k", "L/mol/s", above=0)
    flow = k * a * b
    rates = [(a, -flow), (b, -flow), (c, flow)]
    assert lasts(rates, always=[a > 0, b > 0], never_falls=[c >= 0])


def test_no_part_of_an_epidemic_goes_below_zero() -> None:
    """The SIR model: who can catch it, who has it, and who is over it."""
    s, i, r = unknown("S"), unknown("I"), unknown("R")
    beta, gamma = unknown("beta", above=0), unknown("gamma", above=0)
    rates = [(s, -beta * s * i), (i, beta * s * i - gamma * i), (r, gamma * i)]
    assert lasts(rates, always=[s > 0, i > 0], never_falls=[r >= 0])


def test_what_decays_in_proportion_to_itself_never_reaches_zero() -> None:
    x = unknown("x")
    assert lasts([(x, -x)], always=[x > 0])
    assert lasts([(x, x)], always=[x > 0])
    assert lasts([(x, -(x**2))], always=[x > 0])
    assert lasts([(x, -3 * x)], always=[2 * x > 0])


def test_what_reaches_zero_is_refused_with_its_change_there() -> None:
    """x' = -x - 1 reaches zero, as it falls by at least 1 each second."""
    x = unknown("x")
    with pytest.raises(
        ChemError,
        match=r"cannot show that 'x > 0' lasts: its change is x times a share, plus - 1, which may",
    ):
        lasts([(x, -x - 1)], always=[x > 0])


def test_a_root_that_drains_a_quantity_is_refused() -> None:
    """x' = -sqrt(x) empties x in a finite time, though its change is 0 where x is."""
    x = unknown("x")
    with given(x >= 0):
        root = sqrt(x)
    with pytest.raises(ChemError, match="cannot show that 'x > 0' lasts"):
        lasts([(x, -root)], always=[x > 0])


def test_a_share_with_no_value_at_zero_is_refused() -> None:
    """x' = -x / x^2 is -1 / x, which empties x in a finite time."""
    x = unknown("x")
    with given(x > 0):
        rate = -x / x**2
    with pytest.raises(ChemError, match="a share that may have no value where x is 0"):
        lasts([(x, rate)], always=[x > 0])


def test_a_share_with_a_value_at_zero_is_kept() -> None:
    """Michaelis and Menten: an enzyme uses up its substrate, and never all of it."""
    s, v = unknown("s", "mol/L"), unknown("v", "mol/L/s", above=0)
    half = unknown("K", "mol/L", above=0)
    with given(s >= 0):
        rate = -v * s / (half + s)
    assert lasts([(s, rate)], always=[s > 0])


def test_what_comes_in_may_rest_on_other_claims() -> None:
    """A and B turn into each other. What comes into A is from B, and is not below zero."""
    a, b = unknown("a"), unknown("b")
    there, back = unknown("k1", above=0), unknown("k2", above=0)
    rates = [(a, -there * a + back * b), (b, there * a - back * b)]
    assert lasts(rates, always=[a > 0, b > 0])
    with pytest.raises(
        ChemError,
        match="cannot show that 'a > 0' lasts: its change is a times a share, plus b k2, which may",
    ):
        lasts(rates, always=[a > 0], throughout=[b >= -1])


def test_a_claim_about_more_than_one_unknown_is_not_taken_this_way() -> None:
    x, y = unknown("x"), unknown("y")
    with pytest.raises(ChemError, match=r"cannot show that 'x - y > 0' lasts$"):
        lasts([(x, -(x - y)), (y, 0)], always=[x - y > 0])


def test_staying_above_zero_assumes_nothing_new() -> None:
    result = check(
        "from chemlean import *\nx = unknown('x')\n"
        "@theorem\ndef it():\n"
        "    return lasts([(x, -x)], always=[x > 0])\n"
    )
    assert result.problems == []
    [evidence] = result.evidence
    assert evidence.assumed == ["at the start: 'x > 0'"]


def test_a_share_may_rest_on_another_claim_that_lasts() -> None:
    """x' = x / y has a share 1 / y, which has a value once y > 0 is known to last."""
    x, y = unknown("x"), unknown("y")
    with given(y > 0):
        rate = x / y
    assert lasts([(x, rate), (y, 0)], always=[x > 0, y > 0])
    with pytest.raises(
        ChemError, match="; nor that 'y > 0' lasts: its change is y times a share, plus - 1"
    ):
        lasts([(x, rate), (y, -1)], always=[x > 0, y > 0])


def test_a_root_may_be_part_of_the_share() -> None:
    """x' = -x^(3/2) is x times -sqrt(x), which has a value at 0, so x never reaches it."""
    x = unknown("x")
    with given(x >= 0):
        rate = -(sqrt(x) ** 3)
    assert lasts([(x, rate)], always=[x > 0])
