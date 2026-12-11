"""Claims about every case: what is proved, and above all what has to be refused."""

from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest

from chemlean import ChemError, change, given, lasts, quantity, show, sqrt, unknown, use
from chemlean.checker import check
from chemlean.polynomials import Polynomial
from chemlean.prover import Claim, _adds_up, _Fact


def test_a_claim_covers_every_mass() -> None:
    m, n = unknown("m", "kg", above=0), unknown("n", "kg", above=0)
    assert (m + n) / 2 >= sqrt(m * n)
    assert 1 / m + 1 / n >= 4 / (m + n)
    assert m * n / (m + n) < m


def test_roots_and_sizes_are_never_below_zero() -> None:
    x = unknown("x")
    assert abs(x) >= x
    assert sqrt(x**2) ** 2 == x**2


def test_what_is_given_counts_inside_its_block() -> None:
    x, y = unknown("x"), unknown("y")
    with given(x > y, y > 0):
        assert 1 / y > 1 / x
        assert x**3 > y**3
    with pytest.raises(ChemError, match="it fails for"):
        bool(x > y)


def test_squares_can_be_named_to_help() -> None:
    x, y = unknown("x"), unknown("y")
    assert show(x**2 + x * y + y**2 >= 0, using=[2 * x + y, y])


@pytest.mark.parametrize(
    ("claim", "case"),
    [
        (lambda x, _: x**2 > 0, "x = 0"),
        (lambda x, _: sqrt(x**2) == x, "x = -1000"),
        (lambda _, p: p > 1, "p = "),
    ],
)
def test_a_claim_that_fails_somewhere_names_a_case(claim, case: str) -> None:  # type: ignore[no-untyped-def]
    with pytest.raises(ChemError, match=f"it fails for {case}"):
        bool(claim(unknown("x"), unknown("p", above=0)))


def test_a_claim_that_fails_everywhere_is_false() -> None:
    assert not unknown("x") ** 2 < 0


def test_nothing_is_divided_by_what_could_be_zero() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="division by x, which could be zero"):
        _ = 1 / x
    with given(x != 0):
        assert show(1 / x**2 > 0)


@pytest.mark.parametrize("make", [lambda x: 1 / x, sqrt])
def test_a_formula_does_not_outlive_what_it_needs(make) -> None:  # type: ignore[no-untyped-def]
    """1 / x made where x > 0 was given would otherwise be above zero for every x."""
    x = unknown("x")
    with given(x > 0):
        made = make(x)
    with pytest.raises(ChemError, match="ask for the proof inside the block"):
        bool(made >= 0)


def test_what_can_never_be_true_is_not_given() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="no case was found"), given(x > 1, x < 0):
        pass
    with given(x > 41, x < 42, example=[x == Fraction(83, 2)]):
        assert show(x > 40)
    with pytest.raises(ChemError, match="no case was found"), given(x > 41, example=[x == 3]):
        pass


def test_units_are_kept_apart() -> None:
    with pytest.raises(ChemError, match="cannot add"):
        _ = unknown("x", "m") + unknown("t", "s")


def test_inexact_numbers_are_refused() -> None:
    with pytest.raises(ChemError, match="is not exact"):
        _ = unknown("x") * sqrt(quantity("2"))


def test_a_proof_is_added_up_again_by_code_that_did_not_find_it() -> None:
    x: Polynomial = {((0, 1),): Fraction(1)}
    fact, other = _Fact(x, True), _Fact(x, True)
    assert _adds_up(x, True, [(Fraction(1), (fact,), ())], [fact])
    assert not _adds_up(x, True, [(Fraction(2), (fact,), ())], [fact])
    assert not _adds_up(x, True, [(Fraction(1), (other,), ())], [fact])
    assert not _adds_up(x, True, [(Fraction(1), (_Fact(x, False),), ())], [fact])
    below: Polynomial = {((0, 1),): Fraction(-1)}
    assert not _adds_up(below, False, [(Fraction(-1), (fact,), ())], [fact])


def test_a_theorem_can_return_a_claim() -> None:
    program = dedent(
        """
        from chemlean import *
        x = unknown("x")
        assert x ** 2 >= 0

        @theorem
        def holds():
            return x ** 2 + 1 > 0

        @theorem
        def fails():
            return x > 0
        """
    )
    result = check(program, "x.chem.py")
    assert [theorem.name for theorem in result.theorems] == ["holds"]
    assert "does not hold in every case" in result.problems[0].message


# --- Motion. ---


def test_energy_lasts_for_any_three_bodies_under_the_gravity_of_the_library() -> None:
    raw = use("interacting_bodies")
    strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
    pull = raw.gravity(strength)
    bodies = [
        raw.body(
            unknown(f"m{i}", "kg", above=0),
            [unknown(f"{way}{i}", "m") for way in "xyz"],
            [unknown(f"{way}{i}'", "m/s") for way in "xyz"],
        )
        for i in range(3)
    ]
    pairs = [(bodies[i], bodies[j]) for i in range(3) for j in range(i + 1, 3)]

    def apart(a: Any, b: Any) -> Any:
        return sqrt(sum((p - q) ** 2 for p, q in zip(a.place, b.place, strict=True)))

    with given(*(apart(a, b) > 0 for a, b in pairs)):
        rates = []
        for one in bodies:
            pulls = [pull(one, other) for other in bodies if other is not one]
            for way in range(3):
                rates.append((one.place[way], one.velocity[way]))
                rates.append((one.velocity[way], sum(p[way] for p in pulls) / one.mass))
        stored = sum(strength * a.mass * b.mass / apart(a, b) for a, b in pairs)
        motion = raw.energy_of_motion(bodies)
        assert show(change(motion - stored, rates) == 0)
        with pytest.raises(ChemError):
            show(change(motion + stored, rates) == 0)


def test_faster_than_escape_speed_never_comes_back() -> None:
    pull, far, speed = unknown("GM", "m^3 s^-2", above=0), unknown("R", "m"), unknown("v", "m/s")
    first, kept = unknown("R0", "m", above=0), unknown("w", "m/s", above=0)
    most = unknown("c", "m^2 s^-2")
    with given(most > kept**2, far > 0):
        fall = [(far, speed), (speed, -pull / far**2)]
        grows = far >= first
        assert lasts(
            fall,
            always=[speed > kept, far > first / 2],
            never_falls=[grows, speed**2 - 2 * pull / far >= most],
        )
        with pytest.raises(ChemError, match="cannot show"):
            lasts(fall, always=[speed > 0, far > first / 2], never_falls=[grows])


@pytest.mark.parametrize("rate", [-1, lambda x: x, lambda x: -x])
def test_what_may_stop_being_true_is_not_said_to_last(rate) -> None:  # type: ignore[no-untyped-def]
    x = unknown("x")
    with pytest.raises(ChemError, match="cannot show"):
        lasts([(x, rate(x) if callable(rate) else rate)], always=[x > 0])


def test_what_is_true_at_the_start_is_not_used_later() -> None:
    x = unknown("x")
    with given(x > 1), pytest.raises(ChemError, match="its change is - 1"):
        lasts([(x, -1)], always=[x > 0], never_falls=[x >= 1])


def test_a_claim_is_not_a_number() -> None:
    assert isinstance(unknown("x") > 0, Claim)
    with pytest.raises(ChemError, match="given takes comparisons"), given(3):
        pass


def test_what_nature_makes_true_at_every_moment_can_be_used() -> None:
    """A body in a thin gas slows down, but by no more than its speed over a fixed time."""
    speed, slowing = unknown("v", "m/s"), unknown("a", "m/s^2")
    least, time = unknown("w", "m/s", above=0), unknown("T", "s", above=0)
    place, start = unknown("x", "m"), unknown("x0", "m")
    left = speed + place / time  # It slows by v / T at most, and gains v of way in that time.
    motion = [(place, speed), (speed, slowing)]
    assert lasts(
        motion,
        always=[speed + (place - start) / time > least / 2],
        never_falls=[left >= least + start / time],
        throughout=[slowing >= -speed / time],
    )
    with pytest.raises(ChemError, match="does not fall"):
        lasts(
            motion,
            always=[speed + (place - start) / time > least / 2],
            never_falls=[left >= least + start / time],
            throughout=[slowing >= -2 * speed / time, speed > 0],
        )


def test_assumptions_that_cannot_all_be_true_are_refused() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="no state was found"):
        lasts([(x, -1)], always=[x > 0], throughout=[x < 0])


def test_a_formula_from_another_block_cannot_be_given() -> None:
    """-1 / x > 0 would be read as -1 > 0, from which anything follows."""
    x = unknown("x")
    with given(x > 0):
        below = -1 / x
    with pytest.raises(ChemError, match="cannot be given"), given(below > 0):
        pass
