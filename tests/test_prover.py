"""Claims about every case: what is proved, and above all what has to be refused."""

import itertools
from collections.abc import Iterator
from fractions import Fraction
from textwrap import dedent
from threading import Thread
from typing import Any

import pytest

from chemlean import (
    ChemError,
    change,
    exact,
    given,
    lasts,
    prover,
    quantity,
    show,
    sqrt,
    unknown,
    use,
)
from chemlean.checker import check
from chemlean.evidence import gather
from chemlean.polynomials import Polynomial
from chemlean.prover import Claim, _adds_up, _Fact, nothing_given


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    """`given` and `lasts` are refused outside a claim, so each test is the body of one."""
    with gather("a test", request.function.__code__), nothing_given():
        yield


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


# --- Ways to a false proof that a review found. ---


def test_a_bound_at_the_start_is_not_one_for_what_moves() -> None:
    """x falls by 1 each second, so it does not stay above zero. `above` once said that it does."""
    x, y = unknown("x", above=0), unknown("y", above=0)
    with pytest.raises(ChemError, match="cannot show"):
        lasts([(x, -1)], always=[x > 0])
    with pytest.raises(ChemError, match="cannot show"):
        lasts([(x, -1), (y, -1)], always=[y > 0], never_falls=[y - x >= 0])


def test_a_root_of_what_moves_does_not_bring_its_bound_back() -> None:
    x = unknown("x", above=0)
    for made in (sqrt(x), 1 / x, sqrt(x) ** 2 + 1 / x, abs(x)):
        with pytest.raises(ChemError):
            lasts([(x, -1)], always=[x > 0], using=[made > 0, made >= 0])
    with pytest.raises(ChemError):
        lasts([(x, -1)], always=[x > 0], never_falls=[sqrt(x) >= 0])


def test_the_bound_of_what_stays_the_same_still_counts() -> None:
    x, rate = unknown("x"), unknown("p", above=0)
    assert lasts([(x, rate)], always=[x > 0], never_falls=[x >= rate])


def test_a_bound_that_nature_keeps_can_be_given_at_every_moment() -> None:
    x = unknown("x", above=0)
    assert lasts([(x, unknown("x'"))], always=[x + 1 > 0], throughout=[x > 0])


def test_an_unknown_is_neither_true_nor_false() -> None:
    """Python takes any object for true, so a theorem could return `bool(x)`."""
    x = unknown("x")
    for value in (x, x - x):
        with pytest.raises(ChemError, match="compare it, as in x != 0"):
            bool(value)


def test_two_claims_are_not_compared() -> None:
    """Python would compare which objects they are, so that two claims always differed."""
    x = unknown("x")
    with pytest.raises(ChemError, match="ask for each claim by itself"):
        _ = (x > 0) != (x < 0)
    with pytest.raises(ChemError, match="ask for each claim by itself"):
        _ = (x > 0) == (x > 0)


def test_nothing_is_given_in_a_generator() -> None:
    """It can stop inside of the block, and what is given would then hold for everyone else."""
    x = unknown("x")

    def stops() -> Iterator[int]:
        with given(x > 0):
            yield 1

    with pytest.raises(ChemError, match="cannot be used in a generator"):
        next(stops())
    with pytest.raises(ChemError, match="does not hold in every case"):
        bool(x > 0)


def test_blocks_close_in_the_order_they_opened() -> None:
    x = unknown("x")
    one, two = given(x > 0), given(x > 1)
    one.__enter__()
    two.__enter__()
    with pytest.raises(ChemError, match="opened last has to close first"):
        one.__exit__(None, None, None)
    with pytest.raises(ChemError, match="does not hold in every case"):
        bool(x > 0)


@pytest.mark.parametrize("claim", ["@theorem\ndef it():\n    return bool({})\n", "assert {}\n"])
def test_a_claim_starts_and_ends_with_nothing_given(claim: str) -> None:
    start = "from chemlean import *\nx = unknown('x')\n"
    [open_before] = check(
        start
        + "import chemlean.prover\nchemlean.prover._now.given.append(x > 0)\n"
        + claim.format("x > 0")
    ).problems
    assert "starts with nothing given" in open_before.message
    left = claim.format("given(x > 0).__enter__() is None and x > 0")
    [open_after] = check(start + left).problems
    assert "left a `with given(...):` block open" in open_after.message
    assert check(start + "assert x**2 >= 0\n").problems == []


def test_what_is_given_stays_in_its_thread() -> None:
    x = unknown("x")
    found: list[object] = []

    def ask() -> None:
        try:
            found.append(bool(x > 0))
        except ChemError:
            found.append("refused")

    with given(x > 0):
        other = Thread(target=ask)
        other.start()
        other.join()
    assert found == ["refused"]


def test_the_evidence_names_what_is_assumed() -> None:
    result = check(
        "from chemlean import *\nx, p = unknown('x'), unknown('p', above=0)\nv = unknown('v')\n"
        "@theorem\ndef it():\n    with given(p > 1):\n"
        "        return lasts([(x, v)], always=[x > 0], never_falls=[x >= p], throughout=[v > 0])\n"
        "@theorem\ndef uses_it():\n    return it()\n"
        "assert p > 0\n"
    )
    assert result.problems == []
    it, uses_it = (str(theorem.evidence) for theorem in result.theorems)
    for text in (it, uses_it):
        assert "assumptions" in text
        assert "given: '- 1 + p > 0'" in text
        assert "at every moment: 'v > 0'" in text
        assert "at the start: 'x > 0'" in text
        assert "at the start: 'x - p >= 0'" in text
    assert "nothing but its own numbers" in str(result.assertions[0])


def test_a_fraction_cannot_be_what_always_holds() -> None:
    """1 / x > 0 says that x is not zero, also at the one moment when x has just reached it."""
    x = unknown("x")
    with given(x > 0), pytest.raises(ChemError, match="come to divide by zero"):
        lasts([(x, -1)], always=[x > 0, 1 / x > 0])


def test_a_helper_cannot_hide_what_is_assumed() -> None:
    start = "from chemlean import *\nfrom functools import lru_cache\nx = unknown('x')\n"
    helper = "@lru_cache\ndef helper():\n    with given(x > 1):\n        return show(x > 0)\n"
    [problem] = check(start + helper + "@theorem\ndef it():\n    return helper()\n").problems
    assert "and not in a helper" in problem.message
    [problem] = check(start + "with given(x > 1):\n    kept = show(x > 0)\nassert kept\n").problems[
        :1
    ]
    assert "inside a theorem or an assert" in problem.message


def test_another_program_does_not_see_what_is_given() -> None:
    x = unknown("x")
    with given(x > 0):
        assert check("from chemlean import *\nassert unknown('y')**2 >= 0\n").problems == []
        assert show(x > 0)


def test_a_root_that_moves_has_no_sign_by_its_bound() -> None:
    """Formulas that were made while x was above zero, and used while it falls through zero."""
    x, y = unknown("x", above=0), unknown("y")
    for made in (1 / x, sqrt(1 / x**2), sqrt(x)):
        with pytest.raises(ChemError, match="divide by zero"):
            lasts([(x, -1)], always=[made + 1 > 0])
        with pytest.raises(ChemError, match="cannot show"):
            lasts(
                [(x, -1), (y, -1)], always=[y + 1 > 0], never_falls=[y - x >= 0], using=[made > 0]
            )


def test_a_theorem_inside_a_block_says_what_is_wrong() -> None:
    source = (
        "from chemlean import *\nx = unknown('x')\n@theorem\ndef outer():\n    with given(x > 0):\n"
        "        @theorem\n        def inner():\n            return x > 0\n        return inner()\n"
    )
    [problem] = check(source).problems
    assert "starts with nothing given" in problem.message


# --- Ways to a false proof that a second review found. ---


@pytest.mark.parametrize(
    "spoil",
    [
        lambda x, y: abs(sqrt(x)),
        lambda x, y: sqrt(sqrt(x) ** 2),
        lambda x, y: sqrt(1 / sqrt(x) ** 2),
        lambda x, y: sqrt(sqrt(x) ** 2 * y**2),
        lambda x, y: sqrt(abs(sqrt(x)) ** 2),
        lambda x, y: sqrt(sqrt(x) * sqrt(x)),
        lambda x, y: sqrt(sqrt(x) ** 2 + sqrt(y) ** 2),
        lambda x, y: sqrt(1 / (sqrt(x) ** 2 + 1)),
        lambda x, y: sqrt(y**2 / x),
    ],
)
def test_a_root_of_a_root_does_not_make_it_a_root_of_anything(spoil: Any) -> None:
    """|sqrt(x)| is the root of x again. It was once taken to exist for every x, as y^2 >= 0 is."""
    x, y = unknown("x"), unknown("y")
    with given(x > 0, y > 0):
        root = sqrt(x)
        spoil(x, y)
    with pytest.raises(ChemError, match="cannot help"):
        show(x >= -5000, using=[root])
    with pytest.raises(ChemError, match="could be below"):
        show(root >= 0)


def test_a_root_over_a_root_is_not_sure_either() -> None:
    x, y = unknown("x"), unknown("y")
    with given(x > 0):
        root, larger = sqrt(x), sqrt(sqrt(x) ** 2 + y**2)
    for made in (root, larger):
        with pytest.raises(ChemError, match="could be below"):
            show(made >= 0)
    with pytest.raises(ChemError, match="cannot help"):
        show(x + y**2 >= -5, using=[larger])


def test_a_length_still_exists_in_every_case() -> None:
    x, y = unknown("x"), unknown("y")
    assert sqrt(x**2 + y**2) >= 0
    assert sqrt(sqrt(x**2 + y**2) ** 2 + 1) >= 1
    assert abs(abs(x)) >= x


@pytest.mark.parametrize(
    "spoil",
    [
        lambda y: sqrt(abs(2 / y)),
        lambda y: sqrt(y**2 * abs(2 / y)),
        lambda y: sqrt(abs(2 / y**3)),
        lambda y: sqrt(1 / abs(1 / (2 * y))),
    ],
)
def test_a_size_that_was_divided_by_does_not_make_a_root_sure(spoil: Any) -> None:
    """|2 / y| is written as 2 / y, and is that only where y > 0."""
    y = unknown("y")
    with given(y > 0):
        spoil(y)
        root = sqrt(2 * y)
    with pytest.raises(ChemError, match="could be below"):
        show(root >= 0)
    with pytest.raises(ChemError, match="cannot help"):
        show(y >= 0, using=[root])


@pytest.mark.parametrize(
    "spoil",
    [
        lambda root: sqrt(1 - 0 / root),
        lambda root: sqrt(1 / sqrt(1 / root**4)),
        lambda root: sqrt(2 + sqrt(1 / root**4)),
    ],
)
def test_a_root_that_was_divided_by_is_not_sure_either(spoil: Any) -> None:
    """Nothing is left on top that shows the root, but the formula still has no value without it."""
    x = unknown("x")
    with given(x > 0):
        root = sqrt(x)
        with given(root > 0):
            spoil(root)
    with pytest.raises(ChemError, match="could be below"):
        show(root >= 0)
    with pytest.raises(ChemError, match="cannot help"):
        show(x >= -5000, using=[root])


def test_a_sure_root_has_a_value_whatever_the_unknown_is() -> None:
    """The rule itself, for each pair of these, put together in three ways where y is above 0."""
    y, sure = unknown("y"), 0
    number = len(prover._names) - 1
    with given(y > 0):
        parts: list[Any] = [
            y**2,
            abs(y),
            abs(2 / y),
            1 / abs(y),
            sqrt(y) ** 2,
            1 / sqrt(y),
            1 + sqrt(2 * y) ** 2,
            1 - 0 / sqrt(y),
            sqrt(1 / sqrt(y) ** 4),
        ]
        for a, b in itertools.product(parts, parts):
            for made in (a * b, a + b, a / b):
                sqrt(made)
    for name in prover._names[number + 1 :]:
        if name.square is not None and name.sure:
            sure += 1
            for at in ("-50", "-2", "-1", "-1/9", "0", "1/9", "1", "50"):
                assert _value(name.square, {number: exact(at)}) >= 0, f"{name.text} at {at}"
    assert sure > 5


def _value(polynomial: Any, at: dict[int, Any]) -> Any:
    """A polynomial worked out, with the root of each name that is one.

    Roots carry a bound on their error, so a comparison that rounding could decide is refused.
    """
    total = exact("0")
    for monomial, number in polynomial.items():
        part = exact(str(number))
        for name, power in monomial:
            square = prover._names[name].square
            part *= (at[name] if square is None else sqrt(_value(square, at))) ** power
        total += part
    return total


def test_what_was_built_before_does_not_change_an_answer() -> None:
    """The root of x + w is one shared number, however it came about."""
    x, w = unknown("x"), unknown("w", above=1)

    def ask() -> bool:
        with given(x > 0):
            root = sqrt(x + w)
        try:
            return show(root >= 0)
        except ChemError:
            return False

    assert not ask()
    with given(x > 0):
        sqrt(sqrt(x) ** 2 + sqrt(w) ** 2)
    assert not ask()


def test_claims_can_come_one_at_a_time() -> None:
    """Looking at them once used them up, so that nothing was left to show."""
    x, rate = unknown("x"), unknown("p", above=0)
    with pytest.raises(ChemError, match="cannot show"):
        one_at_a_time: Any = (x > k for k in [0])
        lasts([(x, -rate)], always=one_at_a_time)
    one_at_a_time = (x >= k for k in [0])
    with pytest.raises(ChemError, match="does not fall"):
        lasts([(x, -rate)], always=[rate > 0], never_falls=one_at_a_time)
    with given(*(x > k for k in [1])):
        assert show(x > 0)


def test_a_motion_with_nothing_to_show_is_refused() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="say what lasts"):
        lasts([(x, 1)], always=[])
