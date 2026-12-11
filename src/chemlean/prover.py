"""Claims about every case at once: unknown numbers, and proofs of what holds for all of them.

`unknown("x", "m")` is a length that nobody has chosen. The laws of the library take it like any
other quantity, and give back a formula. Comparing two formulas asks for a proof that covers every
case, and not for a test of some.

**What has to be trusted.** A proof of `N > 0` is a list of parts that add up to N, each a product
of things known to be above or at zero. A search finds the list, and `_adds_up` multiplies it out
and compares. So a fault in the search can lose a proof, but not make a false one. What is left to
trust is the arithmetic of formulas here and in `polynomials.py`, the rule for roots in `_shown`,
`Unknown.change`, `_replaced`, and the rules in `lasts`, `happens`, and `repeats`.
"""

import itertools
import random
import sys
import threading
from collections.abc import Container, Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from fractions import Fraction
from inspect import CO_ASYNC_GENERATOR, CO_COROUTINE, CO_GENERATOR
from math import isqrt

from chemlean.errors import ChemError
from chemlean.evidence import assume
from chemlean.polynomials import (
    ONE,
    Monomial,
    Polynomial,
    add,
    constant,
    divided,
    over,
    solve_nonnegative,
    take_out,
    times,
)
from chemlean.units import Dimension, OwnArithmetic, Quantity, as_quantity, parse_unit

_PLAIN: Dimension = parse_unit("").dimension
_COLUMNS = 600
"""The most products that one search looks at. More would take minutes and seldom help."""


@dataclass(eq=False)
class _Name:
    """A number in a formula: one that nobody has chosen, or the root of a polynomial."""

    number: int
    text: str
    dimension: Dimension
    above: Fraction | None = None
    square: Polynomial | None = None
    sure: bool = False
    """For a root: that its square is a sum of squares, so that it is there in every case."""
    inverse: Polynomial | None = None
    """For one over a polynomial that is above zero. Only a search uses these, and no formula."""


_names: list[_Name] = []
_roots: dict[frozenset[tuple[Monomial, Fraction]], _Name] = {}
_inverses: dict[frozenset[tuple[Monomial, Fraction]], _Name] = {}
_new_names = threading.Lock()


class _Now(threading.local):
    """What a thread takes for true at the moment."""

    def __init__(self) -> None:
        """Start with nothing."""
        self.given: list[Claim] = []
        self.moving: frozenset[int] = frozenset()
        """Names that change with time, so that a bound on their start says nothing of later."""


_now = _Now()


def _multiply(a: Polynomial, b: Polynomial) -> Polynomial:
    """The product. Squares of roots stay as they are, as written out they are long."""
    total: dict[Monomial, Fraction] = {}
    for (one, p), (two, q) in itertools.product(a.items(), b.items()):
        monomial = times(one, two)
        total[monomial] = total.get(monomial, Fraction(0)) + p * q
    return {monomial: number for monomial, number in total.items() if number}


def _written_out(a: Polynomial) -> Polynomial:
    """The same, with the square of each root replaced by what it is the root of."""
    result: Polynomial = {}
    for monomial, number in a.items():
        kept = [(x, n % 2 if _names[x].square is not None else n) for x, n in monomial]
        part: Polynomial = {tuple((x, n) for x, n in kept if n): number}
        for x, n in monomial:
            square = _names[x].square
            if square is not None and n > 1:
                part = _written_out(_multiply(part, _power(square, n // 2)))
        result = add(result, part)
    return result


def _power(a: Polynomial, power: int) -> Polynomial:
    result = constant(1)
    for _ in range(power):
        result = _multiply(result, a)
    return result


_Key = frozenset[tuple[Monomial, Fraction]]


@dataclass(frozen=True)
class _Below:
    """What something is divided by: above zero if `signed`, and otherwise only not zero."""

    terms: _Key
    signed: bool

    @property
    def base(self) -> Polynomial:
        """The same as a polynomial."""
        return dict(self.terms)


_Pieces = Mapping[frozenset[tuple[_Below, int]], Polynomial]
"""A sum of fractions: what is on top, for each thing that some of them are over."""


def _times(a: _Pieces, b: _Pieces) -> _Pieces:
    total: dict[frozenset[tuple[_Below, int]], Polynomial] = {}
    for (one, p), (two, q) in itertools.product(a.items(), b.items()):
        below = dict(one)
        for key, power in two:
            below[key] = below.get(key, 0) + power
        under = frozenset(below.items())
        total[under] = add(total.get(under, {}), _multiply(p, q))
    return total


class Unknown(OwnArithmetic):
    """A formula in unknown numbers: one polynomial over a product of others.

    What it is divided by was shown to be above zero, or not zero if its power is even.
    """

    __slots__ = ("below", "dimension", "everywhere", "made_of", "never_negative", "pieces", "top")

    def __init__(
        self,
        top: Polynomial,
        below: Mapping[_Below, int],
        dimension: Dimension,
        never_negative: bool = False,
        pieces: "_Pieces | None" = None,
        everywhere: bool = False,
    ) -> None:
        """Make a formula. `never_negative` is for what was built so, as squares are.

        That may be so only here. With `y > 0` given, |2 / y| is written as 2 / y, which is below
        zero for other y. And sqrt(x)^2 is written as x where it is put under a root. `everywhere`
        says that it is so for every value of every unknown, wherever nothing is divided by zero,
        and that each root in it has a value for all of them. It is so for numbers that are not
        below zero, for even powers of what has only such roots, and for what is added, multiplied,
        or divided from these. The part about roots is checked here, whoever asks for the mark: a
        root may be left only in what the formula is divided by.
        """
        self.top, self.below, self.dimension = top, below, dimension
        self.never_negative = never_negative
        self.everywhere = everywhere and self._has_sure_roots()
        # The same formula as the sum that it was written as, which shows a search what belongs
        # together: 1 / a - 1 / b rather than (b - a) / (a b).
        self.pieces: _Pieces = {frozenset(below.items()): top} if pieces is None else pieces
        self.made_of: tuple[Unknown, int] | None = None  # What it was made a power of.

    def as_quantity(self) -> Quantity | None:
        """There is no one number to give."""
        return None

    def agrees(self, other: object) -> bool | None:
        """Whether the two are the same in every case."""
        return bool(self == other)

    # --- Arithmetic. ---

    def _with(self, other: object, action: str) -> "Unknown":
        value = _formula(other)
        if value is None:
            raise ChemError(f"cannot {action} {other!r} and an unknown: it is not an exact number")
        if _is_plain_zero(value):
            return Unknown(
                {}, {}, self.dimension, True, None, True
            )  # A plain 0, from which `sum` starts.
        if value.dimension != self.dimension:
            if _is_plain_zero(self):
                return value
            kinds = " and ".join(str(Quantity(Fraction(1), x.dimension)) for x in (self, value))
            raise ChemError(f"cannot {action}: the units are those of {kinds}")
        return value

    def __add__(self, other: object) -> "Unknown":
        value = self._with(other, "add")
        below = dict(self.below)
        for key, power in value.below.items():
            below[key] = max(below.get(key, 0), power)
        tops: list[Polynomial] = []
        for one in (self, value):
            top = one.top
            for key, power in below.items():
                top = _multiply(top, _power(key.base, power - one.below.get(key, 0)))
            tops.append(top)
        both = self.never_negative and value.never_negative
        everywhere = self.everywhere and value.everywhere
        pieces = dict(self.pieces)
        for under, top in value.pieces.items():
            pieces[under] = add(pieces.get(under, {}), top)
        return Unknown(add(tops[0], tops[1]), below, value.dimension, both, pieces, everywhere)

    __radd__ = __add__

    def __neg__(self) -> "Unknown":
        pieces = {under: add({}, top, -1) for under, top in self.pieces.items()}
        return Unknown(
            add({}, self.top, -1), self.below, self.dimension, not self.top, pieces, not self.top
        )

    def __sub__(self, other: object) -> "Unknown":
        return self + -self._with(other, "subtract")

    def __rsub__(self, other: object) -> "Unknown":
        return -self + other

    def __mul__(self, other: object) -> "Unknown":
        value = _formula(other)
        if value is None:
            raise ChemError(f"cannot multiply an unknown by {other!r}: it is not an exact number")
        below = dict(self.below)
        for key, power in value.below.items():
            below[key] = below.get(key, 0) + power
        dimension = tuple(a + b for a, b in zip(self.dimension, value.dimension, strict=True))
        both = self.never_negative and value.never_negative
        everywhere = self.everywhere and value.everywhere
        pieces = _times(self.pieces, value.pieces)
        return Unknown(_multiply(self.top, value.top), below, dimension, both, pieces, everywhere)

    __rmul__ = __mul__

    def __pow__(self, power: int) -> "Unknown":
        if not isinstance(power, int):
            raise ChemError("the power of an unknown has to be a whole number")
        if power < 0:
            return 1 / self**-power
        below = {key: n * power for key, n in self.below.items()} if power else {}
        dimension = tuple(d * power for d in self.dimension)
        good = self.never_negative or power % 2 == 0
        pieces: _Pieces = {frozenset(): constant(1)}
        for _ in range(power):
            pieces = _times(pieces, self.pieces)
        everywhere = self.everywhere or power % 2 == 0
        result = Unknown(_power(self.top, power), below, dimension, good, pieces, everywhere)
        result.made_of = (self, power) if power > 1 else None
        return result

    def __truediv__(self, other: object) -> "Unknown":
        value = _formula(other)
        if value is None:
            raise ChemError(f"cannot divide an unknown by {other!r}: it is not an exact number")
        return self * value._inverse()

    def __rtruediv__(self, other: object) -> "Unknown":
        value = _formula(other)
        if value is None:
            raise ChemError(f"cannot divide {other!r} by an unknown: it is not an exact number")
        return value * self._inverse()

    def _inverse(self) -> "Unknown":
        top = constant(1)
        for key, power in self.below.items():
            top = _multiply(top, _power(key.base, power))
        dimension = tuple(-d for d in self.dimension)
        if self.made_of is not None:
            one, many = self.made_of
            if _sign(one.top):
                return one._inverse() ** many
            if many % 2 == 0 and _is_not_zero(one.top):
                under = {_Below(_key(one.top), False): many}
                return Unknown(top, under, dimension, True, None, self.everywhere)
        if not self.top:
            raise ChemError("division by zero")
        number, factors = _factors(self.top)
        top = _multiply(top, constant(1 / number))
        below: dict[_Below, int] = {}
        for base, power in factors:
            sign = _sign(base)
            if sign:
                top = _multiply(top, constant(sign**power))
                base = base if sign > 0 else add({}, base, -1)
            elif not _is_not_zero(base):
                raise ChemError(
                    f"division by {_text(base)}, which could be zero; say when it is not, "
                    "as in `with given(x > 0):`"
                )
            elif power % 2:  # 1 / D is D / D^2, where D^2 is above zero.
                top, power = _multiply(top, base), power + 1
            key = _Below(_key(base), bool(sign))
            below[key] = below.get(key, 0) + power
        return Unknown(top, below, dimension, self.never_negative, None, self.everywhere)

    def __abs__(self) -> "Unknown":
        return (self**2).square_root()

    def square_root(self) -> "Unknown":
        """The root, which is a new number whose square is this."""
        if any(power % 2 for power in self.dimension):
            raise ChemError(f"cannot take sqrt of {self}: its unit is not the square of a unit")
        if not self.never_negative and not self >= self * 0:
            raise ChemError(f"cannot take sqrt of {self}: it is below zero")
        half = tuple(power // 2 for power in self.dimension)
        top, below = self.top, dict(self.below)
        for key, power in self.below.items():
            base = key.base
            if key.signed:
                # sqrt(N / D^n) is sqrt(N) / D^(n/2), or sqrt(N D) / D^((n+1)/2) if n is odd.
                below[key] = (power + 1) // 2
                top = _multiply(top, _power(base, power % 2))
            else:  # D^n is above zero, but D need not be: sqrt(N / D^n) is sqrt(N D^n) / D^n.
                top = _multiply(top, _power(base, power))
        even = all(power % 2 == 0 for power in below.values())  # 1 / y can be below zero.
        top = _written_out(top)
        if set(top) <= {ONE}:
            number = top.get(ONE, Fraction(0))
            exact = Fraction(isqrt(number.numerator), isqrt(number.denominator))
            if exact**2 == number:
                return Unknown(constant(exact), below, half, True, None, even)
        root = _roots.get(_key(top))
        if root is None:
            inside = tuple(power // 2 for power in _dimension(top))
            root = _named(f"sqrt({_text(top)})", inside, square=top)
            _roots[_key(top)] = root
        # What is under this root is `self` times an even power of what `self` is divided by.
        root.sure |= self.everywhere
        one: Polynomial = {((root.number, 1),): Fraction(1)}
        return Unknown(one, below, half, True, None, root.sure and even)

    def _has_sure_roots(self) -> bool:
        """Whether each root in this formula has a value in every case."""
        names = _all_names_in(self.top, *(key.base for key in self.below))
        return all(name.square is None or name.sure for name in names)

    # --- Change with time. ---

    def change(self, rates: Mapping[int, "Unknown"]) -> "Unknown":
        """How fast this changes if each name changes at the rate given, and others not at all.

        This is the chain rule: the sum over names of how much each matters, times how fast it
        changes. A root changes by its square, over twice the root.
        """
        total = Unknown({}, {}, _PLAIN)
        for name in _names_in(self.top, *(key.base for key in self.below)):
            rate = rates.get(name.number)
            if name.square is not None:
                square = Unknown(name.square, {}, tuple(2 * d for d in name.dimension))
                root = Unknown({((name.number, 1),): Fraction(1)}, {}, name.dimension)
                rate = square.change(rates)
                rate = rate / (2 * root) if rate.top else None
            if rate is not None:
                total = total + self._partly(name) * rate
        return total

    def _partly(self, name: _Name) -> "Unknown":
        """How much this changes for each unit that one name does, with the others kept."""
        dimension = tuple(a - b for a, b in zip(self.dimension, name.dimension, strict=True))
        total = Unknown(_slope(self.top, name), self.below, dimension)
        for key, power in self.below.items():
            # (1 / D^n)' is -n D' / D^(n + 1).
            slope = _multiply(self.top, _slope(key.base, name))
            below = {**self.below, key: power + 1}
            if not key.signed:
                # D may be below zero, so its power has to stay even.
                slope, below[key] = _multiply(slope, key.base), power + 2
            total = total + Unknown(add({}, slope, -power), below, dimension)
        return total

    # --- Comparisons, which are claims about every case. ---

    def __eq__(self, other: object) -> "Claim":  # type: ignore[override]
        return Claim(self - self._with(other, "compare"), "==")

    def __ne__(self, other: object) -> "Claim":  # type: ignore[override]
        return Claim(self - self._with(other, "compare"), "!=")

    def __gt__(self, other: object) -> "Claim":
        return Claim(self - self._with(other, "compare"), ">")

    def __ge__(self, other: object) -> "Claim":
        return Claim(self - self._with(other, "compare"), ">=")

    def __lt__(self, other: object) -> "Claim":
        return Claim(-(self - self._with(other, "compare")), ">")

    def __le__(self, other: object) -> "Claim":
        return Claim(-(self - self._with(other, "compare")), ">=")

    __hash__ = None  # type: ignore[assignment]

    def __bool__(self) -> bool:
        raise ChemError(f"{self} is a number and not a claim; compare it, as in x != 0")

    def __str__(self) -> str:
        below = "".join(
            f" / ({_text(key.base)}){f'^{power}' if power > 1 else ''}"
            for key, power in self.below.items()
        )
        return f"({_text(self.top)}){below}" if below else _text(self.top)

    __repr__ = __str__


# --- Small helpers for polynomials of names. ---


def _named(
    text: str,
    dimension: Dimension,
    above: Fraction | None = None,
    square: Polynomial | None = None,
    inverse: Polynomial | None = None,
) -> _Name:
    """A name with a number that no other has, whichever thread asks."""
    with _new_names:
        name = _Name(len(_names), text, dimension, above, square, inverse=inverse)
        _names.append(name)
        return name


def _key(a: Polynomial) -> _Key:
    return frozenset(a.items())


def _dimension(a: Polynomial) -> Dimension:
    """The dimension of any of its terms, as all have the same."""
    total = [0] * len(_PLAIN)
    for x, n in next(iter(a)):
        total = [t + n * d for t, d in zip(total, _names[x].dimension, strict=True)]
    return tuple(total)


def _slope(a: Polynomial, name: _Name) -> Polynomial:
    total: Polynomial = {}
    for monomial, number in a.items():
        power = dict(monomial).get(name.number, 0)
        if power:
            rest = take_out(monomial, ((name.number, 1),))
            total = add(total, {rest: number * power})
    return total


def _names_in(*polynomials: Polynomial) -> list[_Name]:
    """Every name in them, but not those that a root hides."""
    return [_names[x] for x in sorted({x for a in polynomials for m in a for x, _ in m})]


def _all_names_in(*polynomials: Polynomial) -> list[_Name]:
    """Every name in them, with those that a root hides."""
    found: dict[int, _Name] = {}
    waiting = list(polynomials)
    while waiting:
        for name in _names_in(waiting.pop()):
            if name.number not in found:
                found[name.number] = name
                waiting += [a for a in (name.square, name.inverse) if a is not None]
    return list(found.values())


def _text(a: Polynomial) -> str:
    parts = []
    for monomial, number in sorted(a.items()):
        powers = [_names[x].text + (f"^{n}" if n > 1 else "") for x, n in monomial]
        size = [str(abs(number))] if abs(number) != 1 or not powers else []
        parts.append(("- " if number < 0 else "+ ") + " ".join(size + powers))
    return " ".join(parts).removeprefix("+ ") or "0"


def _formula(value: object) -> Unknown | None:
    if isinstance(value, Unknown):
        return value
    number = None if isinstance(value, OwnArithmetic) else as_quantity(value)
    if number is None:
        return None
    if number.ball is not None:
        raise ChemError(f"{number} is not exact, so nothing can be proved for every case with it")
    return Unknown(
        constant(number.value), {}, number.dimension, number.value >= 0, None, number.value >= 0
    )


def _factors(a: Polynomial) -> tuple[Fraction, list[tuple[Polynomial, int]]]:
    """A number, and polynomials with their powers, whose product is `a`.

    Only what is easy to see is taken out: names that are in every term, and the square of a root.
    """
    shared = dict(next(iter(a)))
    for monomial in a:
        powers = dict(monomial)
        shared = {x: min(n, powers.get(x, 0)) for x, n in shared.items()}
    common = tuple((x, n) for x, n in shared.items() if n)
    rest = {}
    for monomial, number in a.items():
        left = take_out(monomial, common)
        rest[left] = number
    size = abs(rest[min(rest)])
    rest = {monomial: number / size for monomial, number in rest.items()}
    factors: list[tuple[Polynomial, int]] = [({((x, 1),): Fraction(1)}, n) for x, n in common]
    if set(rest) == {ONE}:
        return size * rest[ONE], factors
    for root in _roots.values():
        square = root.square
        if square and set(square) == set(rest):
            share = square[min(square)] / rest[min(rest)]
            if share > 0 and all(square[m] == share * rest[m] for m in rest):
                return size / share, [*factors, ({((root.number, 1),): Fraction(1)}, 2)]
    return size, [*factors, (rest, 1)]


# --- Proofs. ---


@dataclass(frozen=True, eq=False)
class _Fact:
    """Something known: that a polynomial is above zero, or at least not below it."""

    of: Polynomial
    strict: bool


_Part = tuple[Fraction, tuple[_Fact, ...], tuple[Polynomial, ...]]
"""A number above zero, times some facts, times the squares of some polynomials."""


def _expanded(part: _Part) -> Polynomial:
    number, facts, squares = part
    total = constant(number)
    for fact in facts:
        total = _multiply(total, fact.of)
    for one in squares:
        total = _multiply(total, _multiply(one, one))
    return _written_out(total)


def _adds_up(goal: Polynomial, strict: bool, parts: Sequence[_Part], known: list[_Fact]) -> bool:
    """Whether the parts show the goal. This is the step that a proof rests on."""
    total: Polynomial = {}
    above = False
    for number, facts, squares in parts:
        if number <= 0 or not all(any(fact is one for one in known) for fact in facts):
            return False
        total = add(total, _expanded((number, facts, squares)))
        above |= not squares and all(fact.strict for fact in facts)
    return total == goal and (above or not strict)


def _in_parts(formula: Unknown) -> Polynomial:
    """The formula with a name for one over each thing that it is over.

    N / D^2 becomes a + b / D + c / D^2, with `a`, `b`, and `c` as small as dividing N by D makes
    them. So fractions add up like anything else, where multiplying out would hide what they are.
    """
    whole: Polynomial = {}
    for under, top in formula.pieces.items():
        total = _written_out(top)
        for key, power in sorted(under, key=lambda one: sorted(one[0].terms)):
            base, many = key.base, power
            if not key.signed:  # What is not zero has a square that is above zero.
                base, many = _written_out(_multiply(base, base)), power // 2
            one_over = _one_over(base)
            parts: Polynomial = {}
            for left in range(many, 0, -1):
                total, rest = divided(total, base)
                parts = add(parts, _multiply(rest, {((one_over, left),): Fraction(1)}))
            total = add(total, parts)
        whole = add(whole, _written_out(total))
    return whole


def _one_over(base: Polynomial) -> int:
    """The name for one over something that is above zero."""
    name = _inverses.get(_key(base))
    if name is None:
        unit = tuple(-d for d in _dimension(base))
        name = _named(f"1/({_text(base)})", unit, inverse=base)
        _inverses[_key(base)] = name
    return name.number


def _known(*about: Polynomial, split: bool = False) -> list[_Fact]:
    """All that is given, and what the names in it and in `about` say of themselves."""
    facts = []
    for claim in _now.given:
        facts += claim.facts(split)
    for name in _all_names_in(*about, *(fact.of for fact in facts)):
        alone: Polynomial = {((name.number, 1),): Fraction(1)}
        if name.square is not None:
            facts.append(_Fact(alone, False))
        elif name.inverse is not None:
            facts.append(_Fact(alone, True))
            same = add(_multiply(alone, name.inverse), constant(1), -1)
            facts += [_Fact(same, False), _Fact(add({}, same, -1), False)]
        elif name.above is not None and name.number not in _now.moving:
            facts.append(_Fact(add(alone, constant(name.above), -1), True))
            if name.above > 0:
                facts.append(_Fact(alone, True))
    return facts


def _shown(
    goal: Polynomial,
    strict: bool,
    hints: Sequence[Polynomial] = (),
    split: bool = False,
    quick: bool = False,
) -> bool:
    """Whether a proof was found that the goal is above zero, or at least not below it.

    With `split`, what is given is used as `_in_parts` writes it. A `quick` search tries only sums
    of facts, each times a product of names.
    """
    goal, hints = _written_out(goal), [_written_out(hint) for hint in hints]
    if set(goal) <= {ONE}:
        number = goal.get(ONE, Fraction(0))
        return number > 0 or (not number and not strict)
    if len(goal) > 1 and _fails_somewhere(goal):
        return False  # Nothing can show it, and a search that fails takes the longest.
    if _found(goal, strict, hints, split, quick):
        return True
    if split or quick:
        return False
    for root in _names_in(goal):
        # A goal a + b r, with r a root. If a >= 0 and a^2 > b^2 r^2, then a > |b r|. If b >= 0 and
        # b^2 r^2 > a^2, then b r > |a|. The goal is above zero in either case.
        part = {m: number for m, number in goal.items() if root.number in dict(m)}
        if root.square is None or len(part) == len(goal):
            continue
        rest = add(goal, part, -1)
        gap = _written_out(add(_multiply(rest, rest), _multiply(part, part), -1))
        for larger, by in ((rest, gap), (part, add({}, gap, -1))):
            if _found(larger, False, hints) and _found(by, strict, hints):
                return True
    return False


def _found(
    goal: Polynomial,
    strict: bool,
    hints: Sequence[Polynomial],
    split: bool = False,
    quick: bool = False,
) -> bool:
    """Whether the search found facts and squares that add up to the goal."""
    if set(goal) <= {ONE}:
        number = goal.get(ONE, Fraction(0))
        return number > 0 or (not number and not strict)
    known = _with_signs(_known(goal, *hints, split=split))
    if _searched(goal, strict, hints, known, sorted(goal), quick=True):
        return True
    # Suppose that it is not so. If what is known then adds up to 0 > 0, it is.
    against = _Fact(add({}, goal, -1), not strict)
    start = sorted(set(goal).union(*(fact.of for fact in known)))
    if quick:
        return _searched({}, True, hints, [against, *known], start, quick=True)
    for near in _nearest_first(goal, known):
        if _searched(goal, strict, hints, near, sorted(goal)):
            return True
        wider = set(goal).union(*(fact.of for fact in near))
        wider |= {times(a, b) for a in goal for b in wider}
        if _searched({}, True, hints, [against, *near], sorted(wider)):
            return True
    return False


def _nearest_first(goal: Polynomial, known: list[_Fact]) -> Iterator[list[_Fact]]:
    """The facts about nothing but the names in the goal, then those one step further, then all."""
    names = {name.number for name in _names_in(goal)}
    before = -1
    for _ in range(2):
        near = [f for f in known if {name.number for name in _names_in(f.of)} <= names]
        if len(near) not in (before, len(known)):
            yield near
        before = len(near)
        for fact in known:
            about = {name.number for name in _names_in(fact.of)}
            if about & names:
                names = names | about
    yield known


def _with_signs(known: list[_Fact]) -> list[_Fact]:
    """The same facts, and that a name is above zero where that follows, as from x > y and y > 0.

    A product of names can then be multiplied into any fact, which is what most proofs need.
    """
    signed = {next(iter(fact.of)) for fact in known if len(fact.of) == 1 and fact.strict}
    found = list(known)
    for _ in range(2):  # What follows for one name can be what another one needs.
        for fact in known:
            for monomial, number in fact.of.items():
                alone = len(monomial) == 1 and monomial[0][1] == 1 and number > 0
                if alone and len(fact.of) > 1 and monomial not in signed:
                    goal = {monomial: Fraction(1)}
                    if _searched(goal, True, (), found, [monomial], quick=True):
                        signed.add(monomial)
                        found.append(_Fact(goal, True))
    return found


def _searched(
    goal: Polynomial,
    strict: bool,
    hints: Sequence[Polynomial],
    known: list[_Fact],
    wanted: list[Monomial],
    quick: bool = False,
) -> bool:
    """Look for parts that add up to the goal, starting from products that have `wanted` in them."""
    signs: dict[int, _Fact] = {}
    others = []
    for fact in known:
        if len(fact.of) == 1 and (pair := next(iter(fact.of.items())))[1] > 0:
            [(monomial, _)] = [pair]
            if len(monomial) == 1 and monomial[0][1] == 1:
                if fact.strict or monomial[0][0] not in signs:
                    signs[monomial[0][0]] = fact
                continue
        others.append(fact)

    def share(monomial: Monomial) -> tuple[tuple[_Fact, ...], tuple[Polynomial, ...]] | None:
        """A product of powers as facts and squares, or `None` if it could be below zero."""
        facts: list[_Fact] = []
        squares: list[Polynomial] = []
        for x, n in monomial:
            if x in signs:
                facts += [signs[x]] * n
            elif n % 2 == 0:
                squares.append({((x, n // 2),): Fraction(1)})
            else:
                return None
        return tuple(facts), tuple(squares)

    bases: list[tuple[tuple[_Fact, ...], tuple[Polynomial, ...]]] = [((), ())]
    bases += [((fact,), ()) for fact in others] + [((), (hint,)) for hint in hints]
    single = bases[:]
    bases += [((a, b), ()) for a, b in itertools.combinations_with_replacement(others, 2)]
    parts: list[_Part] = []
    columns: list[Polynomial] = []
    seen: set[_Key] = set()

    def offer(part: _Part) -> None:
        column = _expanded(part)
        key = _key(column)
        above = not part[2] and all(fact.strict for fact in part[1])
        if column and len(columns) < _COLUMNS and (key not in seen or above):
            seen.add(key)
            parts.append(part)
            columns.append(column)

    for attempt in range(2 if quick else 3):
        for left, right in itertools.combinations(wanted, 2):
            for one in _squares_between(left, right, goal, signs):
                found = share(one[0])
                if found:
                    offer((Fraction(1), found[0], (*found[1], one[1])))
        for facts, squares in bases if attempt and not quick else single:
            shape = _expanded((Fraction(1), facts, squares))
            for monomial, piece in itertools.product(wanted, shape):
                rest = over(monomial, piece)
                found = None if rest is None else share(rest)
                if found:
                    offer((Fraction(1), facts + found[0], squares + found[1]))
        strictly = [not part[2] and all(fact.strict for fact in part[1]) for part in parts]
        shares = _shares(columns, goal, strictly if strict else [False] * len(parts))
        if shares is not None:
            proof = [(c * p[0], p[1], p[2]) for c, p in zip(shares, parts, strict=True) if c]
            if _adds_up(goal, strict, proof, known):
                return True
        more = sorted(set(wanted).union(*columns))
        if more == wanted or len(columns) >= _COLUMNS:
            return False
        wanted = more
    return False


def _shares(
    columns: list[Polynomial], goal: Polynomial, strictly: list[bool]
) -> list[Fraction] | None:
    """How much of each column adds up to the goal, with some of what is above zero if asked."""
    if goal:
        return solve_nonnegative(columns, goal, strictly)
    # Nothing at all adds up to nothing, so ask for one in all of what is above zero.
    count: Monomial = ((-1, 1),)
    marked = [
        {**column, count: Fraction(1)} if above else column
        for column, above in zip(columns, strictly, strict=True)
    ]
    return solve_nonnegative(marked, {count: Fraction(1)}, [False] * len(columns))


def _squares_between(
    left: Monomial, right: Monomial, goal: Polynomial, signs: Mapping[int, _Fact]
) -> Iterator[tuple[Monomial, Polynomial]]:
    """Squares of differences that have these two as their ends, each with what it is times."""
    odd = []
    for monomial in (left, right):
        odd.append(tuple((x, 1) for x, n in monomial if n % 2))
    if odd[0] != odd[1] or any(x not in signs for x, _ in odd[0]):
        return
    roots = []
    for monomial in (left, right):
        roots.append(tuple((x, n // 2) for x, n in monomial if n // 2))
    sizes = {Fraction(1)}
    a, b = goal.get(left, Fraction(0)), goal.get(right, Fraction(0))
    if a > 0 and b > 0:
        ratio = b / a
        size = Fraction(isqrt(ratio.numerator), isqrt(ratio.denominator))
        if size**2 == ratio:
            sizes.add(size)
    for size in sorted(sizes):
        for sign in (1, -1):
            yield odd[0], {roots[0]: Fraction(1), roots[1]: sign * size}


def _sign(a: Polynomial) -> int:
    """1 if it is above zero in every case, -1 if it is below, and 0 if neither was shown."""
    if _shown(a, True):
        return 1
    return -1 if _shown(add({}, a, -1), True) else 0


def _is_not_zero(a: Polynomial) -> bool:
    """Whether it is shown not to be zero, which is less than to know its sign."""
    a = _written_out(a)
    if not a:
        return False
    if _sign(a):
        return True
    for claim in _now.given:
        top = _written_out(claim.of.top)
        same = claim.kind == "!=" and set(top) == set(a)
        if same and len({top[m] / a[m] for m in a}) == 1:
            return True
    if len(a) > 1:
        return False
    [monomial] = a
    if len(monomial) == 1 and monomial[0][1] == 1:
        square = _names[monomial[0][0]].square
        return square is not None and _is_not_zero(square)
    return all(_is_not_zero({((x, 1),): Fraction(1)}) for x, _ in monomial)


def _is_defined(formula: Unknown) -> bool:
    """Whether it has a value in every case that is open now: no division by zero, no bad root.

    That was checked where it was made, but what was given there may no longer be given.
    """
    for key in formula.below:
        if not (_sign(key.base) > 0 if key.signed else _is_not_zero(key.base)):
            return False
    return all(
        name.sure or name.square is None or _shown(name.square, False)
        for name in _all_names_in(formula.top, *(key.base for key in formula.below))
    )


class Claim:
    """A comparison of formulas: that one is above zero, at least zero, zero, or not zero.

    Asking whether it is true asks for a proof. It is true if it holds in every case, false if it
    fails in every case, and otherwise a `ChemError`, as nobody can tell.
    """

    __slots__ = ("_parts", "kind", "of")

    def __init__(self, of: Unknown, kind: str) -> None:
        """Claim that `of` is `kind` zero."""
        self.of, self.kind = of, kind
        self._parts: Polynomial | None = None

    def parts(self) -> Polynomial:
        """What the claim is about, as `_in_parts` writes it."""
        if self._parts is None:
            self._parts = _in_parts(self.of)
        return self._parts

    def facts(self, split: bool = False) -> list[_Fact]:
        """What follows if this is given: for the top of the formula, or for its parts."""
        if self.kind == "!=":
            return []
        top = self.parts() if split else _written_out(self.of.top)
        facts = [_Fact(top, self.kind == ">")]
        if self.kind == "==":
            facts.append(_Fact(add({}, top, -1), False))
        return facts

    def opposite(self) -> "Claim":
        """What is true where this is not."""
        if self.kind in ("==", "!="):
            return Claim(self.of, "!=" if self.kind == "==" else "==")
        return Claim(-self.of, ">=" if self.kind == ">" else ">")

    def holds(self, hints: Sequence[Polynomial] = (), quickly: bool = False) -> bool:
        """Whether a proof was found that covers every case. `quickly` skips the long searches."""
        if not _is_defined(self.of):
            raise ChemError(
                f"'{self}' divides by what could be zero, or takes a root of what could be below "
                "it. If that was ruled out in a `with given(...):` block, ask for the proof inside "
                "the block, as in `return show(...)`"
            )
        if self.of.top and _a_case([*_now.given, self.opposite()], 20) is not None:
            return False  # Before the squares of roots are written out, which can take long.
        top = _written_out(self.of.top)
        if self.kind == "!=":
            return _is_not_zero(top)
        if self.kind == "==":
            return not top or (_shown(top, False, hints) and _shown(add({}, top, -1), False, hints))
        strict = self.kind == ">"
        forms = [(top, False)]
        if self.of.below or any(claim.of.below for claim in _now.given):
            forms.insert(0, (self.parts(), True))
        return any(
            _shown(form, strict, hints, split, quick)
            for quick in ((True,) if quickly else (True, False))
            for form, split in forms
        )

    def __bool__(self) -> bool:
        if self.holds():
            return True
        if self.opposite().holds():
            return False
        raise _not_shown(self)

    def __eq__(self, other: object) -> bool:
        raise ChemError("claims are not compared with each other; ask for each claim by itself")

    __hash__ = None  # type: ignore[assignment]

    def __str__(self) -> str:
        return f"{self.of} {self.kind} 0"

    __repr__ = __str__


def _not_shown(claim: Claim) -> ChemError:
    case = _a_case([*_now.given, claim.opposite()])
    if case is not None:
        return ChemError(f"'{claim}' does not hold in every case: it fails for {_spoken(case)}")
    return ChemError(
        f"cannot show '{claim}' for every case. It may still be true: split it into smaller steps, "
        "or name what helps with show(claim, using=[...])"
    )


# --- Single cases, to see that something can be true. ---

_Case = dict[int, Fraction]
_SIZES = [Fraction(n) for n in (1, 2, 3, 5, 10, 100, 1000)]
_SIZES += [1 / n for n in _SIZES[1:]]


def _value(formula: Unknown, case: _Case) -> Quantity:
    """The formula in one case, in base units and without a name for its unit."""
    from chemlean.functions import sqrt  # It builds on this module.

    def of(a: Polynomial) -> Quantity:
        total = Quantity(Fraction(0))
        for monomial, number in a.items():
            part = Quantity(number)
            for x, n in monomial:
                square = _names[x].square
                inverse = _names[x].inverse
                if inverse is not None:
                    one = 1 / of(inverse)
                else:
                    one = Quantity(case[x]) if square is None else sqrt(of(square))
                part = part * one**n
            total = total + part
        return total

    result = of(formula.top)
    for key, power in formula.below.items():
        result = result / of(key.base) ** power
    return result


def _is_met(claims: Sequence[Claim], case: _Case) -> bool:
    """Whether all hold in this case, beyond doubt."""
    try:
        for claim in claims:
            value = _value(claim.of, case)
            good = {
                ">": lambda v: v > 0,
                ">=": lambda v: v >= 0,
                "==": lambda v: v == 0,
                "!=": lambda v: v != 0,
            }[claim.kind](value)
            if not good:
                return False
    except ChemError:
        return False
    return True


def _a_case(claims: Sequence[Claim], tries: int = 400) -> _Case | None:
    """One case in which all of these hold, if this many tries find one."""
    names = [
        name
        for name in _all_names_in(
            *(a for c in claims for a in (c.of.top, *(key.base for key in c.of.below)))
        )
        if name.square is None and name.inverse is None
    ]
    chance = random.Random(0)
    for _ in range(tries):
        case = {}
        for name in names:
            low = None if name.number in _now.moving else name.above
            size = chance.choice(_SIZES)
            if low is None:
                size *= chance.choice((1, -1, 0))
            case[name.number] = size + (low or 0)
        if _is_met(claims, case):
            return case
    return None


def _fails_somewhere(goal: Polynomial) -> bool:
    """Whether one of a few cases that meet what is given has the goal below zero."""
    below = Claim(Unknown(add({}, goal, -1), {}, _PLAIN), ">")
    return _a_case([*_now.given, below], 20) is not None


def _spoken(case: _Case) -> str:
    return ", ".join(f"{_names[x].text} = {value}" for x, value in case.items())


# --- What a program uses. ---


def unknown(name: str, unit: str = "", above: object = None) -> Unknown:
    """A number that nobody has chosen, so that what is shown with it holds for every one.

    `above` is a bound that it is always above, such as 0 for a mass:

        m = unknown("m", "kg", above=0)
        assert m + 1 / m * quantity("1 kg^2") >= quantity("2 kg")
    """
    size = parse_unit(unit)
    least = None
    if above is not None:
        bound = as_quantity(above)
        if bound is None or bound.ball is not None:
            raise ChemError(f"'above' has to be an exact number, not {above!r}")
        if bound.dimension == _PLAIN:
            bound = bound * size
        if bound.dimension != size.dimension:
            raise ChemError(f"'above' has another unit than {name}, which is in '{unit}'")
        least = bound.value
    if not isinstance(name, str) or not name.strip():
        raise ChemError('give an unknown a name to print, as in unknown("x", "m")')
    top: Polynomial = {((_named(name, size.dimension, above=least).number, 1),): Fraction(1)}
    return Unknown(top, {}, size.dimension)


def _listed(values: object, word: str, what: str) -> list[object]:
    """All of them at once, as what gives them one at a time can be gone through only once."""
    if not isinstance(values, Iterable):
        raise ChemError(f"`{word}` takes a list of {what}, and not {values!r}")
    return list(values)


def _as_claims(claims: Iterable[object], word: str) -> list[Claim]:
    claims = _listed(claims, word, "claims")
    for claim in claims:
        if claim is False or not isinstance(claim, Claim | bool):
            raise ChemError(f"{word} takes comparisons of unknowns, such as x > 0, not {claim!r}")
    return [claim for claim in claims if isinstance(claim, Claim)]


class given:
    """Assume something inside the `with` block, such as `with given(x > y):`.

    From what can never be true, anything follows. So at least one case has to meet all that is
    given. It is looked for, and `example=[x == 2, y == 1]` names one if none is found.

    Write it in the theorem or `assert` itself, which then says that it rests on this.
    """

    def __init__(self, *claims: object, example: Sequence[object] = ()) -> None:
        """Say what to assume. Nothing is assumed until the block begins."""
        self._claims = _as_claims(claims, "given")
        self._example = _as_claims(example, "example")

    def __enter__(self) -> None:
        caller = sys._getframe(1).f_code
        if caller.co_flags & _STOPS:
            # It can stop inside the block, and what is given would then hold for whoever goes on.
            raise ChemError("`given` cannot be used in a generator or a coroutine")
        for claim in self._claims:
            if not _is_defined(claim.of):
                raise ChemError(
                    f"'{claim}' cannot be given, as it may divide by zero; give what rules that "
                    "out in a `with given(...):` block around this one"
                )
        assume([f"given: '{claim}'" for claim in self._claims], caller)
        before = len(_now.given)
        _now.given.extend(self._claims)
        if not _has_a_case(self._example):
            everything = " and ".join(f"'{claim}'" for claim in _now.given)
            del _now.given[before:]
            raise ChemError(
                f"no case was found in which {everything}. If there is "
                "one, name it with example=[x == 2, ...], with a number for each unknown"
            )

    def __exit__(self, *failure: object) -> None:
        first = len(_now.given) - len(self._claims)
        last = _now.given[max(first, 0) :]
        if first < 0 or any(a is not b for a, b in zip(last, self._claims, strict=True)):
            _now.given.clear()
            if failure[0] is not None:
                return  # What went wrong inside says more.
            raise ChemError(
                "of several `with given(...):` blocks, the one opened last has to close first"
            )
        del _now.given[first:]


_STOPS = CO_GENERATOR | CO_COROUTINE | CO_ASYNC_GENERATOR


@contextmanager
def nothing_given() -> Iterator[None]:
    """Check a claim that has to say itself what it assumes."""
    if _now.given:
        _now.given.clear()
        raise ChemError("a claim starts with nothing given, so write `given` inside it")
    try:
        yield
        if _now.given:
            raise ChemError("this claim left a `with given(...):` block open")
    finally:
        _now.given.clear()


@contextmanager
def set_aside() -> Iterator[None]:
    """Run another program, for which nothing that is assumed here is given."""
    given_here, moving = _now.given[:], _now.moving
    _now.given[:], _now.moving = [], frozenset()
    try:
        yield
    finally:
        _now.given[:], _now.moving = given_here, moving


def _has_a_case(example: list[Claim]) -> bool:
    if not example:
        return (
            _a_case(_now.given, 5000) is not None
        )  # Being refused for bad luck is worse than slow.
    case: _Case = {}
    for claim in example:
        names = _names_in(claim.of.top)
        if claim.kind != "==" or len(names) != 1 or names[0].square or claim.of.below:
            raise ChemError(f"an example names one number at a time, as in x == 2, not '{claim}'")
        alone = ((names[0].number, 1),)
        if set(claim.of.top) - {alone, ONE}:
            raise ChemError(f"an example names one number at a time, as in x == 2, not '{claim}'")
        case[names[0].number] = -claim.of.top.get(ONE, Fraction(0)) / claim.of.top[alone]
    for name in _all_names_in(
        *(a for c in _now.given for a in (c.of.top, *(key.base for key in c.of.below)))
    ):
        if name.square is None and name.number not in case:
            raise ChemError(f"the example gives no number for {name.text}")
    above = (None if x in _now.moving else _names[x].above for x in case)
    if not all(low is None or value > low for low, value in zip(above, case.values(), strict=True)):
        return False
    return _is_met(_now.given, case)


def show(claim: object, using: Sequence[object] = ()) -> bool:
    """Show a claim for every case, with help for the search.

    `using` holds formulas whose squares may help, and claims that are shown first:

        show(x**2 + x * y + y**2 >= 0, using=[2 * x + y, y])
    """
    if isinstance(claim, bool):
        return claim
    if not isinstance(claim, Claim):
        raise ChemError(f"show takes a comparison of unknowns, such as x > 0, not {claim!r}")
    before = len(_now.given)
    try:
        if not claim.holds(_help_from(using)):
            raise _not_shown(claim)
    finally:
        del _now.given[before:]
    return True


def _help_from(using: Sequence[object]) -> list[Polynomial]:
    """Formulas whose squares may help. Claims are shown, and then given until the caller ends."""
    helpers = []
    for hint in _listed(using, "using", "claims and formulas"):
        if isinstance(hint, Unknown):
            if not _is_defined(hint):
                raise ChemError(f"{hint} may divide by zero, so it cannot help")
            helpers.append(hint.top)
            continue
        for step in _as_claims([hint], "using"):
            if not step.holds():
                raise _not_shown(step)
            _now.given.append(step)
    return helpers


def _alone(one: Unknown) -> _Name | None:
    """The name, if this is a single unknown and nothing else."""
    names = _names_in(one.top)
    if len(names) != 1 or names[0].square or one.below:
        return None
    return names[0] if dict(one.top) == {((names[0].number, 1),): Fraction(1)} else None


def _is_plain_zero(value: Unknown) -> bool:
    """Whether it is a 0 without a unit, which fits any unit. A 0 with a unit fits only that one."""
    return not value.top and not value.below and value.dimension == _PLAIN


def _rates(rates: object) -> dict[int, Unknown]:
    found = {}
    pairs = list(rates) if isinstance(rates, list | tuple) else [rates]
    time = None
    for pair in pairs:
        if not isinstance(pair, tuple) or len(pair) != 2 or not isinstance(pair[0], Unknown):
            raise ChemError("say how each unknown changes as pairs, such as [(place, speed)]")
        one, rate = pair[0], _formula(pair[1])
        name = _alone(one)
        if rate is None or name is None:
            raise ChemError(f"only a single unknown has a rate of its own, and not {one}")
        if name.number in found:
            raise ChemError(f"{one} has two rates")
        if not _is_plain_zero(rate):
            unit = tuple(a - b for a, b in zip(one.dimension, rate.dimension, strict=True))
            if time not in (None, unit):
                raise ChemError(f"the rate of {one} is for another unit of time than the others")
            time = unit
        found[name.number] = rate
    return found


def _taken_as_fixed(
    changing: Mapping[int, Unknown], followed: Sequence[Unknown], seen: Sequence[Unknown]
) -> list[str]:
    """What a claim about motion says of the unknowns that have no rate, and have to be fixed.

    `followed` holds the formulas whose change is worked out, and a rate that has to be fixed. An
    unknown in them without a rate counts as one that never changes. So does one that something is
    given about, or that is `above` a number, as that is used at every moment.

    Any other is only in the rates, or in what is `seen` at one moment at a time. Each step of the
    proof is about one moment, and takes the unknown for any number that fits what is said of that
    moment. So it may be another number at the next, and the claim covers that.
    """
    everything = [*changing.values(), *followed, *seen]
    given_about = {one.number for claim in _now.given for one in _unknowns_in([claim.of])}
    matters = {one.number for one in _unknowns_in(followed)} | given_about
    still = sorted(
        {
            one.text
            for one in _unknowns_in(everything)
            if one.number not in changing and (one.number in matters or one.above is not None)
        }
    )
    return ["taken as fixed, having no rate: " + ", ".join(still)] if still else []


def _unknowns_in(formulas: Iterable[Unknown]) -> list[_Name]:
    """Every unknown in some formulas, also inside a root or below a line."""
    parts = (part for one in formulas for part in (one.top, *(key.base for key in one.below)))
    return [one for one in _all_names_in(*parts) if one.square is None and one.inverse is None]


def change(formula: object, rates: object) -> Unknown:
    """How fast a formula changes, if each unknown changes at the rate that is given for it.

    `rates` is a list of pairs, such as `[(place, speed), (speed, force / mass)]`. An unknown that
    is not in it stays the same.
    """
    value = _formula(formula)
    if value is None:
        raise ChemError(f"change takes a formula, not {formula!r}")
    return value.change(_rates(rates))


@dataclass(frozen=True, eq=False)
class Event:
    """A sudden change in a motion, as `event` makes it. `lasts` takes these in `events`."""

    steps: Mapping[int, Unknown]
    when: tuple[Claim, ...]
    example: tuple[Claim, ...]

    def __str__(self) -> str:
        return ", ".join(f"{_names[x].text} -> {value}" for x, value in self.steps.items())


def event(
    steps: Sequence[object], when: Sequence[object] = (), example: Sequence[object] = ()
) -> Event:
    """A sudden change in a motion, such as a bounce, for `lasts` to take in `events`.

    `steps` says what the event makes of the unknowns, all at once, as in `repeats`. An unknown that
    is not in it stays as it is:

        bounce = event([(speed, -speed)], when=[height == 0])

    `when` holds what is true just before the event happens. It is assumed, and not shown: this does
    not say that the event happens, only what is so if it does. The evidence of the theorem lists
    it. With no `when`, the event may happen at any moment.

    `example` names one state in which the event can happen, as it does for `given`, if none is
    found.
    """
    after = _pairs(steps, "steps")
    if not after:
        raise ChemError("say what the event does, as in event([(speed, -speed)])")
    return Event(after, tuple(_as_claims(when, "when")), tuple(_as_claims(example, "example")))


def lasts(
    rates: object,
    always: Sequence[object],
    never_falls: Sequence[object] = (),
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
    events: Sequence[object] = (),
    so: Sequence[object] = (),
) -> bool:
    """Show that something true at the start stays true for as long as the motion goes on.

    `rates` says how the unknowns change. `always` holds claims with `>`, and `never_falls` claims
    with `>=`. If all are true at the start, then they are true at every later time. This shows:

    1. While every claim in `always` is true, what is in `never_falls` does not fall: its change is
       at least zero. Each may build on those before it.
    2. If every claim in `always` were only just true, with `>=` for `>`, then those in
       `never_falls` would make it true with room to spare.

    **Why that is enough.** Take the first time at which a claim in `always` is not true. Until
    then nothing in `never_falls` fell, so each is still true at that time, as it changes without a
    jump. At that time those in `always` are at least just true, for the same reason. So by 2 they
    are true, and there is no such time.

    `throughout` holds what nature makes true at every moment, such as a bound on a force. It is
    assumed, and not shown. An unknown that moves in a way nobody knows needs a rate too, such as
    `(width, unknown("width'", "m/s"))`, and is taken to change without a jump. One without a rate
    is taken to be fixed if it is in `always` or `never_falls`, if something is given about it, or
    if it is `above` a number. Any other may be another number at each moment.

    `using` holds claims that help. Each is shown first, wherever it can be, from those before it.

    At least one state has to meet all of these at once, or they would show anything. It is looked
    for, and `example` names one as it does for `given`.

    What is given and has an unknown that changes is not used, as it may be true only at the start.
    Nor is what such an unknown is `above`. If nature keeps it there, say so in `throughout`.

    `events` holds sudden changes, each made by `event`, such as a bounce. The motion is then a row
    of flights. In a flight the unknowns change at their rates, without a jump. Between two flights
    one event happens, and the next flight starts from what it makes of the last state. For each
    event this shows one more thing:

    3. If every claim is true just before the event, with all of `throughout` and of its `when`,
       then every claim is true of what the event makes of that state.

    **Why that is enough.** The claims are true at the start of the first flight. By 1 and 2 they
    are true at every moment of a flight that starts with them true, its last moment too. By 3 the
    next flight starts with them true. So they hold in every flight, after any number of events.

    This says nothing about whether or when an event happens: it holds for every mix of flights and
    events. All of `throughout` is assumed at every moment of every flight, the first and the last
    too. So what keeps a flight inside its bounds, such as a floor, is in `throughout`. If events
    pile up, as the bounces of a ball that comes to rest do, the claims hold at every moment before
    they have all happened, and nothing is said of what comes after. An unknown that an event
    changes needs a rate, which can be 0.

    `so` holds claims that follow from the others at every moment, such as a height that is at most
    what the energy allows. Each is shown from `always`, `never_falls`, and `throughout`, which are
    true at every moment. It does not have to be true with room to spare, or to never fall.

    The evidence of the theorem says what has to be true at the start, what is assumed, and which
    unknowns are taken to be fixed.
    """
    changing = _rates(rates)
    strict, weak = _as_claims(always, "always"), _as_claims(never_falls, "never_falls")
    if any(c.kind != ">" for c in strict) or any(c.kind != ">=" for c in weak):
        raise ChemError("`always` takes claims with > or <, and `never_falls` those with >= or <=")
    if not strict and not weak:
        raise ChemError("say what lasts, as in always=[x > 0]")
    nature, helpers = _as_claims(throughout, "throughout"), _as_claims(using, "using")
    follows = _as_claims(so, "so")
    starts = [f"at the start: '{claim}'" for claim in [*strict, *weak]]
    starts += [f"at every moment: '{claim}'" for claim in nature]
    jumps = _events(events, changing)
    starts += [f"just before the event '{one}': '{claim}'" for one in jumps for claim in one.when]
    followed = [claim.of for claim in [*strict, *weak]]
    # What an event makes, and what holds just before it, is about one moment, as `throughout` is.
    # So is what follows at each moment.
    seen = [claim.of for claim in [*nature, *follows]]
    seen += [part for one in jumps for part in [*one.steps.values(), *(c.of for c in one.when)]]
    starts += _taken_as_fixed(changing, followed, seen)
    assume(starts, sys._getframe(1).f_code)
    was_moving = _now.moving
    before = _now.given[:]
    _now.given[:] = [claim for claim in before if not _mentions(claim.of, changing)]
    fixed = _now.given[:]
    _now.moving = was_moving | changing.keys()
    try:
        _now.given.extend([*nature, *strict, *weak])
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `always`, `never_falls`, and "
                "`throughout`. If there is one, name it with example=[x == 2, ...]"
            )
        _now.given[:] = fixed
        _now.given.extend(strict)
        if not all(_is_defined(claim.of) for claim in strict):
            raise ChemError("a claim in `always` may divide by zero, so multiply it out")
        _use_if_defined(nature)
        for claim in weak:
            rate = Claim(claim.of.change(changing), ">=")
            if not _is_defined(claim.of) or not _holds_with(rate, helpers):
                raise ChemError(
                    f"cannot show that '{claim}' does not fall: its change is {rate.of}"
                )
            _now.given.append(claim)
            _use_if_defined(nature)
        # At that one time, a formula may divide by what has just become zero. It says nothing then.
        _now.given[:] = fixed
        just_true = [Claim(claim.of, ">=") for claim in strict]
        for _ in range(len(strict) + len(weak) + len(nature)):
            _use_if_defined([*just_true, *weak, *nature])
        if not all(_is_defined(claim.of) for claim in strict):
            raise ChemError("a claim in `always` may come to divide by zero, so multiply it out")
        waiting = [*strict]
        while waiting:
            settled = [claim for claim in waiting if claim.holds(quickly=True)]
            settled = settled or [claim for claim in waiting if _holds_with(claim, helpers)]
            if not settled:
                raise ChemError(f"cannot show that '{waiting[0]}' lasts")
            _now.given.extend(settled)
            waiting = [claim for claim in waiting if not any(claim is one for one in settled)]
        # All that is given now was shown from what is true at each moment of a flight, the last
        # one too.
        for claim in follows:
            if not _is_defined(claim.of):
                raise ChemError(
                    f"'{claim}' may divide by zero, so say in `always` or `throughout` why not"
                )
            if not _holds_with(claim, helpers):
                case = _a_case([*_now.given, claim.opposite()])
                raise ChemError(
                    f"cannot show that '{claim}' follows at every moment"
                    + (f": it fails for {_spoken(case)}" if case else "")
                )
            _now.given.append(claim)
        at_each_moment = _now.given[:]
        for one in jumps:
            _now.given[:] = at_each_moment
            _keep_through(one, [*strict, *weak], nature, helpers)
    finally:
        _now.given[:], _now.moving = before, was_moving
    return True


def _events(events: Sequence[object], changing: Mapping[int, Unknown]) -> list[Event]:
    found = []
    for one in events:
        if not isinstance(one, Event):
            raise ChemError(f"`events` takes what `event` makes, not {one!r}")
        for number, value in one.steps.items():
            text = _names[number].text
            if number not in changing:
                # What is given about it would be used as if it were the same number all along.
                raise ChemError(f"{text} jumps at an event, so give it a rate, as in ({text}, 0)")
            if not _is_plain_zero(value) and value.dimension != _names[number].dimension:
                raise ChemError(f"{text} would change its unit at an event")
        found.append(one)
    return found


def _keep_through(
    one: Event, kept: Sequence[Claim], nature: Sequence[Claim], helpers: Sequence[Claim]
) -> None:
    """Show that an event keeps every claim. What is given now is true just before it happens."""
    for _ in one.when:  # One may divide by what another says is not zero.
        _use_if_defined(one.when)
    for claim in one.when:
        if not any(claim is used for used in _now.given):
            raise ChemError(
                f"'{claim}' may divide by zero just before the event '{one}', so say in "
                "`throughout` why not"
            )
    for number, value in one.steps.items():
        if not _is_defined(value):
            raise ChemError(
                f"{_names[number].text} may have no value after the event '{one}', as {value} "
                "divides by what could be zero, or takes a root of what could be below it. Say in "
                "`always` or `throughout` why not"
            )
    example = list(one.example)
    if not _has_a_case(example):
        raise ChemError(
            f"no state was found in which the event '{one}' can happen, with all claims of "
            "`always`, `never_falls`, and `throughout` true. If there is one, name it with "
            "event(..., example=[x == 2, ...])"
        )
    # The next flight starts where the event ends, and all of `throughout` is assumed there too.
    # That is not used below. An event that cannot be followed would keep any claim at all.
    before = len(_now.given)
    _now.given.extend(_after(claim, one, "`throughout`") for claim in nature)
    lands = _has_a_case(example)
    del _now.given[before:]
    if not lands:
        raise ChemError(
            f"no state was found from which the event '{one}' leads to one where all of "
            "`throughout` is true, so no flight could follow it. If there is one, name it with "
            "event(..., example=[x == 2, ...])"
        )
    for claim in kept:
        later = _after(claim, one, "`always` or `throughout`")
        if not _holds_with(later, helpers):
            case = _a_case([*_now.given, later.opposite()])
            raise ChemError(
                f"'{claim}' is not kept by the event '{one}'"
                + (
                    f": it fails if the event happens at {_spoken(case)}"
                    if case
                    else ", or that cannot be shown"
                )
            )
        _now.given.append(later)


def _after(claim: Claim, one: Event, where: str) -> Claim:
    """The claim about what an event makes of a state, which has to have a value there."""
    try:
        later = Claim(_replaced(claim.of, one.steps), claim.kind)
        defined = _is_defined(later.of)
    except ChemError as error:
        raise ChemError(
            f"'{claim}' may have no value after the event '{one}': {error}. Say in {where} why it "
            "does"
        ) from error
    if not defined:
        raise ChemError(
            f"'{claim}' may have no value after the event '{one}', as it divides by what could be "
            f"zero, or takes a root of what could be below it. Say in {where} why it does"
        )
    return later


def happens(
    goal: object,
    rates: object,
    counts_down: object,
    by: object,
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that something comes true in the end, as `lasts` shows that something stays true.

    `rates` says how the unknowns change. `counts_down` is a formula, and `by` a rate that does not
    change with time. Take the time `counts_down / by`, as it is at the start. If the motion goes on
    for longer than that, then `goal` has been true at some moment before any later time. It need
    not be true by that time itself: with y' = -1 from y = 5, y < 0 comes just after 5. This shows,
    for every state in which `goal` is not true:

    1. `counts_down` is at least zero.
    2. It falls at a rate of at least `by`, which is above zero.

    **Why that is enough.** Say that `goal` is not true up to a time t. By 2, `counts_down` has
    fallen by at least `by` times t, and by 1 it has not fallen below zero. So t is at most what it
    was at the start, over `by`. Falling alone would not do: x' = -x falls and never reaches 0.

    `throughout` holds what is true at every moment until then. It is assumed, and not shown. It can
    be what `lasts` showed, or a fact of nature. The evidence of the theorem lists it.

    **An unknown without a rate is taken to be fixed** if it is in `counts_down` or `by`, if
    something is given about it, or if it is `above` a number. The evidence names each of those. If
    one of them moves in a way nobody knows, it needs a rate too, as in `(v, unknown("a", "m
    s^-2"))`. Any other without a rate may be another number at each moment.

    There are two other ways out. The motion may end first, as at a collision. Or something in
    `throughout` stops being true first. So with a goal that no motion can meet, this says that one
    of these two comes. Nor does it say that the goal stays true: that is for
    `lasts`. What is given about an unknown that changes is not used, nor what such an unknown is
    `above`, as both may be true only at the start. `using` holds claims that help, and `example`
    names one state in which all of `throughout` is true and `goal` is not.
    """
    if not isinstance(goal, Claim):
        raise ChemError(f"the goal is one claim about unknown numbers, such as x <= 0, not {goal}")
    changing = _rates(rates)
    count, rate = _formula(counts_down), _formula(by)
    if count is None or rate is None:
        raise ChemError("`counts_down` and `by` take formulas or exact numbers")
    if _mentions(rate, changing):
        raise ChemError(f"'{rate}' changes with time, and `by` has to be a fixed rate")
    nature, helpers = _as_claims(throughout, "throughout"), _as_claims(using, "using")
    assumed = [f"at every moment until then: '{claim}'" for claim in nature]
    seen = [goal.of, *(claim.of for claim in nature)]
    assumed += _taken_as_fixed(changing, [count, rate], seen)
    assume(assumed, sys._getframe(1).f_code)
    before, was_moving = _now.given[:], _now.moving
    _now.given[:] = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.moving = was_moving | changing.keys()
    try:
        waiting = [*nature, goal.opposite()]
        for _ in waiting:  # One may divide by what another says is not zero.
            _use_if_defined(waiting)
        for claim in waiting:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `throughout` why not")
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `throughout` before the goal is met. "
                "If there is one, name it with example=[x == 2, ...]. If the goal is always true, "
                "`show` it"
            )
        falls = count.change(changing) if _is_defined(count) else None
        fits = falls is None or falls.dimension == rate.dimension
        if not fits and not any(_is_plain_zero(one) for one in (falls, rate) if one is not None):
            raise ChemError(
                f"`by` has the wrong unit: it is how much '{count}' falls in each unit of time, so "
                f"it has the unit of its change, which is '{falls}'"
            )
        if not _is_defined(rate) or not _holds_with(Claim(rate, ">"), helpers):
            raise ChemError(f"cannot show that '{rate}' is above zero, and `by` has to be")
        if falls is None or not _is_defined(falls):
            raise ChemError(f"'{count}' or its change may have no value before the goal is met")
        if not _holds_with(Claim(count, ">="), helpers):
            raise ChemError(f"'{count}' may be below zero before the goal is met, so it has no end")
        if not _holds_with(Claim(-falls - rate, ">="), helpers):
            raise ChemError(f"'{count}' may fall more slowly than '{rate}': its change is {falls}")
    finally:
        _now.given[:], _now.moving = before, was_moving
    return True


def _use_if_defined(claims: Sequence[Claim]) -> None:
    """Take as given those that have a value in every case that is open now."""
    for claim in claims:
        if not any(claim is one for one in _now.given) and _is_defined(claim.of):
            _now.given.append(claim)


def _use_if_shown(claims: Sequence[Claim], quickly: bool = True) -> None:
    """Take as given those that follow from what is given now."""
    for claim in claims:
        if any(claim is one for one in _now.given) or not _is_defined(claim.of):
            continue
        if claim.holds(quickly=quickly):
            _now.given.append(claim)


def _holds_with(claim: Claim, helpers: Sequence[Claim]) -> bool:
    """Whether a claim is shown, with a long search for what helps only if it is needed."""
    _use_if_shown(helpers)
    if claim.holds(quickly=True):
        return True
    _use_if_shown(helpers, quickly=False)
    return claim.holds()


# --- Steps. ---


def repeats(
    steps: Sequence[object],
    start: Sequence[object],
    keeps: Sequence[object],
    new: Sequence[object] = (),
    each: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that claims hold after any number of steps, such as for a sum of any length.

    `steps` says what each step makes of the unknowns, all at once, and `start` what they are
    before the first one:

        repeats(
            [(total, total + size * part), (bound, bound + size)],
            start=[(total, 0), (bound, 0)],
            keeps=[total <= bound],
            new=[size, part],
            each=[size >= 0, part <= 1],
        )

    `new` names unknowns that are other numbers at each step, such as the next term. `each` holds
    what is true of them at every step. It is assumed, and not shown. It may speak of
    what changes as well, such as of how far a step goes. Then that is assumed of every step too,
    so take care that it is not what you set out to show. An unknown in neither `steps` nor `new`
    is the same number all along.

    This shows that each claim in `keeps` holds at the start. Then it takes all of them as given,
    for numbers that nobody has chosen, and shows each for what one step makes of those numbers.

    **Why that is enough.** The claims hold before the first step, so also after it, so also after
    the second, and so on up to any step. This is proof by induction.

    What is given about an unknown that changes, or is new, is not used, as it may be true of one
    of its numbers only. Nor is what an unknown that changes is `above`. `using` holds what helps,
    as in `show`, and is asked for after `keeps` and `each` are given. At least one step has to be
    possible, and `example` names one as it does for `given`.
    """
    after = _pairs(steps, "steps")
    first = _pairs(start, "start")
    fresh = _fresh(new, after)
    for number, value in after.items():
        text = _names[number].text
        if number not in first:
            raise ChemError(f"say where {text} starts, as in start=[({text}, 0)]")
        for result in (first[number], value):
            if not _is_plain_zero(result) and result.dimension != _names[number].dimension:
                raise ChemError(f"{text} would change its unit, from one step to the next")
    for number, value in first.items():
        if number not in after:
            raise ChemError(f"{_names[number].text} has a start and no step")
        if _mentions(value, after):
            raise ChemError(
                f"{_names[number].text} cannot start at {value}, as that changes with the steps"
            )
    kept, true = _as_claims(keeps, "keeps"), _as_claims(each, "each")
    if not kept:
        raise ChemError("say what each step keeps, as in keeps=[x >= 0]")
    for formula in (*first.values(), *(claim.of for claim in kept)):
        for name in fresh:
            if _mentions(formula, {name.number}):
                raise ChemError(
                    f"{name.text} is another number at each step, so it cannot be in `start` or "
                    "`keeps`"
                )
    assumed = [f"'{claim}'" for claim in true]
    assumed += [f"'{name.text} > {name.above}'" for name in fresh if name.above is not None]
    assume([f"at every step: {claim}" for claim in assumed], sys._getframe(1).f_code)
    before, was_moving = _now.given[:], _now.moving
    changing = {*after, *(name.number for name in fresh)}
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.moving = was_moving | after.keys()
    try:
        _now.given[:] = fixed
        for number, value in first.items():
            if not _is_defined(value):
                raise ChemError(
                    f"{_names[number].text} may have no value at the start, as {value} divides by "
                    "what could be zero, or takes a root of what could be below it"
                )
        for claim in kept:
            if not Claim(_replaced(claim.of, first), claim.kind).holds():
                raise ChemError(f"'{claim}' is not so at the start, or that cannot be shown")
        for _ in range(len(kept) + len(true)):
            _use_if_defined([*kept, *true])
        for claim in [*kept, *true]:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `keeps` why it does not")
        for number, value in after.items():
            if not _is_defined(value):
                raise ChemError(
                    f"{_names[number].text} may have no value after a step, as {value} divides by "
                    "what could be zero, or takes a root of what could be below it. Say in `keeps` "
                    "why not"
                )
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no step was found that meets all claims of `keeps` and `each`. If there is one, "
                "name it with example=[x == 2, ...]"
            )
        squares = _help_from(using)
        for claim in kept:
            later = Claim(_replaced(claim.of, after), claim.kind)
            if not later.holds(squares):
                case = _a_case([*_now.given, later.opposite()])
                raise ChemError(
                    f"'{claim}' is not kept by every step"
                    + (f": it fails after {_spoken(case)}" if case else ", or that cannot be shown")
                )
            _now.given.append(later)
    finally:
        _now.given[:], _now.moving = before, was_moving
    return True


def _pairs(pairs: Sequence[object], word: str) -> dict[int, Unknown]:
    found: dict[int, Unknown] = {}
    for pair in _listed(pairs, word, "pairs"):
        if not isinstance(pair, tuple) or len(pair) != 2 or not isinstance(pair[0], Unknown):
            raise ChemError(f"`{word}` takes pairs of an unknown and a formula, as in [(x, x + 1)]")
        name, value = _alone(pair[0]), _formula(pair[1])
        if name is None or value is None:
            raise ChemError(f"`{word}` takes only a single unknown for each formula, not {pair[0]}")
        if name.number in found:
            raise ChemError(f"{name.text} has two {word}")
        found[name.number] = value
    return found


def _fresh(new: Sequence[object], after: Mapping[int, Unknown]) -> list[_Name]:
    found = []
    for one in _listed(new, "new", "unknowns"):
        name = _alone(one) if isinstance(one, Unknown) else None
        if name is None:
            raise ChemError(f"`new` takes unknowns, not {one!r}")
        if name.number in after:
            raise ChemError(f"{name.text} changes in steps, so it cannot be new")
        found.append(name)
    return found


def _mentions(formula: Unknown, numbers: Container[int]) -> bool:
    """Whether any of these names is in a formula, also inside a root or below a line."""
    return any(
        name.number in numbers
        for name in _all_names_in(formula.top, *(key.base for key in formula.below))
    )


def _replaced(formula: Unknown, by: Mapping[int, Unknown]) -> Unknown:
    """The formula with other formulas for some of its names, all put in at once.

    It is worked out again from its parts, by the same arithmetic that made it. So what is divided
    by has to be shown not to be zero, and what a root is taken of not to be below it.
    """
    if not _mentions(formula, by):
        return formula
    # The numbers in a polynomial have no unit of their own, so all of this is without units.
    result = Unknown({}, {}, _PLAIN, True, None, True)
    for under, top in formula.pieces.items():
        part = _put_in(top, by)
        for key, power in under:
            part = part / _put_in(key.base, by) ** power
        result = result + part
    # It is only compared from here on, so it does not say whether it can be below zero.
    return Unknown(result.top, result.below, formula.dimension, pieces=result.pieces)


def _put_in(a: Polynomial, by: Mapping[int, Unknown]) -> Unknown:
    total = Unknown({}, {}, _PLAIN, True, None, True)
    for monomial, number in a.items():
        part = Unknown(constant(number), {}, _PLAIN, number >= 0, None, number >= 0)
        for x, power in monomial:
            part = part * _one_put_in(_names[x], by) ** power
        total = total + part
    return total


def _one_put_in(name: _Name, by: Mapping[int, Unknown]) -> Unknown:
    if name.number in by:
        one = by[name.number]
        return Unknown(one.top, one.below, _PLAIN, one.never_negative, one.pieces, one.everywhere)
    alone = Unknown(
        {((name.number, 1),): Fraction(1)}, {}, _PLAIN, name.square is not None, None, name.sure
    )
    if name.square is None or not _mentions(alone, by):
        return alone
    return _put_in(name.square, by).square_root()
