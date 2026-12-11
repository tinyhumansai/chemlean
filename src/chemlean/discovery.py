"""Looking for what never changes in a motion, for what only rises, and for why something lasts.

`lasts` shows that something true at the start stays true, but has to be told why. That is mostly a
quantity that is kept, such as an energy, or one that only rises, such as a distance while the speed
is above zero. These look for both.

**How.** Multiply the parts of a motion together in every way, up to so many factors. A sum of such
products can only mean something if they have one unit, so each unit is looked at by itself. The rate
of a sum is the sum of the rates, so which sums have the rate 0 is a question about linear equations,
and which have one that is a sum of things above 0 is one about linear programs. Both are answered in
whole fractions. So among the sums of these products, `kept` finds *all* that never change.

**Nothing found is trusted.** Each is shown again by the prover before it is given back, and `stays`
shows what it claims with `lasts`. A search that errs finds less, and nothing false.
"""

import itertools
import sys
from collections.abc import Iterable, Iterator, Mapping, Sequence
from fractions import Fraction
from types import CodeType

from chemlean.errors import ChemError
from chemlean.polynomials import Monomial, Polynomial, add, solve_nonnegative
from chemlean.prover import (
    Claim,
    Unknown,
    _as_claims,
    _formula,
    _is_defined,
    _is_plain_zero,
    _itself,
    _known,
    _mentions,
    _multiply,
    _names,
    _now,
    _power,
    _rates,
    _take_moving,
    _use_if_defined,
    _written_out,
)
from chemlean.units import Dimension

_MOST = 4000
"""How many products are looked at. More take minutes, and mean that the parts should be named."""


def kept(rates: object, made_of: Sequence[object] = (), factors: int = 4) -> list[Unknown]:
    """What never changes in a motion, of all sums of products of some parts.

    `rates` is as for `lasts`. `made_of` names the parts, such as `[v, G * M, 1 / r]`. Without it,
    they are the unknowns in the rates, the roots, and one over whatever is divided by. Each product
    has up to so many `factors`. What follows from others in the list is left out, such as
    the square of an energy, and what never changes as it has no rate.

    There may be more that are sums of other products. That the list is empty shows nothing.
    """
    changing = _rates(rates)
    with _take_moving(changing):
        return _kept(changing, _parts(changing, made_of), factors)


def rising(
    rates: object,
    made_of: Sequence[object] = (),
    during: Sequence[object] = (),
    factors: int = 2,
) -> list[Unknown]:
    """What never falls in a motion while the claims in `during` are true, and is not `kept`.

    A quantity that never rises is there with the other sign. As for `kept`, the list holds sums of
    products of parts, and there can be others. It has the shortest sums that were found.
    """
    changing = _rates(rates)
    with _take_moving(changing):
        _use_if_defined(_as_claims(during, "during"))
        return _rising(changing, _parts(changing, made_of), factors)


# --- Products of parts. ---


def _parts(changing: Mapping[int, Unknown], made_of: Sequence[object]) -> list[Unknown]:
    if made_of:
        found = [_formula(one) for one in made_of]
        for one, asked in zip(found, made_of, strict=True):
            if one is None or not one.top:
                raise ChemError(f"`made_of` takes formulas, and not {asked!r}")
        return [one for one in found if one is not None]
    parts = {number: _itself(_names[number]) for number in changing}
    below: dict[object, Unknown] = {}
    for rate in changing.values():
        for monomial in (*rate.top, *(m for key in rate.below for m in key.base)):
            for number, _ in monomial:
                parts.setdefault(number, _itself(_names[number]))
        for key in rate.below:
            below.setdefault(key, 1 / Unknown(key.base, {}, _unit_of(key.base)))
    return [*parts.values(), *below.values()]


def _unit_of(a: Polynomial) -> Dimension:
    """The unit of a polynomial, from any of its terms."""
    powers = next(iter(a))
    unit = [Fraction(0)] * 7
    for number, power in powers:
        for at, one in enumerate(_names[number].dimension):
            unit[at] += one * power
    return tuple(int(one) if one.denominator == 1 else one for one in unit)  # type: ignore[misc]
