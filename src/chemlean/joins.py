"""Putting theorems about one motion together, with each place where they meet checked.

A proof about a motion has several steps: something never falls, so something else stays true, so
a third thing happens. Each step is a theorem of its own. `a() and b()` says that both are true, and
not that the second is about what the first has shown. `joined` checks that.

**What has to be trusted.** Beside the prover, the rule in `joined`, and what `Shown` says that
each kind of theorem means.
"""

import sys
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, field

from chemlean.errors import ChemError
from chemlean.evidence import assume, keep_shown, use_theorem
from chemlean.prover import (
    Claim,
    Placed,
    Shown,
    Unknown,
    Usable,
    _about_motion,
    _as_claims,
    _check_formulas,
    _first_that_fits,
    _has_a_case,
    _is_defined,
    _itself,
    _listed,
    _mentions,
    _Name,
    _names,
    _need,
    _now,
    _put_into,
    _rates,
    _replaced,
    _said_of_fixed,
    _taken_as_fixed,
    _unknowns_in,
    _use_if_defined,
)


@dataclass
class _Told:
    """What is known of the motion so far, while its theorems are gone through in turn."""

    rates: dict[int, Unknown]
    ever: list[Claim]
    """True at each moment from the one that we have come to."""
    now: list[Claim]
    """True at that moment, and perhaps at no other."""
    helpers: list[Claim]
    followed: list[Unknown] = field(default_factory=list)
    """Formulas whose change was worked out, so that what has no rate in them has to be fixed."""

    @contextmanager
    def at(self, moment: bool) -> Iterator[None]:
        """Take for given what is true at this `moment`, or only what is true at every one."""
        before = _now.given[:]
        _now.given[:] = [*self.ever, *(self.now if moment else [])]
        try:
            yield
        finally:
            _now.given[:] = before

    def need(self, claim: Claim, by: Placed, why: str, moment: bool = False) -> None:
        """Show what a theorem rests on, put in terms of this motion."""
        with self.at(moment):
            _need(_put_into(claim, by.by), why, self.helpers)


def joined(
    theorems: Sequence[object],
    rates: object,
    always: Sequence[object] = (),
    once: Sequence[object] = (),
    start: Sequence[object] = (),
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Put theorems together to one about a motion, and check that each builds on those before it.

    `rates` says how the unknowns change, as in `lasts`. `theorems` are gone through in the order
    given. Each may be one that used `show`, `lasts`, `happens`, or `joined`, and
    `theorem.where([(x, r - a)])` puts formulas in for its unknowns. For each, this shows that:

    - its unknowns change here as they do there, and what it takes as fixed is fixed here,
    - what it was given, and what it says is true at every moment, is true at every moment here,
    - what it needs at the start is true at the moment that we have come to.

    Then what it says is known from here on. After one that used `happens`, we have come to the
    moment at which its goal is met. What was true at each moment is still so, and what was
    only true at the moment before is forgotten.

    `always` is what is then to be shown for every moment from the last one on, and `once` for that
    moment itself. `start` is what is true at the start, and `throughout` at every moment. **Both
    are assumed, and not shown.** The evidence lists them, and nothing else that the theorems assume
    is left over. `using` holds claims that help, and `example` names one state in which all that is
    assumed is true.

    **Why that is enough.** Each theorem is about every motion that obeys its rates and meets what it
    assumes. From any moment on, this motion is one of those, so what the theorem says is true of it.

    As with `happens`, the motion may end before the moment comes. The evidence says what it waits
    for.
    """
    caller = sys._getframe(1).f_code
    changing = _rates(rates)
    if not changing:
        raise ChemError("`joined` is about a motion; for numbers, use `show(..., using=[...])`")
    placed = [_placed(one) for one in _listed(theorems, "theorems", "theorems")]
    wanted, at_last = _as_claims(always, "always"), _as_claims(once, "once")
    if not wanted and not at_last:
        raise ChemError("say what follows from all of it, as in always=[x > 0]")
    begun, nature = _as_claims(start, "start"), _as_claims(throughout, "throughout")
    assume(
        [
            *(f"at the start: '{claim}'" for claim in begun),
            *(f"at every moment: '{claim}'" for claim in nature),
        ],
        caller,
    )
    for one in placed:
        use_theorem(one.of.name, one.of.evidence, caller, assumed=False)
    before, was_moving = _now.given[:], _now.moving
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.moving = was_moving | changing.keys()
    try:
        _now.given[:] = fixed
        _take(nature, "throughout")
        ever = _now.given[:]
        _take(begun, "start")
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `start` and `throughout`. If there is "
                "one, name it with example=[x == 2, ...]"
            )
        told = _Told(changing, ever, _now.given[len(ever) :], _as_claims(using, "using"))
        waited: list[Claim] = []
        for one in placed:
            waited += _follow(told, one)
        for claims, moment in ((wanted, False), (at_last, True)):
            for claim in claims:
                told.need(claim, Placed(Usable()), "it is what is to be shown", moment)
    finally:
        _now.given[:], _now.moving = before, was_moving

    # What was given is about every moment, and so is each bound that an unknown is `above`.
    seen = [claim.of for claim in (*begun, *nature, *wanted, *at_last, *fixed)]
    still = _taken_as_fixed(changing, told.followed, seen)
    goes_on = [f"the motion goes on until: '{claim}'" for claim in waited]
    assume([*_said_of_fixed(still), *goes_on], caller)
    goal = [*waited[-1:], *at_last] if waited else []
    if waited or wanted:
        keep_shown(
            _about_motion(
                changing,
                still,
                fixed,
                start=begun,
                throughout=nature,
                always=wanted,
                goal=at_last or goal,
            )
        )
    return True


def _placed(one: object) -> Placed:
    if isinstance(one, Usable):
        return Placed(one)
    if not isinstance(one, Placed):
        raise ChemError(f"`joined` takes theorems by name, without calling them, and not {one!r}")
    return one


def _take(claims: Sequence[Claim], word: str) -> None:
    """Take claims as given, each of which may divide by what another says is not zero."""
    for _ in claims:
        _use_if_defined(claims)
    for claim in claims:
        if not _is_defined(claim.of):
            raise ChemError(f"'{claim}' may divide by zero, so say in `{word}` why it does not")


def _follow(told: _Told, placed: Placed) -> list[Claim]:
    """Add what one theorem says to what is known. Gives the goals that it waits for."""
    waited: list[Claim] = []

    def one(shown: Shown) -> list[Claim]:
        if shown.rates is None:
            return _about_numbers(told, placed, shown)
        goal, always = _about_this_motion(told, placed, shown)
        if shown.goal:
            told.now[:] = goal
            waited.extend(goal)
        told.ever += always
        return [*goal, *always]

    about = [one for one in placed.of.evidence.shown if isinstance(one, Shown)]
    if not about:
        raise ChemError(
            f"theorem '{placed.of.name}' keeps nothing to build on; "
            "state what it shows with `show`, `lasts`, or `happens`"
        )
    _first_that_fits(placed, [lambda shown=shown: one(shown) for shown in about])
    return waited
