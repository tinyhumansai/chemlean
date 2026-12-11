"""Three bodies, a time T, and a size d: every exact start ends in A, B, or C.

    settled_by(bodies, strength, time, near, budget=None)

Think of `near` as the size of the bodies: nearer than that, they hit each other. For an exact
start in which no two bodies are nearer than `near`, exactly one of these is reported. It is the
first that is found, going forward in time:

| Answer | What it says | Until when |
| --- | --- | --- |
| A | Two bodies, named, come within `near` * (1 + 1/100) of each other. | Before `time`. |
| B | One body, named, leaves for good, and the pair that is left stays within a size that the test knows, until two of the pair hit. | For ever. |
| C | No two came within `near` until `time`. At `time`, each distance is between two numbers. | Only until `time`. |

**C says nothing about what comes after `time`.** It does not say that the three stay together for
ever. Only B speaks of for ever.

**Why there is no "undecided".** The three answers overlap. A distance that is below `near` is
within `near` * 101/100 too, so a hit is always A, and one that stays above `near` is C. A time that
is neither can be made shorter. So no tie keeps the calculation waiting for ever, and the only
reason to stop is the one that `budget` gives. The program has no limit of its own on steps or on
bits. Nothing here changes what is true: the bits and the steps only decide how long it takes.

**The start.** It must be exact, as for `fate`. A start with two bodies already within
`near` * 101/100 is answered A at time 0.

**What it does.** `three_body_ellipsoid.chem.py` follows the bodies in steps, with a bound on the
error. This program asks four things after each step.

1. *Was any pair nearer than `near` at any moment in the step, and not only at its ends?* It can
   say no. See below.
2. If it cannot say no, is a pair within `near` * 101/100 at the end of the step? That is A.
3. If it is not, the step was too long for what the bounds can tell, and it is taken again
   with half the length. This goes on until 2 or the no of 1 comes. If the bounds of the ends are
   wider than `near` / 200, or half the length has been taken 40 times, more bits are needed.
4. Does one body leave? Every 4 steps, and at the end, `leaves_sooner` of
   `tree_escapes_sooner.chem.py` is asked, as `fate` asks `least_speed`. A yes is B. It says yes at
   the same states as `least_speed` or earlier, so B is found sooner.

A step is taken only after the answer to 1 is no for it, so a pass between two sample times cannot
slip through.

**How the distances are bounded during a step.** This is the claim that 1 rests on. `_Run._one`
takes a step with Taylor polynomials p of the three arrows between the bodies, for times from 0 to
h. It works out `least`, a number that the squared length |p|^2 does not fall below at any time of
the step. That comes from the squared length of each polynomial (`_range`, at 9 times, with the
most that it can bend between two of them), less everything that was left out or rounded
(`square_gap`). Then it bounds the error x - p of the true motion x over the whole step, by
`reach`. And it refuses the step, unless for every pair r^2 / |p|^2 is below 1/256^2, where r is
what `reach` allows the arrow to be off by (`light` * reach^2, the squared length of the error of
an arrow, in terms of the mass norm of the error). `_Run._one` does that to be sure that its own
bounds hold. Here it is used for a second thing. If `_one` did not raise, at every time of the step
the true distance is at least |p| - |p| / 256, and |p| is at least the root of `least`. So the
true distance is at least 255/256 of that root, in the length of the step. `_no_nearer_than` gives
it as an exact fraction, rounded down. Nothing about the polynomial is assumed apart from what
`_one` itself shows.

That bound is 1/256 below the truth at most, which is less than the margin 1/100. Compare it with
`near`:

- At or above `near` for every pair: no pair was within `near` in the step.
- Below it for some pair: that pair may have been within `near` in the step. The distance at the
  end of the step is bounded with `now()`, which is much tighter, as it is the ellipsoid and not
  the 1/256. If that is within `near` * 101/100, it is A. If not, the step is made shorter. For a
  short step the two bounds cover every distance: from 255/256 of 1 and a hair (the first),
  the true distance is at least `near`, and below that, it is at the end of the step within
  `near` * 101/100 (the second), if the bounds of the ends are narrower than `near` / 200.

**What is joined by hand.** That `_Run` gives the polynomial and the `least` that are described
above, and that `pair.closer` is the unit of the length of the pair, was checked by reading
`three_body_ellipsoid.chem.py` and by the theorems below. The theorem there that says what the
1/256 means, `_grown`, is in the docstring of `_grown` and `_one` and is not repeated as a theorem.
The step from "the bounds of `_Run` hold" to "the true motion lies inside them" is the one that
`for_ever_step.chem.py` shows. That `leaves_sooner` says B only for a start that leaves for good
is `tree_escapes_sooner.the_sooner_tests_last`, a theorem that holds for every case, with the
facts of `for_ever_after`, which are textbook facts for gravity, as `sorry` there. That the true
motion goes on until two bodies meet, and that a motion of three bodies that does not meet has a
state at each time, is a textbook fact, and is on `sorry` below.

**What it leaves out.** The time `time` is rounded down to a whole number of 2^-64 of the unit
of time of the run, and so the answer is for that time, which `time` of the answer gives. Nothing
is said between. A body can leave at the very end, and A, B, and C are not told apart further.
`near` must be above 0, and for B the pair that stays together has its own size, which
`leaves_sooner` does not give. Only `speed` is given.

**Measured.** See `settled_map.py`, `data/settled_by.csv`, and the numbers that were put here
when it was run.
"""

import copy
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

from chemlean import *
from chemlean.library import check_once

_fates = use("three_body_fates")
_sooner = use("tree_escapes_sooner")
use("three_body_ellipsoid")  # Checked, and kept. Its private names are reached from here.
_ell = SimpleNamespace(**check_once(Path(__file__).resolve().parent / "three_body_ellipsoid.chem.py").names)

_PAIRS = ((0, 1), (0, 2), (1, 2))
_FIRST_BITS = 160  # As `fate` starts.
_MOST_SHORTENED = 40  # Half the length is taken at most this often in a row, then more bits.


class _Watched(_ell._Run):
    """A run that keeps the arrows of the last step that `_one` took, with what it worked out."""

    def _expand(self, h):
        found = super()._expand(h)
        self.watched = found[0]
        return found


def _saved(run):
    """A copy that a step does not change. It is made before a step, to go back to."""
    other = copy.copy(run)
    other.errors = [row[:] for row in run.errors]
    return other


def _length(parts):
    return sqrt(sum(x**2 for x in parts))


def _distances(bodies):
    """The three distances, in the order of `_PAIRS`, as bounds."""
    return [
        _length([b - a for a, b in zip(bodies[i].place, bodies[j].place, strict=True)])
        for i, j in _PAIRS
    ]


def _no_nearer_than(run):
    """For each pair, a fraction of the run's length that its true distance never falls below.

    It holds at every time in the step that `_one` has just taken, and not only at its ends.

    `pair.least` is whole numbers of 2^-64 of the squared length of the pair, which is 2^closer
    times that of the run, as `_Pair` says. It is at most |p|^2 at every time of the step. And
    `_one` has refused every step in which the error of an arrow is not below 1/256 of |p|. So the
    true length is at least 255/256 of |p|, and so of the root of `least`. The root is rounded
    down to a whole number of 2^-64.
    """
    found = []
    for pair in run.watched:
        sure = _ell._root(pair.least << 64)  # sqrt(least) * 2^32, rounded down
        found.append(Fraction(255 * sure, 256 << 64) / Fraction(2) ** pair.closer)
    return found


def _planned(run, horizon):
    """The step that `run.step()` would try first, if it ends by `horizon`, and `None` if not.

    A step that would pass `horizon` is cut to end on it. It is given as `top` and `down`, for
    top / 2^down. The time that has passed and the horizon are both whole numbers of 2^-64 (and
    steps are whole numbers over powers of 2), so the difference is exactly that.
    """
    log = run._guess() if run.next is None else run.next
    top, down = _ell._as_step(log)
    left = horizon - run.passed.value
    if Fraction(top, 1 << down) <= left:
        return None
    return left.numerator, left.denominator.bit_length() - 1


def _halved(size):
    top, down = size
    return top, down + 1


def _advance(run, horizon, near, count):
    """Take one step, as long as it takes to be sure. It gives the run, and a hit or `None`.

    `near` is in the length of the run. A hit is the pair and its bounds at the end of the step.
    """
    start = _saved(run)
    size, shortened = _planned(run, horizon), 0
    while True:
        count()
        try:
            run.step(size)
        except _ell._Long:  # Only a step that was given can be too long. The others shorten.
            size = _halved(size)
            run, shortened = _saved(start), shortened + 1
        else:
            clear = [x >= near for x in _no_nearer_than(run)]
            if all(clear):
                if shortened:
                    run.next = _ell._log(run.h[0]) - 256 * run.h[1]
                return run, None
            ends = _distances(run.now())
            margin = run.length * near * 101 / 100
            for k, (reached, ok) in enumerate(zip(ends, clear, strict=True)):
                if not ok and reached.most <= margin:
                    return run, (_PAIRS[k], reached)
            for k, ok in enumerate(clear):
                if not ok and not (ends[k].most - ends[k].least) * 200 <= run.length * near:
                    raise _ell._Lost("the bounds on a distance are too wide for the margin")
            size, shortened = _halved(run.h), shortened + 1
            run = _saved(start)
        if shortened > _MOST_SHORTENED:
            raise _ell._Lost("even a very short step cannot tell a distance from the margin")


def _answer(letter, meaning, time, asked, run=None, **parts):
    return thing(
        "settled",
        answer=letter,
        meaning=meaning,
        time=time,
        asked=asked,
        steps=0 if run is None else run.steps,
        bits=0 if run is None else run.bits,
        pair=None,
        leaver=None,
        speed=None,
        distance=None,
        distances=None,
        **parts,
    )


_HIT = "two bodies come within d * (1 + 1/100) of each other"
_LEFT = "one body leaves for good, until two of the other pair hit"
_TOGETHER = "no two came within d until this time, and nothing is said of what comes after it"


def settled_by(bodies, strength, time, near, budget=None):
    """Answer A, B, or C for an exact start, as the top of this file says.

    The answer has `answer`, `meaning`, `time` (the time that it speaks of, which is `asked`
    rounded down to a whole number of 2^-64 of a time of its own), `steps`, and `bits`. For A it
    has `pair`, the numbers of the two bodies from 0, and `distance`, the bounds on their distance
    at `time`, with `most` within `near` * 101/100. For B it has `leaver` and `speed`, a speed
    that it keeps as it leaves, as `leaves_sooner` says. For C it has `distances`, the bounds on
    the three distances, of bodies 0 and 1, 0 and 2, and 1 and 2, at `time`.

    `budget` is the most steps that may be taken in all, counting those that are taken again, and
    those of tries that start over with more bits. Without it nothing stops this but an answer.
    With it, a start that needs more raises `ChemError` and says where it was.
    """
    _ell._check(bodies, strength, None)
    if budget is not None and (not isinstance(budget, int) or budget < 1):
        raise ChemError(f"the budget is a whole number of steps from 1 up, not {budget}")
    for name, value, unit in (("time", time, "s"), ("near", near, "m")):
        if value.error:
            raise ChemError(f"{name} must be exact, and {value} is not")
        if value.dimension != quantity(f"1 {unit}").dimension:
            raise ChemError(f"{name} is a number of {unit}, not {value}")
        if not value > 0 * value:
            raise ChemError(f"{name} must be above 0, not {value}")
    if bodies[0].place[0].dimension != near.dimension:
        raise ChemError("the places must be in lengths, as `near` is")
    for (i, j), apart in zip(_PAIRS, _squares(bodies), strict=True):
        if apart <= (near * 101 / 100) ** 2:
            parts = {"pair": (i, j), "distance": _length_of(bodies, i, j)}
            return _answer("A", _HIT, 0 * time, time, **{**_none, **parts})
    spent, bits = [0], _FIRST_BITS

    def count():
        spent[0] += 1
        if budget is not None and spent[0] > budget:
            raise ChemError(
                f"the budget of {budget} steps ran out before the start was settled, "
                f"at {bits} bits: give it a larger budget, or a shorter time"
            )

    while True:
        try:
            return _settle(bodies, strength, time, near, max(bits, _ell._LEAST), count)
        except _ell._Lost:
            bits = bits * 3 // 2


_none = {}


def _squares(bodies):
    return [
        sum((b - a) ** 2 for a, b in zip(bodies[i].place, bodies[j].place, strict=True))
        for i, j in _PAIRS
    ]


def _length_of(bodies, i, j):
    return _length([b - a for a, b in zip(bodies[i].place, bodies[j].place, strict=True)])


def _settle(bodies, strength, time, near, bits, count):
    """One try with this many bits. It raises `_Lost` if more are needed."""
    with digits(_ell._enough(bits)):
        total = _fates.energy(bodies, strength)
        run = _Watched(bodies, strength, bits)
        ratio = (time / run.time).value * (1 << 64)
        horizon = Fraction(ratio // 1, 1 << 64)
        if not horizon > 0:
            raise ChemError(f"{time} is too short to count: below 2^-64 of {run.time}")
        close = (near / run.length).value
        while run.passed.value < horizon:
            run, hit = _advance(run, horizon, close, count)
            if hit is not None:
                pair, reached = hit
                return _answer("A", _HIT, run.clock(), time, run, pair=pair, distance=reached)
            if run.steps % 4 == 0 or run.passed.value >= horizon:
                leaver = run.loner()
                if leaver is not None:
                    speed = _sooner.leaves_sooner(run.now(), strength, leaver, total)
                    if speed is not None:
                        return _answer(
                            "B", _LEFT, run.clock(), time, run, leaver=leaver, speed=speed
                        )
        ends = _distances(run.now())
        return _answer("C", _TOGETHER, run.clock(), time, run, distances=tuple(ends))
