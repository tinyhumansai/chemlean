"""Three bodies, a time T, and a size d: every exact start ends in A, B, or C.

    settled_by(bodies, strength, time, near, budget=None)

Think of `near` as the size of the bodies: nearer than that, they hit each other. For an exact
start, exactly one of these is reported. It is the first that is found, going forward in time:

- **A**: two bodies, named, come within `near` * (1 + 1/100) of each other, before `time`.
- **B**: one body, named, leaves for good, until two of the other pair hit. That holds for ever.
- **C**: no two came within `near` until `time`, and at `time` each distance is between two
  reported numbers.

**C says nothing about what comes after `time`.** It does not say that the three stay together for
ever. Only B speaks of for ever.

**Why there is no "undecided".** The answers overlap. A distance that goes below `near` is within
`near` * 101/100, so that is A. One that stays above `near` all the time is C. Nothing is left that
a shorter step cannot tell apart, so no tie keeps the calculation waiting for ever. The program has
no limit of its own on steps or on bits. When the solver of `three_body_ellipsoid.chem.py` says
that its bounds are too wide, it starts over with half as many bits again, as `fate` does. The
bits and the steps change how long it takes, and never what is true. `budget` is a limit that the
caller may set. It is a number of steps, and when it is used up `ChemError` says so.

**The start** must be exact, as for `fate`. If two bodies are within `near` * 101/100 at time 0,
the answer is A at once. Nothing is special about a start with energy above 0, or one that
`the_tree.chem.py` settles by other means: A, B, or C at `time` is right for it too.

**What it does.** After each step of the solver it asks:

1. Was any pair nearer than `near` at some moment of the step, and not only at its ends? The
   solver can say no. See below.
2. If not, nothing is wrong, and the next step is taken.
3. If it cannot say no, is a pair within `near` * 101/100 at the end of the step, by the tight
   bounds of `now()`? That is A.
4. If not, the step was too long for what the bounds can tell. It is taken again at half the
   length, and so on. If the bounds at its end are wider than `near` / 200, or if half the length
   has been taken over 40 times in a row, more bits are needed, and it starts over with them.
   The limit on halves grows with the bits, as that of the solver does, so it blocks no answer.

Every 4 steps, and at the end, `leaves_sooner` of `tree_escapes_sooner.chem.py` is asked whether
one body leaves. It says yes at the same states as `least_speed` of `fate`, or earlier. A yes is B.

**How a distance is bounded during a step.** `_Run._one` takes a step of length h with Taylor
polynomials p of the three arrows between the bodies, for times from 0 to h. For each pair it
works out `least`, a number that |p|^2 does not fall below at any time of the step: the least of
the polynomial for |p|^2, found at 9 times, less the most that it can bend between them (`_range`),
less all that was cut or left out (`square_gap`). Then it bounds the error x - p of the true motion
x over the whole step by `reach`, and refuses the step unless, for every pair, `reach` allows an
error u of the arrow with |u| below |p| / 256. It needs that for its own bounds. Here it is used a
second time. If `_one` returned, then at every time of the step the true distance |x| is at least
|p| - |u|, which is above 255/256 of |p|, and so of the root of `least`.
`_no_nearer_than` gives that root, rounded down, times 255/256, as an exact fraction. The unit is
that of the pair: `pair.closer` bits shorter than the length of the run. The bound is exact for
every moment of the step. It is 1/256 below the truth at most, which fits in the margin of 1/100.
It rests on nothing but what `_one` checks. `_Watched` only keeps the arrows that `_one` used.

Then, for each pair, the bound is compared with `near`. If it is not below, the pair was nowhere
within `near` in the step. If it is, the pair may have been, and the end of the step is looked at
(3 above). For a short step this settles every case, as the bound at the end is much tighter than
1/256: a distance at least 256/255 of `near` passes the first, and one within 101/100 of it at the
end passes the second. That is why the margin is above 256/255.

**What is on `sorry`, and what is joined by hand.** The facts of textbooks are on `sorry` below:
that a motion goes on until two bodies meet, and the gravity of `for_ever_after`. That `_one` keeps
the true motion inside its bounds is shown in `for_ever_step.chem.py`, for the formulas of the
program. That the program computes those formulas was checked by reading. The same holds for
`leaves_sooner` and `tree_escapes_sooner.the_sooner_tests_last`. What is joined by hand here: that
`_Watched` keeps the arrows of the step that `_one` went on with, that `_saved` goes back to the
state before a step, and that `pair.closer` is the unit that is said. All three were checked by
reading: a step puts new lists in place of the old ones, and changes none of them in place.

**What it leaves out.** The time is rounded down by less than 2^-64 of itself, to a number that the
steps can reach, and the answer says to which time it speaks, in `time`. A reaches the end of a
step, and so is a little later than the first time at which two bodies are within the margin. B
gives the speed `w` that the leaver keeps, but not the size of the pair that `leaves_sooner` used
inside.
Two bodies in one place are refused, as in `fate`. Starts of masses that are not exact are refused.

**Measured** on 2026-12-11, with `settled_map.py`: the 64 starts of each family of `map_tree.py` on
a grid of 8, with d = 1/100 m and T = 100 s, on 8 processes, and at most 120 s for one start (the
programs loaded without their theorems). The whole run took 333 s.

| Family | A | B | C | Over 120 s | Longest that ended | Most steps | Most bits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| plane | 34 | 25 | 5 | 0 | 6.7 s | 1,153 | 160 |
| triangle | 26 | 17 | 21 | 0 | 18.5 s | 3,209 | 160 |
| mirror | 1 | 6 | 46 | 11 | under 120 s | 7,254 | 316 |
| far | 13 | 17 | 34 | 0 | 13.5 s | 2,335 | 160 |

The 11 were stopped and not refused: an answer would come, but they need ever more bits. All 11 end
at "stay together" in `the_tree.chem.py`, which is shown for ever and needs no run. So of the 256
starts each is settled by one or the other. The rows are in `data/settled_by.csv`.

**A check that proves nothing.** A float integrator, with steps of 0.002 of the time to meet, was
run on the 119 starts of the other three families that were answered C, or A before 25 s. It agreed
on all the C starts. It missed 10 of the A starts, and found them as well once its steps were 4 to
20 times shorter: its own error is above the margin of 1/100 there. So no answer was contradicted.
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
_ell = SimpleNamespace(
    **check_once(Path(__file__).resolve().parent / "three_body_ellipsoid.chem.py").names
)

_PAIRS = ((0, 1), (0, 2), (1, 2))
_FIRST_BITS = 160  # As `fate` starts.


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
    square = sum(x**2 for x in parts)
    if square.least < 0:
        raise _ell._Lost("two bodies are too close to tell apart")
    return sqrt(square)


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
    if horizon is None:  # No limit on the time.
        return None
    log = run._guess() if run.next is None else run.next
    top, down = _ell._as_step(log)
    left = horizon - run.passed
    if Fraction(top, 1 << down) <= left:
        return None
    return left.numerator, left.denominator.bit_length() - 1


def _halved(size):
    top, down = size
    return top, down + 1


def _advance(run, horizon, close, near, count):
    """Take one step, as long as it takes to be sure. It gives the run, and a hit or `None`.

    `close` is `near` in the length of the run. A hit is the pair and its bounds at the end.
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
            clear = [x >= close for x in _no_nearer_than(run)]
            if all(clear):
                if shortened:
                    run.next = _ell._log(run.h[0]) - 256 * run.h[1]
                return run, None
            ends = _distances(run.now())
            margin = near.value * 101 / 100
            for k, (reached, ok) in enumerate(zip(ends, clear, strict=True)):
                if not ok and reached.most <= margin:
                    return run, (_PAIRS[k], reached)
            for k, ok in enumerate(clear):
                if not ok and not (ends[k].most - ends[k].least) * 200 <= near.value:
                    raise _ell._Lost("the bounds on a distance are too wide for the margin")
            size, shortened = _halved(run.h), shortened + 1
            run = _saved(start)
        if shortened > 40 + run.bits // 16:  # It grows with the bits, so some number is enough.
            raise _ell._Lost("even a very short step cannot tell a distance from the margin")


def _answer(letter, meaning, time, asked, run=None, **parts):
    fields = {"pair": None, "leaver": None, "speed": None, "distance": None, "distances": None}
    return thing(
        "settled",
        answer=letter,
        meaning=meaning,
        time=time,
        asked=asked,
        steps=0 if run is None else run.steps,
        bits=0 if run is None else run.bits,
        **{**fields, **parts},
    )


_HIT = "two bodies come within d * (1 + 1/100) of each other"
_LEFT = "one body leaves for good, until two of the other pair hit"
_TOGETHER = "no two came within d until this time, and nothing is said of what comes after it"


def settled_by(bodies, strength, time, near, budget=None):
    """Answer A, B, or C for an exact start, as the top of this file says.

    The answer has `answer`, `meaning`, `time` (the time that it speaks of, which is `asked`
    rounded down by less than 2^-64 of itself), `steps`, and `bits`. For A it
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
            reached = _length_of(bodies, i, j)
            return _answer("A", _HIT, 0 * time, time, pair=(i, j), distance=reached)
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


def _squares(bodies):
    return [
        sum((b - a) ** 2 for a, b in zip(bodies[i].place, bodies[j].place, strict=True))
        for i, j in _PAIRS
    ]


def _length_of(bodies, i, j):
    return _length([b - a for a, b in zip(bodies[i].place, bodies[j].place, strict=True)])


def _horizon(run, time):
    """`time` in the unit of the run, rounded down by less than 2^-64 of itself.

    What is left is a number that steps can reach.
    """
    ratio = (time / run.time).value
    grid = 1 << (64 + max(0, ratio.denominator.bit_length() - ratio.numerator.bit_length() + 1))
    return Fraction(ratio * grid // 1, grid)


def _walk(run, horizon, close, near, count, sample):
    """Take steps until a hit, an answer, or `horizon`, or for ever if that is `None`.

    `_advance` takes each step and reports a hit. After every 4th step, and at `horizon`,
    `sample(run)` is asked, and what it returns ends the walk if it is not `None`. It may ask for
    more bits, by `_Lost`, as a step may. It cannot change a step, a moment of asking, or what is
    called a hit. It gives `(run, hit, answer)`, where one of the last two is `None`. If both are,
    the walk got to `horizon`.

    `what_happens_to` of `any_start.chem.py` walks with this too. So what `settled_by_proof` says
    of the steps, the hits, and the moments of asking is said of both.
    """
    while horizon is None or run.passed < horizon:
        run, hit = _advance(run, horizon, close, near, count)
        if hit is not None:
            return run, hit, None
        if run.steps % 4 == 0 or run.passed == horizon:
            answer = sample(run)
            if answer is not None:
                return run, None, answer
    return run, None, None


def _settle(bodies, strength, time, near, bits, count):
    """One try with this many bits. It raises `_Lost` if more are needed."""
    with _ell._keep(bits):
        total = _fates.energy(bodies, strength)
        run = _Watched(bodies, strength, bits)
        horizon = _horizon(run, time)
        close = (near / run.length).value

        def ask(run):
            leaver = run.loner()
            if leaver is None:
                return None
            speed = _sooner.leaves_sooner(run.now(), strength, leaver, total)
            if speed is None:
                return None
            return _answer("B", _LEFT, run.clock(), time, run, leaver=leaver, speed=speed)

        run, hit, answer = _walk(run, horizon, close, near, count, ask)
        if hit is not None:
            return _answer("A", _HIT, run.clock(), time, run, pair=hit[0], distance=hit[1])
        if answer is not None:
            return answer
        ends = _distances(run.now())
        return _answer("C", _TOGETHER, run.clock(), time, run, distances=tuple(ends))


# --- What was checked. ---

_m, _s, _speed = quantity("1 m"), quantity("1 s"), quantity("1 m/s")
_G = _ell._G
_body = _ell._start
_falling = _ell._falling
_calm = (
    (1, "-1/2", 0, 0, "-7/10"),
    (1, "1/2", 0, 0, "7/10"),
    ("1/1000", 10, 0, 0, "4/9"),
)
_fast = ((1, 0, 0, 0, 0), (1, 1, 0, 0, 3), (1, 0, 1, -3, 0))


def _ask(rows, seconds, metres, budget=None):
    """`settled_by` for rows of mass, place, and velocity, a time, and a size, as exact numbers."""
    return settled_by(_body(*rows), _G, exact(seconds) * _s, exact(metres) * _m, budget=budget)


def _refused(ask):
    """The message of the `ChemError` that `ask()` raises, or `None` if it does not."""
    try:
        ask()
    except ChemError as problem:
        return str(problem)
    return None


@theorem
def a_hit_is_found_before_the_time_is_up():
    """Two at rest, 1 m apart, G m = 1 each, meet at about 0.785 s. A third is 50 m off.

    The size is 1/10 m. They are within 101/1000 m of each other soon after they have fallen 9/10
    of the way, so the answer is A, for the first two, before the 1 s that was asked.
    """
    got = _ask(_falling, 1, "1/10")
    return (
        got.answer == "A"
        and got.pair == (0, 1)
        and got.distance.most <= exact("101/1000")
        and got.time < exact(1) * _s
        and got.leaver is None
    )


@theorem
def a_pass_between_two_sample_times_is_not_missed():
    """Two that pass each other at 2.516e-7 m, in about 0.785 s, as the run sees it from its steps.

    The closest approach falls inside one very short step. At the time of the run's own steps the
    pair is never that near, yet the answer is A for 1/4000000 m, whose margin 1.01 reaches it, and
    C for 1/4100000 m, whose margin does not. So it looks at every moment of a step, and not only
    at its ends. In the second case, every distance is above the size at the end too.
    """
    rows = ((1, 0, 0, 0, 0), (1, 1, 0, 0, "1/1000"), (1, 50, 0, 0, 0))
    hit = _ask(rows, 1, "1/4000000")
    clear = _ask(rows, 1, "1/4100000")
    return (
        hit.answer == "A"
        and hit.pair == (0, 1)
        and hit.time < exact("0.7855") * _s
        and clear.answer == "C"
        and all(x.least > exact("1/4100000") for x in clear.distances)
    )


@theorem
def a_pass_that_stays_just_above_the_size_is_a_hit_by_the_margin():
    """The two of the last theorem come to 2.4998e-7 m, as bisecting on the size shows.

    For the size 2.495e-7 m they stay above it by 1/500. The bound that holds for the whole step is
    255/256 of the true distance, so it cannot say that the pair stayed above the size. The ends
    of the steps are tight, and one is within the margin 1/100. So the answer is A, and it is
    reached with the margin, which is what the margin is for. For 2.48e-7 m, 1/125 above, the bound
    does say no for every step, and the answer is C.
    """
    rows = ((1, 0, 0, 0, 0), (1, 1, 0, 0, "1/1000"), (1, 50, 0, 0, 0))
    just = _ask(rows, 1, "2495/10000000000")
    over = _ask(rows, 1, "248/1000000000")
    return (
        just.answer == "A"
        and just.pair == (0, 1)
        and exact("2.495e-7") < just.distance.most <= exact("2.52e-7")
        and over.answer == "C"
    )


@theorem
def a_very_short_pass_is_judged_right():
    """Two of almost no mass pass on a straight line, at 1.2 times the size, or at half of it.

    The size is 1e-21 m and the speed 1 m/s, so they are near for 1e-21 s of the 2 s. With masses
    of 1e-60 kg there is no pull to speak of, so the true answers are known: C, and then A. The 2 s
    are far below 2^-64 of the time that such a pull would take, and are answered all the same.
    """
    light, size = exact("1e-60"), exact("1e-21")

    def ask(aside):
        rows = ((light, 0, 0, 0, 0), (light, -1, aside * size, 1, 0), (light, 0, 50, 0, 0))
        return _ask(rows, 2, size)

    clear, hit = ask(exact("6/5")), ask(exact("1/2"))
    return clear.answer == "C" and hit.answer == "A" and hit.pair == (0, 1)


@theorem
def a_body_that_leaves_for_good_is_named():
    """A light body comes in at 1 m/s, passes a heavier pair and leaves, as in `_visitor`.

    The answer is B, for body 2, with a speed above 1.1 m/s, in about 3.9 s, long before 30 s.
    """
    got = _ask(_ell._visitor, 30, "1/100")
    return (
        got.answer == "B"
        and got.leaver == 2
        and got.speed > exact("1.1") * _speed
        and got.time < exact(5) * _s
    )


@theorem
def a_calm_orbit_is_c_and_says_only_that():
    """A pair that almost circles, 1 m wide, and a body of 1/1000 of their mass 10 m off.

    For 5 s and the size 1/100 m, no two come near, and the answer is C. It has the bounds on each
    distance at 5 s, and it does not say that this goes on.
    """
    got = _ask(_calm, 5, "1/100")
    first, second, third = got.distances
    return (
        got.answer == "C"
        and exact("4.99") * _s < got.time <= exact(5) * _s
        and exact("0.99") < first.least
        and first.most < 1
        and second.least > 10
        and third.most < 11
        and "nothing is said" in got.meaning
    )


@theorem
def the_same_orbit_is_a_hit_for_a_larger_size():
    """The pair of `_calm` is 0.9912 m apart at its least. A size of 0.99 m has the margin 0.9999 m.

    Its distance is at 1 m at the start, and a little under at 0.899 s, so this is A, and was
    found with tight bounds at the end of a step, not with the 1/256.
    """
    got = _ask(_calm, 50, "99/100")
    return got.answer == "A" and got.pair == (0, 1) and got.distance.most <= exact("0.9999")


@theorem
def a_start_with_energy_above_zero_needs_no_case_of_its_own():
    """The energy is above 0, the three part, and none comes near. C is right at 2000 s, as at 5 s.

    Nothing here asks about the energy. The answer is the same as for any other start.
    """
    rows = _fast
    first, last = _ask(rows, 5, "1/100"), _ask(rows, 2000, "1/100")
    return (
        _fates.energy(_body(*rows), _G).least > 0
        and first.answer == last.answer == "C"
        and all(x.least > 10 for x in first.distances)
    )


@theorem
def a_start_that_is_already_within_the_margin_is_a_hit_at_time_0():
    """Two bodies 1 m apart. For the size 100/101 m the margin is 1 m, and that is enough.

    For the size 98/100 m it is not, and for 1/10 s the answer is C, up to the time asked.
    """
    near = _ask(_falling, 1, "100/101")
    far = _ask(_falling, "1/10", "98/100")
    return (
        near.answer == "A"
        and near.time == 0 * _s
        and near.pair == (0, 1)
        and far.answer == "C"
        and exact("0.0999") * _s < far.time <= exact("0.1") * _s
    )


@theorem
def a_try_with_too_few_bits_starts_over_with_more():
    """Two that fall onto each other, with a size of 1/10^9 m, are lost with 64 bits.

    `_settle` raises `_Lost` then, as `fate` does for this start. `settled_by` begins at 160 bits
    and gives an answer. If it is lost, it takes half as many bits again, and begins at time 0.
    """
    count = lambda: None  # noqa: E731 (no budget here)
    try:
        _settle(_body(*_falling), _G, _s, exact("1/1000000000") * _m, 64, count)
    except _ell._Lost:
        lost = True
    else:
        lost = False
    got = _ask(_falling, 1, "1/1000000000")
    return lost and got.answer == "A" and got.pair == (0, 1)


@theorem
def a_budget_ends_with_a_message_that_says_why():
    """It is a whole number of steps, counting every try. A start that needs more is not guessed."""
    said = _refused(lambda: _ask(_calm, 5, "1/100", budget=3))
    zero = _refused(lambda: _ask(_calm, 5, "1/100", budget=0))
    return (
        said is not None
        and "budget of 3 steps ran out" in said
        and "larger budget" in said
        and zero is not None
        and "whole number of steps" in zero
    )


@theorem
def what_cannot_be_answered_is_refused_with_what_to_change():
    """A size or a time with an error, with the wrong unit, or not above 0."""
    start = _body(*_calm)
    inexact = Quantity.bounded(Fraction(1, 100), _m.dimension, Fraction(1, 1000))
    answers = [
        _refused(lambda: settled_by(start, _G, 5 * _s, inexact)),
        _refused(lambda: settled_by(start, _G, 5 * _s, exact("1/100") * _s)),
        _refused(lambda: settled_by(start, _G, 5 * _m, exact("1/100") * _m)),
        _refused(lambda: settled_by(start, _G, 0 * _s, exact("1/100") * _m)),
        _refused(lambda: settled_by(start, _G, 5 * _s, 0 * _m)),
    ]
    return (
        all(a is not None for a in answers)
        and "must be exact" in answers[0]
        and "not 0.01 s" in answers[1]
        and "number of s" in answers[2]
        and "above 0" in answers[3]
        and "above 0" in answers[4]
    )


@theorem
def the_bound_is_below_the_distance_at_the_end_of_every_step():
    """Over 190 steps, in which two bodies pass at 2.5e-7 m, the bound is below each end distance.

    The bound is for the whole step, so it is below the distance at its end. It is also near it:
    in the best step it is above 99/100 of it. That checks the units, which are the root of
    `least`, the length of the pair, and `closer`: with one wrong by a power of 2, one fails.
    """
    rows = ((1, 0, 0, 0, 0), (1, 1, 0, 0, "1/1000"), (1, 50, 0, 0, 0))
    best = Fraction(0)
    with digits(60):
        run = _Watched(_body(*rows), _G, 160)
        for _ in range(190):
            run.step()
            ends = [sum(x * x for x in arrow) for arrow in _ell._three(run.places)]
            for low, end in zip(_no_nearer_than(run), ends, strict=True):
                square = Fraction(end, 1 << 2 * run.bits)
                if not low * low < square:
                    return False
                best = max(best, low * low / square)
    return best > Fraction(99, 100) ** 2


# What is on `sorry`, and why. Each says what it is.


@theorem
def the_true_distance_is_at_least_255_256_of_the_root_of_least():
    """For a step that `_one` did not refuse: |x| >= |p| - |u|, |u| <= |p| / 256, |p|^2 >= least.

    So 256 |x| >= 255 |p|, and |p| is at least the root of `least`, which `_no_nearer_than` rounds
    down. The two lines of it are `for_ever_step.no_place_on_the_way_is_much_nearer` and
    `for_ever_step.the_test_is_about_every_pair`, from which this takes its facts.
    """
    x, p, u = unknown("|x|", above=0), unknown("|p|", above=0), unknown("|u|")
    with given(u >= 0, x + u >= p, 256 * u < p):
        return show(256 * x > 255 * p)


@theorem
def the_motion_goes_on_until_two_bodies_meet():
    """Textbook fact: the equations of three bodies have one solution for as long as none meet.

    `_one` and every other step here take it that a motion with the start that was given exists,
    and that the bounds speak of it. So A, B, and C all rest on it.
    """
    return sorry(
        "textbook fact: the equations of motion of point bodies under gravity have a unique "
        "solution, as long as no two are in one place (Picard and Lindelof, with the pull "
        "smooth away from the diagonal)"
    )


@theorem
def b_is_for_ever_as_the_test_says():
    """`tree_escapes_sooner.the_sooner_tests_last` shows it, with the facts of `for_ever_after`.

    This program asks the test, and does not add to it. The speed that it gives is `w`, and the size
    A of the pair that the test used is not given back: only that there is one.
    """
    return sorry(
        "`tree_escapes_sooner.the_sooner_tests_last` holds for every case, with the facts of "
        "`for_ever_after` (textbook: Newton's law of gravity, and a bound of the pull on the "
        "leaver). It is joined here by hand: that `leaves_sooner` is called with bounds that hold "
        "the true state, which `follow` shows in `for_ever_step`"
    )


# Prints:
#
#     two that fall onto each other: A at 0.7759404089 s, after 12 steps
#       two bodies come within d * (1 + 1/100) of each other
#       bodies (0, 1), at most 0.0912956 m apart
#     a pass at 2.5e-7 m, with size 1/4100000 m: C at 1 s, after 186 steps
#       no two came within d until this time, and nothing is said of what comes after it
#       then the nearest pair is at least 0.626224 m apart
#     a visitor: B at 3.911142066 s, after 40 steps
#       one body leaves for good, until two of the other pair hit
#       body 2, which keeps a speed of at least 1.140069841 ± 4.4e-10 m s^-1
#     a calm orbit: C at 5 s, after 11 steps
#       no two came within d until this time, and nothing is said of what comes after it
#       then the nearest pair is at least 0.991242 m apart
@main
def settle_some_starts():
    far = ((1, 0, 0, 0, 0), (1, 1, 0, 0, "1/1000"), (1, 50, 0, 0, 0))
    for name, rows, seconds, metres in (
        ("two that fall onto each other", _falling, 1, "1/10"),
        ("a pass at 2.5e-7 m, with size 1/4100000 m", far, 1, "1/4100000"),
        ("a visitor", _ell._visitor, 30, "1/100"),
        ("a calm orbit", _calm, 5, "1/100"),
    ):
        got = _ask(rows, seconds, metres)
        print(f"{name}: {got.answer} at {got.time}, after {got.steps} steps")
        print(f"  {got.meaning}")
        if got.answer == "A":
            print(f"  bodies {got.pair}, at most {float(got.distance.most):.6g} m apart")
        if got.answer == "B":
            print(f"  body {got.leaver}, which keeps a speed of at least {got.speed}")
        if got.answer == "C":
            least = float(min(x.least for x in got.distances))
            print(f"  then the nearest pair is at least {least:.6g} m apart")
