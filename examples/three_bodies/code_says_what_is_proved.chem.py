"""Run the code of the tests on unknown numbers, and compare what it asks with what the proofs need.

A part of `general_theorem.chem.py`. Its proofs are about formulas. The tests of
`for_ever_parting.chem.py`, `tree_escapes_sooner.chem.py`, and the rest are Python. That the code
computes those formulas was joined by reading. Here it is shown, as far as it can be.

**How.** The code works on numbers with bounds. An unknown number (`every-case.md`) has none: it is
one point that nobody has chosen. So each test is run on a stand-in, `_Num`, that holds an unknown
and has `least` and `most`, both that unknown. The code asks things like `x.least > 0`. The stand-in
makes the formula `x > 0`, writes it down, and answers as we say, which is yes unless a rule below
says otherwise. Whatever the code does with the answers, it does as written: it is not changed, and
not copied. A yes at the end then comes with the list of the questions that were asked on the way.

Two things are then shown, with every one of those questions given:

1. Each hypothesis of the theorem that the test is for follows. The theorem has unknowns of its
   own (r, s, w, ...). Each is replaced by the formula that it stands for, from the bodies. That
   list is the only thing joined by reading, and it is written in `_means`.
2. The value that the test gives is the one in the theorem. This is `extras` below.

Some questions need an earlier answer to make sense (a division by what a question showed to be
above 0). So a run that ends in "could be zero" is run again with what it asked so far given.

**What this does not show.** Each point is a thing to trust, separately.

- The arithmetic on bounds. With real bounds the code asks about the worst ends, so a yes there
  says more than the same question about the true numbers. That is `units.py` and `balls.py`.
- A loop over a fixed list is run once for each entry: the earlier entries are made to say no (rule
  `reject`), and the entry is made to say yes. It needs a start for which that entry says yes, so
  the entries that are run are those that a start was found for. The others are in the report below.
- A branch that only an interval can take is not taken by a point. `_above` of
  `for_ever_parting.chem.py` has one, for a bound that is across 0.
- Nothing about how long a solver runs, or about what the steps of `settled_by.chem.py` do.
- **Only bodies on a line (one direction).** With three directions `all_part` on unknowns took over
  10 minutes and did not end, and with two it took 2 minutes 24 seconds, as the root of a sum of
  squares and the divisions by it make a formula too large for the prover. On a line it takes
  about 5 seconds. The line is a case of the code, and not a proof for two or three directions.
  Passing the root as an unknown of its own (r with r^2 = the sum, and r > 0) was not tried. It is
  what to try next, and then `leaves_a_loose_pair`, `leaves_sooner`, and `never_this_near`, which
  are **not covered here**: no check of them was made.
- The run takes the code of `for_ever_parting`, `tree_escapes_sooner`, and `three_body_fates`
  without their theorems (`_loaded`), and the one theorem of `for_ever_parting` that is joined.

**What is joined by hand,** by reading: that `_Num` stands for the numbers of the code in the one
way said above, that `_means` says what each unknown of a theorem is, and that a test is given the
energy where it asks for one (`any_start.chem.py` passes the energy of `three_body_fates.energy`,
which is
checked here as `energy_is_the_energy_seen_from_the_centre`).
"""

import inspect
import linecache
import sys
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

from chemlean import *
from chemlean import checker, library
from chemlean.prover import _alone, _put_into, _unknowns_in
from chemlean.units import OwnArithmetic

_HERE = Path(__file__).resolve().parent


def _loaded(parts):
    """Programs checked as far as a cut, so that only what is asked about is loaded.

    `parts` is a list of `(name, cut)`: the program, and the text where it is cut. The checked
    parts stand in for the programs while the later ones are checked, and are taken away after, so
    that no other program sees them. This is as `settled_map.py` does it. Checking a whole program
    checks every theorem of it, which takes minutes, and what is asked about is its code and one
    theorem.
    """
    lent, found = [], {}
    try:
        for name, cut in parts:
            path = (_HERE / f"{name}.chem.py").resolve()
            result = checker.check(path.read_text().split(cut)[0], str(path))
            if result.problems:
                raise ChemError(f"'{name}' has problems, so what its code does cannot be asked")
            if path not in library._checked:
                library._checked[path] = result
                lent.append(path)
            found[name] = SimpleNamespace(**result.names)
    finally:
        for path in lent:
            del library._checked[path]
    return found


_found = _loaded(
    [
        ("three_body_fates", "# --- What was checked. ---"),
        ("tree_escapes_sooner", "\n@theorem"),
        ("for_ever_parting", "# --- 2. One leaves a loose pair. ---"),
    ]
)
_parting, _sooner, _fates = (
    _found[n] for n in ("for_ever_parting", "tree_escapes_sooner", "three_body_fates")
)

# --- The stand-in. ---


class _Fact:
    """One question that the code asked, as the claim that was true on the path that was taken."""

    def __init__(self, claim, line, left, right):
        self.claim, self.line, self.left, self.right = claim, line.strip(), left, right


class _Trace:
    """What the code asked, and how it is answered.

    `reject` is `{text: (times, answer, drops)}`: the first `times` questions at a line with that
    text are answered `answer`, which makes the code skip that entry of a loop. What the code asked
    earlier in such an entry is not kept, if it is at a line with one of the `drops` texts.
    `force` is `{text: {n: answer}}`: the n-th question at that line is answered so.
    """

    def __init__(self, reject=None, force=None):
        self.reject, self.force = reject or {}, force or {}
        self.facts, self.calls = [], {}

    def reset(self):
        """Forget what was asked, to run the code again."""
        self.facts, self.calls = [], {}

    def ask(self, claim, left, right, usual, depth):
        """Answer one question, and write it down."""
        frame = sys._getframe(depth)
        line = linecache.getline(frame.f_code.co_filename, frame.f_lineno)
        key = next((text for text in (*self.reject, *self.force) if text in line), None)
        count = self.calls.get(key, 0)
        if key is not None:
            self.calls[key] = count + 1
        if key in self.reject and count < self.reject[key][0]:
            return self.reject[key][1]
        answer = self.force.get(key, {}).get(count, usual)
        coming = any(
            self.calls.get(text, 0) < times and any(drop in line for drop in drops)
            for text, (times, _, drops) in self.reject.items()
        )
        if not coming:
            self.facts.append(_Fact(claim if answer else claim.opposite(), line, left, right))
        return answer

    def at(self, text, side):
        """The last number compared on that side of a question at a line with `text`."""
        found = [fact for fact in self.facts if text in fact.line]
        return getattr(found[-1], side)


def _formula(x):
    return x.u if isinstance(x, (_Num, _End)) else x


class _Num(OwnArithmetic):
    """An unknown number, which the code can ask about the way it asks about a bound."""

    __slots__ = ("trace", "u")

    def __init__(self, u, trace):
        self.u, self.trace = u, trace

    def as_quantity(self):
        """There is no one number to give."""
        return None

    def square_root(self):
        """The root, as an unknown."""
        return _Num(self.u.square_root(), self.trace)

    def _same(self, u):
        return _Num(u, self.trace)

    def __add__(self, other):
        return self._same(self.u + _formula(other))

    __radd__ = __add__

    def __sub__(self, other):
        return self._same(self.u - _formula(other))

    def __rsub__(self, other):
        return self._same(_formula(other) - self.u)

    def __mul__(self, other):
        return self._same(self.u * _formula(other))

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self._same(self.u / _formula(other))

    def __rtruediv__(self, other):
        return self._same(_formula(other) / self.u)

    def __pow__(self, power):
        return self._same(self.u**power)

    def __neg__(self):
        return self._same(-self.u)

    def __abs__(self):
        return self._same(abs(self.u))

    @property
    def dimension(self):
        """The unit, as the code asks for it."""
        return self.u.dimension

    @property
    def least(self):
        """The lowest end, which for a point is the point."""
        return _End(self.u, self.trace)

    @property
    def most(self):
        """The highest end, which for a point is the point."""
        return _End(self.u, self.trace)

    @property
    def value(self):
        """The middle, which for a point is the point."""
        return self

    # `==`, `!=`, and truth are asked of whole numbers in some places. The usual answer is the one
    # that goes on with the test: not zero, and not different.
    def __bool__(self):
        return self.trace.ask(self.u != 0, self, 0, False, 2)

    def __eq__(self, other):
        return self.trace.ask(self.u == _formula(other), self, other, False, 2)

    def __ne__(self, other):
        return self.trace.ask(self.u != _formula(other), self, other, False, 2)

    __hash__ = object.__hash__


class _End:
    """One end of a bound, which the code compares with another."""

    def __init__(self, u, trace):
        self.u, self.trace = u, trace

    def _ask(self, claim, other):
        return self.trace.ask(claim, self.u, _formula(other), True, 3)

    def __gt__(self, other):
        return self._ask(self.u > _formula(other), other)

    def __ge__(self, other):
        return self._ask(self.u >= _formula(other), other)

    def __lt__(self, other):
        return self._ask(self.u < _formula(other), other)

    def __le__(self, other):
        return self._ask(self.u <= _formula(other), other)


# --- Asking the code, and comparing. ---

_WORDS = ("could be zero", "below zero", "may divide")


def _by_path(name, doc, build, call, means, shown, extras=None, left=(), refused=None):
    """A theorem that the code of a test, run on unknowns, asks what the theorem needs.

    `build()` makes the case: `.trace`, `.atoms` (a start for which the test says yes, which shows
    that the answers can all be yes together), and `.base` (what is true of every start). `call`
    runs the test. `means` says what each unknown of the theorems `shown` is, from the case and the
    answer. `extras` are claims of our own about the answer. `left` is the text of each hypothesis
    that is not about the code, which is not asked. With `refused`, a claim has to fail, and the
    text of the refusal has to contain one of those words.
    """

    def claim():
        case = build()
        trace, facts = case.trace, []

        def under(items, k, then):
            """Everything of `items` given, one at a time, as each may divide by the ones before."""
            if k < len(items):
                with given(items[k], example=case.atoms):
                    return under(items, k + 1, then)
            return then()

        def ask():
            trace.reset()
            try:
                return True, call(case), [fact.claim for fact in trace.facts]
            except ChemError as error:
                if len(trace.facts) <= len(facts) or not any(w in str(error) for w in _WORDS):
                    raise
                return False, None, [fact.claim for fact in trace.facts]

        with given(*case.base, example=case.atoms):
            while True:
                done, answer, asked = under(facts, 0, ask)
                if done:
                    break
                facts[:] = asked

            def compare():
                by, texts = {}, {}
                for theorem_ in shown:
                    for one in (*theorem_.given, *theorem_.start):
                        for unknown_ in _unknowns_in([one.of]):
                            texts[unknown_.text] = unknown_
                for key, value in means(case, answer).items():
                    name_ = texts[key] if isinstance(key, str) else _alone(key)
                    by[name_.number] = value.u if isinstance(value, _Num) else value
                wanted, skipped, bounds = [], [], {}
                for theorem_ in shown:
                    for one in (*theorem_.given, *theorem_.start):
                        names = _unknowns_in([one.of])
                        if names and all(n.number in by for n in names):
                            wanted.append(one)
                            bounds.update({n.number: n for n in names if n.above is not None})
                        elif names:
                            skipped.append(str(one))
                if sorted(skipped) != sorted(left):
                    raise ChemError(f"'{name}' leaves out {skipped}, and not {list(left)}")
                for number, one in bounds.items():
                    if one.above != 0:
                        raise ChemError(f"{one.text} has to be above {one.above}, not 0")
                    show(by[number] > 0)
                # A control is refused at the first claim that fails, so the last come first.
                for one in wanted[::-1] if refused else wanted:
                    show(_put_into(one, by))
                for one in extras(case, answer, by) if extras else ():
                    show(one)
                return True

            if refused is None:
                return under(asked, 0, compare)
            try:
                under(asked, 0, compare)
            except ChemError as error:
                return any(word in str(error) for word in refused)
            return False

    claim.__name__, claim.__doc__ = name, doc
    return theorem(claim)


def _case(trace, base=()):
    """A case: its trace, what is known to hold, and the numbers of one start."""
    return SimpleNamespace(trace=trace, atoms=[], base=list(base))


def _atom(case, name, unit, value, above=None):
    """An unknown for the code, with its value in the start where all the answers are yes."""
    one = unknown(name, unit, above=above)
    case.atoms.append(one == quantity(f"{value} {unit}"))
    return _Num(one, case.trace)


def _bodies(case, rows):
    """Three bodies of unknown mass, place, and speed, with those of the start."""
    found = []
    for i, (mass, place, pace) in enumerate(rows, start=1):
        found.append(
            SimpleNamespace(
                mass=_atom(case, f"m{i}", "kg", mass, above=0),
                place=[_atom(case, f"x{i}{w}", "m", x) for w, x in zip("xyz", place, strict=False)],
                velocity=[
                    _atom(case, f"v{i}{w}", "m/s", v) for w, v in zip("xyz", pace, strict=False)
                ],
            )
        )
    for one, other in ((0, 1), (0, 2), (1, 2)):
        apart = [a - b for a, b in zip(found[one].place, found[other].place, strict=True)]
        case.base.append(sqrt(sum(x * x for x in apart)).u > 0)
    return found


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


_PAIRS = ((0, 1), (0, 2), (1, 2))
_UNIT = "m^3 kg^-1 s^-2"

# --- 1. all_part. ---

_FLYING = (
    (1, (0,), (-3,)),
    (1, (10,), (4,)),
    (1, (25,), (9,)),
)


def _flying():
    case = _case(_Trace())
    case.bodies = _bodies(case, _FLYING)
    case.strength = _atom(case, "G", _UNIT, 1, above=0)
    return case


def _means_all_part(case, slow):
    """r is a distance, s how fast it grows, w what the test returns, and the pulls are G m."""
    found = {}
    for k, (i, j) in enumerate(_PAIRS):
        one, other, third = case.bodies[i], case.bodies[j], case.bodies[3 - i - j]
        apart = [b - a for a, b in zip(one.place, other.place, strict=True)]
        pace = [b - a for a, b in zip(one.velocity, other.velocity, strict=True)]
        size = sqrt(_dot(apart, apart))
        found |= {
            f"r{k + 1}": size,
            f"r{k + 1} at the start": size,
            f"s{k + 1}": _dot(apart, pace) / size,
            f"w{k + 1}": slow[k],
            f"G (m + m') of {k + 1}": case.strength * (one.mass + other.mass),
            f"G m'' of {k + 1}": case.strength * third.mass,
        }
    return found


_grows = _parting.distances_that_outrun_gravity_grow_for_ever.shown[0]

all_part_asks_what_the_proof_needs = _by_path(
    "all_part_asks_what_the_proof_needs",
    """If `all_part` says yes, the start has what the growth theorem needs.

    That is `distances_that_outrun_gravity_grow_for_ever`. Run on three bodies of any mass,
    any place, and any speed (so G too). The questions that it
    asked are given, and then every hypothesis of the theorem is shown for the formulas that r, s,
    and w stand for. The values of the three w are those that it returns.
    """,
    _flying,
    lambda case: _parting.all_part(case.bodies, case.strength),
    _means_all_part,
    [_grows],
)


# --- The control: a copy of the test with its loss halved is refused. ---


def _with_half_the_loss():
    """`all_part` with `lost` halved, so that it says yes to what the theorem does not allow."""
    text = inspect.getsource(_parting.all_part)
    wrong = text.replace("lost = strength * (", "lost = strength / 2 * (")
    if wrong == text:
        raise ChemError("the line `lost = strength * (` of `all_part` is not there to change")
    space = dict(_parting.all_part.__globals__)
    exec(wrong, space)
    return space["all_part"]


_halved = _with_half_the_loss()

a_test_with_half_the_loss_is_refused = _by_path(
    "a_test_with_half_the_loss_is_refused",
    """The same check, for a copy of `all_part` that counts only half of the pull: it is refused.

    It says yes to starts where the speeds do not outrun the pull, so what the theorem needs does
    not follow from its questions. This is the control: without it, a check that cannot fail
    would look the same as one that passes.
    """,
    _flying,
    lambda case: _halved(case.bodies, case.strength),
    _means_all_part,
    [_grows],
    refused=("does not hold in every case", "cannot show"),
)


@theorem
def a_test_with_half_the_loss_says_yes_where_the_theorem_does_not_hold():
    """A check on numbers, and not a proof: the copy with half the loss is wrong at a start.

    Three bodies of 30 kg on a line, at 0, 10, and 25 m, at -3, 4, and 9 m/s, with G = 1. The real
    `all_part` says no. The copy says yes, and gives w = s / 2 for each pair. With those w, the
    quantity of the growth theorem, s - G (m + m') / (w r) - the other two pulls, is below w for
    some pair, so the theorem has not got what it needs. That is what the control above is for, and
    this is the same fact on one start. The sum is done with exact fractions, apart from the code.
    """
    spots, speeds, mass = (0, 10, 25), (-3, 4, 9), 30
    bodies = [
        SimpleNamespace(
            mass=quantity(f"{mass} kg"), place=[quantity(f"{x} m")], velocity=[quantity(f"{v} m/s")]
        )
        for x, v in zip(spots, speeds, strict=True)
    ]
    strength = quantity("1 m^3 kg^-1 s^-2")
    real, fake = _parting.all_part(bodies, strength), _halved(bodies, strength)
    if real is not None or fake is None:
        return False
    rates = {}
    for k, (i, j) in enumerate(_PAIRS):
        apart = abs(spots[j] - spots[i])
        rates[k] = (
            Fraction(apart),
            Fraction((spots[j] - spots[i]) * (speeds[j] - speeds[i]), apart),
        )
    low = False
    for k in range(3):
        r, s = rates[k]
        w = [rates[n][1] / 2 for n in range(3)]
        lost = Fraction(2 * mass) / (w[k] * r) + sum(
            Fraction(mass) / (w[n] * rates[n][0]) for n in range(3) if n != k
        )
        low = low or s - lost < w[k]
    return low


# --- 2. energy. ---


def _the_energy():
    case = _case(_Trace())
    case.bodies = _bodies(case, _FLYING)
    case.strength = _atom(case, "G", _UNIT, 1, above=0)
    return case


@theorem
def energy_is_the_energy_seen_from_the_centre():
    """`three_body_fates.energy` is the energy of motion about the centre, less the pulls.

    It is the sum of m (v - V)^2 / 2 over the bodies, V being the mean speed, less the sum of
    G m m' / r over the pairs, for any masses, places, and speeds. So the `total` that the tests
    are given is the E of the theorems.
    """
    case = _the_energy()
    bodies, strength = case.bodies, case.strength
    with given(*case.base, example=case.atoms):
        every = sum((b.mass for b in bodies), 0 * bodies[0].mass)
        centre = [
            sum(
                (b.mass * b.velocity[w] for b in bodies), 0 * bodies[0].mass * bodies[0].velocity[0]
            )
            / every
            for w in range(len(bodies[0].place))
        ]
        moving = sum(
            b.mass * sum((v - c) ** 2 for v, c in zip(b.velocity, centre, strict=True)) / 2
            for b in bodies
        )
        pulls = []
        for i, j in _PAIRS:
            apart = [a - b for a, b in zip(bodies[i].place, bodies[j].place, strict=True)]
            pulls.append(strength * bodies[i].mass * bodies[j].mass / sqrt(_dot(apart, apart)))
        pulls = sum(pulls[1:], pulls[0])
        return show(_fates.energy(bodies, strength).u == (moving - pulls).u)
