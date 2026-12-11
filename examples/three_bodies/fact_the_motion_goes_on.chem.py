"""The motion of three bodies goes on for as long as no two meet, and there is only one.

A part of `general_theorem.chem.py`. It takes the place of the one `sorry` of
`settled_by_proof.a_motion_goes_on_while_it_stays_apart` (a textbook fact about equations of
motion), and of `for_ever_after.a_motion_goes_on_from_each_state`, which is the same fact. It
is the theorem of Picard and Lindelof, for the one equation that we need, with every constant
written out. The prover has no functions of time and no limits, so the proof is cut in two. What
is about numbers is shown here. What is about functions of time is two `sorry` of the end, named
and put as small as they could be.

**The statement.** Take any three masses above 0, a strength of gravity G above 0, and a size d
above 0 at which two bodies hit. The numbers are in one fixed set of units, as in
`settled_by_proof`. Call g = G (m1 + m2 + m3), and V a bound on the relative speed of each pair
(`settled_by_proof.speeds_are_bounded_while_the_bodies_are_apart` gives it from the energy, the
masses, G, and d alone). Then there is a length of time h0, from d, g, and V alone, with this: if
a motion is there up to a time t, and every pair is at least d apart at t, then the motion goes on
to t + h0. There is only one motion from a start. So the motion reaches any time T, for as long as
no two bodies come within d.

**The proof, in parts.**

1. *Gravity, for pairs at least d / 2 apart.* The pull of one body on another is at most 4 / d^2
   (`a_pull_is_at_most_4_over_d_squared`). It changes by at most 16 / d^3 for each unit that the
   places move (`the_pull_changes_by_at_most_16_over_d_cubed_a_unit`). Each is for one pair, in
   three directions. The three pulls on a pair then give a bound on how fast their gap in
   velocity changes, A = 8 g / d^2 (`the_pulls_on_a_pair_are_at_most_A`), and how much that
   changes, L = 32 g / d^3 for each unit that each gap in place moves
   (`the_pulls_on_a_pair_change_by_at_most_L_a_unit`). The pairs 13 and 23 are the same with the
   names of the bodies changed. That is by reading, as are the names in the next part.
2. *A span that is short enough.* `the_span_h_is_short_enough` gives h from d, g, and V, and three
   facts of it. `picard_guesses_stay_apart_and_come_closer` is then the Picard steps, for any
   number of them. Every guess stays where all distances are at least d / 2, and the gap between
   one guess and the next is at most half of that between the two before it.
3. *The guesses settle.* `the_guesses_stay_close_to_each_other` gives a bound on how far apart two
   guesses are that depends on their number alone, and goes to 0. By
   `a_settling_sequence_has_a_limit` they tend to a motion.
4. *A span, and then another.* `spans_reach_any_time` puts spans one after another. Each has the
   same h, as h does not depend on the time.
5. *Only one.* `two_motions_from_one_start_are_one` is `for_ever_after.a_start_has_one_motion`,
   which is shown there (Gronwall, with `lasts`) and does not depend on the fact that is open
   there.

**What is left, in two `sorry`.** Both are textbook facts.

- `a_settling_sequence_has_a_limit`: numbers that settle have a limit. This is the completeness
  of the real numbers, and no more. It is the one general axiom about numbers.
- `a_picard_guess_is_a_motion_in_the_limit`: the facts about functions of time that the numbers
  of 2 to 4 speak of. What a Picard guess is, the bound |integral of f| <= h max |f|, that the
  limit of the guesses solves the equation, and that two motions that meet at one time are one.

**Joined by hand.** The prover reads no programs and no functions of time, so these are by
reading: that the unknowns of one theorem are the numbers of the next with the same name; that
`each` of `picard_guesses_stay_apart_and_come_closer` and of `spans_reach_any_time` is what the
docstring of that theorem derives; that the facts of 1 are used for each pair, as said above; that
V comes from `settled_by_proof.speeds_are_bounded_while_the_bodies_are_apart`; and that the
theorems of this file are what `settled_by_proof.a_motion_goes_on_while_it_stays_apart` and
`for_ever_after.a_motion_goes_on_from_each_state` say. No other file was changed. Those two still
carry their own `sorry`, until each is made to use `the_motion_goes_on_while_it_stays_apart`.

    uv run chemlean --sorries examples/three_bodies/fact_the_motion_goes_on.chem.py
"""

from chemlean import *

_SIZE = unknown("d", above=0)  # The size at which two bodies hit, in the units of the file.
_PULL = unknown("g", above=0)  # G (m1 + m2 + m3).
_FAST = unknown("V", above=0)  # At least the relative speed of each pair.


def _arrow(name):
    return [unknown(name + way) for way in "xyz"]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _size(arrow):
    return sqrt(sum(a**2 for a in arrow))


def _less(one, other):
    return [a - b for a, b in zip(one, other, strict=True)]


def _toward(way):
    """The arrow of the pull along `way`, with no masses: way / |way|^3. Its size is 1 / |way|^2."""
    size = _size(way)
    return [x / size**3 for x in way]


def _short_of(one, other, sizes):
    """Factors that make |a| |b| - a.b, which is |(|b| a - |a| b)|^2 over 2 |a| |b|."""
    a, b = sizes
    return [(1 / (2 * a * b), [b * x - a * y]) for x, y in zip(one, other, strict=True)]


def _adds_up(formula, *parts):
    """The formula is the sum of these products, and no factor of them is below zero.

    Each part is a tuple of factors. One in a list stands for its square, which never is. So the
    formula is not below zero either.
    """
    total = 0
    for factors in parts:
        whole = 1
        for factor in factors:
            if isinstance(factor, list):
                whole = whole * factor[0] ** 2
            else:
                show(factor >= 0)
                whole = whole * factor
        total = total + whole
    return show(formula == total)


def _no_longer_than(one, other):
    """u.v <= |u| |v|, from (u.v)^2 <= |u|^2 |v|^2, which is the identity of Lagrange."""
    (a, b, c), (x, y, z) = one, other
    cross = (a * y - b * x) ** 2 + (a * z - c * x) ** 2 + (b * z - c * y) ** 2
    square = show(_dot(one, one) * _dot(other, other) - _dot(one, other) ** 2 == cross)
    with given(_dot(one, one) * _dot(other, other) >= _dot(one, other) ** 2):
        return square and show(_dot(one, other) <= _size(one) * _size(other))


def _sum_is_at_most(arrows, weights):
    """|w1 u1 + w2 u2 + w3 u3| <= w1 |u1| + w2 |u2| + w3 |u3|, for weights above 0."""
    one, two, three = arrows
    dots = all(_no_longer_than(a, b) for a, b in ((one, two), (one, three), (two, three)))
    total = [sum(w * x for w, x in zip(weights, parts, strict=True)) for parts in zip(*arrows)]
    with given(
        _dot(one, two) <= _size(one) * _size(two),
        _dot(one, three) <= _size(one) * _size(three),
        _dot(two, three) <= _size(two) * _size(three),
    ):
        return dots and show(
            _size(total) <= sum(w * _size(u) for w, u in zip(weights, arrows, strict=True))
        )


# --- 1. Gravity, for pairs at least d / 2 apart. ---


@theorem
def a_pull_is_at_most_4_over_d_squared():
    """The pull of one body on another, with no masses, is at most 4 / d^2 if they are d / 2 apart.

    Its size is 1 / r^2 for the distance r, and r >= d / 2. Put as squares, in three directions.
    """
    way = _arrow("p")
    with given(_size(way) >= _SIZE / 2):
        return show(
            sum(x**2 for x in _toward(way)) <= 16 / _SIZE**4,
            using=[_size(way) ** 4 >= _SIZE**4 / 16],
        )


def _most_change(one, other):
    """How much a pull can change for each unit of length: (a + b) / (a^2 b^2) for lengths a, b."""
    a, b = _size(one), _size(other)
    return (a + b) / (a**2 * b**2)


def _pulls_differ(one, other):
    """Parts that make L^2 |one - other|^2 - |pull of one - pull of other|^2, L as above."""
    a, b = _size(one), _size(other)
    share = 2 * (a**2 + a * b + b**2) / (a**4 * b**4)
    return [(share, *some) for some in _short_of(one, other, (a, b))]


_RATE, _TOP, _BIG, _SMALL = unknown("L"), unknown("c"), unknown("|g|^2"), unknown("|q|^2")


@theorem
def a_bound_on_a_rate_gives_one_on_a_square():
    """If |q|^2 <= L^2 |g|^2 and 0 <= L <= c, then |q|^2 <= c^2 |g|^2."""
    with given(_RATE >= 0, _RATE <= _TOP, _BIG >= 0, _RATE**2 * _BIG >= _SMALL):
        return show(
            _SMALL <= _TOP**2 * _BIG,
            using=[
                _RATE * _RATE <= _RATE * _TOP,
                _RATE * _TOP <= _TOP * _TOP,
                _RATE**2 * _BIG <= _TOP**2 * _BIG,
            ],
        )


@theorem
def a_bound_on_a_square_gives_one_on_a_size():
    """If |q|^2 <= c^2 |g|^2 and c >= 0, then |q| <= c |g|, with |q|^2 and |g|^2 not below 0."""
    with given(_TOP >= 0, _BIG >= 0, _SMALL >= 0, _SMALL <= _TOP**2 * _BIG):
        return show(sqrt(_SMALL) <= _TOP * sqrt(_BIG))


@theorem
def the_pull_changes_by_at_most_16_over_d_cubed_a_unit():
    """|pull of p - pull of q| <= (16 / d^3) |p - q|, if p and q are both at least d / 2 long.

    First, L^2 |p - q|^2 - |pull of p - pull of q|^2 is a sum of squares times factors above 0, for
    L = (a + b) / (a^2 b^2) with a = |p| and b = |q|. In a line, with q = s p for s above 0, this
    is the change of 1 / r^2, which is (a + b) |a - b| / (a^2 b^2). Then L is at most 16 / d^3, as
    a and b are at least d / 2: L = 1 / (a b^2) + 1 / (a^2 b). The two lemmas above turn that
    into squares and then into sizes.
    """
    one, other = _arrow("p"), _arrow("q")
    a, b = _size(one), _size(other)
    with given(a >= _SIZE / 2, b >= _SIZE / 2):
        gap, pull = _less(one, other), _less(_toward(one), _toward(other))
        rate = _most_change(one, other)
        exactly = _adds_up(rate**2 * _dot(gap, gap) - _dot(pull, pull), *_pulls_differ(one, other))
        small = show(
            rate <= 16 / _SIZE**3,
            using=[a * b**2 >= _SIZE**3 / 8, a**2 * b >= _SIZE**3 / 8],
        )
        flat = [(_RATE, rate), (_TOP, 16 / _SIZE**3)]
        flat += [(_BIG, _dot(gap, gap)), (_SMALL, _dot(pull, pull))]
        squares = show(
            _dot(pull, pull) <= (16 / _SIZE**3) ** 2 * _dot(gap, gap),
            using=[
                show(rate >= 0),
                show(_dot(gap, gap) >= 0),
                a_bound_on_a_rate_gives_one_on_a_square.where(flat),
            ],
        )
        flat = [(_TOP, 16 / _SIZE**3), (_BIG, _dot(gap, gap)), (_SMALL, _dot(pull, pull))]
        return (
            exactly
            and small
            and squares
            and show(
                _size(pull) <= 16 / _SIZE**3 * _size(gap),
                using=[a_bound_on_a_square_gives_one_on_a_size.where(flat)],
            )
        )
