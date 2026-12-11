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

1. *Gravity, for pairs at least d / 2 apart,* in three directions, as squares. The pull of one
   body on another, with no masses, has size at most 4 / d^2
   (`a_pull_is_at_most_4_over_d_squared`), and it changes by at most 16 / d^3 for each unit that
   the place moves (`the_pull_changes_by_at_most_16_over_d_cubed_a_unit`). A sum of three vectors
   is no larger than the sum of the sizes (`a_sum_of_three_is_at_most_the_sum_of_sizes`). The
   three pulls on a pair add up to the gap in the accelerations of the two, which is then at most
   A = 8 g / d^2 (`the_pulls_on_a_pair_are_at_most_A`), and which changes by at most
   L = 32 g / d^3 for each unit that a gap in place moves, the same for all three pairs
   (`the_pulls_on_a_pair_change_by_at_most_L_a_unit`). The pairs 13 and 23 are the pair 12 with
   the names of the bodies changed.
2. *A span that is short enough.* `the_span_h_is_short_enough` gives three facts of h = 1 / D, and
   `the_formula_for_D_does_it` that D can be written from d, g, and V alone.
   `picard_guesses_stay_apart_and_come_closer` is then the Picard steps, for any number of them.
   Every guess stays where all distances are at least d / 2, and the gap between one guess and
   the next is at most half of that between the two before it (`repeats`).
3. *The guesses settle.* `the_guesses_stay_close_to_each_other` bounds how far apart two guesses
   are by a number that depends on their number alone and goes to 0. By
   `a_settling_sequence_has_a_limit` they tend to a motion.
4. *A span, and then another.* `spans_reach_any_time` puts spans one after another (`repeats`).
   Each has the same h, as h does not depend on the time. The speeds are bounded in each by
   `settled_by_proof.speeds_are_bounded_while_the_bodies_are_apart`.
5. *Only one.* `two_motions_from_one_start_are_one` is `for_ever_after.a_start_has_one_motion`,
   which is shown there (Gronwall, with `lasts`) and does not depend on the fact that is open
   there.

**What is left, in two `sorry`.** Both are textbook facts, and neither is research.

- `a_settling_sequence_has_a_limit`: numbers that settle have a limit. This is the completeness
  of the real numbers, and no more. It is the one general axiom about numbers.
- `a_picard_guess_is_a_motion_in_the_limit`: the facts about functions of time that the numbers
  of 2 to 4 speak of. What a Picard guess is, the bound |integral of f| <= h max |f|, the
  triangle inequality for the distance between paths, that the limit of the guesses solves the
  equation, and that two pieces of a motion that meet at one time make one.

**Joined by hand.** The prover reads no programs and no functions of time, so these are by
reading:

- The e1, e2, e3 of `the_three_pulls_on_a_pair_add_up_to_at_most_2_g_c` are the pulls, or the
  differences of pulls, of the two theorems before it. Also the L, c, |g|^2, and |q|^2 of
  `a_bound_on_a_rate_gives_one_on_a_square` in `the_pull_changes_by_...`. That a sum of squares
  times factors above 0 is not below 0 is left to the reader, as in `for_ever_after`.
- The D and h of `the_span_h_is_short_enough` are the number D of `the_formula_for_D_does_it`,
  and 1 / D. The L, A, V, and d of `picard_guesses_stay_apart_and_come_closer` are the same
  numbers as above.
- Every `each` of the `repeats` in 2 to 4 is the fact that its docstring derives from the
  pointwise bounds of 1, the integral bound, and the triangle inequality. **They are assumed.**
  Those rest on `a_picard_guess_is_a_motion_in_the_limit`.
- V comes from `settled_by_proof.speeds_are_bounded_while_the_bodies_are_apart`, for each pair,
  and the span of a motion is in the frame of the pair, so only relative places and speeds enter.
- The theorems here are what `settled_by_proof.a_motion_goes_on_while_it_stays_apart` and
  `for_ever_after.a_motion_goes_on_from_each_state` say. No other file was changed, so those two
  still carry their own `sorry` until each is made to use
  `the_motion_goes_on_while_it_stays_apart`.

    uv run chemlean --sorries examples/three_bodies/fact_the_motion_goes_on.chem.py
"""

from chemlean import *

_SIZE = unknown("d", above=0)  # The size at which two bodies hit, in the units of the file.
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
def the_pull_changes_by_at_most_16_over_d_cubed_a_unit():
    """|pull of p - pull of q|^2 <= (16 / d^3)^2 |p - q|^2, if p and q are both at least d / 2 long.

    First, L^2 |p - q|^2 - |pull of p - pull of q|^2 is a sum of squares times factors above 0, for
    L = (a + b) / (a^2 b^2) with a = |p| and b = |q|. That is shown below as an equation, with each
    factor shown not to be below 0. That the sum is then not below 0 is left to the reader. In a
    line, with q = s p for s above 0, this is the change of 1 / r^2, which is
    (a + b) |a - b| / (a^2 b^2). Then L is at most 16 / d^3, as a and b are at least d / 2:
    L = 1 / (a b^2) + 1 / (a^2 b). With L above 0, the lemma above gives the square.
    **Joined by hand:** the L, c, |g|^2, and |q|^2 of the lemma are `rate`, `16 / d^3`,
    |p - q|^2, and |pull of p - pull of q|^2 here.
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
        return exactly and small and show(rate >= 0) and a_bound_on_a_rate_gives_one_on_a_square()


# --- The three pulls on a pair. ---

_G = unknown("G", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", above=0) for i in (1, 2, 3))
_ALL = _m1 + _m2 + _m3
_U, _V, _W = _arrow("u"), _arrow("v"), _arrow("w")
_wa, _wb, _wc = (unknown(n, above=0) for n in ("a", "b", "c"))
_cap = unknown("c0")


@theorem
def a_sum_of_three_is_at_most_the_sum_of_sizes():
    """|a u + b v + c w|^2 <= ((a + b + c) c0)^2, if |u|, |v|, |w| <= c0, for a, b, c above 0.

    By the identity of Lagrange, (u.v)^2 <= |u|^2 |v|^2, so u.v <= |u| |v|, for each two. So the
    square of a u + b v + c w is at most that of a |u| + b |v| + c |w|, which has |u||v| where this
    has u.v. That is at most (a + b + c) c0, as each size is. It is put as squares, so that no root
    of a long formula is needed when this is used with formulas for u, v, and w.
    """
    pairs = ((_U, _V), (_U, _W), (_V, _W))
    squares = [_dot(x, x) * _dot(y, y) >= _dot(x, y) ** 2 for x, y in pairs]
    claims = [_dot(x, y) <= _size(x) * _size(y) for x, y in pairs]
    total = [_wa * x + _wb * y + _wc * z for x, y, z in zip(_U, _V, _W, strict=True)]
    reach = _wa * _size(_U) + _wb * _size(_V) + _wc * _size(_W)
    with given(_size(_U) <= _cap, _size(_V) <= _cap, _size(_W) <= _cap, _cap >= 0):
        return show(
            sum(x**2 for x in total) <= ((_wa + _wb + _wc) * _cap) ** 2,
            using=[
                *squares,
                *claims,
                sum(x**2 for x in total) <= reach**2,
                _wa * _size(_U) <= _wa * _cap,
                _wb * _size(_V) <= _wb * _cap,
                _wc * _size(_W) <= _wc * _cap,
                reach <= (_wa + _wb + _wc) * _cap,
                reach >= 0,
                reach**2 <= ((_wa + _wb + _wc) * _cap) ** 2,
            ],
        )


@theorem
def the_three_pulls_on_a_pair_add_up_to_at_most_2_g_c():
    """The size of G ((m1 + m2) e1 + m3 e2 - m3 e3) is at most 2 g c, if each e has size at most c.

    Put as squares: the sum of the squares of the three parts is at most (2 g c)^2.

    This is the gap of the accelerations of bodies 1 and 2: body 1 has G m2 e1 + G m3 e2 and body 2
    has -G m1 e1 + G m3 e3, with e1, e2, e3 the pulls 12, 13, 23, or the gaps of those in two
    motions. It is the lemma above, with -e3 for w, a = G (m1 + m2), and b = c = G m3. The sum of
    those three is G (m1 + m2 + 2 m3), at most 2 g. The pairs 13 and 23 are the same with the
    names of the bodies changed.
    """
    one, two, three = _arrow("e1"), _arrow("e2"), _arrow("e3")
    minus = [-x for x in three]
    weights = (_G * (_m1 + _m2), _G * _m3, _G * _m3)
    total = [
        _G * ((_m1 + _m2) * a + _m3 * b - _m3 * c) for a, b, c in zip(one, two, three, strict=True)
    ]
    flat = [*zip(_U, one, strict=True), *zip(_V, two, strict=True), *zip(_W, minus, strict=True)]
    flat += [(_wa, weights[0]), (_wb, weights[1]), (_wc, weights[2])]
    with given(_size(one) <= _cap, _size(two) <= _cap, _size(three) <= _cap, _cap >= 0):
        return show(
            sum(x**2 for x in total) <= (2 * _G * _ALL * _cap) ** 2,
            using=[
                _size(minus) <= _cap,
                a_sum_of_three_is_at_most_the_sum_of_sizes.where(flat),
                (_G * (_m1 + _m2) + 2 * _G * _m3) * _cap >= 0,
                (_G * (_m1 + _m2) + 2 * _G * _m3) * _cap <= 2 * _G * _ALL * _cap,
                ((_G * (_m1 + _m2) + 2 * _G * _m3) * _cap) ** 2 <= (2 * _G * _ALL * _cap) ** 2,
            ],
        )


_PULL = _G * _ALL  # g, as in the top of this file.


@theorem
def the_pulls_on_a_pair_are_at_most_A():
    """The gap in velocity of a pair changes at most A = 8 g / d^2 each moment, with g = G M.

    The three pulls on a pair are each at most c = 4 / d^2 in size, by
    `a_pull_is_at_most_4_over_d_squared`, as each is a pair of distance at least d / 2. Then
    `the_three_pulls_on_a_pair_add_up_to_at_most_2_g_c` gives 2 g c = 8 g / d^2. As squares.
    **Joined by hand:** its e1, e2, e3 are the pulls 12, 13, 23 of that theorem.
    """
    return the_three_pulls_on_a_pair_add_up_to_at_most_2_g_c() and show(
        2 * _PULL * (4 / _SIZE**2) == 8 * _PULL / _SIZE**2
    )


@theorem
def the_pulls_on_a_pair_change_by_at_most_L_a_unit():
    """The gap in acceleration changes at most L E = 32 g E / d^3, if each gap in place is under E.

    The three differences of pulls are each at most c = 16 E / d^3 in size, by
    `the_pull_changes_by_at_most_16_over_d_cubed_a_unit`, for each of the three gaps in place, which
    are at most E long. Then `the_three_pulls_on_a_pair_add_up_to_at_most_2_g_c` gives
    2 g c = 32 g E / d^3, so L = 32 g / d^3. As squares. **Joined by hand:** its e1, e2, e3 are
    the three differences of pulls of that theorem, for the gaps of 12, 13, and 23.
    """
    reach = unknown("E", above=0)
    return the_three_pulls_on_a_pair_add_up_to_at_most_2_g_c() and show(
        2 * _PULL * (16 * reach / _SIZE**3) == 32 * _PULL * reach / _SIZE**3
    )


# --- 2. A span that is short enough, and the Picard steps. ---

_LIP, _ACC = unknown("L", above=0), unknown("A", above=0)
_INV, _SPAN = unknown("D", above=0), unknown("h", above=0)
_HALF, _QUARTER = exact("1/2"), exact("1/4")


@theorem
def the_span_h_is_short_enough():
    """With h = 1 / D and D as `the_formula_for_D_does_it`, three facts hold that the steps need.

    1. h (1 + L) <= 1/2, so h <= 1/2 and h L <= 1/2.
    2. h (V + h A) <= d / 2, as h V <= d / 4, h A <= 1/4, and h <= d / 4.
    3. h A <= 1/4.

    D is at least 2 (1 + L), at least 4 V / d, at least 4 A, and at least 4 / d. Here D is a
    number with those four, and h is 1 / D. The next theorem shows that the D below is one.
    """
    with given(
        _INV >= 2 * (1 + _LIP),
        *(_INV * _SIZE >= 4 * _FAST, _INV >= 4 * _ACC),
        *(_INV * _SIZE >= 4, _SPAN * _INV == 1),
    ):
        return (
            show(_SPAN * (1 + _LIP) <= _HALF)
            and show(_SPAN * _FAST <= _SIZE / 4, using=[_SPAN * _INV * _SIZE >= 4 * _SPAN * _FAST])
            and show(_SPAN * _ACC <= _QUARTER, using=[_SPAN * _INV >= 4 * _SPAN * _ACC])
            and show(_SPAN <= _SIZE / 4, using=[_SPAN * _INV * _SIZE >= 4 * _SPAN])
            and show(
                _SPAN * (_FAST + _SPAN * _ACC) <= _SIZE / 2,
                using=[
                    _SPAN * _FAST <= _SIZE / 4,
                    _SPAN * _ACC <= _QUARTER,
                    _SPAN <= _SIZE / 4,
                    _SPAN * (_SPAN * _ACC) <= _SPAN * _QUARTER,
                ],
            )
        )


@theorem
def the_formula_for_D_does_it():
    """D = 2 (1 + L) + 4 V / d + 4 A + 4 / d, with A = 8 g / d^2 and L = 32 g / d^3, is big enough.

    Each of the four is one of its terms, and the others are above 0. So h = 1 / D depends on d, g,
    and V alone: not on the time, and not on where the motion is.
    """
    acc, lip = 8 * _PULL / _SIZE**2, 32 * _PULL / _SIZE**3
    big = 2 * (1 + lip) + 4 * _FAST / _SIZE + 4 * acc + 4 / _SIZE
    return (
        show(big >= 2 * (1 + lip))
        and show(big * _SIZE >= 4 * _FAST)
        and show(big >= 4 * acc)
        and show(big * _SIZE >= 4)
    )


_rho, _sig, _r, _s, _bound = (unknown(n) for n in ("rho", "sigma", "r", "s", "B"))
_rho2, _sig2, _r2, _s2 = (unknown(n) for n in ("rho'", "sigma'", "r'", "s'"))
_r0, _s0 = unknown("r0"), unknown("s0")


@theorem
def picard_guesses_stay_apart_and_come_closer():
    """Each Picard guess stays where all distances are at least d / 2, and gaps halve.

    The numbers, for the guess n over the span 0 to h, in the units of the file:

    - rho: the most that a distance of a pair is off from its start, at any time of the span.
    - sigma: the most that a gap in velocity of a pair is off from its start.
    - r and s: the same, for the gap between guess n + 1 and guess n, in place and velocity.
    - B: a bound for L r + s, which halves.

    The start is the constant guess. Then rho = sigma = 0, and for the next guess r0 <= h V and
    s0 <= h A, as it moves each pair by its start speed times t, and changes each speed by the
    pull at the start times t. The pull is at most A there, as all distances are at least d.

    `each` is the step, from the integral bound, |integral of f over 0 to t| <= h max |f|:
    sigma' <= h A, and rho' <= h (V + sigma), as the relative speed is at most V plus how much
    it has
    moved. For the gaps, r' <= h s and s' <= h L r. The pulls are at most A, and change by at most L
    for each unit of place, if both guesses are where all distances are at least d / 2. They are,
    as rho <= d / 2 puts each distance at least d - rho >= d / 2, by the keeps below for guess n,
    and by rho' <= d / 2 for guess n + 1, shown in the same step. These are **assumed**, and not
    shown: they use functions of time. See `a_picard_guess_is_a_motion_in_the_limit`.

    Then L r' + s' <= h L s + h L r <= (L r + s) / 2, as h <= 1/2 and h L <= 1/2. So the gaps shrink
    by the share 1/2 at each step.
    """
    with given(
        *(_SPAN * (1 + _LIP) <= _HALF, _SPAN * (_FAST + _SPAN * _ACC) <= _SIZE / 2),
        *(_SPAN * _ACC <= _QUARTER, _SPAN > 0, _LIP > 0, _ACC > 0),
        *(_r0 >= 0, _s0 >= 0, _r0 <= _SPAN * _FAST, _s0 <= _SPAN * _ACC),
    ):
        return repeats(
            [(_rho, _rho2), (_sig, _sig2), (_r, _r2), (_s, _s2), (_bound, _bound / 2)],
            start=[
                *[(_rho, 0), (_sig, 0), (_r, _r0), (_s, _s0)],
                (_bound, _LIP * _SPAN * _FAST + _SPAN * _ACC),
            ],
            keeps=[
                *[_rho >= 0, _rho <= _SIZE / 2, _sig >= 0, _sig <= _SPAN * _ACC],
                *[_r >= 0, _s >= 0, _LIP * _r + _s <= _bound, _bound >= 0],
            ],
            new=[_rho2, _sig2, _r2, _s2],
            each=[
                *[_sig2 >= 0, _sig2 <= _SPAN * _ACC, _rho2 >= 0],
                *[_rho2 <= _SPAN * (_FAST + _sig), _r2 >= 0, _r2 <= _SPAN * _s],
                *[_s2 >= 0, _s2 <= _SPAN * _LIP * _r],
            ],
            example=[
                *[_SIZE == 2, _LIP == 1, _FAST == 1, _ACC == 1, _SPAN == _QUARTER, _r0 == 0],
                *[_s0 == 0, _rho == 0, _sig == 0, _r == 0, _s == 0, _bound == 1, _rho2 == 0],
                *[_sig2 == 0, _r2 == 0, _s2 == 0],
            ],
        )


# --- 3. The guesses settle. ---


@theorem
def the_guesses_stay_close_to_each_other():
    """Two guesses, n and n + m, are at most 2 B / 2^n apart in the weight L (place) + (velocity).

    Weighted so that L r + s is the size of a gap. B is that of the step from guess 0 to guess 1,
    B = L h V + h A, and the gap of guess n + 1 to guess n is at most B / 2^n, by the theorem
    before. `halves` is that B / 2^n times 2^n is B, and 2^n >= n + 1. `tail` adds up the gaps
    from n to n + m: D is the distance of guess n + m to guess n, which is at most D plus the next
    gap (the triangle inequality, `each`, **assumed**: it is about functions of time), and Q is
    the sum, with Q + 2 p = 2 B at n, where p is the next gap. So D <= 2 B at n, which is at most
    2 B / (n + 1). That goes to 0 as n grows.
    """
    first = unknown("B at the start", above=0)
    count, power, left = unknown("n"), unknown("2^n"), unknown("B at n")
    halves = repeats(
        [(count, count + 1), (power, 2 * power), (left, left / 2)],
        start=[(count, 0), (power, 1), (left, first)],
        keeps=[power >= count + 1, power >= 1, left * power == first, left >= 0],
        using=[power >= 1],
    )
    with given(left >= 0, power >= count + 1, left * power == first):
        small = show(left * (count + 1) <= first, using=[left * (count + 1) <= left * power])
    far, total, part = unknown("D"), unknown("Q"), unknown("p")
    base, later = unknown("B at n", above=0), unknown("D'")
    tail = repeats(
        [(far, later), (total, total + part), (part, part / 2)],
        start=[(far, 0), (total, 0), (part, base)],
        keeps=[far >= 0, part >= 0, far <= total, total + 2 * part <= 2 * base],
        new=[later],
        each=[later >= 0, later <= far + part],
    )
    with given(far >= 0, part >= 0, far <= total, total + 2 * part <= 2 * base):
        near = show(far <= 2 * base)
    return halves and small and tail and near


@theorem
def a_settling_sequence_has_a_limit():
    """Numbers u(0), u(1), ... with |u(n + m) - u(n)| <= c / (n + 1) tend to a number.

    The number u has |u - u(n)| <= c / (n + 1) too. This is the completeness of the real numbers
    (Cauchy sequences converge, as in W. Rudin, Principles of Mathematical Analysis, theorem 3.11),
    with the bound kept in the limit, as it is for each m. Here it is used for each time of the
    span, and each of the six numbers of a place and a velocity, with one c for all of them. It is
    **the one general axiom about numbers**. The prover has no limits, so it cannot show it.
    """
    return sorry(
        "textbook: the real numbers are complete. A sequence u(n) with |u(n + m) - u(n)| <= "
        "c / (n + 1) for all n, m tends to a number u, and then |u - u(n)| <= c / (n + 1)"
    )


# --- 4. A span, and then another. ---


@theorem
def spans_reach_any_time():
    """If each span of length h adds h to the time reached, then n spans reach n h, and so any T.

    `more >= reach + h` is `each`, **assumed** here and derived in the docstring below: at the time
    `reach`, the motion is there, and all distances are at least d, as long as the motion has not
    met the hit that ends it. Then its speeds are at most V, by the energy
    (`speeds_are_bounded_while_the_bodies_are_apart`), and the span h of this file, which does not
    depend on `reach`, gives a motion on `more = reach + h`. It is the same motion as before on
    the time before, as there is only one (`two_motions_from_one_start_are_one`). If the motion
    reaches a time at which two bodies are within d, this does not apply, and that is the end that
    the theorems above speak of: the motion is there as long as all distances stay at least d.
    """
    reach, more, count = unknown("t reached"), unknown("t reached next"), unknown("n")
    span, goal = unknown("h", above=0), unknown("T")
    goes = repeats(
        [(reach, more), (count, count + 1)],
        start=[(reach, 0), (count, 0)],
        keeps=[reach >= count * span, count >= 0],
        new=[more],
        each=[more >= reach + span],
    )
    with given(count * span >= goal, reach >= count * span):
        late = show(reach >= goal)
    with given(count >= goal / span):
        enough = show(count * span >= goal)
    return goes and late and enough


# --- 5. Only one. ---

_after = use("for_ever_after")


@theorem
def two_motions_from_one_start_are_one():
    """Two motions of the same three bodies from one start are the same, as long as both last.

    This is `for_ever_after.a_start_has_one_motion`: a gap that starts at 0 stays 0 (Gronwall, by
    `lasts`). It rests on assumptions and not on the `sorry` of that file, which is on another
    fact. It needs no more than that no two bodies meet.
    """
    return _after.a_start_has_one_motion()


# --- What is left, and the theorem. ---


@theorem
def a_picard_guess_is_a_motion_in_the_limit():
    """The facts about functions of time that the numbers above speak of.

    A *Picard guess* for the start (x0, v0) over the time 0 to h is a pair of paths. The first
    is constant: x(t) = x0 and v(t) = v0. From the guess n comes the guess n + 1:
    x(t) = x0 + integral over 0 to s = t of v(s), and v(t) = v0 + integral of the pull at x(s)
    for the guess n. What is left is these four, each from a textbook:

    1. A guess is a pair of paths without a jump, and `|integral of f| <= h max |f|` for each
       over 0 to h. This gives `each` in `picard_guesses_stay_apart_and_come_closer` from 1.
    2. The distance between two guesses at the same time is at most the sum of the gaps between
       the ones in between (the triangle inequality). This gives `each` in `the_guesses_stay...`.
    3. The limit of guesses that settle, by `a_settling_sequence_has_a_limit`, at each time, has
       no jump, and the integrals of the guesses tend to the integrals of the limit, as the gaps
       are at most B / 2^n for all times. So x(t) = x0 + integral of v and v(t) = v0 + integral of
       the pull at x, which is Newton's law for the three bodies. And all distances are at least
       d / 2 at all times of the span, as they are for each guess.
    4. A motion on 0 to t and another on t to t + h that meet at t, with the same x and v there,
       make one motion on 0 to t + h, by the integrals above.
    """
    return sorry(
        "textbook, Picard and Lindelof (as in V. I. Arnold, Ordinary Differential Equations, "
        "section 31): the integral bound |integral of f| <= h max |f|, the triangle inequality "
        "for uniform distance, that a uniform limit of continuous paths is one and may be taken "
        "inside an integral, and that the limit of Picard guesses solves x' = v, v' = pull"
    )


@theorem
def the_motion_goes_on_while_it_stays_apart():
    """There is one motion from each start, and it goes on while no two bodies are within d.

    It replaces `settled_by_proof.a_motion_goes_on_while_it_stays_apart`, and
    `for_ever_after.a_motion_goes_on_from_each_state`. The parts join as the top of this file
    says. Every part is shown, but for the two `sorry` of the end.
    """
    return (
        a_pull_is_at_most_4_over_d_squared()
        and the_pull_changes_by_at_most_16_over_d_cubed_a_unit()
        and the_pulls_on_a_pair_are_at_most_A()
        and the_pulls_on_a_pair_change_by_at_most_L_a_unit()
        and the_span_h_is_short_enough()
        and the_formula_for_D_does_it()
        and picard_guesses_stay_apart_and_come_closer()
        and the_guesses_stay_close_to_each_other()
        and a_settling_sequence_has_a_limit()
        and spans_reach_any_time()
        and two_motions_from_one_start_are_one()
        and a_picard_guess_is_a_motion_in_the_limit()
    )
