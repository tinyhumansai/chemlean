"""A motion of three bodies goes on for a short span from each start that keeps the bodies apart.

A part of `general_theorem.chem.py`. It is the one step of Picard and Lindelof for the one equation
that we need, with every constant written out. It stands for three of the steps that were open:
the step of `settled_by_proof.a_motion_goes_on_while_it_stays_apart`, of
`for_ever_after.a_motion_goes_on_from_each_state`, and the two facts that
`fact_the_motion_goes_on` named. They are now one fact,
`one_step_exists`, and it rests on one `sorry`, `a_uniform_limit_of_paths_is_a_path`, which says
nothing about gravity. This file uses no other file, so that `for_ever_after` and
`fact_the_motion_goes_on` can both use it.

**The statement.** Take masses above 0, G above 0, a size d above 0 at which two bodies hit, and a
bound V on the relative speed of each pair. In one fixed set of units. Let g = G (m1 + m2 + m3).
There is a span h = 1 / D, with D from d, g, and V alone, such that each state with every distance
at least d and every relative speed at most V has a motion that obeys gravity for the time h, with
every distance at least d / 2 in it.

**The tree.** S: shown here. W: in words (a definition or a plain reading). T: textbook.

- `one_step_exists`: the statement.
  - 1. Gravity for pairs at least d / 2 apart, as squares: S. `a_pull_is_at_most_4_over_d_squared`,
    `the_pull_changes_by_at_most_16_over_d_cubed_a_unit`, `the_pulls_on_a_pair_are_at_most_A`,
    `the_pulls_on_a_pair_change_by_at_most_L_a_unit`.
  - 2. The span: S. `the_span_h_is_short_enough`, `the_formula_for_D_does_it`.
  - 3. The Picard guesses stay apart and their gaps halve: S, given the four `each` lines of
    `picard_guesses_stay_apart_and_come_closer`. Those are now shown too, in 3b:
    - |integral of f| <= M h, for |f| <= M: S. `a_rate_of_size_at_most_M_moves_a_path_at_most_M_h`,
      by `lasts`, along each arrow of size 1, and then along the arrow of the path itself.
    - the pointwise bounds that give M in each of the four lines: S. `the_four_lines_of_each`.
    - what a guess is, and that a bound for all times of a span is one for the largest of them
      (the supremum): W. They are definitions.
  - 4. The guesses settle, to the numbers of `the_guesses_stay_close_to_each_other`: S, given its
    `each`, which is the triangle inequality: S, `the_gap_of_two_guesses_is_at_most_the_two_gaps`.
  - 5. The limit of the guesses is a motion: T, **the one `sorry`**,
    `a_uniform_limit_of_paths_is_a_path`. Completeness of the real numbers and what a uniform limit
    of paths does with an integral. No gravity in it.

**Joined by hand.** The prover reads no programs and no functions of time, so by reading:

- The e1, e2, e3 of `the_three_pulls_on_a_pair_add_up_to_at_most_2_g_c` are the pulls, or the
  differences of pulls, of the two theorems before it. Also the L, c, |g|^2, and |q|^2 of
  `a_bound_on_a_rate_gives_one_on_a_square` in `the_pull_changes_by_...`. That a sum of squares
  times factors above 0 is not below 0 is left to the reader, as in `for_ever_after`.
- The D and h of `the_span_h_is_short_enough` are the number D of `the_formula_for_D_does_it`, and
  1 / D. The L, A, V, and d of `picard_guesses_stay_apart_and_come_closer` are the same numbers.
- The `each` lines of the three `repeats` are what 3b shows, for the M of each line, as its
  docstring says. `repeats` takes `each` as assumed, and cannot be joined, so this is reading.
- The pulls are given as squares (`sum of squares <= (A)^2`): the size is at most A by the root.
- V comes from `settled_by_proof.speeds_are_bounded_while_the_bodies_are_apart`, for each pair, and
  the span of a motion is in the frame of the pair, so only relative places and speeds enter.

    uv run chemlean --sorries examples/three_bodies/fact_one_step_exists.chem.py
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
    and by rho' <= d / 2 for guess n + 1, shown in the same step. `repeats` assumes these `each`
    lines, but each is derived in `the_four_lines_of_each` (3b below), from the integral bound and
    the pointwise bounds of 1.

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
    gap (the triangle inequality: `each` is assumed by `repeats`, and shown in
    `the_gap_of_two_guesses_is_at_most_the_two_gaps`), and Q is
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


# --- 3b. The steps of the guesses, from the integral bound. ---

_P, _Q = _arrow("p"), _arrow("q")


@theorem
def the_triangle_inequality():
    """|p + q| <= |p| + |q| for arrows of three parts.

    By the identity of Lagrange, (p.q)^2 <= |p|^2 |q|^2, so p.q <= |p| |q|. So the square of
    p + q is at most that of |p| + |q|.
    """
    both = [a + b for a, b in zip(_P, _Q, strict=True)]
    return show(
        _size(both) <= _size(_P) + _size(_Q),
        using=[
            _dot(_P, _P) * _dot(_Q, _Q) >= _dot(_P, _Q) ** 2,
            _dot(_P, _Q) <= _size(_P) * _size(_Q),
            _dot(both, both) <= (_size(_P) + _size(_Q)) ** 2,
        ],
    )


_RATE_OF, _UNIT = _arrow("y'"), _arrow("e")
_NOW, _TOP, _SPAN2 = unknown("t"), unknown("M"), unknown("h")


@theorem
def the_square_of_a_rate_along_an_arrow_is_at_most_that_of_the_rate():
    """If |y'|^2 <= M^2 and |e|^2 = 1, then (y'.e)^2 <= M^2.

    By the identity of Lagrange, (y'.e)^2 <= |y'|^2 |e|^2, and |e|^2 = 1.
    """
    along = _dot(_RATE_OF, _UNIT)
    with given(_dot(_UNIT, _UNIT) == 1, _dot(_RATE_OF, _RATE_OF) <= _TOP**2):
        return show(
            along**2 <= _TOP**2,
            using=[
                _dot(_RATE_OF, _RATE_OF) * _dot(_UNIT, _UNIT) >= along**2,
                _dot(_RATE_OF, _RATE_OF) * _dot(_UNIT, _UNIT) <= _TOP**2,
            ],
        )


@theorem
def a_number_whose_square_is_at_most_that_of_M_is_at_most_M():
    """If p^2 <= M^2 and M >= 0, then p <= M. With p = y'.e, this is a rate along an arrow."""
    number = unknown("p")
    with given(_TOP >= 0, number**2 <= _TOP**2):
        return show(number <= _TOP, using=[sqrt(number**2) <= _TOP, number <= sqrt(number**2)])


@theorem
def a_rate_of_at_most_M_moves_a_number_at_most_M_t():
    """If z starts at 0, and z' <= M at every moment, then z <= M t.

    This is the integral bound for one number, from 0 to t. z is y.e of a path y, and so
    z' = y'.e, which is at most M by the two theorems before. **Joined by hand:** the z' of this is
    the y'.e of those, with the same M, and the p of the second is that y'.e.
    """
    value, rate = unknown("z"), unknown("z'")
    return lasts(
        [(value, rate), (_NOW, 1)],
        always=[_NOW > -1],
        never_falls=[_NOW >= 0, _TOP * _NOW - value >= 0],
        throughout=[rate <= _TOP],
    )


@theorem
def a_size_met_along_one_arrow_is_at_most_that_bound():
    """If y.e = |y| for an arrow e of size 1, y.e <= M t, and t <= h, then |y| <= M h.

    At the time t, take e = y / |y| (any arrow if y = 0). The lemma above holds for every e of
    size 1, so for this one. **Joined by hand:** its e is not the e of the lemma, which is fixed
    there, and it is the lemma for that e, which is any.
    """
    size, along = unknown("|y|"), unknown("y.e")
    with given(along == size, along <= _TOP * _NOW, _NOW <= _SPAN2, _NOW >= 0, _TOP >= 0):
        return show(size <= _TOP * _SPAN2, using=[_TOP * _NOW <= _TOP * _SPAN2])


@theorem
def a_rate_of_size_at_most_M_moves_a_path_at_most_M_h():
    """If y starts at 0 and |y'| <= M for a time h, then |y| <= M h at each time of it.

    Along each arrow e of size 1, y.e <= M t, by the two theorems before. At a time t, take the e
    of y itself. It is `|integral of f| <= h max |f|`, for a path of three parts, which is all
    that the four lines of `each` use. M is at least 0 there.
    """
    return (
        the_square_of_a_rate_along_an_arrow_is_at_most_that_of_the_rate()
        and a_number_whose_square_is_at_most_that_of_M_is_at_most_M()
        and a_rate_of_at_most_M_moves_a_number_at_most_M_t()
        and a_size_met_along_one_arrow_is_at_most_that_bound()
    )


_ONE_X, _NEAR_X = _arrow("X0"), _arrow("X")
_ROOM = unknown("rho", above=-1)


@theorem
def a_guess_off_by_at_most_d_over_2_stays_d_over_2_apart():
    """If |X0| >= d, |X - X0| <= rho, and rho <= d / 2, then |X| >= d / 2.

    X0 = X + (X0 - X), so |X0| <= |X| + |X0 - X| by the triangle inequality, and |X| >= d - rho.
    X is the gap in place of a pair, at a time of a span, in a guess; X0 is that at the start.
    """
    far = _less(_ONE_X, _NEAR_X)
    with given(_size(_ONE_X) >= _SIZE, _size(far) <= _ROOM, _ROOM <= _SIZE / 2):
        return show(
            _size(_NEAR_X) >= _SIZE / 2,
            using=[
                _size(_ONE_X) <= _size(_NEAR_X) + _size(far),
                the_triangle_inequality.where(
                    [*zip(_P, _NEAR_X, strict=True), *zip(_Q, far, strict=True)]
                ),
            ],
        )


@theorem
def a_speed_is_at_most_the_start_speed_plus_how_far_it_moved():
    """If |Y0| <= V and |Y - Y0| <= sigma, then |Y| <= V + sigma.

    Y = Y0 + (Y - Y0), and the triangle inequality. Y is the gap in velocity of a pair.
    """
    start, now = _arrow("Y0"), _arrow("Y")
    moved = _less(now, start)
    sigma = unknown("sigma", above=-1)
    with given(_size(start) <= _FAST, _size(moved) <= sigma):
        return show(
            _size(now) <= _FAST + sigma,
            using=[
                _size(now) <= _size(start) + _size(moved),
                the_triangle_inequality.where(
                    [*zip(_P, start, strict=True), *zip(_Q, moved, strict=True)]
                ),
            ],
        )


@theorem
def the_four_lines_of_each():
    """What each line of `each` in `picard_guesses_stay_apart_and_come_closer` rests on.

    A guess n over a span 0 to h, for a pair. Its gap in place X and in velocity Y at a time t. X0
    and Y0 are those at the start, with |X0| >= d and |Y0| <= V, as the state is. rho and sigma are
    the most that |X - X0| and |Y - Y0| are for the guess n over the span, and r and s the most
    that |X' - X| and |Y' - Y| are for guess n + 1 and guess n.

    1. sigma' <= h A. The rate of Y' (guess n + 1) is the pull at X: size at most A, by
       `the_pulls_on_a_pair_are_at_most_A`, as |X| >= d / 2, by
       `a_guess_off_by_at_most_d_over_2_stays_d_over_2_apart` and rho <= d / 2 (`keeps`).
    2. rho' <= h (V + sigma). The rate of X' is Y, of size at most V + sigma, by
       `a_speed_is_at_most_the_start_speed_plus_how_far_it_moved`.
    3. r' <= h s. The rate of X' - X (guess n + 2 and n + 1) is Y' - Y of size at most s: by the
       meaning of s, with nothing to show.
    4. s' <= h L r. The rate of Y' - Y is the difference of two pulls, of size at most L |X' - X|
       <= L r, by `the_pulls_on_a_pair_change_by_at_most_L_a_unit`. Both guesses are where
       distances are at least d / 2: guess n by `keeps` and guess n + 1 by 2 above and
       `the_span_h_is_short_enough`, which gives h (V + h A) <= d / 2.

    In each, `a_rate_of_size_at_most_M_moves_a_path_at_most_M_h` gives the bound M h for the path
    of the difference, with M = A, V + sigma, s, and L r. M is at least 0 in all four. A bound that
    holds at every time of the span is one for the most that it is (the supremum): a definition.
    The same is done for the other two pairs, as the guesses differ only in the names of the
    bodies. The sizes of the pulls are put as squares in their theorems, and here the root.

    **Joined by hand:** that what a guess is, in `a_uniform_limit_of_paths_is_a_path` below, is the
    X, Y of this theorem, and the facts under it are about those. These are readings.
    """
    return (
        a_rate_of_size_at_most_M_moves_a_path_at_most_M_h()
        and a_guess_off_by_at_most_d_over_2_stays_d_over_2_apart()
        and a_speed_is_at_most_the_start_speed_plus_how_far_it_moved()
        and the_pulls_on_a_pair_are_at_most_A()
        and the_pulls_on_a_pair_change_by_at_most_L_a_unit()
        and the_span_h_is_short_enough()
    )


@theorem
def the_gap_of_two_guesses_is_at_most_the_two_gaps():
    """The `each` of `tail` in `the_guesses_stay_close_to_each_other`: D' <= D + p.

    Three guesses, k, k + 1, k + 2 for k = n + m - 1 or alike: let X1, Y1 be the gaps of one to the
    next, and X2, Y2 those of the next to the one after it. At each time, the gap of the first to
    the last is X1 + X2 in place and Y1 + Y2 in velocity. In the weight L |X| + |Y|, by the triangle
    inequality twice, that is at most the sum of the two weights. If each is at most its bound for
    all times (p, and D), then so is the sum: by the meaning of the most (the supremum).
    """
    one_x, one_y, two_x, two_y = _arrow("X1"), _arrow("Y1"), _arrow("X2"), _arrow("Y2")
    both_x = [a + b for a, b in zip(one_x, two_x, strict=True)]
    both_y = [a + b for a, b in zip(one_y, two_y, strict=True)]
    weight, part, far = unknown("L", above=0), unknown("p"), unknown("D")
    first = weight * _size(one_x) + _size(one_y)
    second = weight * _size(two_x) + _size(two_y)
    with given(first <= part, second <= far):
        return show(
            weight * _size(both_x) + _size(both_y) <= far + part,
            using=[
                _size(both_x) <= _size(one_x) + _size(two_x),
                _size(both_y) <= _size(one_y) + _size(two_y),
                the_triangle_inequality.where(
                    [*zip(_P, one_x, strict=True), *zip(_Q, two_x, strict=True)]
                ),
                the_triangle_inequality.where(
                    [*zip(_P, one_y, strict=True), *zip(_Q, two_y, strict=True)]
                ),
                weight * _size(both_x) <= weight * (_size(one_x) + _size(two_x)),
            ],
        )


# --- 4. The one general fact that is left. ---


@theorem
def a_uniform_limit_of_paths_is_a_path():
    """The one `sorry`: the limit of Picard guesses is a solution. Nothing about gravity.

    Let K be a part of R^k and F a map from K to R^k with |F(a) - F(b)| <= L |a - b| (this is what
    `the_pulls_on_a_pair_change_by_at_most_L_a_unit` gives for the pull, and the velocity is
    a part of the map that is linear). Let u(0), u(1), ... be paths on [0, h] with values in K,
    u(0) constant and u(n + 1)(t) = u(0)(0) + integral over 0 to t of F(u(n)(s)) ds, and with
    sup over t of |u(n + m)(t) - u(n)(t)| <= c / (n + 1) for all n and m, as in
    `the_guesses_stay_close_to_each_other`. Then:

    1. For each t, u(n)(t) tends to a number u(t), with |u(t) - u(n)(t)| <= c / (n + 1)
       (completeness of the real numbers, Cauchy sequences, with the bound kept in the limit).
    2. u is continuous, and has values in K if K is closed (a uniform limit of continuous maps).
    3. F(u(n)) tends to F(u) uniformly, as L bounds the difference of the two. The integral of a
       uniform limit is the limit of the integrals: |integral of f| <= h sup |f|, which is
       `a_rate_of_size_at_most_M_moves_a_path_at_most_M_h`.
    4. So u(t) = u(0)(0) + integral of F(u(s)) ds, and by the fundamental theorem of calculus u'
       = F(u) at each time. For the bodies, this is Newton's law, with F the velocity and the
       pull.
    5. A path on 0 to t that obeys it and another on t to t + h that obeys it and meets the first
       at t are one path that obeys it on 0 to t + h, as integrals add over two spans that meet.

    Each of these is a theorem of real analysis that does not mention bodies. **It is the only
    `sorry` under this file.** The prover has no limits, no real numbers that are not given, no
    functions of time, and no integrals. What the language would need to show it: a way to say
    "a path" and "an integral of a path" and the rules above for them.
    """
    return sorry(
        "textbook, real analysis, with nothing about gravity: (1) a sequence u(n)(t) with "
        "|u(n + m)(t) - u(n)(t)| <= c / (n + 1) tends to a number with the same bound "
        "(completeness of R); (2) a uniform limit of continuous paths is continuous; "
        "(3) integrals of a uniformly convergent sequence tend to the integral of the limit, "
        "also for F of the paths if F is Lipschitz; (4) u(t) = a + integral of F(u) means u' = "
        "F(u) (the fundamental theorem of calculus); (5) integrals add over spans that meet "
        "(Rudin, Principles of Mathematical Analysis, 3rd ed., theorems 3.11, 7.12, 7.16 and "
        "6.21: cited, not read; Arnold, Ordinary Differential Equations, section 31)"
    )


@theorem
def one_step_exists():
    """From each state with distances at least d and relative speeds at most V, a motion goes on.

    It goes on for the time h = 1 / D of `the_formula_for_D_does_it`, with distances at least d / 2.
    D depends on d, g, and V alone. The parts join as the top of this file says. Every part is
    shown but for the `sorry` of `a_uniform_limit_of_paths_is_a_path`. It says nothing about more
    than one motion: that there is only one is `for_ever_after.a_start_has_one_motion`.
    """
    return (
        a_pull_is_at_most_4_over_d_squared()
        and the_pull_changes_by_at_most_16_over_d_cubed_a_unit()
        and the_pulls_on_a_pair_are_at_most_A()
        and the_pulls_on_a_pair_change_by_at_most_L_a_unit()
        and the_span_h_is_short_enough()
        and the_formula_for_D_does_it()
        and the_four_lines_of_each()
        and picard_guesses_stay_apart_and_come_closer()
        and the_gap_of_two_guesses_is_at_most_the_two_gaps()
        and the_guesses_stay_close_to_each_other()
        and a_uniform_limit_of_paths_is_a_path()
    )
