"""A motion of three bodies goes on for a short span from each start that keeps the bodies apart.

A part of `general_theorem.chem.py`. It is the one step of Picard and Lindelof for the one equation
that we need, with every constant written out. It stands for three of the steps that were open:
the step of `settled_by_proof.a_motion_goes_on_while_it_stays_apart`, of
`for_ever_after.a_motion_goes_on_from_each_state`, and the two facts that
`fact_the_motion_goes_on` named. They are now one fact, `one_step_exists`, and no `sorry` is under
it. This file has what is about gravity, and `fact_a_motion_exists` has the rest. It uses no other
file, so that `for_ever_after` and `fact_the_motion_goes_on` can both use it.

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
  - 3. A motion is there for that span: S, `fact_a_motion_exists`, by polygons with finer and finer
    steps and `settles`. Its tree, and what is joined by reading in it, is the top of that file.

**Joined by hand.** The prover reads no programs and no functions of time, so by reading:

- The e1, e2, e3 of `the_three_pulls_on_a_pair_add_up_to_at_most_2_g_c` are the pulls, or the
  differences of pulls, of the two theorems before it. Also the L, c, |g|^2, and |q|^2 of
  `a_bound_on_a_rate_gives_one_on_a_square` in `the_pull_changes_by_...`. That a sum of squares
  times factors above 0 is not below 0 is left to the reader, as in `for_ever_after`.
- The D and h of `the_span_h_is_short_enough` are the number D of `the_formula_for_D_does_it`, and
  1 / D. The d, V, A, L, and h of `fact_a_motion_exists` are the same numbers: 1 shows what it says
  of A and L, and 2 shows its h (1 + L) <= 1/2 and h (V + h A) <= d / 2.
- A function given point by point, with the rate that the law gives at each time, is a motion in the
  sense of `lasts` and the others. No program checks this sentence.
- The pulls are given as squares (`sum of squares <= (A)^2`): the size is at most A by the root.
- V comes from `settled_by_proof.speeds_are_bounded_while_the_bodies_are_apart`, for each pair, and
  the span of a motion is in the frame of the pair, so only relative places and speeds enter.

    uv run chemlean --sorries examples/three_bodies/fact_one_step_exists.chem.py
"""

from chemlean import *

_motion = use("fact_a_motion_exists")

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


# --- 2. A span that is short enough. ---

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


# --- 3. The motion. ---


@theorem
def one_step_exists():
    """From each state with distances at least d and relative speeds at most V, a motion goes on.

    It goes on for the time h = 1 / D of `the_formula_for_D_does_it`, with distances at least d / 2.
    D depends on d, g, and V alone. The parts join as the top of this file says. Every part is
    shown, and what is left to the reader is there too. It says nothing about more than one motion:
    that there is only one is `for_ever_after.a_start_has_one_motion`.
    """
    return (
        a_pull_is_at_most_4_over_d_squared()
        and the_pull_changes_by_at_most_16_over_d_cubed_a_unit()
        and the_pulls_on_a_pair_are_at_most_A()
        and the_pulls_on_a_pair_change_by_at_most_L_a_unit()
        and the_span_h_is_short_enough()
        and the_formula_for_D_does_it()
        and _motion.three_bodies_have_a_motion_for_a_span()
    )
