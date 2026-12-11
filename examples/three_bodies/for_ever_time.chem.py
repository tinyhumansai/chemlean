"""Steps reach every time: the time that they cover does not stop short.

A part of `for_ever.chem.py`, which says how the parts fit together. It is about the faster solver,
`three_body_ellipsoid`, and rests on no Lean. A step that nobody has shown is a `sorry`.

**What this found.** Two limits in the program did not grow with the bits, and now they do. The
first made the claim false for a time that needs very many bits. The second cost time only:

- `_range` kept 64 bits, and takes up to k (k - 1) / 512 units off for order k. With 2^25 orders
  that is more than a distance of 1. No step with so many orders is taken, however calm the motion.
- `_tune` asked for more orders while the gap of the pulls was over 2^14 units. Rounding alone adds
  units for each order. So in a long run it asked for more at each step, until only shorter steps
  were left. A run up to T has a number of steps that is known before the bits, so more bits still
  got there. An earlier version of this file said otherwise.

`the_program_leaves_room_for_many_orders` has the case for each, and what mended it. The program has
both changes. The rest needed three more, which are listed after it. The program has those too.
**No start is known for which it failed without them.** They make it possible to show that none
does.

**The argument.** Until some time T, let all distances stay above some d > 0.

1. Energy stays the same, so no speed is above some V (`energy_bounds_the_speeds`).
2. Let r be the least distance now, and M the sum of G m over all three. A step h is called *safe*
   if h v <= (distance) / 256 for each pair, with v its speed, if h^2 M <= r^3 / 4096, and if h is
   at most one `time` of the run. Some h0 > 0 that depends on d, V, M, and the start alone is
   always safe (`one_length_is_always_safe`).
3. No check raises `_Long` for a safe step, if there are enough bits. These are the theorems from
   `a_safe_step_moves_each_arrow_little` to `the_linear_part_fits_its_room`.
4. So no step is shorter than half of h0, or than the first guess if that is less
   (`no_step_is_shorter_than_a_floor`), and enough of them pass T (`enough_steps_pass_any_time`).
5. That many steps let the error grow by some factor. With enough bits it is still small at the end
   (`enough_bits_outlast_any_number_of_steps`), so no check raises `_Lost`.

A step that was taken need not be safe. So what is said of taken steps comes from the checks alone.

The program keeps numbers in other units than those here, and the theorems are about formulas. That
the program computes these formulas is by hand, and each docstring says how. Bodies move in at most
four directions here.
"""

from chemlean import *

_EIGHT = range(9)


# --- What the program had to change first. ---


def _range_as_it_was(series, bits, more=0):
    """The lines of `_range` in `three_body_ellipsoid`. They had 0 for `more` once."""
    room = 64 + more
    short = [x >> bits - room if bits >= room else x << room - bits for x in series]
    values = []
    for i in _EIGHT:
        y = 0
        for x in reversed(short):
            y = (y * i >> 3) + x
        values.append(y)
    bend = -(-sum(k * (k - 1) * (abs(x) + 1) for k, x in enumerate(short)) // 512)
    return min(values) - bend >> more


def _taken_off(orders):
    """What `_range` takes off for rounding alone, in units of 2^-64."""
    return -(-orders * (orders - 1) * (orders - 2) // (3 * 512))


@theorem
def rounding_in_a_range_grows_as_the_cube():
    """The sum of k (k - 1) over n orders is n (n - 1) (n - 2) / 3."""
    total, n = unknown("total"), unknown("n")
    return repeats(
        [(total, total + n * (n - 1)), (n, n + 1)],
        start=[(total, 0), (n, 0)],
        keeps=[3 * total == n * (n - 1) * (n - 2)],
    )


@theorem
def a_range_fails_with_many_orders():
    """A distance that stays at 1 gets a bound below 0 from `_range`, with 2^25 orders.

    Then `least` is not above 0, and `_bound_pulls` raises `_Long`. A shorter step needs fewer
    orders, but not below some number that grows with the bits. With 40 tries a step gets 2^24.4
    times shorter. So from about 10^9 bits on, no first step is taken at all, and more bits do harm.
    """
    one = 1 << 64
    seen = all(
        _range_as_it_was([one] + [0] * (n - 1), 64) == one - _taken_off(n) for n in (3, 50, 1000)
    )
    return rounding_in_a_range_grows_as_the_cube() and seen and one - _taken_off(1 << 25) < 0


@theorem
def more_room_mends_the_range():
    """Keep 3 more bits for each bit of the number of orders. `power` is 2 to that number of bits.

    Then rounding takes off less than 1/1536 of a unit of 2^-64, for any number of orders. Cutting
    the result back to 2^-64, away from the middle, adds at most one unit.
    """
    n, power = unknown("n"), unknown("2^length", above=0)
    one, many = 1 << 64, 1000
    better = _range_as_it_was([one] + [0] * (many - 1), 64, 3 * many.bit_length())
    with given(n >= 2, n <= power):
        return (
            show(
                n * (n - 1) * (n - 2) / 1536 <= power**3 / 1536,
                using=[n**2 <= power**2, n**3 <= power**3],
            )
            and one - 1 <= better <= one
        )


@theorem
def orders_are_added_until_a_step_is_refused():
    """If each step were at least h long, `later` would pass any limit. So none is.

    For one length h, the gap of the pulls is at least `share` units for each order, where `share`
    is above 0 and the same for any bits: h^2 times `force` over `unit` is in it, and the floors of
    `_bound_pulls`. With enough bits there are more than 2^15 / share orders, so `pulls` is above 14
    and `later` grows by 2 at each step. `_expand` can stop only if 2 + later orders fit into
    `most`. After `most` / 2 steps they do not, and it raises `_Long` for every h like that one.

    Measured on three bodies that circle in a line, with the limit set from 14 to 4 so that 160 bits
    show it: `later` grew to 47, every order was in use, and the step fell from 0.69 to 0.09. With
    the limit of 14, about 2000 orders are needed.
    """
    later, steps = unknown("later"), unknown("steps")
    orders, share, most = unknown("orders"), unknown("share", above=0), unknown("most")
    grows = repeats(
        [(later, later + 2), (steps, steps + 1)],
        start=[(later, 0), (steps, 0)],
        keeps=[later == 2 * steps],
    )
    with given(orders >= 2**15 / share):
        loud = show(orders * share >= 2**15)
    with given(later == 2 * steps, steps >= most / 2):
        return grows and loud and show(2 + later > most)


@theorem
def the_program_leaves_room_for_many_orders():
    """The two changes. The program has both: see `_range`, and the call of `_tune` in `_one`."""
    return (
        a_range_fails_with_many_orders()
        and more_room_mends_the_range()
        and orders_are_added_until_a_step_is_refused()
    )


# --- Three more changes that the program has, and why the proof needs each. ---
#
# 1. `step` makes 40 + bits / 16 tries. It made 40 for any number of bits. If a step was taken that
#    is over 2^24 times as long as a safe one, more bits would not have helped. Bodies that pull on
#    each other turn too fast for that, as far as is known here, but a proof would have to follow
#    all orders.
# 2. `_expand` stops after 2 + later small orders. Nothing shows that the orders after them
#    are small
#    too. If they are not, the gap of the pulls is large. It is counted, so the bounds hold,
#    but more bits may not make it smaller. So `_one` refuses such a step, and works out more
#    orders for the next try. It also refuses a linear part that is off by as much as the
#    error.
# 3. `step` raises `_Lost` after 2^16 guard steps. Nothing else ended a run that has too few
#    bits and
#    makes ever shorter steps.


@theorem
def few_orders_are_added():
    """`later` starts at 6. A step adds at most 2, and a refused try sets it to at most 7 b / 24.

    So after n steps it is at most 7 b / 24 + 6 + 2 n. With b >= 48 n that leaves the room which
    `a_safe_step_needs_few_orders` asks for. And n is known before b is chosen. Here `kept` is what
    the tries of a step leave, in the two cases.
    """
    later, steps, kept, more = (unknown(x) for x in ("later", "n", "kept", "later next"))
    bits = unknown("b", above=0)
    cap = 7 * bits / 24 + 6
    tune = [more <= kept + 2]
    few = all(
        repeats(
            [(later, more), (steps, steps + 1)],
            start=[(later, 6), (steps, 0)],
            keeps=[steps >= 0, later <= cap + 2 * steps],
            new=[kept, more],
            each=[*tune, case],
        )
        for case in (kept <= later, kept <= 7 * bits / 24)
    )
    with given(steps >= 0, bits >= 48 * steps):
        return few and show(cap + 2 * steps <= bits / 3 + 8)


# --- 1. Speeds. ---


@theorem
def energy_bounds_the_speeds():
    """While all distances are at least d, the energy of motion T is at most E + (sum of k) / d.

    Here k is G m_i m_j for each pair, and E = T - (sum of k / r) is the energy without the motion
    of the centre. `for_ever_after` shows that E stays.
    T is the sum of m_i m_j |v_ij|^2 / (2 M). So |v12|^2 <= 2 (m1 + m2) T / (m1 m2), and the same
    for each pair. This is for one direction, and the squares of all directions add up.
    """
    pull, far = unknown("k", "kg m^3 s^-2", above=0), unknown("r", "m")
    least = unknown("d", "m", above=0)
    with given(far >= least):
        near = show(pull / far <= pull / least)
    motion = unknown("T", "kg m^2 s^-2")
    now = [unknown(f"k{i} / r{i}", "kg m^2 s^-2") for i in (12, 13, 23)]
    most = [unknown(f"k{i} / d", "kg m^2 s^-2") for i in (12, 13, 23)]
    with given(*(x <= y for x, y in zip(now, most, strict=True))):
        stored = show(motion <= (motion - sum(now)) + sum(most))
    m1, m2, m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
    u, w = unknown("v12", "m/s"), unknown("v13", "m/s")
    double = m1 * m2 * u**2 + m1 * m3 * w**2 + m2 * m3 * (w - u) ** 2  # This is 2 M T.
    side = unknown("(m1 + m2) v13 - m2 v12", "kg m/s")
    room = (m1 + m2) * double - m1 * m2 * (m1 + m2 + m3) * u**2
    fast = show(room == m3 * ((m1 + m2) * w - m2 * u) ** 2) and show(m3 * side**2 >= 0)
    return near and stored and fast


# --- 2. One length is always safe. ---

_h, _every = unknown("h", above=0), unknown("M", above=0)
_near = unknown("r")  # The least distance now.
_SAFE = exact("1/4096")


@theorem
def one_length_is_always_safe():
    """The run follows a made-up motion, so its distances and speeds are off from the true ones.

    While the error is small, as in part 5, its distances are still at least d, if the true ones are
    at least 2 d, and its speeds at most V, if the true ones are at most V / 2. Then any h with
    h V <= d / 256 and h^2 M <= d^3 / 4096 is safe, if it is not above one `time` of the run. `far`
    is any of the distances, and `v` the speed of that pair.
    """
    least, fastest = unknown("d", above=0), unknown("V", above=0)
    true, off, pace, slip = unknown("true"), unknown("off"), unknown("v true"), unknown("slip")
    far, v = unknown("far"), unknown("v")
    with given(true >= 2 * least, off <= least, pace <= fastest / 2, slip <= fastest / 2):
        near = show(true - off >= least) and show(pace + slip <= fastest)
    with given(far >= least, v >= 0, v <= fastest, _h * fastest <= least / 256):
        slow = show(_h * v <= far / 256, using=[_h * v <= _h * fastest])
    with given(_near >= least, _h**2 * _every <= _SAFE * least**3):
        calm = show(
            _h**2 * _every <= _SAFE * _near**3, using=[_near**2 >= least**2, _near**3 >= least**3]
        )
    return near and slow and calm


# --- 3. No check finds a safe step too long. ---


@theorem
def a_coefficient_of_a_power_has_a_small_share():
    """In `_inverse_power` the weight odd j + 2 (k - j) over 2 k is at most odd / 2."""
    j, k = unknown("j"), unknown("k")
    with given(j >= 1, k >= j):
        return all(show((odd * j + 2 * (k - j)) / (2 * k) <= exact(odd) / 2) for odd in (3, 5))


@theorem
def a_safe_step_moves_each_arrow_little():
    """Coefficient k of an arrow is at most 1/16 of its length over 8^k, for k from 1 up.

    This is for the exact coefficients of Taylor. For a series x let |x| be the sum of |x_k| 8^k up
    to some order. For a product, |x y| <= |x| |y|, as each term on the left is also on the right.
    In terms of its own length, take the largest over the three pairs of

    - `moved`: |a| without order 0. Order 0 is 1 in these terms.
    - `cube`: |W|, for W = 1 / |a|^3. The square |a|^2 has at most 2 moved + moved^2 past order 0.
      So W has at most 1 + (3/2) (2 moved + moved^2) cube one order later, by the theorem before.
    - Order k + 2 of an arrow is h^2 / ((k + 1) (k + 2)) times order k of how it speeds up. That is
      at most 2 M times the largest pull, (1 + moved) cube / r^2. Two orders more are a factor of
      64. Order 1 is h v, with a factor of 8.

    So a safe step keeps both small, one order after the other.
    """
    moved, cube = unknown("moved"), unknown("cube")
    more, next_cube = unknown("moved next"), unknown("cube next")
    return repeats(
        [(moved, more), (cube, next_cube)],
        start=[(moved, 0), (cube, 1)],
        keeps=[moved >= 0, moved <= exact("1/16"), cube >= 0, cube <= exact("5/4")],
        new=[more, next_cube],
        each=[
            more >= 0,
            next_cube >= 0,
            next_cube <= 1 + exact("3/2") * (2 * moved + moved**2) * cube,
            more <= exact("8/256") + 64 * _SAFE * (1 + moved) * next_cube,
        ],
        using=[
            moved**2 <= moved / 16,
            (2 * moved + moved**2) * cube <= exact("33/256") * cube,
            next_cube <= exact("5/4"),
            moved * next_cube <= next_cube / 16,
        ],
    )


@theorem
def rounding_stays_below_two_units():
    """How far the coefficients that `_expand` finds are from the exact ones, in units of 2^-bits.

    `off` is for the arrows from the first body, and the third arrow is off by up to 2 off. All else
    is in units of its own pair, where the arrow has a length l from 1/2 to 1. The sums of sizes are
    those of the theorem before. There are up to four directions. Each floor takes less than 1. What
    two errors give together falls with the bits, so it is below 1 with enough of them.

    - `square` is off by 1, by 2 * 2 * (17/16) * 2 off, and by that small part.
    - `cube` is l^4 times what W is off by: 1, the small part, 1/4 of what it was, and 8 square.
    - `pull` is l^3 times what a pull is off by: likewise, with (17/16) cube and (5/4) 2 off.
    - An arrow loses a floor of its own, and one of a velocity, times h / (k + 2). With h at most 1
      `time` of the run, as for a safe step, that is 3/2. And h^2 M times what a pull is
      off by is at most 1/4096 of `pull`, in units of the arrow.
    """
    off, cube = unknown("off"), unknown("cube")
    more, square = unknown("off next"), unknown("square")
    next_cube, pull = unknown("cube next"), unknown("pull")
    return repeats(
        [(off, more), (cube, next_cube)],
        start=[(off, 1), (cube, 1)],
        keeps=[off >= 0, off <= 2, cube >= 0, cube <= 210],
        new=[more, square, next_cube, pull],
        each=[
            more >= 0,
            next_cube >= 0,
            square <= 2 + exact("17/2") * off,
            next_cube <= 2 + cube / 4 + 8 * square,
            pull <= 2 + exact("17/16") * next_cube + exact("5/2") * off,
            more <= exact("3/2") + _SAFE * pull,
        ],
    )


@theorem
def a_safe_step_needs_few_orders():
    """`_expand` ends before `most`, so it does not raise `_Long`.

    The exact part of a coefficient is below one unit from order (bits + 2) / 3 on, as it is at most
    2^bits / 8^k. With less than 2 units of rounding it is a whole number below 4, so it is quiet.
    Then 1 + later more orders are enough. `most` is 2 bits / 3 + 12, rounded down, and
    `few_orders_are_added` bounds `later`.
    """
    bits, later, most = unknown("bits"), unknown("later"), unknown("most")
    with given(later <= bits / 3 + 8, most >= (2 * bits - 2) / 3 + 12):
        return show((bits + 2) / 3 + 1 + later <= most - 1)


@theorem
def the_bend_is_a_small_part():
    """k (k - 1) is at most 8^k / 32, for k from 2 up. Below that it is 0."""
    k, power = unknown("k"), unknown("8^k")
    return repeats(
        [(k, k + 1), (power, 8 * power)],
        start=[(k, 2), (power, 64)],
        keeps=[k >= 2, 32 * k * (k - 1) <= power],
        using=[k**2 >= 2 * k],
    )


@theorem
def a_safe_step_keeps_bodies_apart():
    """`least` in `_bound_pulls` is at least 15/16 of |a|^2 at the start, and in `_tides` 7/8.

    In terms of that start, the rest of the polynomial has a sum of |S_k| 8^k of at most `rest`, as
    in `a_safe_step_moves_each_arrow_little`. So it moves by at most rest / 8, and `_range` takes
    off at most rest / 32 / 512 for its bend. What is in `tiny` falls with the bits, but for the
    orders left out. At least two are worked out, so those are at most rest / 8^2, or 1/400.
    `_tides` drops at most rest / 8^2 as well. So neither check fails.
    """
    moved, rest, tiny = unknown("moved"), unknown("rest"), unknown("tiny")
    with given(moved >= 0, moved <= exact("1/16"), tiny <= exact("1/64")):
        small = show(2 * moved + moved**2 <= exact("33/256"), using=[moved**2 <= moved / 16])
    with given(rest >= 0, rest <= exact("33/256"), tiny <= exact("1/64")):
        low = 1 - rest / 8 - rest / 32 / 512 - tiny
        return (
            the_bend_is_a_small_part()
            and small
            and show(low >= exact("15/16"))
            and show(low - rest / 64 - tiny >= exact("7/8"))
        )


@theorem
def a_safe_step_is_not_stiff():
    """`stiff` is far below 12.

    It is the sum of 2 h^2 (m_i + m_j) / r^3 over two pairs, with r^2 at least 15/16 of what it was
    at the start, and r less by 1/256. Both together make it at most 5/4 as large.
    """
    share = unknown("h^2 M / r^3")
    one, two = unknown("share of one pair"), unknown("share of the other")
    factor = (exact(16) / 15) ** 3 * (exact(256) / 255) ** 6 <= exact("5/4") ** 2
    with given(share <= _SAFE, one <= share, two <= share):
        return factor and show(2 * exact("5/4") * (one + two) < 12)


@theorem
def the_weights_of_the_tides_are_at_most_all_the_masses():
    """Each number in `tugs` is at most M, when `scales` are the roots that they stand for.

    One is m1 + m2. The others are m3 times m1 or m2 over m1 + m2, M times one of these, and twice
    the root of m1 m2 m3 M over (m1 + m2)^2, which is shown as a square. The scales are rounded, so
    this is off by a share of 2^-60, which the room in the next theorem covers.
    """
    m1, m2, m3 = (unknown(f"m{i}", above=0) for i in (1, 2, 3))
    pair, every = m1 + m2, m1 + m2 + m3
    return (
        show(pair <= every)
        and show(m3 * m1 <= every * pair)
        and show(every * m1 <= every * pair)
        and show(m1 * m2 * m3 * every <= every**2 * pair**2, using=[m1 - m2, m1 * m2 <= pair**2])
    )


@theorem
def the_linear_part_fits_its_room():
    """The last check of `_solve`: n * (sum of `sizes`) * `tops` stays below 2^31.

    `fifth` is the sum of the coefficients of |a|^-5, found like `cube` before. So the tides
    3 a a^T / |a|^5 - 1 / |a|^3 have a sum of at most 3 (17/16)^2 (3/2) + 5/4, over r^3. Three pairs
    and h^2 M make that at most 1/200 for a part of the matrix. With at most 8 rows, the next
    coefficient of Y is at most 8/200 of the largest so far, and some rounding.
    """
    moved, fifth, next_fifth = unknown("moved"), unknown("fifth"), unknown("fifth next")
    top, more = unknown("top"), unknown("top next")
    part = 3 * _SAFE * (3 * exact("17/16") ** 2 * exact("3/2") + exact("5/4"))
    with given(moved >= 0, moved <= exact("1/16")):
        powers = repeats(
            [(fifth, next_fifth)],
            start=[(fifth, 1)],
            keeps=[fifth >= 0, fifth <= exact("3/2")],
            new=[next_fifth],
            each=[next_fifth >= 0, next_fifth <= 1 + exact("5/2") * (2 * moved + moved**2) * fifth],
            using=[
                moved**2 <= moved / 16,
                (2 * moved + moved**2) * fifth <= exact("33/256") * fifth,
            ],
        )
    tops = repeats(
        [(top, more)],
        start=[(top, 1)],
        keeps=[top >= 0, top <= 1],
        new=[more],
        each=[more >= 0, more <= exact("8/200") * top + exact("1/4")],
    )
    return (
        the_weights_of_the_tides_are_at_most_all_the_masses()
        and powers
        and tops
        and part <= exact("1/200")
        and 8 * 8 * 8 * part < 2**31
    )


def _power_is_off(square, other, odd, start=0, floors=0):
    """What `_power_gap` gives for a safe step, if S is off by `square` in all it needs.

    `other` bounds the dropped orders of S W. S is at most 17/16, and at least 1/1.08, of its start.
    """
    inverse = exact("1.08")
    root = {3: exact("1.13"), 5: exact("1.22"), 7: exact("1.31")}  # inverse^(n / 2) is below these.
    if not all(inverse**n <= x**2 for n, x in root.items()):
        raise ChemError("the roots are too small")
    most = {3: exact("1.04"), 5: exact("1.1")}[odd]  # S^(odd / 2 - 1)
    if not exact("17/16") ** (odd - 2) <= most**2:
        raise ChemError("the powers are too small")
    missing = floors + odd * other
    return root[odd] * (start + most * missing / 2) + exact(odd) / 2 * root[odd + 2] * square


@theorem
def a_safe_step_has_a_good_linear_part():
    """`linear_place + linear_pace` is below 1/4 for a safe step, so it is not refused for that.

    Everything is in terms of the distance at the start. An arrow has a sum of |a_k| 8^k of at most
    17/16, |a|^2 at most 1 + 33/256, |a|^-3 at most 5/4, and |a|^-5 at most 3/2, as shown above.
    What is left out of one of these, or of a product, starts at order 2 or later. So it is at most
    1/64 of the sum of its orders past 0. The numbers follow `_bound_pulls`, `_tides`, and `_solve`
    line by line. `tiny` is more than all rounding, with enough bits. Each number grows with
    those it is made of. So one case, the largest, is enough.
    """
    tiny, two = exact("1/10000"), exact("3/2")  # more than the root of 2
    arrow, square, cube, fifth = exact("17/16"), exact("289/256"), exact("5/4"), exact("3/2")

    def dropped(one, other):
        return (one * other - 1) / 64 + tiny

    gap = dropped(arrow, arrow)
    arrow_gap = (arrow - 1) / 64 + tiny
    square_gap = (square - 1) / 64 + tiny + gap
    cube_gap = (cube - 1) / 64 + tiny + _power_is_off(gap, dropped(square, cube), 3, tiny, tiny)
    fifth_gap = _power_is_off(square_gap, dropped(square, fifth), 5, tiny, tiny)
    longest, fifth_most = exact("1.03"), exact("1.22")
    over = two * dropped(arrow, fifth) + arrow_gap * (fifth_most + fifth_gap) + longest * fifth_gap
    tide = two * dropped(arrow, arrow * fifth) + arrow_gap * (longest * fifth_most + over)
    tide = (tide + longest * over) * 3 + cube_gap
    # Four parts of at most h^2 M / r^3 have a root of squares of at most twice that.
    whole = 3 * (2 * _SAFE * tide + tiny)
    # `sizes` are at most 1/200 over 8^k, and `each` is at most 12, for up to 8 rows.
    sizes = 8 * exact("1/200") * exact("8/7")
    tops = 2 + 12 * sizes
    return (
        the_linear_part_fits_its_room()
        and arrow**2 == square
        and 1 - exact("33/2048") - square_gap - gap - tiny >= 1 / exact("1.08")
        and 1 + exact("33/2048") + gap + tiny <= longest**2
        and 2 * tiny + sizes * tops + whole * tops < exact("1/4")
    )


@theorem
def a_safe_step_has_a_small_gap():
    """`pulls` is at most `guard` // 2 for a safe step, if enough orders were worked out.

    After a try is refused for its gap, there are at least 7 b / 24 orders. The exact coefficients
    past those add up to at most `tail`, which is 2^(b/8) units. So the gap is made of `tail` and of
    n orders of rounding. Both are counted as `e` here: tail + n units. In units of its own pair, an
    order of an arrow is off by at most 16 units, over all directions and with the length of at
    least 1/2. From `rounding_stays_below_two_units`, one of |a|^2 is off by 88, and one of W by
    420.
    The sums are those of the theorem before, and now nothing is left of the part 1 in 64.

    The result is at most 4 e for the three pairs, as h^2 M / r^3 is at most 1/4096. `force` is at
    most M `unit`. The last line has `part` for 2^(b/8). `bits` of two bounds can differ by 1 more
    than their logarithms do, and `guard` // 2 is more than b / 8 - 1. So a fourth of it is enough.
    """
    arrow, square, cube = exact("17/16"), exact("289/256"), exact("5/4")

    def dropped(one, off, other, wrong):
        # With n units below 1 / 10000, what two errors give together is at most 1 part more.
        return one * other + off * other + one * wrong + 1

    square_gap = 4 + 4 * dropped(arrow, 16, arrow, 16)
    cube_gap = _power_is_off(square_gap, dropped(square, 88, cube, 420), 3, 4, 8)
    gap = 8 + 4 * dropped(arrow, 16, cube, 420) + exact("1.03") * cube_gap
    m1, m2, m3 = (unknown(f"m{i}", above=0) for i in (1, 2, 3))
    force = show(m1 * m2 * (m1 + m2) <= (m1 * m2 + m1 * m3 + 4 * m2 * m3) * (m1 + m2 + m3))
    part, orders = unknown("2^(b/8)"), unknown("n", above=0)
    with given(part >= 32, orders >= 32):
        last = show(
            4 * (part + orders) <= part / 4 * orders, using=[(part - 32) * (orders - 32) >= 0]
        )
    return force and last and 3 * _SAFE * gap <= 4


@theorem
def a_safe_step_is_never_too_long():
    """All places that raise `_Long`: the orders in `_expand`, `least` and `stiff` in
    `_bound_pulls`, the long numbers of `_solve`, and the two new ones in `_one`.

    One try can be refused although it is safe: if its gap was too large, the next one has enough
    orders.
    """
    return (
        the_program_leaves_room_for_many_orders()
        and few_orders_are_added()
        and a_coefficient_of_a_power_has_a_small_share()
        and a_safe_step_moves_each_arrow_little()
        and rounding_stays_below_two_units()
        and a_safe_step_needs_few_orders()
        and a_safe_step_keeps_bodies_apart()
        and a_safe_step_is_not_stiff()
        and the_linear_part_fits_its_room()
        and a_safe_step_has_a_good_linear_part()
        and a_safe_step_has_a_small_gap()
    )


# --- 4. So steps have a least length. `log` is 256 times the logarithm of a step to the base 2. ---

_safe, _floor = unknown("safe"), unknown("floor")


@theorem
def a_step_is_close_to_its_logarithm():
    """`_as_step` is at least 2^(log / 256), and at most 17/16 of it. `_log` is at most 24 too low.

    These are all the cases, since only the part of `log` below 256 counts, and the first 9 bits of
    a number. So a step is safe if 17/16 of 2^(log / 256) is. The largest such `log` is `safe`.
    """
    steps = all(
        256**256 * 2**part <= (256 + part) ** 256
        and (16 * (256 + part)) ** 256 <= (17 * 256) ** 256 * 2**part
        for part in range(256)
    )
    logs = all(
        2 ** (7 * 256 + x) <= x**256 and (x + 1) ** 256 <= 2 ** (7 * 256 + x + 24)
        for x in range(256, 512)
    )
    return steps and logs


@theorem
def a_safe_step_is_followed_by_a_longer_try():
    """`_rate` is at most -768 for a safe step, so `self.next` is at least `log` + 168.

    `first` is 256 log2 of the largest part of an arrow. With up to four directions that is at least
    half of its length. So coefficient j is below 1/6 of it over 8^j, rounding included, and
    256 log2 of that is at most first - 640 - 768 j.
    """
    first, found, start, j = unknown("first"), unknown("found"), unknown("start"), unknown("j")
    case = [j == 2, first == 0, start == 0, found == -2400]
    with given(j >= 2, found <= first - 640 - 768 * j, start >= first - 24, example=case):
        return (
            a_safe_step_moves_each_arrow_little()
            and show(found - start <= -768 * j)
            and min(-600 + 768, 256) == 168
        )


@theorem
def no_step_is_shorter_than_a_floor():
    """`floor` is the first guess, or `safe` - 256 if that is less. No step is below it by over 160.

    `log` is where the tries start, and `taken` the one that was taken. There are four cases, two
    of them under 2. Each keeps the same claim, so any mix of them does.

    1. The first try was taken, and was safe. The next one starts higher.
    2. A safe try was taken after one that was refused. That one was too long and not safe, or it
       was safe and had too few orders. This happens once in a step, by
       `a_safe_step_is_never_too_long`. So `taken` is at least log - 160, or safe - 320. The next
       tries start 168 above it.
    3. The one that was taken was not safe. `_rate` may cut it by half.

    As `floor` depends on d, V, M, and the start alone, so does the least length of a step. Nothing
    in `step` forces a least length: it comes from the motion.
    """
    log, taken, turn, first = (unknown(x) for x in ("log", "taken", "turn", "first"))
    cases = (
        [taken >= log, turn >= 168],
        [taken >= log - 160, turn >= 168],
        [taken >= _safe - 320, turn >= 168],
        [taken > _safe, turn >= -256],
    )
    with given(first >= _floor, _floor <= _safe - 256):
        kept = all(
            repeats(
                [(log, taken + turn)],
                start=[(log, first)],
                keeps=[log >= _floor],
                new=[taken, turn],
                each=case,
            )
            for case in cases
        )
        with given(log >= _floor):
            for case in cases:
                with given(*case):
                    kept = kept and show(taken >= _floor - 160)
    return a_step_is_close_to_its_logarithm() and a_safe_step_is_followed_by_a_longer_try() and kept


@theorem
def a_taken_step_has_a_greatest_length():
    """`stiff` < 12 says that h^2 (m_i + m_j) <= 6 r^3 for each pair.

    Until T no distance is above some R, as speeds are at most V. So h^2 is at most 6 R^3 over the
    mass of a pair, for any number of bits. The first guess does not depend on them either.
    """
    far, most = unknown("r", above=0), unknown("R", above=0)
    pair = unknown("pair", above=0)
    with given(far <= most, _h**2 * pair <= 6 * far**3):
        return show(_h**2 * pair <= 6 * most**3, using=[far**2 <= most**2, far**3 <= most**3])


@theorem
def enough_bits_make_enough_tries():
    """The tries start at most 256 above the last taken step, so at most `top` + 256.

    The first of them that is safe is the one after (top + 256 - safe) / 160 others, at the latest.
    One more can be needed for its orders. So there are enough tries if 40 + b / 16 is more than
    that. Both `top` and `safe` are known before the bits are chosen.
    """
    top, tries, bits = unknown("top"), unknown("tries"), unknown("b", above=0)
    with given(bits >= (top - _safe) / 10, tries >= 40 + bits / 16 - 1):
        return show(top + 256 - 160 * (tries - 2) <= _safe)


@theorem
def enough_steps_pass_any_time():
    """n steps of at least `least` cover at least n times that, so T or more if n >= T / least."""
    passed, steps, h = unknown("passed"), unknown("n"), unknown("h now")
    least, goal = unknown("least", above=0), unknown("T")
    covered = repeats(
        [(passed, passed + h), (steps, steps + 1)],
        start=[(passed, 0), (steps, 0)],
        keeps=[passed >= steps * least],
        new=[h],
        each=[h >= least],
    )
    with given(passed >= steps * least, steps >= goal / least):
        return covered and show(passed >= goal, using=[steps * least >= goal])


# --- 5. Enough bits. ---


@theorem
def a_step_stretches_an_error_by_at_most_this():
    """`_grown` with `stiff` below 12: its stretch is at most 19, so both parts add up to 247."""
    place, pace = unknown("place", above=0), unknown("pace", above=0)
    stiff = unknown("stiff", above=0)
    stretch = 1 + stiff / 2 + stiff**2 / 12
    with given(stiff <= 12):
        both = stiff * place + place + 2 * pace
        return show(stretch <= 19, using=[stiff**2 <= 12 * stiff]) and show(
            stretch * both <= 247 * (place + pace),
            using=[
                stretch <= 19,
                both <= 13 * (place + pace),
                stretch * both <= 19 * both,
            ],
        )


@theorem
def the_gap_of_a_taken_step_falls_with_the_bits():
    """A step is refused if `pulls` is above `guard` // 2, which is at most b / 8.

    `bits` of a bound is at least its logarithm, and at most 1 more. So the gap is at most
    2^(b/8) * 4 n units, with n orders. The other new errors are n + 2 units for places, and n + 1
    for velocities times h, which is at most H. Together they are `new`. A unit is 2^-b here, times
    `unit`. And n is at most b.
    """
    gap, part, unit, orders = (unknown(x, above=0) for x in ("gap", "2^(b/8)", "unit", "n"))
    longest, bits = unknown("H", above=0), unknown("b", above=0)
    with given(part >= 1, orders >= 2, orders <= bits, gap <= part * 4 * orders * unit):
        new = unit * (orders + 2) + unit * longest * (orders + 1) + gap
        each = unit * orders
        return show(
            new <= (6 + 2 * longest) * unit * bits * part,
            using=[
                unit * (orders + 2) <= 2 * each,
                unit * longest * (orders + 1) <= 2 * longest * each,
                each <= unit * bits,
                each * part <= unit * bits * part,
                unit * bits <= unit * bits * part,
                longest * each <= longest * unit * bits,
                longest * unit * bits <= longest * unit * bits * part,
            ],
        )


@theorem
def the_map_of_a_taken_step_has_a_bound():
    """The matrix M of `_push` makes no error over 988 times as large, whatever the step.

    Y solves the linear equations up to defects of at most `linear_place` and `linear_pace` for each
    unit of error, which is below 1 together. So `_grown` bounds Y e too, with |e| for each part at
    the start, and |e| more. And a sum of squares of rows grows by at most the square of that.
    """
    size, place, pace = unknown("|e|", above=0), unknown("place"), unknown("pace")
    total, moved = unknown("sum |v|^2"), unknown("sum |M v|^2")
    part, after, most = unknown("|v|^2"), unknown("|M v|^2"), unknown("|M|^2", above=0)
    with given(place <= 2 * size, pace <= 2 * size):
        one = show(247 * (place + pace) <= 988 * size)
    return (
        a_step_stretches_an_error_by_at_most_this()
        and one
        and repeats(
            [(total, total + part), (moved, moved + after)],
            start=[(total, 0), (moved, 0)],
            keeps=[moved <= most * total],
            new=[part, after],
            each=[after <= most * part],
        )
    )


@theorem
def the_bend_of_a_taken_step_has_a_bound():
    """`bend * reach * reach` is at most reach / 4.

    For a pair it is 3 (h^2 (m_i + m_j) / r^3) (sqrt(light) reach / r) reach, as sqrt(light) times
    `force` is m_i + m_j. The first is at most 6 by `stiff`, and the second below 1/256 by the test
    in `_one`.
    """
    stiff, share, reach = unknown("h^2 m / r^3"), unknown("share"), unknown("reach", above=0)
    with given(stiff >= 0, stiff <= 6, share >= 0, share <= exact("1/256")):
        one = show(stiff * share <= exact("6/256"), using=[stiff * share <= stiff / 256])
    bends = unknown("stiff * share")
    with given(bends <= exact("6/256")):
        return one and show(3 * 3 * bends * reach <= reach / 4)


@theorem
def what_a_taken_step_adds_has_a_bound():
    """`_grown(in_place, in_pace, stiff)` is at most 15561 (s + q), over both of its parts.

    s is `place` + `pace`, and q all that is new, which is `new` in
    `the_gap_of_a_taken_step_falls_with_the_bits`.
    `reach` is at most 247 (s + q). The linear part adds at most s, and the bend reach / 4.
    """
    s, q = unknown("s", above=0), unknown("q", above=0)
    reach, bend, added = unknown("reach"), unknown("bend"), unknown("added")
    with given(reach <= 247 * (s + q), bend <= reach / 4, added <= 247 * (q + s + bend)):
        return show(added <= 15561 * (s + q))


@theorem
def a_taken_step_makes_the_ellipsoid_larger_by_a_factor():
    """The factor B is 2^26, whatever the step.

    X is a number such that the diagonal of `errors` adds up to at most X^2. It never falls.

    1. `_rescale` makes h up to 17/8 times as long. That and its cuts are below 5 X^2 together.
    2. `_sizes` then gives s <= 7 X, as `loose` is below 2.
    3. `_push` moves the ellipsoid. With |M| <= 988 in the mass norm, and `loose`, and 2^-13 more,
       that is at most 2 * 1976^2 * 5 X^2.
    4. `_widen` adds 2 (2^13 + 1) times the square of what is added, for each of up to 8 directions.
       That is below 2^18 times its square.
    5. Cuts are below X^2: the largest part keeps 2 `thin` + 16 bits, and `thin` is at least 64. At
       the start a unit is 2^-64 of the square of the first error, and that error is in q.
    """
    size, q = unknown("X", above=0), unknown("q", above=0)
    s, added = unknown("s", above=0), unknown("added", above=0)
    square = unknown("X^2 next")
    with given(s <= 7 * size, added <= 15561 * (s + q)):
        most = show(added <= 15561 * (7 * size + q))
    with given(
        added <= 15561 * (7 * size + q),
        square <= 2 * 1976**2 * 5 * size**2 + 2**18 * added**2 + size**2,
    ):
        return most and show(
            square <= (2**26 * (size + q)) ** 2,
            using=[added**2 <= (15561 * (7 * size + q)) ** 2, size * q >= 0],
        )


@theorem
def no_digits_are_dropped_while_the_error_is_small():
    """`_shorten` drops nothing while the error is below 2^(-3 b / 4) `unit`. So a unit stays 2^-b.

    Here `size` and `unit` are `bits` of these. With c = b / 8 rounded down, `place` + `pace` is at
    most 7 `unit` / 2^(6 c), so `size` is at most unit - 3 b / 4 + 10. `less` has to be 8 for
    anything to be dropped. `guard` is b // 4.
    """
    bits, guard, unit, size = (unknown(x) for x in ("b", "guard", "unit", "size"))
    with given(guard >= bits / 4 - 1, size <= unit - 3 * bits / 4 + 10):
        return show(bits - (guard + 8 + unit - size) < 8)


@theorem
def an_error_grows_by_a_factor_a_step():
    """If a step makes at most B (error + A) of the error, then n steps make at most A (2 B)^n.

    The error starts at A or less. A is the q of the theorems before, which is the same at each
    step.
    """
    error, growth, more = unknown("error"), unknown("(2 B)^n"), unknown("error next")
    factor, added = unknown("B"), unknown("A", above=0)
    with given(factor >= 1):
        return repeats(
            [(error, more), (growth, growth * 2 * factor)],
            start=[(error, added), (growth, 1)],
            keeps=[growth >= 1, error <= added * growth],
            new=[more],
            each=[more <= factor * (error + added)],
            using=[
                added * growth >= added,
                factor * (error + added) <= factor * 2 * added * growth,
                factor * growth >= growth,
            ],
        )


@theorem
def a_power_of_two_outgrows_a_square():
    """2^c >= c^2, for c from 4 up."""
    b, power = unknown("c"), unknown("2^c")
    return repeats(
        [(b, b + 1), (power, 2 * power)],
        start=[(b, 4), (power, 16)],
        keeps=[b >= 4, power >= b**2],
        using=[b**2 >= 4 * b],
    )


@theorem
def enough_bits_outlast_any_number_of_steps():
    """Let c be b / 8 rounded down, and p = 2^c. From c = C G on, the error is at most 1 / p^6.

    What a step adds is at most C c 2^(b/8) / 2^b, by `the_gap_of_a_taken_step_falls_with_the_bits`,
    so at most C c p / p^8, with another C. G is (2 B)^n for the n steps that are needed. Neither
    depends on the bits. And 1 / p^6 is at most 2^(6 - 3 b / 4), so `_shorten` drops nothing. It is
    also as small as one likes: at most `most` as soon as c is 1 / most.
    """
    c, part = unknown("c", above=0), unknown("p", above=0)
    size, growth, most = (unknown(n, above=0) for n in ("C", "G", "most"))
    with given(part >= c**2, size * growth <= c, c >= 1, c >= 1 / most):
        small = show(
            size * growth * c * part <= part**2,
            using=[size * growth * c <= c**2, size * growth * c <= part],
        )
        tiny = show(
            most * part >= 1, using=[most * c >= 1, c**2 >= c, part >= c, most * part >= most * c]
        )
    with given(part >= 1, size * growth * c * part <= part**2):
        error = show(size * c * part / part**8 * growth <= 1 / part**6)
    return (
        an_error_grows_by_a_factor_a_step()
        and a_power_of_two_outgrows_a_square()
        and small
        and tiny
        and error
    )


@theorem
def a_taken_step_keeps_a_distance_from_collisions():
    """`least` of a taken step is above some number that does not depend on the bits.

    `stiff` < 12 says that h^2 (m_i + m_j) <= 6 least^(3/2) in the units of the run, and no try that
    can be taken is shorter than the floor. Here `root` is the root of `least`.
    """
    root, least_h, pair = (unknown(x, above=0) for x in ("root", "least h", "pair"))
    with given(_h >= least_h, _h**2 * pair <= 6 * root**3):
        return show(
            root**3 >= least_h**2 * pair / 6,
            using=[_h**2 >= least_h**2, _h**2 * pair >= least_h**2 * pair],
        )


@theorem
def the_linear_part_is_not_lost():
    """`_tides` raises `_Lost` if what it leaves out of |a|^2 is as large as `least`. It is not.

    - The bend in `_range` is below the least value of the polynomial, or the step was too long. So
      the orders from f on add up to at most 512 `most` / (f (f - 1)), with `most` for the largest
      |a|^2 up to T. `few` starts at thin / 4 + 4 and falls by at most 1 a step, so f grows with the
      bits. If there are fewer orders than that, none is left out.
    - `square_gap` is at most the gap of the pulls over some `share`, as `cube_gap` counts it and is
      in there times h^2 `force` |a|. So it falls with the bits.

    `low` is the number of the theorem before.
    """
    tail, most, low = unknown("tail"), unknown("most", above=0), unknown("low", above=0)
    orders, gap, share = unknown("f (f - 1)", above=0), unknown("gap"), unknown("share", above=0)
    lost, floors, least = unknown("square gap"), unknown("floors"), unknown("least")
    few, steps, start = unknown("few"), unknown("n"), unknown("few at the start")
    more = unknown("few next")
    with given(tail * orders <= 512 * most, orders >= 2048 * most / low):
        short = show(tail <= low / 4, using=[orders * low >= 2048 * most])
    with given(lost * share <= gap, gap <= share * low / 4):
        small = show(lost <= low / 4)
    with given(tail <= low / 4, lost <= low / 4, floors <= low / 4, least >= low):
        left = show(least - (tail + lost + floors) > 0)
    return (
        a_taken_step_keeps_a_distance_from_collisions()
        and repeats(
            [(few, more), (steps, steps + 1)],
            start=[(few, start), (steps, 0)],
            keeps=[few >= start - steps],
            new=[more],
            each=[more >= few - 1],
        )
        and short
        and small
        and left
    )


@theorem
def a_small_error_passes_the_checks():
    """`_one` raises `_Lost` unless |reach|^2 light / |a|^2 is below 1 / 256^2.

    `reach` is at most 247 (s + q), which falls with the bits. `root` squared is at least `light`,
    and `low` squared at most `least`, by the theorems before. `_expand` raises `_Lost` unless an
    arrow has 16 bits, so 2^b has to be 2^16 / d. This is for any step, safe or not. So a try that
    is too long raises `_Long`, and never `_Lost`.
    """
    reach, root, low = unknown("reach", above=0), unknown("root", above=0), unknown("low", above=0)
    least, light, far = unknown("least"), unknown("light"), unknown("far")
    floor, power = unknown("d", above=0), unknown("2^b", above=0)
    with given(light >= 0, light <= root**2, least >= low**2, reach * root <= low / 512):
        wide = show(
            reach**2 * light * 256**2 < least,
            using=[
                reach**2 * light <= reach**2 * root**2,
                (reach * root) ** 2 <= low**2 / 512**2,
            ],
        )
    case = [floor == 1, far == 1, power == 2**16]
    with given(far >= floor, power >= 2**16 / floor, example=case):
        return wide and show(far * power >= 2**16, using=[floor * power >= 2**16])


@theorem
def a_step_adds_an_error_that_falls_with_the_bits():
    """B is 2^26, and what is added falls with the bits. Neither asks for a step to be safe."""
    return (
        the_gap_of_a_taken_step_falls_with_the_bits()
        and the_map_of_a_taken_step_has_a_bound()
        and the_bend_of_a_taken_step_has_a_bound()
        and what_a_taken_step_adds_has_a_bound()
        and a_taken_step_makes_the_ellipsoid_larger_by_a_factor()
        and no_digits_are_dropped_while_the_error_is_small()
    )


@theorem
def a_run_with_too_few_bits_ends():
    """`fate` tries one number of bits after the other. So those before the right one have to end.

    With the third change a run has at most 2^16 `guard` steps, and each step a known number of
    tries. That does not stop the run that reaches T: it needs n steps, and 2^14 b - 2^16 >= n.

    The limit hardly costs anything. `_push` makes the squares of the ellipsoid 1 + 2^-13 times as
    large as the motion does, and the motion keeps volumes. So b bits should be used up long before.
    """
    tries, steps, each, limit = (unknown(x) for x in ("all tries", "n", "tries", "limit"))
    most = unknown("most tries", above=0)
    ends = repeats(
        [(tries, tries + each), (steps, steps + 1)],
        start=[(tries, 0), (steps, 0)],
        keeps=[tries <= most * steps],
        new=[each],
        each=[each <= most],
    )
    guard, bits = unknown("guard"), unknown("b")
    case = [steps == 1, bits == 160, guard == 40, limit == 2**16 * 40]
    with given(
        guard >= bits / 4 - 1, bits >= steps / 2**14 + 4, limit == 2**16 * guard, example=case
    ):
        return ends and show(limit >= steps)


# --- All of it. ---


@theorem
def a_motion_ends_only_in_a_collision():
    """If nothing collides up to a time T, then all distances stay above some d > 0 until then."""
    return sorry(
        "known: a motion of three bodies goes on until two of them meet (Painleve, 1897), and a "
        "distance that changes without a jump, and is never 0 from 0 to T, has a least value there"
    )


@theorem
def steps_reach_every_time():
    """If nothing collides up to a time T, some number of bits takes a run past T.

    This is for the program as it is now, with all five changes. Take d from
    the first theorem, then V and the greatest distance, then `safe`, then the least and the
    greatest step, then n = T / least + 1, then G = (2 B)^n, and last the bits. None of these
    depends on one that comes later. While the error is small all of this holds for the next
    step, and the bits keep it small for n steps.
    """
    return (
        a_motion_ends_only_in_a_collision()
        and energy_bounds_the_speeds()
        and one_length_is_always_safe()
        and a_safe_step_is_never_too_long()
        and no_step_is_shorter_than_a_floor()
        and a_taken_step_has_a_greatest_length()
        and enough_bits_make_enough_tries()
        and enough_steps_pass_any_time()
        and a_step_adds_an_error_that_falls_with_the_bits()
        and enough_bits_outlast_any_number_of_steps()
        and the_linear_part_is_not_lost()
        and a_small_error_passes_the_checks()
        and a_run_with_too_few_bits_ends()
    )


@theorem
def steps_reach_every_time_when_the_floor_is_given():
    """The same as `steps_reach_every_time`, for distances that are all at least d, given.

    In `general_theorem` no two bodies come within d of each other before a hit ends the motion.
    So there d is given, and is the floor. The fact that a continuous distance, never 0, has a
    least value on a closed stretch (`a_motion_ends_only_in_a_collision`) is not needed, and is
    not called here. The steps after it are those of `steps_reach_every_time`, one for one.

    What is left of that sorry is that the motion goes on until two meet. Here the motion is
    given: for all time in a clean escape, and in `settled_by_proof` by
    `a_motion_goes_on_while_it_stays_apart`. The `d` of `energy_bounds_the_speeds` and of
    `one_length_is_always_safe` is that d, or d / 2 for the run (see `few_steps_pass_any_time`).
    That these `d` are one number is joined by hand: the names are private to each theorem.
    """
    return (
        energy_bounds_the_speeds()
        and one_length_is_always_safe()
        and a_safe_step_is_never_too_long()
        and no_step_is_shorter_than_a_floor()
        and a_taken_step_has_a_greatest_length()
        and enough_bits_make_enough_tries()
        and enough_steps_pass_any_time()
        and a_step_adds_an_error_that_falls_with_the_bits()
        and enough_bits_outlast_any_number_of_steps()
        and the_linear_part_is_not_lost()
        and a_small_error_passes_the_checks()
        and a_run_with_too_few_bits_ends()
    )
