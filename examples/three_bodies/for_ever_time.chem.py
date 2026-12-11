"""Steps reach every time: the time that they cover does not stop short.

A part of `for_ever.chem.py`, which says how the parts fit together. It is about the faster solver,
`three_body_ellipsoid`, and rests on no Lean. A step that nobody has shown is a `sorry`.

**For the program as it is, the claim is false.** Two limits in it do not grow with the bits:

- `_range` keeps 64 bits, and takes up to k (k - 1) / 512 units off for order k. With 2^25 orders
  that is more than a distance of 1. No step with so many orders is taken, however calm the motion.
- `_tune` asks for more orders while the gap of the pulls is over 2^14 units. Rounding alone adds
  units for each order. So with many bits it asks for more at each step, until only shorter steps
  are left. The least step then depends on the bits.

`the_program_leaves_room_for_many_orders` has the case for each, and a small change that mends it.
The rest is about the program with both changes.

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

The program keeps numbers in other units than those here, and the theorems are about formulas. That
the program computes these formulas is by hand, and each docstring says how. Bodies move in at most
four directions here.
"""

from chemlean import *

_EIGHT = range(9)


# --- What the program has to change first. ---


def _range_as_it_is(series, bits, more=0):
    """The lines of `_range` in `three_body_ellipsoid`, where `more` is 0, with the change."""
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
        _range_as_it_is([one] + [0] * (n - 1), 64) == one - _taken_off(n) for n in (3, 50, 1000)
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
    better = _range_as_it_is([one] + [0] * (many - 1), 64, 3 * many.bit_length())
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
    """The two changes. Until they are made, the goal of this file does not hold for the program.

    With both, the 24 theorems of `three_body_ellipsoid` still passed in a copy.
    """
    return (
        a_range_fails_with_many_orders()
        and more_room_mends_the_range()
        and orders_are_added_until_a_step_is_refused()
        and sorry(
            "two changes in three_body_ellipsoid: `_range` works with 3 * len(series).bit_length() "
            "more bits and rounds its answer out to 2^-64; `_one` takes count.bit_length() off the "
            "first argument of `_tune`"
        )
    )


@theorem
def few_orders_are_added():
    """With the change, `later` has a bound L that does not depend on the bits.

    It grows only if the gap is above 2^14 units for each order. Rounding gives fewer. What else is
    in the gap are the orders left out. They start after 2 + later orders of at most 3 units each,
    in a series that falls by a fixed share an order, as the step was taken.
    """
    return sorry(
        "for the changed program: some L, the same for any number of bits, such that after any "
        "taken step with later >= L the gap of the pulls is at most 2^14 units an order"
    )


# --- 1. Speeds. ---


@theorem
def energy_bounds_the_speeds():
    """While all distances are at least d, the energy of motion T is at most E + (sum of k) / d.

    Here k is G m_i m_j for each pair, and E = T - (sum of k / r) is the energy without the motion
    of the centre. `their_own_energy_never_changes` in `proof_of_the_facts` shows that E stays. T is
    the sum of m_i m_j |v_ij|^2 / (2 M). So |v12|^2 <= 2 (m1 + m2) T / (m1 m2), and the same for
    each pair. This is for one direction, and the squares of all directions add up.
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
    off at most rest / 32 / 512 for its bend. All rounding is in `tiny`, which falls with the bits.
    With `few` at 8 or more, `_tides` drops at most rest / 8^8. So neither check fails.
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
            and show(low - rest / 8**8 - tiny >= exact("7/8"))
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


@theorem
def a_safe_step_is_never_too_long():
    """All places that raise `_Long`: the orders in `_expand`, `least` and `stiff` in
    `_bound_pulls`, and the long numbers of `_solve`.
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
def a_safe_step_is_not_followed_by_a_shorter_one():
    """`_rate` is at most -600 for a safe step, so `self.next` is not below `log`.

    `first` is 256 log2 of the largest part of an arrow. With up to four directions that is at least
    half of its length. So coefficient j is below 1/6 of it over 8^j, rounding included, and
    256 log2 of that is at most first - 640 - 768 j.
    """
    first, found, start, j = unknown("first"), unknown("found"), unknown("start"), unknown("j")
    case = [j == 2, first == 0, start == 0, found == -2400]
    with given(j >= 2, found <= first - 640 - 768 * j, start >= first - 24, example=case):
        return a_safe_step_moves_each_arrow_little() and show(found - start <= -600 * j)


@theorem
def no_try_goes_far_below_a_safe_step():
    """A try is shortened by 160 only if it was too long, so only if `log` was above `safe`."""
    log, first = unknown("log"), unknown("first")
    with given(_floor <= first, _floor <= _safe - 160):
        return repeats(
            [(log, log - 160)], start=[(log, first)], keeps=[log >= _floor], each=[log > _safe]
        )


@theorem
def no_step_is_shorter_than_a_floor():
    """`floor` is the first guess, or `safe` - 256 if that is less. No step is below it.

    `log` is where the tries start, and `taken` the one that was taken, which is at least `floor` by
    the theorem before. The first case is a step that was safe, and the second one that was not.
    Each keeps the same claim, so any mix of them does. `turn` is what `step` adds for the next.

    As `floor` depends on d, V, M, and the start alone, so does the least length of a step. `_rate`
    may cut a step that was not safe by half, so a half of the safe length is the most that can be
    said. Nothing in `step` forces a least length: it comes from the motion.
    """
    log, taken, turn = unknown("log"), unknown("taken"), unknown("turn")
    first = unknown("first")
    with given(first >= _floor, _floor <= _safe - 256):
        safe, long = (
            repeats(
                [(log, taken + turn)],
                start=[(log, first)],
                keeps=[log >= _floor],
                new=[taken, turn],
                each=[taken >= _floor, *case],
            )
            for case in ([turn >= 0], [taken > _safe, turn >= -256])
        )
    return (
        a_step_is_close_to_its_logarithm()
        and a_safe_step_is_not_followed_by_a_shorter_one()
        and no_try_goes_far_below_a_safe_step()
        and safe
        and long
    )


@theorem
def a_taken_step_moved_no_pair_by_much_more_than_its_distance():
    """What the next theorem needs of the step before.

    From `least` > 0 the bend is below |a|^2 at the end. So |h v|^2 is at most 256 |a|^2 there, if
    the bodies did not pull. With the pull the number is larger, and not worked out.
    """
    return sorry(
        "at the end of a step that passed all checks, h times the speed of a pair is at most 2^12 "
        "times its distance, for each pair, from `least` > 0, `stiff` < 12, and the end of _expand"
    )


@theorem
def forty_tries_are_enough():
    """After a step of length h, the last of 40 tries is safe. Otherwise `step` raises `_Lost`, with
    any number of bits.

    The first try is at most 2 * 17/16 as long as the step before, and the last one is 39 * 160 /
    256 halvings shorter. Together that is below 2^-23 of h. The step before passed `stiff` < 12, so
    h^2 (m_i + m_j) <= 6 r^3 at its end for the closest pair, with `pair` for its sum of masses.
    Here that pair has to have at least 2^-31 of all the mass, and h has to be at most 2^23 times
    the `time` of the run.

    The first step of all starts from `_guess`, a quarter of the least time in which two could meet.
    """
    pair, far, v = unknown("pair", above=0), unknown("far", above=0), unknown("v")
    last = _h / 2**23
    halvings = exact("17/8") ** 256 * 2 ** (23 * 256) <= 2 ** (39 * 160)
    with given(_near > 0, _every <= 2**31 * pair, _h**2 * pair <= 6 * _near**3):
        calm = show(
            last**2 * _every <= _SAFE * _near**3, using=[_h**2 * _every <= _h**2 * 2**31 * pair]
        )
    with given(_h * v <= 2**12 * far):
        slow = show(last * v <= far / 256)
    return (
        a_taken_step_moved_no_pair_by_much_more_than_its_distance() and halvings and calm and slow
    )


@theorem
def forty_tries_are_enough_in_the_other_cases():
    """The same for a close pair with less than 2^-31 of all the mass, and after a very long step.

    A heavy third body pulls both alike, and `a_safe_step_moves_each_arrow_little` does not count on
    that. Pairs with 2^-10 to 2^-80 of the mass took one try for each of 60 steps. After bodies went
    far apart, a step can be long in the `time` of the run. Then `_expand` multiplies the floor of a
    velocity by it, which is below one unit only from some order on.
    """
    return sorry(
        "two cases. Light pairs: with m3 |pull 13 - pull 23| bounded by the tides, 2 m3 r12 / r^3, "
        "in place of the sum of both pulls, h is safe if h^2 (m_i + m_j) / r_ij^3 is small for "
        "each pair on its own. Steps over 2^23 `time`: with enough bits, h / (k + 2) is below 1/2 "
        "long before the orders end, and the rounding of the first orders dies out"
    )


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
def an_error_grows_by_a_factor_a_step():
    """If a step makes at most B error + A of the error, then n steps make at most A (B + 1)^n."""
    error, growth, more = unknown("error"), unknown("(B + 1)^n"), unknown("error next")
    factor, added = unknown("B"), unknown("A", above=0)
    with given(factor >= 1):
        return repeats(
            [(error, more), (growth, growth * (factor + 1))],
            start=[(error, added), (growth, 1)],
            keeps=[growth >= 1, error <= added * growth],
            new=[more],
            each=[more <= factor * error + added],
            using=[
                added * growth >= added,
                factor * error <= factor * added * growth,
                factor * growth >= growth,
            ],
        )


@theorem
def a_power_of_two_outgrows_a_square():
    """2^b >= b^2, for b from 4 up."""
    b, power = unknown("b"), unknown("2^b")
    return repeats(
        [(b, b + 1), (power, 2 * power)],
        start=[(b, 4), (power, 16)],
        keeps=[b >= 4, power >= b**2],
        using=[b**2 >= 4 * b],
    )


@theorem
def enough_bits_outlast_any_number_of_steps():
    """Let a step add at most C b / 2^b. From b = C G / most on, the error is at most `most`.

    G is (B + 1)^n for the n steps that are needed. Neither it nor C depends on the bits. That is
    what the two changes are for: else n would grow with the bits.
    """
    bits, power = unknown("b", above=0), unknown("2^b", above=0)
    size, growth, most = (unknown(n, above=0) for n in ("C", "G", "most"))
    with given(power >= bits**2, size * growth <= most * bits):
        return (
            an_error_grows_by_a_factor_a_step()
            and a_power_of_two_outgrows_a_square()
            and show(
                size * bits / power * growth <= most,
                using=[size * growth * bits <= most * bits**2, most * bits**2 <= most * power],
            )
        )


@theorem
def a_small_error_passes_the_checks():
    """`_one` raises `_Lost` unless |error|^2 light / |a|^2 is below 1 / 256^2 at the `reach`.

    `_expand` does so unless the arrow has 16 bits. `root` squared is at least `light`. So both pass
    if reach * root is at most d / 512, and 2^bits at least 2^16 / d. While the error is small,
    `_shorten` leaves a quarter of the bits of the start, so there are as many as one likes.
    """
    reach, root, least = unknown("reach", above=0), unknown("root", above=0), unknown("d", above=0)
    far, light, power = unknown("far"), unknown("light"), unknown("2^bits")
    with given(light >= 0, light <= root**2, far >= least, reach * root <= least / 512):
        # `pair.inverse` is at most 16/15 of 1 / far^2, by `a_safe_step_keeps_bodies_apart`.
        wide = show(
            reach**2 * light * exact("16/15") * 256**2 < far**2,
            using=[
                reach**2 * light <= reach**2 * root**2,
                (reach * root) ** 2 <= least**2 / 512**2,
                least**2 <= far**2,
            ],
        )
    case = [least == 1, far == 1, power == 2**16]
    with given(far >= least, power >= 2**16 / least, example=case):
        return wide and show(far * power >= 2**16, using=[least * power >= 2**16])


@theorem
def a_step_adds_an_error_that_falls_with_the_bits():
    """The B and C of the theorems before."""
    return a_step_stretches_an_error_by_at_most_this() and sorry(
        "for steps between the floor and T, distances from d up, and errors below a fixed size: "
        "the root of the sum of the diagonal of `errors` grows by at most a factor B in `_rescale` "
        "and `_push`, and by C b / 2^b more, with B and C the same for any number of bits. "
        "`_shorten` counts towards B, as it adds at most 2^-guard of the error"
    )


@theorem
def a_run_with_too_few_bits_ends():
    """`fate` tries one number of bits after the other. So those before the right one have to end.

    `_push` makes the squares of the ellipsoid 1 + 2^-13 times as large as the motion does. The
    motion keeps volumes. So the volume passes any limit: after n steps it is more than 1 + n / 2^13
    times what it was, and then some check of a distance fails.
    """
    volume, steps, moved = unknown("volume"), unknown("n"), unknown("volume next")
    share = exact(1) / 2**13
    return repeats(
        [(volume, moved), (steps, steps + 1)],
        start=[(volume, 1), (steps, 0)],
        keeps=[steps >= 0, volume >= 1 + steps * share],
        new=[moved],
        each=[moved >= volume * (1 + share)],
    ) and sorry(
        "`_push` with the matrix of `_solve` makes the volume at least 1 + 2^-13 times as large, "
        "and an ellipsoid with a large volume fails a check, if distances and speeds are bounded"
    )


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

    This is for the program with the two changes of `the_program_leaves_room_for_many_orders`. Take
    d from the first theorem, then V, then `safe`, then the least step, then n = T / least, then
    G = (B + 1)^n, and last the bits. None of these depends on one that comes later. While the error
    is small all of this holds for the next step, and the bits keep it small for n steps.
    """
    return (
        a_motion_ends_only_in_a_collision()
        and energy_bounds_the_speeds()
        and one_length_is_always_safe()
        and a_safe_step_is_never_too_long()
        and no_step_is_shorter_than_a_floor()
        and forty_tries_are_enough()
        and forty_tries_are_enough_in_the_other_cases()
        and enough_steps_pass_any_time()
        and a_step_adds_an_error_that_falls_with_the_bits()
        and enough_bits_outlast_any_number_of_steps()
        and a_small_error_passes_the_checks()
        and a_run_with_too_few_bits_ends()
    )
