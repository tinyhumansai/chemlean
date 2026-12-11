"""Why the bounds on sums in `three_body_ellipsoid.chem.py` hold, however many terms they have.

`proof_of_the_ellipsoid.chem.py` shows what those bounds say of a few numbers. Here each step adds
one more term, and `repeats` shows what holds after any number of steps. The same limits apply:
these theorems are about formulas, and **do not show that the program computes them**.
"""

from chemlean import *

_t = unknown("t")  # The time within a step, from 0 to 1, and the same for all terms.
_PART = (_t >= 0, _t <= 1)


@theorem
def a_polynomial_is_at_most_the_sum_of_its_coefficients():
    """In size, at every time from 0 to 1. This is the bound on what was left out, in `_dropped`.

    `power` is t^k for the next term. The terms of a product of two polynomials are
    x_j y_l t^(j+l). They can be added in any order, so it covers those too, with |x_j| |y_l| for
    `size`.
    """
    value, total, power = unknown("value"), unknown("total"), unknown("t^k")
    term, size, more = unknown("c"), unknown("|c|"), unknown("t^j")
    with given(*_PART):
        return repeats(
            [(value, value + term * power), (total, total + size), (power, power * more)],
            start=[(value, 0), (total, 0), (power, 1)],
            keeps=[value <= total, -value <= total, power >= 0, power <= 1],
            new=[term, size, more],
            each=[term <= size, -term <= size, more >= 0, more <= 1],
        )


@theorem
def rounding_each_term_costs_a_unit_an_order():
    """Each coefficient is off by less than a unit, up or down. So n are off by n at most."""
    gap, count, power = unknown("gap"), unknown("n"), unknown("t^k")
    cut = unknown("cut")
    with given(*_PART):
        return repeats(
            [(gap, gap + cut * power), (count, count + 1), (power, power * _t)],
            start=[(gap, 0), (count, 0), (power, 1)],
            keeps=[-count <= gap, gap <= count, power >= 0, power <= 1],
            new=[cut],
            each=[cut >= -1, cut <= 1],
            using=[cut * power <= power, -power <= cut * power],
        )


@theorem
def a_value_worked_out_from_the_last_term_is_off_by_two_units_a_term():
    """`_range` starts from the last coefficient, and multiplies by t before it adds the next one.

    Both the product and the coefficient are rounded down by less than a unit.
    """
    true, found, count = unknown("true"), unknown("found"), unknown("n")
    term, cut, floor = unknown("c"), unknown("cut"), unknown("floor")
    with given(*_PART):
        return repeats(
            [
                (true, true * _t + term),
                (found, found * _t - floor + term - cut),
                (count, count + 1),
            ],
            start=[(true, 0), (found, 0), (count, 0)],
            keeps=[true - found >= 0, true - found <= 2 * count],
            new=[term, cut, floor],
            each=[cut >= 0, cut <= 1, floor >= 0, floor <= 1],
        )


@theorem
def a_power_stays_under_its_line():
    """Between a and b, t^k is below the straight line from a^k to b^k, by `under`.

    `slope` is that of the line. This shows how `under` changes with k, for the next theorem.
    """
    a, b = unknown("a"), unknown("b")
    low, high, now = unknown("a^k"), unknown("b^k"), unknown("t^k")
    slope, under = unknown("slope"), unknown("under")
    with given(a >= 0, _t >= a, b >= _t):
        return repeats(
            [
                *[(low, low * a), (high, high * b), (now, now * _t), (slope, high + a * slope)],
                (under, _t * under + slope * (_t - a) * (b - _t)),
            ],
            start=[(low, 1), (high, 1), (now, 1), (slope, 0), (under, 0)],
            keeps=[high - low == slope * (b - a), under == low + slope * (_t - a) - now],
            example=[
                a == 0,
                b == 1,
                _t == 0,
                low == 1,
                high == 1,
                now == 1,
                slope == 0,
                under == 0,
            ],
        )


@theorem
def a_power_bends_by_at_most_this():
    """`under` is at most k (k - 1) / 2 times (t - a) (b - t), written as `room` here."""
    a, b, high = unknown("a"), unknown("b"), unknown("b^k")
    slope, under, count = unknown("slope"), unknown("under"), unknown("k")
    room = unknown("(t - a) (b - t)")
    with given(a >= 0, a <= 1, b >= 0, b <= 1, room >= 0, *_PART):
        return repeats(
            [
                *[(high, high * b), (slope, high + a * slope), (count, count + 1)],
                (under, _t * under + slope * room),
            ],
            start=[(high, 1), (slope, 0), (count, 0), (under, 0)],
            keeps=[
                *[high >= 0, high <= 1, slope >= 0, slope <= count],
                *[under >= 0, under <= count * (count - 1) / 2 * room],
            ],
            using=[a * slope <= slope, _t * under <= under, slope * room <= count * room],
        )


@theorem
def the_bend_of_an_eighth_is_at_most_a_512th():
    """With a and b 1/8 apart, (t - a) (b - t) / 2 is at most 1 / 512."""
    a = unknown("a")
    b = a + exact("1/8")
    with given(_t >= a, _t <= b):
        return show((_t - a) * (b - _t) / 2 <= exact("1/512"), using=[2 * _t - a - b])


@theorem
def a_line_is_off_by_the_sum_of_the_bends():
    """The whole polynomial is off its straight line by at most the sum of k (k - 1) |c_k| / 512."""
    off, total = unknown("off"), unknown("total")
    term, size, bend, most = unknown("c"), unknown("|c|"), unknown("bend"), unknown("k (k-1) / 512")
    return repeats(
        [(off, off + term * bend), (total, total + size * most)],
        start=[(off, 0), (total, 0)],
        keeps=[off <= total, -off <= total],
        new=[term, size, bend, most],
        each=[term <= size, -term <= size, bend >= 0, bend <= most],
    )


@theorem
def the_floors_of_a_power_add_up():
    """`_power_gap`, 2: for each k from 1, over the step, at most 2 k S_0 times the sum of t^(k-1).

    That sum is 1 / k, so each order adds at most 2 S_0 units.
    """
    total, count, first = unknown("total"), unknown("n"), unknown("S0", above=0)
    cut = unknown("cut")
    return repeats(
        [(total, total + 2 * first * cut), (count, count + 1)],
        start=[(total, 0), (count, 0)],
        keeps=[total >= 0, total <= 2 * count * first],
        new=[cut],
        each=[cut >= 0, cut <= 1],
    )


@theorem
def a_row_of_numbers_is_at_most_its_length():
    """(x.y)^2 <= |x|^2 |y|^2 in any number of directions (Cauchy)."""
    dot, one, two = unknown("x.y"), unknown("|x|^2"), unknown("|y|^2")
    x, y = unknown("xi"), unknown("yi")
    return repeats(
        [(dot, dot + x * y), (one, one + x**2), (two, two + y**2)],
        start=[(dot, 0), (one, 0), (two, 0)],
        keeps=[one >= 0, two >= 0, dot**2 <= one * two],
        new=[x, y],
        using=[2 * dot * x * y <= one * y**2 + two * x**2],
        example=[dot == 1, one == 2, two == 2, x == 1, y == 1],
    )


@theorem
def a_cut_row_is_covered_by_the_diagonal():
    """One row of a matrix, each part cut by less than a unit, with c_i and c of n parts."""
    total, squares, count = unknown("total"), unknown("sum of cj^2"), unknown("n")
    mine, other, cut = unknown("ci"), unknown("cj"), unknown("cut")
    half = (count * mine**2 + squares) / 2
    return repeats(
        [(total, total + cut * mine * other), (squares, squares + other**2), (count, count + 1)],
        start=[(total, 0), (squares, 0), (count, 0)],
        keeps=[total <= half, -total <= half],
        new=[other, cut],
        each=[cut >= 0, cut <= 1],
        using=[
            *[mine - other, mine + other],
            2 * cut * mine * other <= mine**2 + other**2,
            -2 * cut * mine * other <= mine**2 + other**2,
        ],
    )


@theorem
def a_cut_matrix_is_covered_by_n_units():
    """All rows: each is at most (n c_i^2 + |c|^2) / 2, by the theorem before, with |c|^2 the same.

    After i rows that is at most (n (c_1^2 + ... + c_i^2) + i |c|^2) / 2. After all n it is n |c|^2.
    """
    total, squares, rows = unknown("total"), unknown("sum of ci^2"), unknown("i")
    size, whole, mine, row = unknown("n"), unknown("|c|^2"), unknown("ci"), unknown("row")
    most = (size * squares + rows * whole) / 2
    return repeats(
        [(total, total + row), (squares, squares + mine**2), (rows, rows + 1)],
        start=[(total, 0), (squares, 0), (rows, 0)],
        keeps=[total <= most, -total <= most],
        new=[mine, row],
        each=[
            2 * row <= size * mine**2 + whole,
            -2 * row <= size * mine**2 + whole,
        ],
    )
