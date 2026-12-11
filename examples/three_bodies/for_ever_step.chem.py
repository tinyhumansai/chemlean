"""One step: if the bounds hold the true motion before it, they do after it.

A part of `for_ever.chem.py`, which says how the parts fit together. This one is about
`three_body_ellipsoid.chem.py`, whose docstrings give the argument. `proof_of_the_ellipsoid` and
`proof_of_the_sums` show much of the algebra. Here is the rest, and the chain that joins it:

1. `the_true_motion_stays_within_reach`: x - p never gets past `reach`.
2. `the_rest_grows_as_said`: z = x - p - Y e obeys the linear equations, up to what is bounded.
3. `the_new_ellipsoid_holds_the_error`: Y e + z is in what `_push` gives.
4. `the_start_is_inside`: so is the rounding of the start in the first ellipsoid.

**One step is open**, in `the_gap_of_the_tides_is_enough`. The reason that the program gives for
that bound is wrong, as `a_mirrored_product_can_be_larger` shows. No case is known in which the
bound itself fails.

**How to read the joins.** The machine checks each theorem and not that they fit together. Each
docstring names the lines that it is about, and which name stands for what. These are by hand:

- *An arrow and its size.* Sizes are in the mass norm unless it says "plain". Where a theorem is
  about one direction, the squares of all directions add up.
- *Sums over time.* If an arrow changes at a rate of size at most f, then it changes by at most the
  sum of f over time. `what_is_added_is_at_most_the_sum_of_the_sizes` shows it for each direction.
- *The motion goes on.* While no distance gets to zero, Newton's law has a solution that goes on.
  This is a known theorem (Picard and Lindelof), and is taken for true.
- *The program computes these formulas.* This was checked by reading, line by line.
"""

from chemlean import *

_ellipsoid = use("proof_of_the_ellipsoid")
_sums = use("proof_of_the_sums")


# --- Rounding: `_root`, `_cut`, and `_Most`. ---


@theorem
def rounding_up_gives_a_bound():
    """`_up`, `_Most.__init__`, `_ratio`, `_share`, and `units` divide by `size`, and round up.

    The result is the true one and a `lift` from 0 up to 1. Times `size`, it is at least the number.
    `scaled` changes the power alone, so it is exact.
    """
    number, size = unknown("number"), unknown("size", above=0)
    lift = unknown("lift")
    with given(lift >= 0, lift < 1):
        return show((number / size + lift) * size >= number)


@theorem
def bounds_on_the_parts_bound_the_whole():
    """`_Most.__add__` and `__mul__`: a and b are the true numbers, A and B their bounds."""
    a, b, most_a, most_b = unknown("a"), unknown("b"), unknown("A"), unknown("B")
    with given(a >= 0, b >= 0, a <= most_a, b <= most_b):
        return show(a + b <= most_a + most_b) and show(
            a * b <= most_a * most_b, using=[a * b <= most_a * b, most_a * b <= most_a * most_b]
        )


@theorem
def two_cuts_are_one():
    """Round down, divide by a whole number d, and round down again. It loses less than one unit.

    After the first cut the number is whole. So what the second one cuts is at most (d - 1) / d.
    This is about `_root`, about `_solve` (a pace is cut, and then the place from it), and about
    `_shorten`, which can cut twice if a step is tried again.
    """
    first, second, d = unknown("first cut"), unknown("second cut"), unknown("d")
    with given(d >= 1, first >= 0, first < 1, second >= 0, second * d <= d - 1):
        return show(first / d + second >= 0) and show(
            (first / d + second) * d < d, using=[first + second * d < d]
        )


@theorem
def newtons_method_never_falls_below_the_root():
    """`_root(n)`, with s for the true root, and n from 2 up, so s is above 1.

    It starts at a power of 2 that is at least s. One step gives `mean`, which is (x + n / x) / 2,
    less a cut below 1, by `two_cuts_are_one`. The mean is at least s. So x + 1 is always above s.
    """
    s, x, start, cut = unknown("s"), unknown("x"), unknown("start"), unknown("cut")
    mean = unknown("mean")
    with given(s > 1, x > 0):
        high = show((x + s**2 / x) / 2 >= s, using=[x - s])
    with given(s > 1, start >= s):
        return high and repeats(
            [(x, mean - cut)],
            start=[(x, start)],
            keeps=[x > 0, x + 1 > s],
            new=[mean, cut],
            each=[mean >= s, cut >= 0, cut < 1],
            example=[s == 2, start == 2, x == 2, mean == 2, cut == 0],
        )


@theorem
def it_stops_at_the_root_rounded_down():
    """It stops when the next number y is not below x. Then x^2 is at most n.

    And n is below (x + 1)^2, by the theorem before. So x is the root rounded down, and the root of
    anything up to n is at most x + 1. That is what `_Most.root` gives.
    """
    s, x, cut = unknown("s"), unknown("x"), unknown("cut")
    number = unknown("number")
    with given(s > 1, x > 0, cut >= 0), given((x + s**2 / x) / 2 - cut >= x):
        low = show(x**2 <= s**2, using=[s**2 / x >= x, s**2 / x * x >= x * x])
    with given(x > 0, s > 1, x + 1 > s, number >= 0, number <= s**2):
        return low and show(sqrt(number) <= x + 1, using=[sqrt(number) <= s])


# --- The mass norm: `_weigh`, `_sizes`, and the parts of e. ---

_m1, _m2, _m3 = (unknown(f"m{i}", above=0) for i in (1, 2, 3))
_one, _two = unknown("u12"), unknown("u13")


def _norm(one, two):
    """The square of the mass norm, in one direction, from the two arrows of the first body."""
    parts = _m1 * _m2 * one**2 + _m1 * _m3 * two**2 + _m2 * _m3 * (two - one) ** 2
    return parts / (_m1 + _m2 + _m3)


@theorem
def the_mass_norm_has_two_parts():
    """`reduced` in `_weigh`: a part for u12, and one for the third body from the centre of both."""
    pair, every = _m1 + _m2, _m1 + _m2 + _m3
    centre = _two - _m2 / pair * _one
    return show(_norm(_one, _two) == _m1 * _m2 / pair * _one**2 + _m3 * pair / every * centre**2)


@theorem
def the_plain_length_is_close_to_the_mass_norm():
    """`scales` are roots rounded down, and `loose` is at least each root over its scale.

    e has the parts g u and k v, with g and k for `scales`, and r and q for `reduced`. Its plain
    length is at most the mass norm, and `loose` times it is at least that.
    """
    u, v, g, k = unknown("u"), unknown("v"), unknown("g", above=0), unknown("k", above=0)
    r, q, loose = unknown("r"), unknown("q"), unknown("loose", above=0)
    plain, norm = (g * u) ** 2 + (k * v) ** 2, r * u**2 + q * v**2
    with given(g**2 <= r, k**2 <= q, r <= (loose * g) ** 2, q <= (loose * k) ** 2):
        return show(plain <= norm, using=[g**2 * u**2 <= r * u**2, k**2 * v**2 <= q * v**2]) and (
            show(
                norm <= loose**2 * plain,
                using=[
                    r * u**2 <= (loose * g) ** 2 * u**2,
                    q * v**2 <= (loose * k) ** 2 * v**2,
                ],
            )
        )


@theorem
def a_unit_in_each_direction_counts_as_said():
    """`unit`: if both arrows are off by up to 1, the square of the mass norm is at most this."""
    near = [_one <= 1, _one >= -1, _two <= 1, _two >= -1]
    with given(*near):
        squares = [_one**2 <= 1, _two**2 <= 1, (_two - _one) ** 2 <= 4]
        parts = [
            _m1 * _m2 * _one**2 <= _m1 * _m2,
            _m1 * _m3 * _two**2 <= _m1 * _m3,
            _m2 * _m3 * (_two - _one) ** 2 <= 4 * _m2 * _m3,
        ]
        most = _m1 * _m2 + _m1 * _m3 + 4 * _m2 * _m3
        # Both sides are times the mass of all.
        norm = _norm(_one, _two) * (_m1 + _m2 + _m3)
        return all(show(part, using=squares) for part in parts) and show(norm <= most, using=parts)


@theorem
def the_diagonal_bounds_the_size():
    """`_sizes`: a row c with one 1 and else zeros says that e_i^2 is at most the part at i, i."""
    total, diagonal = unknown("|e|^2"), unknown("sum of the diagonal")
    part, most = unknown("ei"), unknown("Pii")
    return repeats(
        [(total, total + part**2), (diagonal, diagonal + most)],
        start=[(total, 0), (diagonal, 0)],
        keeps=[total >= 0, total <= diagonal],
        new=[part, most],
        each=[part**2 <= most],
    )


# --- From arrows to sizes. ---


@theorem
def the_sides_of_a_triangle():
    """|a + b| <= |a| + |b|, with A and B for the sizes, and a.b at most A B (Cauchy)."""
    a, b, dot = unknown("A"), unknown("B"), unknown("a.b")
    with given(a >= 0, b >= 0, dot <= a * b):
        most = _sums.a_row_of_numbers_is_at_most_its_length()
        return most and show(a**2 + 2 * dot + b**2 <= (a + b) ** 2)


@theorem
def what_is_added_is_at_most_the_sum_of_the_sizes():
    """If x changes at a rate of size at most f, then x is at most |x at the start| + (sum of f).

    `along` is c.x for a fixed c of length 1, so it changes by at most f, and `sum` adds up f. At
    any one time, take for c the direction of x then. So this is about |x| itself.
    """
    along, total, first = unknown("c.x"), unknown("sum"), unknown("|x| at the start")
    rate, size = unknown("c.x'"), unknown("f")
    return lasts(
        [(along, rate), (total, size)],
        always=[first + 1 + total - along > 0],
        never_falls=[first + total - along >= 0],
        throughout=[rate <= size],
    )


# --- How far the polynomials are from Newton's law: `_expand` and `_bound_pulls`. ---

_t = unknown("t")


@theorem
def a_term_adds_its_coefficient():
    """The rate of t^k is k t^(k - 1), for any k, and over the step it adds 1.

    The change of a product gives the rate of t^(k + 1) from that of t^k, in the first line. So c
    t^k has a rate of one sign that adds |c|, and c t^j in a rate adds |c| / (j + 1).
    """
    power, rate = unknown("t^k"), unknown("rate of t^k")
    below, count = unknown("t^(k-1)"), unknown("k")
    with given(_t >= 0, _t <= 1):
        step = show(change(power * _t, [(_t, 1), (power, rate)]) == rate * _t + power)
        return step and repeats(
            [(below, power), (power, power * _t), (rate, rate * _t + power), (count, count + 1)],
            start=[(below, 1), (power, _t), (rate, 1), (count, 1)],
            keeps=[power == below * _t, rate == count * below, below >= 0, below <= 1],
            example=[_t == 1, below == 1, power == 1, rate == 1, count == 1],
        )


@theorem
def each_cut_coefficient_adds_a_unit():
    """`in_place` and `in_pace` in `_one`: a cut of k x_k by k cuts adds one cut over the step.

    So the places with coefficients 1 to count + 1 are off by count + 1 units, and the velocities
    with 1 to count by count. `_shorten` adds one more to both. Here n counts the cuts.
    """
    total, count = unknown("total"), unknown("n")
    unit, cut = unknown("unit", above=0), unknown("size of the cut")
    return repeats(
        [(total, total + cut), (count, count + 1)],
        start=[(total, 0), (count, 0)],
        keeps=[total >= 0, total <= count * unit],
        new=[cut],
        each=[cut >= 0, cut <= unit],
    )


@theorem
def a_coefficient_of_a_power_leaves_only_its_cut():
    """`_inverse_power`, and 2 and 3 in `_power_gap`.

    `others` is the sum over S_l W_j (2 j + odd l) for l from 1. The program divides it by -2 k S_0
    and cuts. What is left at that order of R is -2 k S_0 times the cut. And for an order that was
    never set to 0, the factor (2 j + odd l) over j + l is at most odd, which is 3 or 5.
    """
    others, first = unknown("others"), unknown("S0", above=0)
    k, cut = unknown("k", above=0), unknown("cut")
    j, length, odd = unknown("j"), unknown("l"), unknown("odd")
    found = -others / (2 * k * first) - cut
    left = show(2 * k * first * found + others == -2 * k * first * cut)
    with given(j >= 0, length >= 0, j + length > 0, odd >= 2):
        return left and show(2 * j + odd * length <= odd * (j + length), using=[odd * j >= 2 * j])


@theorem
def a_power_is_within_its_gap():
    """The last line of `_power_gap`. `power` is S^(odd/2), and `low` is least^(odd/2).

    Q = W S^(odd/2) is off from 1 by at most `off`, the start and the change. So W is off from
    S^(-odd/2) by at most `off` / least^(odd/2).
    """
    power, low, off = unknown("power"), unknown("low", above=0), unknown("off", above=0)
    found = unknown("W")
    with given(power >= low), given(found * power - 1 <= off, 1 - found * power <= off):
        smaller = [off / power <= off / low]
        return show(found - 1 / power <= off / low, using=smaller) and show(
            1 / power - found <= off / low, using=smaller
        )


@theorem
def a_power_changes_no_faster_than_this():
    """2 in `_bound_pulls` and in `_tides`: S^(-3/2) and S^(-5/2), if S is off.

    x and y are the roots of two values, and both are at least l, the root of `least`. The factors
    are 3 / 2 over least^(5/2), and 5 / 2 over least^(7/2). Both sides are multiplied out.
    """
    x, y, least = unknown("x"), unknown("y"), unknown("l", above=0)
    with given(x >= least, y >= x):
        three = show(
            2 * least**5 * (y**2 + y * x + x**2) <= 3 * x**3 * y**3 * (x + y),
            using=[
                2 * (y**2 + y * x + x**2) <= 3 * y * (x + y),
                x**3 >= least**3,
                y**2 >= least**2,
                x**3 * y**2 >= least**5,
                x**3 * y**2 * (3 * y * (x + y)) >= least**5 * (3 * y * (x + y)),
                least**5 * (3 * y * (x + y)) >= least**5 * 2 * (y**2 + y * x + x**2),
            ],
        )
        same = show(
            (1 / x**3 - 1 / y**3) * (x**3 * y**3) == (y - x) * (y**2 + y * x + x**2)
        ) and show(
            (1 / x**5 - 1 / y**5) * (x**5 * y**5)
            == (y - x) * (y**4 + y**3 * x + y**2 * x**2 + y * x**3 + x**4)
        )
        all_five = 2 * (y**4 + y**3 * x + y**2 * x**2 + y * x**3 + x**4)
        five = show(
            least**7 * all_five <= 5 * x**5 * y**5 * (x + y),
            using=[
                all_five <= 5 * y**3 * (x + y),
                x**5 >= least**5,
                y**2 >= least**2,
                x**5 * y**2 >= least**7,
                x**5 * y**2 * (5 * y**3 * (x + y)) >= least**7 * (5 * y**3 * (x + y)),
                least**7 * (5 * y**3 * (x + y)) >= least**7 * all_five,
            ],
        )
        return same and three and five


@theorem
def the_polynomials_obey_newton_up_to_the_gap():
    """`_bound_pulls`, 1 to 4, put together from the theorems above and those of two programs."""
    return (
        a_term_adds_its_coefficient()
        and each_cut_coefficient_adds_a_unit()
        and a_coefficient_of_a_power_leaves_only_its_cut()
        and a_power_is_within_its_gap()
        and a_power_changes_no_faster_than_this()
        and _ellipsoid.the_error_of_a_power_changes_as_said()
        and _ellipsoid.a_product_is_off_by_at_most_this()
        and _ellipsoid.a_wrong_pull_counts_as_said()
        and _sums.a_polynomial_is_at_most_the_sum_of_its_coefficients()
        and _sums.rounding_each_term_costs_a_unit_an_order()
        and _sums.the_floors_of_a_power_add_up()
        and _sums.a_value_worked_out_from_the_last_term_is_off_by_two_units_a_term()
        and _sums.a_power_stays_under_its_line()
        and _sums.a_power_bends_by_at_most_this()
        and _sums.the_bend_of_an_eighth_is_at_most_a_512th()
        and _sums.a_line_is_off_by_the_sum_of_the_bends()
    )


# --- How the pulls change on the way from p to x: `_bound_pulls`, 5 and 6. ---


@theorem
def no_place_on_the_way_is_much_nearer():
    """a is the arrow along the polynomials, and a + s u one on the way to the true one.

    A and B are the sizes of a and u, and B is at most A / 256. So the size r on the way is at least
    255/256 of A, for s from 0 to 1. That gives `_NEARER` for each power of 1 / r.
    """
    a, b, dot, s = unknown("A", above=0), unknown("B"), unknown("a.u"), unknown("s")
    r = unknown("r", above=0)
    with given(b >= 0, 256 * b <= a, dot >= -a * b, s >= 0, s <= 1):
        square = show(
            a**2 + 2 * s * dot + s**2 * b**2 >= (a * exact("255/256")) ** 2,
            using=[
                s * dot >= -s * a * b,
                s * b <= b,
                a - s * b >= a * exact("255/256"),
                (a - s * b) ** 2 >= (a * exact("255/256")) ** 2,
            ],
        )
    with given(r >= a * exact("255/256")):
        return square and show(1 / r <= exact("256/255") / a)


@theorem
def a_symmetric_matrix_is_as_large_as_its_form():
    """What `a_matrix_is_no_larger_than_its_largest_row` takes for granted.

    Let w.(K w) be at most `most` |w|^2 in size for every w. `sum` and `less` are that form for v +
    w and v - w, so v.(K w) is a quarter of their difference, as K is symmetric. Now take v = K w /
    most. Then v.(K w) is q / most and |v|^2 is q / most^2, with q = |K w|^2. So |K w| <= most |w|.
    """
    vv, ww, vw = unknown("|v|^2"), unknown("|w|^2"), unknown("v.w")
    more, less = unknown("sum"), unknown("less")
    most, q = unknown("most", above=0), unknown("|K w|^2")
    with given(more <= most * (vv + 2 * vw + ww), less >= -most * (vv - 2 * vw + ww)):
        half = show((more - less) / 4 <= most * (vv + ww) / 2)
    with given(q / most <= most * (q / most**2 + ww) / 2):
        return half and show(q <= most**2 * ww, using=[2 * q <= q + most**2 * ww])


@theorem
def a_bend_adds_half_of_itself():
    """6: what a straight line leaves out, from s = 0 at p to s = 1 at x.

    `gap` is c.(F(p + s u) - F(p) - s F'(p) u) for a c of length 1. It starts at 0, and so does its
    rate. The rate of that is at most `bend`. So the gap is at most bend s^2 / 2.
    """
    s, gap, slope = unknown("s"), unknown("gap"), unknown("gap'")
    turn, bend = unknown("gap''"), unknown("bend", above=0)
    return lasts(
        [(s, 1), (gap, slope), (slope, turn)],
        always=[s > -1],
        never_falls=[s >= 0, bend * s - slope >= 0, bend * s**2 / 2 - gap >= 0],
        throughout=[turn <= bend],
    )


@theorem
def the_pulls_change_as_said():
    """`stiff` and `bend`, for as long as no distance is off by over 1/256 of itself."""
    return (
        no_place_on_the_way_is_much_nearer()
        and a_symmetric_matrix_is_as_large_as_its_form()
        and a_bend_adds_half_of_itself()
        and _ellipsoid.a_pull_changes_by_at_most_2_over_the_cube()
        and _ellipsoid.the_second_change_is_at_most_6_over_the_fourth()
        and _ellipsoid.a_matrix_is_no_larger_than_its_largest_row()
        and _ellipsoid.an_arrow_is_no_longer_than_the_mass_norm_allows()
        and _ellipsoid.a_wrong_pull_counts_as_said()
    )


# --- 1. x - p stays below `reach`: the lines of `_one` up to the test of `share`. ---


@theorem
def no_distance_is_ever_off_by_a_256th():
    """The first time argument: no distance is ever off by 1/256 of its own.

    At any time, `far` bounds the size of x - p, and `fast` that of its pace. They start at `place`
    and `pace`, which count all that the defects add on the way, so it is there from the start. Then
    `far` grows at the size of the pace, and `fast` at most at `stiff` times `far`. `guess` and
    `slope` are those of `the_guess_for_the_growth_is_consistent`.

    `pull` is at least light / |a|^2 times 256^2 for each pair. So while pull far^2 is below 1, no
    distance is off by 1/256 of its own. Only then is the bound on the pulls known. `wrong` is how
    far they break it: it is not below 0, and it is 0 while `near` is above 0, which is what the
    product says. So nothing is assumed of the pulls when a distance is off by more.

    The test in `_one` gives pull reach^2 < 1. The guess only grows, and ends at most at `reach`, by
    `the_growth_is_what_the_program_says`. So it is at most `reach` all along. The guess starts with
    some room, which can be as small as one likes, so the bound holds with none. That is by hand.
    """
    stiff, pull = unknown("stiff", above=0), unknown("pull", above=0)
    reach, wrong = unknown("reach", above=0), unknown("wrong")
    guess, slope, bend = unknown("guess"), unknown("slope"), unknown("slope'")
    far, fast = unknown("far"), unknown("fast")
    far_rate, fast_rate = unknown("far'"), unknown("fast'")
    room, pace_room = unknown("room", above=0), unknown("room of the pace", above=0)
    below, slower = guess - far, slope - fast
    near = 1 - pull * far**2
    with given(pull * reach**2 < 1):
        return lasts(
            [
                *[(guess, slope), (slope, bend), (far, far_rate), (fast, fast_rate)],
                (wrong, unknown("wrong'")),
            ],
            always=[below > 0, slower > 0, near > 0],
            never_falls=[far >= 0, below >= room, slower >= pace_room],
            throughout=[
                *[bend >= stiff * guess, guess <= reach, far_rate >= 0, far_rate <= fast],
                *[wrong >= 0, wrong * near <= 0, fast_rate <= stiff * far + wrong],
            ],
            using=[
                *[wrong <= 0, stiff * below >= 0, far <= reach, far**2 <= reach**2],
                pull * far**2 <= pull * reach**2,
            ],
            example=[
                *[stiff == 1, pull == exact("1/1000"), reach == 10, guess == 3, slope == 3],
                *[bend == 3, far == 1, fast == 1, far_rate == 1, fast_rate == 1, wrong == 0],
                *[room == 1, pace_room == 1],
            ],
        )


@theorem
def the_test_is_about_every_pair():
    """`share` in `_one`: |u|^2 <= light reach^2, and `inverse` is at least 1 / |a|^2.

    If light reach^2 inverse 2^16 is below 1, then |u| is below |a| / 256.
    """
    u, a, light = unknown("|u|"), unknown("|a|", above=0), unknown("light", above=0)
    reach, inverse = unknown("reach", above=0), unknown("inverse", above=0)
    with given(
        *[u >= 0, u**2 <= light * reach**2, inverse * a**2 >= 1],
        65536 * light * reach**2 * inverse < 1,
        example=[u == 0, a == 1, light == 1, reach == exact("1/1000"), inverse == 1],
    ):
        most = light * reach**2
        return show(
            65536 * u**2 < a**2,
            using=[
                65536 * most * inverse * a**2 < a**2,
                most * inverse * a**2 >= most,
            ],
        ) and show(256 * u < a, using=[65536 * u**2 < a**2])


@theorem
def the_true_motion_stays_within_reach():
    """`reach` in `_one`, from `place`, `pace`, and what the polynomials get wrong."""
    return (
        the_polynomials_obey_newton_up_to_the_gap()
        and the_pulls_change_as_said()
        and the_mass_norm_has_two_parts()
        and the_plain_length_is_close_to_the_mass_norm()
        and a_unit_in_each_direction_counts_as_said()
        and the_diagonal_bounds_the_size()
        and the_sides_of_a_triangle()
        and what_is_added_is_at_most_the_sum_of_the_sizes()
        and _ellipsoid.the_guess_for_the_growth_is_consistent()
        and _ellipsoid.the_growth_is_what_the_program_says()
        and the_test_is_about_every_pair()
        and no_distance_is_ever_off_by_a_256th()
    )


# --- 2. The linear part: `_tides`, `_solve`, and the second half of `_one`. ---


@theorem
def the_rest_obeys_the_linear_equations():
    """z = x - p - Y e, in one direction, after the line `start = ...` in `_one`.

    x'' is the pull F, p'' is the pull G along p with a defect, and (Y e)'' is T Y e with another.
    T is the true matrix h^2 A along p, times an arrow. `left` is what a straight line leaves out of
    F - G, so it is at most bend reach^2 in size. This is for one direction, where T is a number. In
    more, T (x - p) is a sum over directions, and the same holds as T is linear.
    """
    x, p, moved, tide = unknown("x"), unknown("p"), unknown("Y e"), unknown("T")
    g, left = unknown("G"), unknown("left")
    off, linear = unknown("defect of p"), unknown("defect of Y e")
    f = g + tide * (x - p) + left
    z = x - p - moved
    return show(f - (g + off) - (tide * moved + linear) == tide * z + (left - off - linear))


@theorem
def the_linear_defects_count_in_the_mass_norm():
    """`linear_place * start`: the defect of Y is per unit of the plain length of e.

    `_sizes` has `loose` in it, so `start` is at least `loose` times the plain length of e. The
    defect of Y e is at most `gap` times that plain length, and its mass norm at most `loose` times
    more.
    """
    plain, loose = unknown("plain |e|"), unknown("loose", above=0)
    gap, start = unknown("gap"), unknown("start")
    defect, norm = unknown("plain defect"), unknown("mass norm of it")
    with given(
        *[plain >= 0, gap >= 0, defect <= gap * plain, norm <= loose * defect],
        loose * plain <= start,
    ):
        return show(
            norm <= gap * start,
            using=[loose * defect <= loose * gap * plain, gap * (loose * plain) <= gap * start],
        )


@theorem
def a_matrix_is_at_most_the_root_of_its_squares():
    """|M x|^2 <= (sum of the squares of M) |x|^2, one row at a time.

    Each row gives (row.x)^2 <= |row|^2 |x|^2, by `a_row_of_numbers_is_at_most_its_length`. This is
    `each` in `_solve` too: n rows with 2 n parts of at most 1 have squares that add up to 2 n^2.
    """
    total, squares, size = unknown("|M x|^2"), unknown("squares"), unknown("|x|^2")
    part, row = unknown("row.x"), unknown("|row|^2")
    with given(size >= 0):
        return _sums.a_row_of_numbers_is_at_most_its_length() and repeats(
            [(total, total + part**2), (squares, squares + row)],
            start=[(total, 0), (squares, 0)],
            keeps=[total <= squares * size],
            new=[part, row],
            each=[part**2 <= row * size],
        )


@theorem
def a_matrix_of_matrices_is_at_most_the_product():
    """`size` in `_tides`: four parts c times one matrix T count as |c| |T|.

    y and z are the sizes of T on the two halves of an arrow. Both are at most |T| times the halves.
    The parts are the sizes of those of c.
    """
    a, b, c, d = (unknown(f"|c{i}|") for i in (11, 12, 21, 22))
    y, z = unknown("|T x1|"), unknown("|T x2|")
    return show(
        (a * y + b * z) ** 2 + (c * y + d * z) ** 2 <= (a**2 + b**2 + c**2 + d**2) * (y**2 + z**2),
        using=[a * z - b * y, c * z - d * y],
    )


@theorem
def a_tide_is_at_most_2_over_the_cube():
    """4 in `_tides`: T u = 3 a (a.u) / |a|^5 - u / |a|^3, with W = |a|^2 |u|^2 and C = (a.u)^2.

    |T u|^2 is (3 C + W) / |a|^8, as in `a_pull_changes_by_at_most_2_over_the_cube`, so at most
    4 |u|^2 / |a|^6. With each of four parts of c off by less than a unit, c is off by at most 2.
    """
    parts = [unknown(f"cut {i}") for i in range(4)]
    with given(*(p >= 0 for p in parts), *(p <= 1 for p in parts)):
        return _ellipsoid.a_pull_changes_by_at_most_2_over_the_cube() and show(
            sum(p**2 for p in parts) <= 4, using=[p**2 <= 1 for p in parts]
        )


@theorem
def a_mirrored_product_can_be_larger():
    """`_tides` works out a_i b_j for i <= j alone, and puts the same number at j, i.

    Here a is (3, 1), b is the error (1, 3) of a / |a|^5, and w is (1, 1). The matrix of all a_i b_j
    has a size of |a| |b| = 10. But the mirrored one has the rows (3, 9) and (9, 3), and w.(matrix
    w) is 12 |w|^2. So 3 in `_tides` is wrong to count the error as `longest * over_gap`.
    """
    a, b = (3, 1), (1, 3)
    mirrored = [[a[min(i, j)] * b[max(i, j)] for j in (0, 1)] for i in (0, 1)]
    form = sum(x for row in mirrored for x in row)
    product = sum(x * x for x in a) * sum(y * y for y in b)
    return mirrored == [[3, 9], [9, 3]] and form == 12 * 2 and product == 10**2


@theorem
def a_mirrored_product_is_at_most_root_2_times_larger():
    """Its squares add up to at most twice |a|^2 |b|^2, here in three directions.

    In two directions one can leave out the third. So `longest` times the root of `lost`, times a
    bound on the root of 2, would do in `_tides`.
    """
    a, b = [unknown(f"a{i}") for i in range(3)], [unknown(f"b{i}") for i in range(3)]
    squares = [[(x * y) ** 2 for y in b] for x in a]
    mirrored = sum(squares[min(i, j)][max(i, j)] for i in range(3) for j in range(3))
    product = sum(x**2 for x in a) * sum(y**2 for y in b)
    return show(mirrored <= 2 * product, using=[x * y for x in a for y in b])


@theorem
def the_gap_of_the_tides_is_enough():
    """`gap` from `_tides`, with its line for `tide_gap` that has `longest * over_gap` in it.

    All the rest of its argument is shown here or in the other two programs. Of `over_gap`, the part
    that comes from a times an error of |a|^-5, or from an error of a, gives a symmetric matrix, so
    mirroring does not matter there. What is open is the part `lost` of `over_gap`, from cutting
    a / |a|^5. In a search by floating point, 15,675 random sets of polynomials in a plane used at
    most 77% of the whole gap. So there may be room elsewhere.
    """
    return (
        a_matrix_is_at_most_the_root_of_its_squares()
        and a_matrix_of_matrices_is_at_most_the_product()
        and a_tide_is_at_most_2_over_the_cube()
        and a_mirrored_product_can_be_larger()
        and a_mirrored_product_is_at_most_root_2_times_larger()
        and a_power_is_within_its_gap()
        and a_power_changes_no_faster_than_this()
        and _ellipsoid.the_error_of_a_power_changes_as_said()
        and _ellipsoid.a_product_is_off_by_at_most_this()
        and _sums.a_polynomial_is_at_most_the_sum_of_its_coefficients()
        and _sums.rounding_each_term_costs_a_unit_an_order()
        and sorry(
            "`_tides` in three_body_ellipsoid: call the cut arrow x, and what cutting leaves out of "
            "a / |a|^5 b, with |x| <= longest + arrow_gap and |b| <= lost.root(). The matrix x_i b_j "
            "for i <= j, mirrored, is covered by the rest of `gap`. It can be 1.2 times |x| |b| in a "
            "plane. Either find the room for it, or multiply lost.root() in `over_gap` by a bound on "
            "the root of 2 in the program, and then the theorems here show it"
        )
    )


@theorem
def an_order_left_out_counts_as_little():
    """2 in `_solve`: an order k from count - 1 on adds |c_k| / (k + 1), so at most |c_k| / count.

    And a matrix of n by n parts of at most s in size has a size of at most n s.
    """
    k, count, size = unknown("k"), unknown("count", above=0), unknown("|ck|")
    with given(k >= count - 1, size >= 0):
        return show(size / (k + 1) <= size / count)


@theorem
def a_long_number_gives_its_parts_back():
    """`_solve` packs the columns in one whole number, with `wide` bits for each.

    With 2^(wide - 1) added, each part is a digit from 0 to one - 1, with one = 2^wide. `low` is the
    number made of the digits so far, and `size` the next place. As low <= size - 1, shifting cuts
    exactly the lower digits, and the mask leaves one digit. The test before `each` says that every
    part is below half of `one` in size: at most n sum(sizes) max(tops).
    """
    low, size, one, digit = unknown("low"), unknown("size"), unknown("one"), unknown("digit")
    half, part = unknown("half"), unknown("part")
    with given(part < half, -part < half):
        digits_fit = show(part + half > 0) and show(part + half < 2 * half)
    with given(one >= 2):
        return digits_fit and repeats(
            [(low, low + size * digit), (size, size * one)],
            start=[(low, 0), (size, 1)],
            keeps=[size >= 1, low >= 0, low <= size - 1],
            new=[digit],
            each=[digit >= 0, digit <= one - 1],
            using=[size * digit >= 0, size * digit <= size * (one - 1)],
        )


@theorem
def the_linear_part_is_within_its_gap():
    """`_solve`, 1 to 3: Y' - Z and Z' - (true matrix) Y, summed over the step.

    The places lose one cut an order, as do the paces, and `count` covers each. Then come the orders
    left out. Last, the true matrix is off by `gap`, times the size of Y, which is at most the sum
    of `tops`.
    """
    return (
        the_gap_of_the_tides_is_enough()
        and a_matrix_is_at_most_the_root_of_its_squares()
        and an_order_left_out_counts_as_little()
        and a_long_number_gives_its_parts_back()
        and two_cuts_are_one()
        and a_term_adds_its_coefficient()
        and each_cut_coefficient_adds_a_unit()
        and _sums.a_polynomial_is_at_most_the_sum_of_its_coefficients()
    )


@theorem
def the_rest_grows_as_said():
    """`_grown(in_place, in_pace, stiff)` bounds z at the end of the step.

    z starts at what `_shorten` cut, which is one of the units in `in_place` and in `in_pace`. It
    obeys the linear equations along p, where `stiff` holds. What is added to its pace has three
    parts: those of p, those of Y times `start`, and bend reach^2. As these equations hold whatever
    the size of z, the guess needs no first time here.
    """
    return (
        the_true_motion_stays_within_reach()
        and the_rest_obeys_the_linear_equations()
        and the_linear_defects_count_in_the_mass_norm()
        and the_linear_part_is_within_its_gap()
        and the_sides_of_a_triangle()
        and what_is_added_is_at_most_the_sum_of_the_sizes()
        and a_bend_adds_half_of_itself()
        and _ellipsoid.an_error_stays_below_the_guess()
        and _ellipsoid.the_guess_for_the_growth_is_consistent()
        and _ellipsoid.the_growth_is_what_the_program_says()
    )


# --- 3. The new ellipsoid: `_push`, `_widen`, `_rescale`, and `_shorten`. ---


@theorem
def a_row_can_be_moved_past_a_matrix():
    """c.(M y) = (M^T c).y, for matrices of any size. So c.(M e) is a row of numbers times e.

    The first `repeats` adds one row of M, over its parts j: d is the row made so far, and it
    becomes d + c_i m. The second adds up the rows i, with `gain` for what the first one shows.

    Use it for y = e: the old ellipsoid holds for the row M^T c. Use it for y = P (M^T c), and for
    each part of M P M^T c, and that gives (M^T c).P (M^T c) = c.(M P M^T) c.
    """
    before, after, row = unknown("d.y"), unknown("(d + ci m).y"), unknown("m.y")
    d, m, y, c = unknown("dj"), unknown("mj"), unknown("yj"), unknown("ci")
    left, right, gain, value = (
        unknown("c.(M y)"),
        unknown("(M^T c).y"),
        unknown("gain"),
        unknown("(M y)i"),
    )
    one_row = repeats(
        [(before, before + d * y), (after, after + (d + c * m) * y), (row, row + m * y)],
        start=[(before, 0), (after, 0), (row, 0)],
        keeps=[after == before + c * row],
        new=[d, m, y],
    )
    return one_row and repeats(
        [(left, left + c * value), (right, right + gain)],
        start=[(left, 0), (right, 0)],
        keeps=[left == right],
        new=[c, value, gain],
        each=[gain == c * value],
    )


@theorem
def the_last_cut_of_push_is_below_two_units():
    """`x + (x >> 13)` against (1 + t) times the true part, with t = 1 / 8192.

    x is the true part less a cut below 1. As x is whole, shifting it cuts at most 8191 / 8192. So
    each part is too small by less than 2 units, and not too large. 2 n units on the diagonal cover
    that, by `a_cut_matrix_is_covered_by_n_units` for half of each cut. The program adds 2 n + 2.
    """
    x, cut, shifted = unknown("x"), unknown("cut"), unknown("second cut")
    t = exact("1/8192")
    with given(cut >= 0, cut < 1, shifted >= 0, shifted <= 1 - t):
        lost = (1 + t) * (x + cut) - (x + (t * x - shifted))
        return show(lost >= 0) and show(lost < 2)


@theorem
def cuts_leave_the_ellipsoid_large_enough():
    """If each part was cut by less than a unit, and n was added to the diagonal, it still holds e.

    `form` is c.(P c), and `lost` what the cuts take from it, at most n |c|^2. This is for the start
    of `_push`, for `_rescale`, and, with 2 units, for the end of `_push`. A cut that leaves P with
    more bits than before is exact.
    """
    dot, form = unknown("c.e"), unknown("c.(P c)")
    lost, n, size = unknown("lost"), unknown("n"), unknown("|c|^2")
    with given(dot**2 <= form, lost <= n * size):
        return _sums.a_cut_matrix_is_covered_by_n_units() and show(dot**2 <= form - lost + n * size)


@theorem
def a_new_unit_of_time_moves_the_ellipsoid():
    """`_rescale`: the velocities of e times r, the new h over the old one.

    This is the matrix with 1 for places and r for velocities. So a part of P for a place and a
    velocity is multiplied by r, and one for two velocities by r^2. `up` / `low` is r, exactly.
    """
    c, d, r = unknown("c1"), unknown("c2"), unknown("r", above=0)
    e, v = unknown("e1"), unknown("e2")
    p, q, s = unknown("P11"), unknown("P12"), unknown("P22")
    form = c**2 * p + 2 * c * d * (r * q) + d**2 * (r**2 * s)
    with given((c * e + (d * r) * v) ** 2 <= c**2 * p + 2 * c * (d * r) * q + (d * r) ** 2 * s):
        return show((c * e + d * (r * v)) ** 2 <= form)


@theorem
def the_pushed_ellipsoid_holds_the_sum():
    """The end of `_push`, with `_widen`. `moved` is c.(M e), and y and w are c1.z1 and c2.z2.

    `form` is c.(P' c) for P' = M P M^T, and `new` the same for what stands in `errors` before the
    last line. `place` and `pace` bound the plain sizes of z1 and z2, as they bound the mass norm. C
    and D are |c1|^2 and |c2|^2. `_widen` is given root(8193) times both, as 1 + 1 / t is 8193.
    """
    moved, y, w = unknown("c.(M e)"), unknown("c1.z1"), unknown("c2.z2")
    form, new = unknown("form"), unknown("new")
    place, pace = unknown("place"), unknown("pace")
    c, d = unknown("C"), unknown("D")
    t = exact("1/8192")
    with given(
        *[moved**2 <= form, (1 + t) * form <= new],
        *[y**2 <= place**2 * c, w**2 <= pace**2 * d],
    ):
        z = y + w
        return show(
            (moved + z) ** 2 <= (1 + t) * moved**2 + 8193 * z**2, using=[moved - 8192 * z]
        ) and (
            show(
                (moved + z) ** 2 <= new + 8193 * (2 * place**2 * c + 2 * pace**2 * d),
                using=[moved - 8192 * z, y - w],
            )
        )


@theorem
def the_new_ellipsoid_holds_the_error():
    """From e inside the old `errors`, to Y e + z inside the new ones."""
    return (
        a_row_can_be_moved_past_a_matrix()
        and a_new_unit_of_time_moves_the_ellipsoid()
        and the_last_cut_of_push_is_below_two_units()
        and cuts_leave_the_ellipsoid_large_enough()
        and the_pushed_ellipsoid_holds_the_sum()
        and the_plain_length_is_close_to_the_mass_norm()
        and two_cuts_are_one()
        and _sums.a_row_of_numbers_is_at_most_its_length()
        and _sums.a_cut_row_is_covered_by_the_diagonal()
        and _ellipsoid.two_ellipsoids_fit_in_a_third()
    )


# --- 4. The start: the end of `_Run.__init__`. ---


@theorem
def the_start_is_inside():
    """Rounding the start down is off by less than a unit in each direction, for both arrows.

    `unit` bounds the mass norm of that, so the plain length too. h is 1, so it is the same for the
    velocities. `errors` is 0, and `_widen` adds 2 unit^2 to the diagonal. y and w are c1.e1 and
    c2.e2.
    """
    y, w, unit = unknown("c1.e1"), unknown("c2.e2"), unknown("unit")
    c, d = unknown("|c1|^2"), unknown("|c2|^2")
    with given(y**2 <= unit**2 * c, w**2 <= unit**2 * d):
        room = show((y + w) ** 2 <= 2 * unit**2 * c + 2 * unit**2 * d, using=[y - w])
    return (
        room
        and a_unit_in_each_direction_counts_as_said()
        and the_plain_length_is_close_to_the_mass_norm()
        and _sums.a_row_of_numbers_is_at_most_its_length()
    )


# --- The whole step. ---


@theorem
def one_step_keeps_the_bounds():
    """The true error at the end of a step is inside the ellipsoid that `_push` gives.

    In the order of `_one`: `_rescale` and `_shorten` keep the error inside, up to a unit. `reach`
    bounds x - p. Then z is bounded, and Y e + z is inside. All bounds are numbers of `_Most`. A try
    that fails has changed `errors` by `_rescale` alone, and the places by a cut, so the next one
    starts with what is said here.
    """
    return (
        rounding_up_gives_a_bound()
        and bounds_on_the_parts_bound_the_whole()
        and newtons_method_never_falls_below_the_root()
        and it_stops_at_the_root_rounded_down()
        and the_start_is_inside()
        and the_true_motion_stays_within_reach()
        and the_rest_grows_as_said()
        and the_new_ellipsoid_holds_the_error()
    )
