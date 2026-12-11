"""One step: if the bounds hold the true motion before it, they do after it.

A part of `for_ever.chem.py`, which says how the parts fit together. This one is about
`three_body_ellipsoid.chem.py`, whose docstrings give the argument. `proof_of_the_ellipsoid` and
`proof_of_the_sums` show much of the algebra. Here is the rest, and the chain that joins it:

1. `the_true_motion_stays_within_reach`: x - p never gets past `reach`.
2. `the_rest_grows_as_said`: z = x - p - Y e obeys the linear equations, up to what is bounded.
3. `the_new_ellipsoid_holds_the_error`: Y e + z is in what `_push` gives.
4. `the_start_is_inside`: so is the rounding of the start in the first ellipsoid.

**One step is open**, in `the_gap_of_the_tides_is_enough`. The reason that the program gives for
that bound is wrong, as `a_mirrored_product_can_be_larger` shows. No case is known in which the bound
itself fails.

**How to read the joins.** The machine checks each theorem and not that they fit together. Each
docstring names the lines that it is about, and which name stands for what. These are by hand:

- *An arrow and its size.* Sizes are in the mass norm unless it says "plain". Where a theorem is about
  one direction, the squares of all directions add up.
- *Sums over time.* If an arrow changes at a rate of size at most f, then it changes by at most the sum
  of f over time. `what_is_added_is_at_most_the_sum_of_the_sizes` shows it for each direction.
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

    After the first cut the number is whole. So what the second one cuts is at most (d - 1) / d. This
    is about `_root`, about `_solve` (a pace is cut, and then the place from it), and about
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
    """`reduced` in `_weigh`: one part for u12, and one for the third body from the centre of both."""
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

    The change of a product gives the rate of t^(k + 1) from that of t^k, in the first line. So c t^k
    has a rate of one sign that adds |c|, and c t^j in a rate adds |c| / (j + 1).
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

    Let w.(K w) be at most `most` |w|^2 in size for every w. `sum` and `less` are that form for v + w
    and v - w, so v.(K w) is a quarter of their difference, as K is symmetric. Now take v = K w / most.
    Then v.(K w) is q / most and |v|^2 is q / most^2, with q = |K w|^2. So |K w| <= most |w|.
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
    """The first time argument, as in `an_error_stays_below_the_guess`, whose names these are.

    The size of x - p is at most rest + added. `pull` is at least light / |a|^2 times 256^2 for each
    pair. So while pull (rest + place)^2 is below 1, no distance is off by 1/256 of its own.

    Only then is the bound on the pulls known. `wrong` is what they could break it by: it is not
    below 0, and it is 0 while `near` is above 0. This is what the product says. So nothing is
    assumed of the pulls at a time when a distance is off by more.

    The test in `_one` gives pull reach^2 < 1. The guess only grows, and ends below `reach`, by
    `the_growth_is_what_the_program_says`. So it is below `reach` all along.
    """
    place, pace = unknown("place", above=0), unknown("pace", above=0)
    stiff, pull = unknown("stiff", above=0), unknown("pull", above=0)
    reach, wrong = unknown("reach", above=0), unknown("wrong")
    guess, slope, bend = unknown("guess"), unknown("slope"), unknown("slope'")
    rest, left = unknown("rest"), unknown("left")
    rest_rate, left_rate = unknown("rest'"), unknown("left'")
    added, pushed = unknown("p"), unknown("q")
    room, pace_room = unknown("room", above=0), unknown("room of the pace", above=0)
    below, slower = guess - rest - place, slope - left - pace
    near = 1 - pull * (rest + place) ** 2
    with given(pull * reach**2 < 1):
        return lasts(
            [
                *[(guess, slope), (slope, bend), (rest, rest_rate), (left, left_rate)],
                *[(added, unknown("p'")), (pushed, unknown("q'")), (wrong, unknown("wrong'"))],
            ],
            always=[below > 0, slower > 0, near > 0],
            never_falls=[rest >= 0, below >= room, slower >= pace_room],
            throughout=[
                *[bend >= stiff * guess, guess <= reach, added <= place, pushed <= pace],
                *[rest_rate >= 0, rest_rate <= left + pushed],
                *[wrong >= 0, wrong * near <= 0, left_rate <= stiff * (rest + added) + wrong],
            ],
            using=[
                wrong <= 0,
                stiff * (rest + added) <= stiff * (rest + place),
                stiff * below >= 0,
                rest + place <= reach,
                (rest + place) ** 2 <= reach**2,
                pull * (rest + place) ** 2 <= pull * reach**2,
            ],
            example=[
                *[place == 1, pace == 1, stiff == 1, pull == exact("1/1000"), reach == 10],
                *[guess == 3, slope == 3, bend == 3, rest == 0, left == 0, wrong == 0],
                *[rest_rate == 0, left_rate == 0, added == 1, pushed == 1],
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
