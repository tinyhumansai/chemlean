"""The older solver adds no more error in a step than these rules say, so more bits help.

A part of `for_ever.chem.py`. It is about `three_body_fates`.

**What is followed.** `_series` works out coefficients n = 0, 1, 2, ... of places and speeds, up to
`order` = bits // 2 + 2. Coefficient n is multiplied by the step to the power n. Each has a bound on
its error. All numbers here are in the units of `_Run`, where the whole number 1 is u = 2^-bits. At
each n, take the largest bound over the bodies, the pairs, and the directions:

    x_n  of a place             s_n  of a squared distance      p_n  of a pull, for a mass of 1
    v_n  of a speed             c_n  of 1 / distance^3

**The rules.** x_0 = v_0 = 0, all are at least 0, and for each n below `order`:

    s_n     <= alpha W(x)_n + kappa u
    c_n     <= sum over j < n of (1.7 q + phi) c_j  +  gamma W(s)_n + kappa u
    p_n     <= beta W(c + x)_n + kappa u
    v_(n+1) <= theta p_n / (n + 1) + kappa u
    x_(n+1) <= theta v_n / (n + 1) + kappa u

with q = 4^-(n - j), W(y)_n = sum over j from 0 to n of (q + phi) y_j, and phi = 2^-26. They are
those that an earlier proof in Lean started from, where phi can be anything up to 1/4.

**The constants** do not depend on the bits. Take the largest over the pairs:

    alpha = 8 D X             D directions, and X the distance of a pair at the start of the step
    beta  = 2 X + 4 W         W = 4.46 / X^3
    gamma = the larger of 3.2 W / X^2 and 3 / (2 g^5), where g is below each distance
    theta = h (1 + M)         h the length of the step, and M the sum of the strengths `pulls`
    kappa = the largest of 5, 4 h + 2, and 2 + 3 / g^4

So they are bounded if distances have a floor and a ceiling. A larger constant keeps a rule true,
as all that it is multiplied by is at least 0.

**How the parts join.** No machine checks this. Go through n = 0, 1, 2, ... in turn. Say that all
is shown for smaller n, and that no check has stopped the run. Then each number is within its error
(part 1), and so its `size` is close to the true one, which falls as 4^-n (parts 2 and 3). So the
rules hold for n (part 4), the errors are small (part 5), and so the checks for n pass (part 6). For
a rule about what is not worked out yet, put 0 for it: the rules then still hold.

Names such as `found` are for the number of the program, and `true` for that of the exact motion
that starts from the exact numbers which the program holds at the start of a step.
"""

from chemlean import *

_UNIT = unknown("u", above=0)  # The last bit, 2^-bits.
_PHI = exact(1) / 2**26
_FINE = exact(1) / 2**29
_PART = exact("9/16")  # How much the square of a distance can change within `reach`.

_q = unknown("q")  # 4^-(n - j), another number for each term.
_true, _found, _off = unknown("true"), unknown("found"), unknown("error")


# --- 1. Each number is within the error that it is given with. ---


@theorem
def a_product_is_within_twice_its_error():
    """One term of `_dot`. The true factors are x + s and y + t, and e and f the bounds on s and t.

    `_Factor.add` checks that e < 2^drop, and a size is at least 2^drop. So e is at most the size.
    """
    x, y, s, t = (unknown(name) for name in ("x", "y", "s", "t"))
    e, f = unknown("e"), unknown("f")
    one, two = unknown("size of x"), unknown("size of y")
    with given(
        *[x <= one, -x <= one, y <= two, -y <= two, s <= e, -s <= e, t <= f, -t <= f],
        *[e <= one, e >= 0, f >= 0, one >= 0, two >= 0],
    ):
        most = 2 * (one * f + e * two)
        # Each of the three parts, first one way, and then the other.
        across = [one * f - x * t >= 0, one * f + x * t >= 0]
        along = [e * two - s * y >= 0, e * two + s * y >= 0]
        rest = [one * f - s * t >= 0, one * f + s * t >= 0]
        more = (x + s) * (y + t) - x * y
        return (
            all(show(claim) for claim in across + along + rest)
            and show(more <= most, using=[across[0], along[0], rest[0]])
            and show(-more <= most, using=[across[1], along[1], rest[1]])
        )


@theorem
def a_sum_of_products_is_within_twice_its_error():
    """`_dot`, with `most` = 1, and the sum of `_later`, with `most` = 3 k. Any number of terms.

    `wrong` is how far one product is off. In `_later` term j has the factor -3 (k - j) - 2 j, which
    is between -3 k and 0. So there `factor` is that with its sign turned, and so is `wrong`.
    """
    gap, total, most = unknown("gap"), unknown("total"), unknown("most")
    factor, wrong, off = unknown("factor"), unknown("wrong"), unknown("e_j")
    with given(most >= 0):
        return repeats(
            [(gap, gap + factor * wrong), (total, total + off)],
            start=[(gap, 0), (total, 0)],
            keeps=[gap <= 2 * most * total, -gap <= 2 * most * total],
            new=[factor, wrong, off],
            each=[factor >= 0, factor <= most, off >= 0, wrong <= 2 * off, -wrong <= 2 * off],
            using=[
                *[factor * wrong <= 2 * factor * off, -factor * wrong <= 2 * factor * off],
                factor * off <= most * off,
            ],
        )


@theorem
def taking_it_down_stays_within():
    """`(2 * error >> bits) + 2` in `next`: rounding both down costs less than the 2 that it adds.

    `middle` is the sum before it is rounded, and `spread` the error that `_dot` gives for it.
    """
    middle, spread = unknown("middle"), unknown("spread")
    with given(
        *[_true - middle <= 2 * spread, middle - _true <= 2 * spread],
        *[_found <= middle, _found > middle - _UNIT, _off > 2 * spread - _UNIT + 2 * _UNIT],
    ):
        return show(_true - _found <= _off) and show(_found - _true <= _off)


@theorem
def the_first_is_within_its_error():
    """`_first`: 1 / t^3 for a distance t between a and b, where a^2 and b^2 are `low` and `high`.

    `floor` and `above` are `_root(low << bits)` and `_root(high << bits) + 1`. Halving rounds both
    sums down by the same `half`, which is 0 or half a unit, as they differ by twice `least`.
    """
    a, t, b = unknown("a", above=0), unknown("t", above=0), unknown("b", above=0)
    floor, above = unknown("floor", above=0), unknown("above", above=0)
    most, least, half = unknown("most"), unknown("least"), unknown("half")
    with given(
        *[a <= t, t <= b, floor <= a, above >= b, half >= 0, 2 * half <= _UNIT],
        *[most * a**2 * floor >= 1, least * b**2 * above <= 1, least >= 0],
    ):
        upper = show(most * a**3 >= 1, using=[most > 0, most * a**2 * (a - floor) >= 0])
        lower = show(least * b**3 <= 1, using=[least * b**2 * (above - b) >= 0])
    with given(a <= t, t <= b, most * a**3 >= 1, least * b**3 <= 1, least >= 0):
        wider = show(t**3 >= a**3) and show(b**3 >= t**3)
        with given(t**3 >= a**3, b**3 >= t**3):
            wider = (
                wider
                and show(most * t**3 >= 1, using=[most > 0, most * (t**3 - a**3) >= 0])
                and show(least * t**3 <= 1, using=[least * (b**3 - t**3) >= 0])
            )
    with given(_true <= most, least <= _true, half >= 0, 2 * half <= _UNIT):
        found = (most + least) / 2 - half
        error = (most - least) / 2 - half + _UNIT
        inside = show(_true - found <= error) and show(found - _true <= error)
    return upper and lower and wider and inside


@theorem
def the_cube_changes_as_the_rule_says():
    """w = s^(-3/2) has 2 s w' = -3 s' w. So coefficient k of both sides is the same.

    In the product of s and w', coefficient k - 1 is the sum of s_(k - j) j w_j, and in that of s'
    and w the sum of (k - j) s_(k - j) w_j, for j up to k. Move all but the term with w_k to one
    side: 2 k s_0 w_k is the sum over j < k of (-3 (k - j) - 2 j) s_(k - j) w_j. This step, from
    the series to their coefficients, is by hand.
    """
    square, rate = unknown("s", above=0), unknown("s'")
    cube = 1 / sqrt(square) ** 3
    return show(2 * square * change(cube, [(square, rate)]) == -3 * rate * cube)


@theorem
def the_later_are_within_their_errors():
    """`_later`: the true w_k is `exactly` / (2 k S), and the program has `middle` / (2 k s).

    `error` is the sum before the factor 6 k, and `doubt` is that of s. `share` is
    `middle` / (2 k s) before it is rounded down, and `size` is |result|. `_up` only adds.
    """
    share, size, k = unknown("share"), unknown("|result|"), unknown("k", above=0)
    exactly, middle, error = unknown("exactly"), unknown("middle"), unknown("total")
    sure, first, doubt = unknown("S", above=0), unknown("s"), unknown("doubt")
    low = unknown("s - doubt", above=0)
    with given(
        *[2 * k * sure * _true == exactly, 2 * k * first * share == middle],
        *[exactly - middle <= 6 * k * error, middle - exactly <= 6 * k * error, error >= 0],
        *[sure >= low, first - sure <= doubt, sure - first <= doubt, doubt >= 0],
        *[share <= size + _UNIT, -share <= size + _UNIT, size >= 0],
    ):
        gap, push = sure * (_true - share), (size + _UNIT) * doubt
        turned = [push - share * (first - sure) >= 0, push + share * (first - sure) >= 0]
        parts = show(2 * k * gap == exactly - middle + 2 * k * share * (first - sure))
        parts = parts and all(show(claim) for claim in turned)
        near = show(k * gap <= k * (3 * error + push)) and show(-k * gap <= k * (3 * error + push))
    off = unknown("true - share")
    with given(
        *[sure >= low, push + 3 * error >= 0],
        *[sure * off <= 3 * error + push, -sure * off <= 3 * error + push],
    ):
        most = (3 * error + push) / low
        wide = show(low * off <= 3 * error + push) and show(-low * off <= 3 * error + push)
    with given(low * off <= 3 * error + push, -low * off <= 3 * error + push):
        wide = wide and show(off <= most) and show(-off <= most)
    spread = unknown("spread")
    with given(
        *[_true - share <= spread, share - _true <= spread],
        *[_found <= share, _found > share - _UNIT],
    ):
        done = show(_true - _found <= spread + 2 * _UNIT) and show(
            _found - _true <= spread + 2 * _UNIT
        )
    return parts and near and wide and done


@theorem
def a_share_is_within_its_error():
    """`_series`: a number times `factor` is rounded down, and its error rounded up, plus 1.

    For a place the factor is step / (n + 1). For a pull it is the strength of the other body, and
    for a speed it is step / (n + 1) again, after the two pulls and their errors are added up.
    """
    number, error, factor = unknown("number"), unknown("e"), unknown("factor")
    with given(
        *[_true - number <= error, number - _true <= error, factor >= 0],
        *[_found <= number * factor, _found > number * factor - _UNIT],
        _off >= error * factor + _UNIT,
    ):
        steps = [(_true - number) * factor <= error * factor]
        steps += [(number - _true) * factor <= error * factor]
        return show(_true * factor - _found <= _off, using=steps) and show(
            _found - _true * factor <= _off, using=steps
        )


# --- 2. The true coefficients fall as 4^-n. ---


@theorem
def a_motion_is_a_power_series_within_reach():
    """While no arrow has changed by over a quarter of its length, there is a motion in complex
    time, and Cauchy's bound holds for it.

    **Only the older solver needs it.** It bounds what `fate` of `three_body_fates` cuts off from a
    series of the true motion. `three_body_ellipsoid`, and so `any_start` and `general_theorem`,
    hold a polynomial and bound what it gets wrong in `for_ever_step`, with no bound on the
    coefficients of the true motion, and call nothing of this file. The claim of
    `general_theorem` for a leaver rests on `for_ever_escapes.
    a_clean_escape_is_found_by_the_faster_solver`, which does not call this file.

    **Not replaced by real numbers.** A majorant proof would show that the coefficients of
    s = x.x, of w = s^(-3/2), of the pull w x, and of x and v, which obey sums of products
    (`s_n = sum x_j x_(n-j)`, `n w_n = ...`, `(n + 1) v_(n+1) = p_n`), are at most M / R^n. The
    sum of products has n + 1 terms, so a bound of the form c / R^n does not carry to the next
    n by itself: the majorant is a series with its own radius, found by a differential equation,
    and it has to be shown that it is at least R. That is a proof of its own, and nobody has
    written it here. It is still the `sorry` below.
    """
    return sorry(
        "known: for a law of motion that is a power series, a motion that stays away from where "
        "two bodies meet goes on in complex time (Cauchy), and if a power series changes by at "
        "most M while |t| < R, then its coefficient k is at most M / R^k for each k from 1"
    )


@theorem
def reach_is_short_enough():
    """`_plan`: v t + a t^2 / 2 <= d / 4 for t up to `reach` = d / (2 (v + root)), rounded down.

    `root` is `_root(...) + 1`, so its square is more than v^2 + a d / 2.
    """
    pace, pull, time = unknown("v"), unknown("a"), unknown("t")
    apart, root = unknown("d", above=0), unknown("root", above=0)
    with given(
        *[pace >= 0, pull >= 0, time >= 0, root**2 >= pace**2 + pull * apart / 2],
        2 * time * (pace + root) <= apart,
    ):
        both = pace + root
        gone = pace * time + pull * time**2 / 2
        return show(
            gone <= apart / 4,
            using=[
                4 * time**2 * both**2 <= apart**2,
                2 * pace * time * both <= pace * apart,
                8 * both**2 * gone <= 4 * pace * both * apart + pull * apart**2,
            ],
        )


@theorem
def no_arrow_changes_by_more_than_a_quarter():
    """As v t + a t^2 / 2 < d / 4 before `reach`, no arrow changes by more than that before it.

    Here `gone` is the size of the change of an arrow, and `pace` of its rate, less v. `throughout`
    has what is assumed: the time is before `reach`, and the pulls add up to at most a. That is so
    while no arrow has changed by over d / 4 (`the_pull_is_at_most_this`), and so up to the first
    time that one has. As this shows that there is none, that is always. It starts at t = 0. The
    `room` can be as small as one likes, and that nothing of it is needed is by hand.
    """
    time, gone, pace = unknown("t"), unknown("gone"), unknown("pace")
    rate, turn, room = unknown("gone'"), unknown("pace'"), unknown("room", above=0)
    start, pull, apart = unknown("v"), unknown("a"), unknown("d", above=0)
    slow = lasts(
        [(time, 1), (pace, turn)],
        always=[pace < pull * time + room],
        never_falls=[pull * time - pace >= 0],
        throughout=[turn <= pull],
    )
    return slow and lasts(
        [(time, 1), (gone, rate)],
        always=[gone < apart / 4],
        never_falls=[start * time + pull * time**2 / 2 - gone >= 0],
        throughout=[
            *[rate <= start + pull * time],
            start * time + pull * time**2 / 2 < apart / 4,
        ],
    )


@theorem
def the_square_changes_by_at_most_nine_sixteenths():
    """For an arrow q + z, with z complex and |z| <= |q| / 4, its square q.q + 2 q.z + z.z.

    The size of 2 q.z + z.z is at most 2 |q| |z| + |z|^2 (Cauchy, as in `proof_of_the_sums`).
    """
    far, gone = unknown("|q|", above=0), unknown("|z|")
    with given(gone >= 0, gone <= far / 4):
        return show(2 * far * gone + gone**2 <= _PART * far**2)


@theorem
def the_cube_changes_by_at_most_this():
    """|s| >= 7/16 |q|^2 within `reach`. So |w| = |s|^(-3/2) is at most 3.46 / |q|^3, and w changes

    by at most 4.46 / |q|^3. So W = 4.46 / |q|^3 is enough for all its coefficients.
    """
    size, far = unknown("|s|", above=0), unknown("|q|", above=0)
    cube = 1 / sqrt(size) ** 3
    with given(size >= (1 - _PART) * far**2):
        steps = show(size**3 >= (1 - _PART) ** 3 * far**6)
    with given(size**3 >= (1 - _PART) ** 3 * far**6):
        return steps and show(cube**2 <= (exact("3.46") / far**3) ** 2)


@theorem
def the_pull_is_at_most_this():
    """An arrow over its length cubed is at most 5/4 |q| times that: 4.32 / |q|^2, as in `_plan`.

    With the theorem before, whose rounded 3.46 is not used here: this compares the squares.
    """
    return exact("5/4") ** 2 / (1 - _PART) ** 3 <= exact("4.32") ** 2


@theorem
def coefficients_fall_by_four():
    """A step is at most a quarter of `reach`. So (step / reach)^n is at most 4^-n.

    With Cauchy's bound, coefficient n from 1 on, times step^n, is at most 4^-n times the greatest
    change: for an arrow |q| / 4, for its square 9/16 |q|^2, and for the cube W. That of a speed is
    at most a reach 4^-n, and of a pull 5.32 / |q|^2 4^-n. Coefficient 0 of an arrow is at most |q|,
    and that of the cube is 1 / |q|^3, so at most W.
    """
    ratio, power, quarter = unknown("step / reach"), unknown("ratio^n"), unknown("4^-n")
    with given(ratio >= 0, ratio <= exact("1/4")):
        return repeats(
            [(power, power * ratio), (quarter, quarter / 4)],
            start=[(power, 1), (quarter, 1)],
            keeps=[power >= 0, power <= quarter],
            using=[power * ratio <= power / 4],
        )


# --- 3. The sizes that errors are worked out with. ---


@theorem
def sizes_keep_32_bits():
    """`_Factor.scale`: 2^drop is between 2^-32 and 2^-31 of the number that it is given.

    `top` is the largest power of 2 up to that number. Its bit length is at least 32 for enough
    bits, so that `drop` is not cut off at 0.
    """
    top, largest = unknown("top", above=0), unknown("largest")
    with given(largest >= top, largest < 2 * top):
        return show(top / 2**31 <= largest / 2**31) and show(top / 2**31 > largest / 2**32)


@theorem
def a_size_is_little_more_than_the_truth():
    """A size, times 2^drop, is at most K (q + 2^-29), if the true coefficient is at most K q.

    `cut` is 2^drop, and `largest` the number that `scale` was given, the first one. It is at most
    2 K for enough bits. `_Factor.add` checks the error. It is used for an arrow with K = X, for
    its square with q K = 9/16 s_0 q and K = s_0 below, and for the cube with K = W.
    """
    size, cut, largest = unknown("size"), unknown("2^drop", above=0), unknown("largest")
    most, at_most = unknown("K", above=0), unknown("K q")
    example = [size == 1, cut == 1, largest == 2**31, most == 2**31, at_most == 1, _found == 1]
    with given(
        *[size <= _found + cut, _found <= at_most + _off, _off <= cut],
        *[cut <= largest / 2**31, largest <= 2 * most],
        example=[*example, _off == 0],
    ):
        return show(size <= at_most + _FINE * most)


# --- 4. The rules, one function at a time. ---


@theorem
def the_error_of_one_square_adds_up():
    """`_dot(s, s, count)` for one direction: at most 4 X W(x)_n.

    An error of an arrow is the sum of those of two places, so at most 2 x_j.
    """
    total, row = unknown("total"), unknown("W(x)")
    size, off, worst = unknown("size"), unknown("e_j"), unknown("x_j")
    most = unknown("X", above=0)
    return repeats(
        [(total, total + size * off + off * size), (row, row + (_q + _PHI) * worst)],
        start=[(total, 0), (row, 0)],
        keeps=[total <= 4 * most * row],
        new=[size, off, worst, _q],
        each=[size <= most * (_q + _FINE), off >= 0, off <= 2 * worst, _q >= 0],
        using=[
            size * off <= most * (_q + _PHI) * off,
            most * (_q + _PHI) * off <= 2 * most * (_q + _PHI) * worst,
        ],
    )


@theorem
def the_square_follows_its_rule():
    """`next`: s_n <= 8 D X W(x)_n + 2 u, with D directions. Their errors are added up first."""
    spread, count, one = unknown("spread"), unknown("D"), unknown("one direction")
    most, row = unknown("X", above=0), unknown("W(x)")
    adds = repeats(
        [(spread, spread + one), (count, count + 1)],
        start=[(spread, 0), (count, 0)],
        keeps=[spread <= count * 4 * most * row],
        new=[one],
        each=[one <= 4 * most * row],
    )
    with given(spread <= count * 4 * most * row, _off <= 2 * spread + 2 * _UNIT):
        return adds and show(_off <= 8 * count * most * row + 2 * _UNIT)


@theorem
def the_first_cube_follows_its_rule():
    """`_first`: c_0 <= 3 / (2 g^5) s_0 + (2 + 3 / g^4) u, where s_0 is the error of the square.

    `low` = a^2 and `high` = b^2 are s_0 to either side of the square, so b^2 - a^2 = 2 s_0. The
    roots are rounded down. So with A = a - u and B = b + u, `most` is at most 1 / A^3 + u, and
    `least` at least 1 / B^3 - u. And g is any floor of A.
    """
    low, b, doubt = unknown("A", above=0), unknown("b", above=0), unknown("s_0")
    a, high, g = low + _UNIT, b + _UNIT, unknown("g", above=0)
    most, least = unknown("most"), unknown("least")
    floor, above = unknown("floor"), unknown("above")
    with given(floor > low, above <= high, above > 0):
        # What is rounded: 1 / (a^2 floor) < 1 / A^3, and 1 / (b^2 above) >= 1 / B^3.
        rounds = show(a**2 * floor >= low**3, using=[a >= low, a**2 >= low**2]) and show(
            b**2 * above <= high**3, using=[b**2 <= high**2, b**2 * above <= b**2 * high]
        )
    with given(a >= g, b >= a, b**2 - a**2 == 2 * doubt, doubt >= 0):
        near = show(g * (b - a) <= doubt, using=[(b - a) * (b + a - 2 * g) >= 0])
    end = unknown("B", above=0)
    with given(end >= low):
        bend = show(
            (end**3 - low**3) * low <= 3 * (end - low) * end**3,
            using=[end**2 >= low**2, end**3 >= low**3, end**3 >= low * end**2],
        ) and show(
            1 / low**3 - 1 / end**3 <= 3 * (end - low) / low**4,
            using=[(end**3 - low**3) * low <= 3 * (end - low) * end**3],
        )
    gap = unknown("B - A")
    with given(low >= g, gap >= 0, g * (gap - 2 * _UNIT) <= doubt):
        even = show(gap / low**4 <= gap / g**4, using=[low**2 >= g**2, low**4 >= g**4]) and show(
            gap / g**4 <= doubt / g**5 + 2 * _UNIT / g**4
        )
    fall = unknown("1 / A^3 - 1 / B^3")
    with given(
        fall <= 3 * (doubt / g**5 + 2 * _UNIT / g**4),
        most - least <= fall + 2 * _UNIT,
        _off <= (most - least) / 2 + _UNIT,
    ):
        done = show(_off <= 3 / (2 * g**5) * doubt + (2 + 3 / g**4) * _UNIT)
    return rounds and near and bend and even and done


_first, _large = unknown("S_0", above=0), unknown("W", above=0)
_total, _own, _other = unknown("total"), unknown("own"), unknown("other")


@theorem
def the_errors_of_the_later_cubes_add_up():
    """`_later`: the sum of errors, before the factor 6 k, for any number of terms.

    S_0 is the true square. `own` is the sum over j < n of (1.7 q + phi) c_j, and `other` the part
    of W(s)_n without its term for s_0. The sizes of the square are for its coefficients from 1 on,
    as 9/16 is not enough for number 0. The slice in `_later` leaves that one out.
    """
    size, gap, off = unknown("size of s"), unknown("c_j"), unknown("s_(n-j)")
    cube, part = unknown("size of w"), unknown("4^-j")
    return repeats(
        [
            (_total, _total + size * gap + off * cube),
            (_own, _own + (exact("1.7") * _q + _PHI) * gap),
            (_other, _other + (part + _PHI) * off),
        ],
        start=[(_total, 0), (_own, 0), (_other, 0)],
        keeps=[3 * _total <= exact("0.993") * _first * _own + 3 * _large * _other],
        new=[size, gap, off, cube, _q, part],
        each=[
            *[size <= _first * (_PART * _q + _FINE), gap >= 0, _q >= 0],
            *[cube <= _large * (part + _FINE), off >= 0, part >= 0],
        ],
        using=[
            *[size * gap <= _first * (_PART * _q + _FINE) * gap, _first * gap * _q >= 0],
            *[off * cube <= off * _large * (part + _FINE), _first * gap >= 0, _large * off >= 0],
        ],
    )


@theorem
def the_later_cubes_follow_their_rule():
    """c_n <= own + 3.2 W / S_0 W(s)_n + 5 u, where W(s)_n is at least `other` + q s_0.

    `doubt` is s_0, and `low` the square less its error, which is at least S_0 - 2 s_0. For enough
    bits s_0 = 2 u is at most S_0 / 2000. The program divides by `low`, and adds 4 u in all: 2, and
    less than 1 for each `_up`. What it adds for s_0 has |result| in it, and that is at most the
    true size, W q, and c_n itself. So c_n is on both sides.
    """
    found, doubt, low = unknown("c_n"), unknown("s_0"), unknown("low")
    result = unknown("|result|")
    with given(
        3 * _total <= exact("0.993") * _first * _own + 3 * _large * _other,
        *[_own >= 0, _other >= 0, _q >= 0, found >= 0, doubt >= 0, doubt <= _first / 2000],
        *[low >= _first - 2 * doubt, low <= _first + 2 * doubt, result <= _large * _q + found],
        (found - 4 * _UNIT) * low <= 3 * _total + (result + _UNIT) * doubt,
    ):
        rest = _large * (_q * doubt + _other)
        return show(
            _first * found <= _first * _own + exact("3.2") * rest + 5 * _UNIT * _first,
            using=[
                low >= exact("0.999") * _first,
                low <= exact("1.001") * _first,
                result * doubt <= (_large * _q + found) * doubt,
                found * doubt <= found * _first / 2000,
                _UNIT * doubt <= _UNIT * _first / 2000,
                _UNIT * low <= exact("1.001") * _UNIT * _first,
                found * low >= exact("0.999") * found * _first,
                *[_large * _q * doubt >= 0, _large * _other >= 0, _first * _own >= 0],
                exact("0.9985") * found * _first
                <= exact("0.993") * _first * _own + 3 * rest + exact("4.005") * _UNIT * _first,
            ],
        )


@theorem
def the_pull_follows_its_rule():
    """p_n <= (2 X + 4 W) W(c + x)_n + 2 u. An error of an arrow is at most 2 x_j, as before."""
    total, row = unknown("total"), unknown("W(c + x)")
    size, gap = unknown("size"), unknown("c_j")
    off, worst, cube = unknown("e_j"), unknown("x_j"), unknown("size of w")
    most, large = unknown("X", above=0), unknown("W", above=0)
    part = _q + _PHI
    adds = repeats(
        [(total, total + size * gap + off * cube), (row, row + part * (gap + worst))],
        start=[(total, 0), (row, 0)],
        keeps=[total <= (most + 2 * large) * row],
        new=[size, gap, off, worst, cube, _q],
        each=[
            *[size <= most * (_q + _FINE), gap >= 0, _q >= 0],
            *[cube <= large * (_q + _FINE), off >= 0, off <= 2 * worst],
        ],
        using=[
            *[size * gap <= most * part * gap, off * cube <= off * large * part],
            off * large * part <= 2 * worst * large * part,
            *[most * part * worst >= 0, large * part * gap >= 0],
        ],
    )
    with given(total <= (most + 2 * large) * row, _off <= 2 * total + 2 * _UNIT):
        return adds and show(_off <= (2 * most + 4 * large) * row + 2 * _UNIT)


@theorem
def speeds_and_places_follow_their_rules():
    """v_(n+1) <= h M / (n + 1) p_n + (4 h + 2) u, and x_(n+1) <= h / (n + 1) v_n + 2 u.

    `share` is h / (n + 1), with h the length of the step. The two others pull with strengths m1 and
    m2. Each `_up` adds less than a unit, and the program adds another one each time.
    """
    share, step, doubt = unknown("h / (n + 1)"), unknown("h"), unknown("doubt")
    one, two, pulled = unknown("m1", above=0), unknown("m2", above=0), unknown("p_n")
    slow, next_speed, next_place = unknown("v_n"), unknown("v_(n+1)"), unknown("x_(n+1)")
    with given(
        *[share >= 0, share <= step, doubt <= (one + two) * pulled + 4 * _UNIT],
        *[next_speed <= doubt * share + 2 * _UNIT, next_place <= slow * share + 2 * _UNIT],
    ):
        speed = show(
            next_speed <= share * (one + two) * pulled + (4 * step + 2) * _UNIT,
            using=[
                doubt * share <= ((one + two) * pulled + 4 * _UNIT) * share,
                _UNIT * share <= _UNIT * step,
            ],
        )
        return speed and show(next_place <= share * slow + 2 * _UNIT)


@theorem
def each_coefficient_follows_the_rules():
    """`_dot`, `_first`, `_later`, and `_series` follow the rules at the top, for any order.

    The docstring at the top says how the parts join. `_shorten` comes after the coefficients, and
    is in `dropping_digits_adds_little`.
    """
    within = (
        a_product_is_within_twice_its_error()
        and a_sum_of_products_is_within_twice_its_error()
        and taking_it_down_stays_within()
        and the_first_is_within_its_error()
        and the_cube_changes_as_the_rule_says()
        and the_later_are_within_their_errors()
        and a_share_is_within_its_error()
    )
    falls = (
        a_motion_is_a_power_series_within_reach()
        and reach_is_short_enough()
        and no_arrow_changes_by_more_than_a_quarter()
        and the_square_changes_by_at_most_nine_sixteenths()
        and the_cube_changes_by_at_most_this()
        and the_pull_is_at_most_this()
        and coefficients_fall_by_four()
        and sizes_keep_32_bits()
        and a_size_is_little_more_than_the_truth()
    )
    return (
        within
        and falls
        and the_error_of_one_square_adds_up()
        and the_square_follows_its_rule()
        and the_first_cube_follows_its_rule()
        and the_errors_of_the_later_cubes_add_up()
        and the_later_cubes_follow_their_rule()
        and the_pull_follows_its_rule()
        and speeds_and_places_follow_their_rules()
    )


# --- 5. What the rules make of a step. Errors are counted in last bits here, so u is 1. ---

_alpha, _beta, _gamma, _theta, _kappa = (
    unknown(name, above=0) for name in ("alpha", "beta", "gamma", "theta", "kappa")
)
_most, _power = unknown("P"), unknown("2^n")


@theorem
def a_weighted_sum_is_at_most_this():
    """If y_j <= P 2^j for j up to n, then W(y)_n <= 1.2 P 2^n.

    `near` is the sum of 4^-(n - j) y_j, and `plain` that of y_j. `next_power` is 2^(n + 1).
    """
    near, plain, power, term = unknown("near"), unknown("plain"), unknown("power"), unknown("y")
    with given(_most >= 0):
        adds = repeats(
            [(near, near / 4 + term), (plain, plain + term), (power, 2 * power)],
            start=[(near, 0), (plain, 0), (power, 1)],
            keeps=[near <= exact("4/7") * _most * power, plain <= _most * power, power >= 1],
            new=[term],
            each=[term <= _most * power],
        )
    with given(
        *[_most >= 0, _power > 0],
        *[near <= exact("8/7") * _most * _power, plain <= 2 * _most * _power],
    ):
        whole = near + _PHI * plain
        return adds and show(whole <= exact("1.2") * _most * _power, using=[_most * _power >= 0])


@theorem
def the_errors_of_the_cubes_hold_themselves_down():
    """If c_n <= own + P 2^n, with `own` as in the rule, then c_n <= 1.5 P 2^n.

    `near` is the sum over j < n of 4^-(n - j) c_j, and `last` the c of the step before, for which
    2^n was half as large. The factor 1.7 could be up to 2.3 here. In the rule it comes from 9/16.
    """
    near, plain, power = unknown("near"), unknown("plain"), unknown("power")
    last, term = unknown("last"), unknown("c_n")
    with given(_most >= 0):
        return repeats(
            [(near, (near + term) / 4), (plain, plain + term), (power, 2 * power), (last, term)],
            start=[(near, 0), (plain, 0), (power, 1), (last, 0)],
            keeps=[
                *[near <= exact("3/14") * _most * power, plain <= exact("3/2") * _most * power],
                *[power >= 1, last <= exact("3/4") * _most * power],
            ],
            new=[term],
            each=[term <= exact("1.7") * near + _PHI * plain + _most * power],
            using=[_most * power >= 0, term <= exact("3/2") * _most * power],
        )


def _square(most):
    return exact("1.2") * _alpha * most + _kappa


def _cube(most):
    return exact("1.5") * (exact("1.2") * _gamma * _square(most) + _kappa)


def _pull(most):
    return exact("1.2") * _beta * (_cube(most) + most) + _kappa


_STEEP = exact("1.2") * _beta * (exact("2.16") * _alpha * _gamma + 1)
_FLAT = exact("1.2") * _beta * exact("1.5") * (exact("1.2") * _gamma + 1) * _kappa + _kappa


@theorem
def one_more_coefficient_is_off_by_little():
    """If x_j and v_j are at most P 2^j up to n, then s_n, c_n, and p_n are at most fixed multiples
    of 2^n, and x_(n+1) and v_(n+1) at most (theta (A + 1) P / (n + 1) + B) 2^n, with B = theta K +
    kappa, and A and K from the constants of the rules alone.

    Here `square`, `cube`, and `pull` are s_n, c_n, and p_n over 2^n, and `weighed` are the sums
    W(x), W(s), and W(c + x) over 2^n. As 2^n is at least 1, so is kappa 2^n at least kappa.
    """
    square, cube, pull = unknown("s_n"), unknown("c_n"), unknown("p_n")
    one, two, three = unknown("W(x)"), unknown("W(s)"), unknown("W(c + x)")
    more = exact("1.2") * _gamma * _square(_most) + _kappa
    with given(
        *[_most >= 0, one <= exact("1.2") * _most, square <= _alpha * one + _kappa],
        *[two <= exact("1.2") * _square(_most), cube <= exact("1.5") * more],
        *[three <= exact("1.2") * (_cube(_most) + _most), pull <= _beta * three + _kappa],
    ):
        first = show(
            square <= _square(_most), using=[_alpha * one <= _alpha * _most * exact("1.2")]
        )
        first = first and show(_gamma * two + _kappa <= more)
        last = show(pull <= _pull(_most)) and show(_pull(_most) == _STEEP * _most + _FLAT)
    next_speed, share, slow = unknown("v_(n+1)"), unknown("1 / (n + 1)"), unknown("v_n")
    next_place = unknown("x_(n+1)")
    steep, flat = unknown("A", above=0), unknown("K", above=0)
    with given(
        *[_most >= 0, share > 0, share <= 1, slow <= _most, pull <= steep * _most + flat],
        *[
            next_speed <= _theta * share * pull + _kappa,
            next_place <= _theta * share * slow + _kappa,
        ],
    ):
        most = _theta * (steep + 1) * share * _most + _theta * flat + _kappa
        small = _theta * share
        speed = show(
            next_speed <= most,
            using=[
                small * pull <= small * (steep * _most + flat),
                _theta * flat * share <= _theta * flat,
                small * _most >= 0,
            ],
        )
        place = show(
            next_place <= most, using=[small * slow <= small * _most, small * steep * _most >= 0]
        )
    return first and last and speed and place


@theorem
def errors_at_most_double_with_each_coefficient():
    """There is a P for all n, which does not depend on the bits: x_n and v_n are at most P 2^n.

    Write `grows` for theta (A + 1). For any n, (grows + 1) P + B will do in place of P for number
    n + 1 as well. Do this for as many n as it takes until n + 1 >= grows. That is a fixed number
    of them, so P becomes a fixed number. From then on the same P is enough.
    """
    grows, adds = unknown("grows", above=0), unknown("B", above=0)
    share = unknown("1 / (n + 1)", above=0)
    with given(_most >= 0, share <= 1, _power >= 1):
        early = show(
            (grows * share * _most + adds) * _power <= ((grows + 1) * _most + adds) * 2 * _power,
            using=[
                *[grows * _most * (1 - share) >= 0, grows * _most * (1 - share) * _power >= 0],
                *[grows * _most >= 0, grows * _most * _power >= 0],
                *[adds * _power >= 0, _most * _power >= 0],
            ],
        )
    with given(_most >= adds, grows * share <= 1, _power >= 1):
        late = show(
            (grows * share * _most + adds) * _power <= _most * 2 * _power,
            using=[(1 - grows * share) * _most >= 0, (1 - grows * share) * _most * _power >= 0],
        )
    return early and late


_root_bits = unknown("R", above=0)  # 2^(bits // 2), so u is at most 1 / R^2.


@theorem
def all_errors_of_a_step_vanish():
    """With n up to bits // 2 + 2, each bound is at most C / R, and so is their sum, with R =
    2^(bits // 2). C is 16 times the P of the theorem before, or that of s, c, and p.

    This is `the_new_error_of_a_step_vanishes`. Here `total` is the sum of x_n + v_n over all n.
    """
    total, power, term = unknown("total"), unknown("power"), unknown("x_n + v_n")
    with given(_most >= 0):
        adds = repeats(
            [(total, total + term), (power, 2 * power)],
            start=[(total, 0), (power, 1)],
            keeps=[total <= 2 * _most * (power - 1), power >= 1],
            new=[term],
            each=[term <= 2 * _most * power],
        )
    # 2^(order + 1) is 8 R, and all of this is in units of u.
    with given(
        *[_most >= 0, _UNIT * _root_bits**2 <= 1, power == 8 * _root_bits],
        total <= 2 * _most * (power - 1) * _UNIT,
        example=[_most == 0, _UNIT == 1, _root_bits == 1, power == 8, total == 0],
    ):
        return adds and show(
            total <= 16 * _most / _root_bits,
            using=[
                total <= 16 * _most * _root_bits * _UNIT,
                _most * _root_bits * _UNIT <= _most / _root_bits,
            ],
        )


@theorem
def what_a_step_adds_vanishes():
    """`step`: the rules leave out three things that `step` adds, and all of them vanish too.

    For each body it adds `cut`, for the terms after `order`, and one unit for each of the order + 1
    coefficients in each direction. Then `_together` weighs the three sums, and adds up to 4 units.
    `moved` is at most a bound on how far a body gets, and 2^(2 order + 2) is at least 32 / u.
    `sums` is D times the sum of all errors, and `count` is D (order + 1), at most 3 D R.
    """
    moved, cut, sums, count = unknown("moved"), unknown("cut"), unknown("sums"), unknown("count")
    errors, ways = unknown("C", above=0), unknown("D", above=0)
    unit = unknown("u", above=0)
    with given(
        *[moved >= 0, unit * _root_bits**2 <= 1, _root_bits >= 1],
        *[cut <= 2 * (moved + 1) * unit / 32 + unit, sums <= errors / _root_bits],
        count <= 3 * ways * _root_bits,
    ):
        each = (moved + 1) / 16 + 1 + errors + 3 * ways
        steps = [
            *[unit * _root_bits <= 1 / _root_bits, unit <= 1 / _root_bits],
            *[moved * unit <= moved / _root_bits, count * unit <= 3 * ways * _root_bits * unit],
            *[ways * _root_bits * unit <= ways / _root_bits],
        ]
        body = show(cut + sums + count * unit <= each / _root_bits, using=steps)
    new, error, weights = unknown("new"), unknown("of one body"), unknown("weights", above=0)
    most = unknown("E", above=0)
    with given(
        *[new <= error * weights + 4 * unit, error <= most / _root_bits],
        *[unit * _root_bits**2 <= 1, _root_bits >= 1],
    ):
        return body and show(
            new <= (most * weights + 4) / _root_bits,
            using=[error * weights <= most * weights / _root_bits, unit <= 1 / _root_bits],
        )


@theorem
def dropping_digits_adds_little():
    """`_shorten`: each number loses less than the new last bit, which is what `lost` allows.

    It keeps at least 2 `fine` bits, and 4 `fine` is at least bits - 3. So the bits in use are at
    least bits / 2 - 3 / 2, whatever it drops. `lost` is then at most `weights` D + 4 of the new
    last bits, as in the theorem before. So the bits in use grow with the bits of the run, and all
    that is said here of enough bits holds for a run that has dropped some.
    """
    number, kept, unit = unknown("number"), unknown("kept"), unknown("new last bit", above=0)
    bits, fine, used = unknown("bits"), unknown("fine"), unknown("bits in use")
    with given(kept * unit <= number, number < (kept + 1) * unit):
        near = show(number - kept * unit < unit) and show(number - kept * unit >= 0)
    with given(4 * fine >= bits - 3, used >= 2 * fine):
        return near and show(used >= bits / 2 - exact("3/2"))


@theorem
def a_step_multiplies_the_bounds_by_a_fixed_number():
    """`_grow`: both new bounds are at most B Z + u, with B = 5 + 2 H + S (2 H + 1).

    Z is the larger of the two before. S is a ceiling on `stiff` and H on the step. `one` is the
    last bit of what has `fine` bits. The check that `angle` is at most 1/25 has passed.
    """
    angle, squared, one = unknown("angle"), unknown("squared"), unknown("one", above=0)
    even, odd, wait = unknown("even"), unknown("odd"), unknown("wait")
    step, stiff = unknown("h"), unknown("stiff")
    high, most = unknown("H", above=0), unknown("S", above=0)
    with given(
        *[angle >= 0, 25 * angle <= 1, one <= exact("1/100"), squared <= angle**2 + one],
        *[even <= 1 + angle / 2 + squared / 23 + 2 * one],
        *[odd <= 1 + angle / 6 + squared / 117 + 2 * one],
    ):
        small = [angle**2 <= angle / 25]
        flat = show(even <= 2, using=small) and show(odd <= 2, using=small)
    with given(step >= 0, step <= high, odd >= 0, odd <= 2, one <= 1, wait <= step * odd + one):
        flat = flat and show(wait <= 2 * high + 1, using=[step * odd <= 2 * step])
    off, slip, large = unknown("off"), unknown("slip"), unknown("Z", above=0)
    new_off, new_slip, turn = unknown("new off"), unknown("new slip"), unknown("stiff wait")
    with given(
        *[off >= 0, slip >= 0, off <= large, slip <= large, even >= 0, even <= 2],
        *[wait >= 0, wait <= 2 * high + 1, stiff >= 0, stiff <= most, one <= 1],
        turn <= stiff * wait + one,
        *[
            new_off <= off * even + slip * wait + _UNIT,
            new_slip <= slip * even + off * turn + _UNIT,
        ],
    ):
        times = 5 + 2 * high + most * (2 * high + 1)
        push = most * (2 * high + 1) + 1
        turned = show(turn <= push, using=[stiff * wait <= most * wait, most * wait <= push - 1])
        waits = [off * even <= 2 * off, slip * wait <= slip * (2 * high + 1)]
        waits += [slip * (2 * high + 1) <= large * (2 * high + 1)]
        first = show(new_off <= times * large + _UNIT, using=waits)
    with given(
        *[off >= 0, slip >= 0, off <= large, slip <= large, even >= 0, even <= 2],
        *[turn <= push, new_slip <= slip * even + off * turn + _UNIT],
    ):
        turns = [slip * even <= 2 * slip, off * turn <= off * push, off * push <= large * push]
        second = show(new_slip <= times * large + _UNIT, using=turns)
    return flat and turned and first and second


@theorem
def errors_vanish_over_many_steps():
    """If a step makes at most B Z + e of an error Z, and the first one is at most e, then after k
    steps it is at most G_k e, with G_0 = 1 and G_(k+1) = B G_k + 1.

    G does not depend on the bits, and e is at most a constant over R. So for enough bits the error
    after any fixed number of steps n is as small as one likes. If the rule for a step holds only
    while Z is at most some `room`, ask for G_n e <= room as well. As G only grows for B >= 1, the
    rule then holds at each step up to n. These last two sentences are by hand.
    """
    error, times, new, count = unknown("Z"), unknown("B"), unknown("e"), unknown("G")
    after = unknown("Z after")
    with given(times >= 1, new >= 0):
        return repeats(
            [(error, after), (count, times * count + 1)],
            start=[(error, new), (count, 1)],
            keeps=[error <= count * new, count >= 1],
            new=[after],
            each=[after <= times * error + new],
            using=[times * error <= times * count * new, times * count >= count],
        )


@theorem
def two_to_the_bits_passes_any_number():
    """2^m is more than m. So for enough bits, R = 2^(bits // 2) is above any fixed number."""
    power, count = unknown("2^m"), unknown("m")
    return repeats(
        [(power, 2 * power), (count, count + 1)],
        start=[(power, 1), (count, 0)],
        keeps=[power >= count + 1, count >= 0],
    )


# --- 6. Each check that stops a run passes for enough bits. ---
#
# There are seven places with `raise _Lost`. Given are a floor and a ceiling for distances, and a
# ceiling for speeds. Those for the pulls, the stiffness, and the length of a step follow from them.

_scale = unknown("F", above=0)  # 2^fine, which also grows with the bits.


@theorem
def no_mass_is_too_light():
    """1. `_Run.__init__`: `light` is the strength m, times F^2, rounded down. It is above 0 if
    F >= 1 and F m >= 1. This one is about the masses, and not about the distances.
    """
    strength, light = unknown("m", above=0), unknown("light")
    with given(_scale >= 1, _scale * strength >= 1, light > strength * _scale**2 - 1):
        return show(light > 0, using=[_scale * (_scale * strength - 1) >= 0])


@theorem
def no_error_is_too_large_for_its_numbers():
    """2. `_Factor.add`: an error of at most C / R is below 2^drop for R > 2^32 C / least.

    `least` is a floor for the first number of the series. For an arrow that is its longest part, at
    least |q| over the root of D. For the square and the cube it is half of the true one.
    """
    off, cut, errors = unknown("error"), unknown("2^drop"), unknown("C", above=0)
    least, largest = unknown("least", above=0), unknown("largest")
    with given(
        *[off <= errors / _root_bits, cut > largest / 2**32, largest >= least],
        _root_bits * least > 2**32 * errors,
        example=[
            *[errors == 1, least == 1, largest == 1, _root_bits == 2**33, off == 0, cut == 1],
        ],
    ):
        return show(off < cut, using=[errors / _root_bits < least / 2**32])


@theorem
def no_square_is_lost_in_its_error():
    """3. `_first`: the square is off by 2 u at most, and so is `error`. So `low` > 0 if S_0 > 4 u.

    The errors of an arrow are 0 at the start of a step, so `error` is the 2 that `next` adds.
    """
    square, true = unknown("square"), unknown("S_0", above=0)
    with given(square >= true - 2 * _UNIT, true > 4 * _UNIT):
        return show(square - 2 * _UNIT > 0)


@theorem
def no_two_are_too_close_to_follow():
    """4. `_plan`: `near` is a distance d times F, rounded down twice. It is at least 2^(fine // 2).

    `root` is that power of 2, so F is at least its square. It is enough that d times it is >= 3.
    """
    near, apart, root = unknown("near"), unknown("d", above=0), unknown("root")
    with given(near >= apart * _scale - 2, _scale >= root**2, root >= 1, apart * root >= 3):
        return show(
            near >= root,
            using=[apart * (_scale - root**2) >= 0, (apart * root - 3) * root >= 0],
        )


@theorem
def no_step_is_too_short():
    """5. `_plan`: `step` is at least 2^24, if F d / (2 L) >= 2^28, with L = 2 V + A + D + 2.

    Here d and D are the floor and the ceiling of `near`, V a ceiling of `pace`, and A of the two
    `pulls`, all as lengths and not yet times F. `root` is that of v^2 + a d / 2 rounded up.
    `fate` gives no `longest`. Dropping the last digits of a number of over 24 loses less than half.
    """
    pace, pull, apart = unknown("v"), unknown("a"), unknown("d")
    least, root = unknown("least", above=0), unknown("root")
    fast, strong, wide = unknown("V"), unknown("A"), unknown("D")
    one = unknown("1 / F", above=0)
    long = 2 * fast + strong + wide + 2
    with given(
        *[pace >= 0, pace <= fast, pull >= 0, pull <= strong, apart >= least, apart <= wide],
        *[one <= 1, root >= 0, root**2 <= pace**2 + pull * apart / 2 + one],
    ):
        turns = show(
            root**2 <= (pace + pull + apart + 1) ** 2,
            using=[pace * pull >= 0, pace * apart >= 0, pull * apart >= 0],
        )
    total = unknown("v + a + d + 1", above=0)
    with given(root >= 0, root**2 <= total**2):
        flat = show(root <= total, using=[root + total > 0])
    with given(
        pace <= fast, pull <= strong, apart <= wide, one <= 1, root <= pace + pull + apart + 1
    ):
        flat = flat and show(2 * (pace + root + one) <= 2 * long)
    reach, quarter, step = unknown("reach"), unknown("reach // 4"), unknown("step")
    below, length = unknown("below", above=0), unknown("L", above=0)
    with given(
        *[below <= 2 * length, apart >= least, reach > apart * _scale / below - 1],
        *[_scale * least >= 2**29 * length, quarter > reach / 4 - 1, step >= quarter / 2],
        example=[
            *[least == 1, apart == 1, below == 1, length == 1, _scale == 2**29, reach == 2**29],
            *[quarter == 2**27, step == 2**26],
        ],
    ):
        far = show(apart * _scale / below >= 2**28)
        return turns and flat and far and show(step >= 2**24)


@theorem
def no_step_is_too_long():
    """6. `_grow`: `angle` is at most 1/25, if F >= 250 (2 H^2 + 1), with H a ceiling on the step.

    For one pair: the pulls on both are at least 4.32 k / d^2, with k the two strengths. And `reach`
    is the t with v t + a t^2 / 2 <= d / 4, so a t^2 <= d / 2. A step is at most t / 4. So k h^2 /
    d^3 is at most 1 / 138.24. The stiffness is the sum over two pairs, rounded up, of 2 (256/239)^3
    k / d^3. That makes 0.0356, as the code says, and the rest is for what is rounded. It also gives
    H: h^2 is at most D^3 / (138.24 k), with D a ceiling on the distance.
    """
    both, apart, pull = unknown("k", above=0), unknown("d", above=0), unknown("a")
    pace, reach, step = unknown("v"), unknown("t"), unknown("h")
    with given(
        *[pace >= 0, reach >= 0, step >= 0, 4 * step <= reach],
        *[pull * apart**2 >= exact("4.32") * both],
        pace * reach + pull * reach**2 / 2 <= apart / 4,
    ):
        one = show(
            both * step**2 <= apart**3 / exact("138.24"),
            using=[
                *[pace * reach >= 0, pull * reach**2 <= apart / 2, 16 * step**2 <= reach**2],
                pull * reach**2 * apart**2 <= apart**3 / 2,
                (pull * apart**2 - exact("4.32") * both) * reach**2 >= 0,
                both * 16 * step**2 <= both * reach**2,
            ],
        )
    stiff, angle, high = unknown("stiff"), unknown("angle"), unknown("H")
    first, second = unknown("k1 / d1^3"), unknown("k2 / d2^3")
    share = 2 * exact("256/239") ** 3
    with given(
        *[step >= 0, step <= high, 250 * (2 * high**2 + 1) <= _scale],
        *[first * step**2 <= 1 / exact("138.24"), second * step**2 <= 1 / exact("138.24")],
        stiff <= share * (first + second) + 2 / _scale,
        angle <= stiff * step**2 + 1 / _scale,
        example=[
            *[step == 0, high == 0, _scale == 250, first == 0, second == 0, stiff == 0, angle == 0]
        ],
    ):
        rounds = (2 * high**2 + 1) / _scale
        two = show(
            angle <= exact("1/25"),
            using=[
                stiff * step**2 <= (share * (first + second) + 2 / _scale) * step**2,
                2 * step**2 / _scale <= 2 * high**2 / _scale,
                rounds <= exact("1/250"),
            ],
        )
    return one and two


@theorem
def no_bound_grows_too_wide():
    """7. `_grow`: the bound `off` on the error has to be small next to the closest distance.

    `light` is a ceiling on the sum of two of `lightness`, and B Z + u on the new `off`, from
    `a_step_multiplies_the_bounds_by_a_fixed_number`. `errors_vanish_over_many_steps` makes Z as
    small as one likes. So what is given last holds for enough bits.
    """
    off, light, most = unknown("off"), unknown("l1 + l2"), unknown("light")
    gap, near, least = unknown("gap"), unknown("near"), unknown("least", above=0)
    grown = unknown("B Z + u")
    with given(
        *[off >= 0, off <= grown, light >= 0, light <= most, gap <= off * light + _UNIT],
        *[near >= least, 256 * (grown * most + _UNIT) <= least],
    ):
        return show(
            256 * gap <= near, using=[off * light <= off * most, off * most <= grown * most]
        )


@theorem
def every_check_passes_for_enough_bits():
    """If distances have a floor and a ceiling, and speeds a ceiling, no check stops the run.

    This is for any fixed number of steps. Each theorem says how many bits are enough, by what R or
    F has to be above. The least of those that will do is then enough for all seven.
    """
    return (
        two_to_the_bits_passes_any_number()
        and no_mass_is_too_light()
        and no_error_is_too_large_for_its_numbers()
        and no_square_is_lost_in_its_error()
        and no_two_are_too_close_to_follow()
        and no_step_is_too_short()
        and no_step_is_too_long()
        and no_bound_grows_too_wide()
    )


@theorem
def the_new_error_of_a_step_vanishes():
    """From the rules alone: what a step adds is at most C / 2^(bits // 2), with one C for all bits.

    `bits` is for those in use at that step (`dropping_digits_adds_little`).
    """
    return (
        a_weighted_sum_is_at_most_this()
        and the_errors_of_the_cubes_hold_themselves_down()
        and one_more_coefficient_is_off_by_little()
        and errors_at_most_double_with_each_coefficient()
        and all_errors_of_a_step_vanish()
        and what_a_step_adds_vanishes()
        and dropping_digits_adds_little()
    )


@theorem
def the_program_follows_the_rules():
    """The program follows the rules above, if distances have a floor.

    Given a floor and a ceiling for distances, and a ceiling for speeds. One step is open:
    `a_motion_is_a_power_series_within_reach`.
    """
    return (
        each_coefficient_follows_the_rules()
        and the_new_error_of_a_step_vanishes()
        and a_step_multiplies_the_bounds_by_a_fixed_number()
        and errors_vanish_over_many_steps()
        and every_check_passes_for_enough_bits()
    )
