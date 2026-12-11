"""The older solver adds no more error in a step than these rules say, so more bits help.

A part of `for_ever.chem.py`. It is about `three_body_fates`, and shows what `proof_stopping` calls
`the_program_follows_the_rules`. Nothing here rests on Lean.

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
those of `ErrorRules` in `lean/StoppingDigits.lean`, where phi can be anything up to 1/4.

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
    """
    return sorry(
        "known: for a law of motion that is a power series, a motion that stays away from where "
        "two bodies meet goes on in complex time (Cauchy), and if a power series changes by at "
        "most M while |t| < R, then its coefficient k is at most M / R^k for each k from 1"
    )


@theorem
def no_arrow_changes_by_more_than_a_quarter():
    """`reach` is so short that v t + a t^2 / 2 < d / 4 before it, and no arrow changes by more.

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
    a, b, doubt = unknown("a"), unknown("b"), unknown("s_0")
    g, low, high = unknown("g", above=0), unknown("A", above=0), unknown("B", above=0)
    most, least = unknown("most"), unknown("least")
    floor, above = unknown("floor"), unknown("above")
    with given(low == a - _UNIT, floor > low, high == b + _UNIT, b > 0, above <= high, above > 0):
        # What is rounded: 1 / (a^2 floor) < 1 / A^3, and 1 / (b^2 above) >= 1 / B^3.
        rounds = show(a**2 * floor >= low**3, using=[a >= low, a**2 >= low**2]) and show(
            b**2 * above <= high**3, using=[b**2 <= high**2, b**2 * above <= b**2 * high]
        )
    with given(a >= g, b >= a, b**2 - a**2 == 2 * doubt, doubt >= 0):
        near = show(g * (b - a) <= doubt, using=[(b - a) * (b + a - 2 * g) >= 0])
    with given(high >= low):
        bend = show(
            (high**3 - low**3) * low <= 3 * (high - low) * high**3,
            using=[high**2 >= low**2, high**3 >= low**3, high**3 >= low * high**2],
        ) and show(
            1 / low**3 - 1 / high**3 <= 3 * (high - low) / low**4,
            using=[(high**3 - low**3) * low <= 3 * (high - low) * high**3],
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
