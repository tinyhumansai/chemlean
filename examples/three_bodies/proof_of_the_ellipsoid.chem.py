"""Why some of the bounds in `three_body_ellipsoid.chem.py` hold, for every case at once.

That program argues for its bounds in its docstrings. Each theorem here shows one of those
arguments, and the headings name the function that uses it. They are about formulas. **They do not
show that the program computes these formulas**, or that the steps join up as it says. These parts
are still by hand:

- `_dropped`, `_range`, and the sums over orders in `_power_gap`, `_tides`, and `_solve`, as they
  have any number of terms;
- that each number is rounded the way its docstring says;
- the first time at which a distance could be off by 1/256, in `_one`;
- from two parts to many: a matrix cut by less than a unit in each place, in `_rescale` and `_push`;
- that a matrix M moves an ellipsoid P to M P M^T, in `_push`.
"""

from chemlean import *

_raw = use("interacting_bodies")


# --- How an error grows within a step: `_grown`. ---

_place, _pace = unknown("place", above=0), unknown("pace", above=0)
_stiff = unknown("stiff", above=0)
_time = unknown("t")


def _most_place(t):
    """More than place cosh(x t) + pace sinh(x t) / x, with x^2 = stiff: a few terms of each."""
    s = _stiff * t**2
    even = 1 + s / 2 + s**2 / 24 + s**3 / 720 + s**4 / 31680
    odd = t * (1 + s / 6 + s**2 / 120 + s**3 / 5040 + s**4 / 302400)
    return _place * even + _pace * odd


def _most_pace(t):
    """How fast that grows."""
    s = _stiff * t**2
    even = _stiff * t * (1 + s / 6 + s**2 / 120 + s**3 * exact("8/31680"))
    odd = 1 + s / 2 + s**2 / 24 + s**3 / 720 + s**4 * exact("9/302400")
    return _place * even + _pace * odd


def _stretch():
    return 1 + _stiff / 2 + _stiff**2 / 12


@theorem
def the_guess_for_the_growth_is_consistent():
    """The bound on the pace is how fast the one on the place grows, and itself grows enough.

    This is for a stiffness of at most 12, which the program asks for, and for t from 0 to 1.
    """
    with given(_stiff <= 12, _time >= 0, _time <= 1):
        rates = [(_time, 1)]
        speeds = change(_most_place(_time), rates) == _most_pace(_time)
        enough = change(_most_pace(_time), rates) >= _stiff * _most_place(_time)
        return show(speeds) and show(enough, using=[_stiff * _time**2 <= 12])


@theorem
def an_error_stays_below_the_guess():
    """Let U and V be bounds on the errors of place and pace, that grow as the equations allow.

    All that was added to the place so far is p, and to the pace q. Here `rest` is U - p, and `left`
    is V - q. So rest' is at most V = left + q, and left' at most stiff U = stiff (rest + p).
    `guess` and `slope` are those of the theorem before, which shows what is said of them here.

    The start has to have some room. As it can be as small as one likes, the bound also holds with
    none. That last step is by hand.
    """
    guess, slope, bend = unknown("guess"), unknown("slope"), unknown("slope'")
    rest, left = unknown("rest"), unknown("left")
    rest_rate, left_rate = unknown("rest'"), unknown("left'")
    added, pushed = unknown("p"), unknown("q")
    room, pace_room = unknown("room", above=0), unknown("room of the pace", above=0)
    below, slower = guess - rest - _place, slope - left - _pace
    return lasts(
        [
            *[(guess, slope), (slope, bend), (rest, rest_rate), (left, left_rate)],
            *[(added, unknown("p'")), (pushed, unknown("q'"))],
        ],
        always=[below > 0, slower > 0],
        never_falls=[below >= room, slower >= pace_room],
        throughout=[
            *[bend >= _stiff * guess, added <= _place, pushed <= _pace],
            *[rest_rate <= left + pushed, left_rate <= _stiff * (rest + added)],
        ],
        using=[_stiff * (rest + added) <= _stiff * (rest + _place), _stiff * below >= 0],
    )


@theorem
def the_growth_is_what_the_program_says():
    """At the end of the step the guess is at most what `_grown` gives, if stiff is at most 12."""
    with given(_stiff <= 12):
        return show(_most_place(exact(1)) <= _stretch() * (_place + _pace)) and show(
            _most_pace(exact(1)) <= _stretch() * (_stiff * _place + _pace)
        )


# --- How gravity changes with the place: `_bound_pulls`, 5 and 6. ---

_a = [unknown(f"a{way}", "m") for way in "xyz"]
_u = [unknown(f"u{way}", "m") for way in "xyz"]
_distance = sqrt(sum(x**2 for x in _a))
_UNIT = quantity("1 kg m^3 s^-2")  # G m1 m2, for a G of 1 and bodies of 1 kg.


def _turned():
    (a, b, c), (x, y, z) = _a, _u
    return [a * y - b * x, a * z - c * x, b * z - c * y]


def _pull():
    """The pull of the library between two bodies of 1 kg, with G = 1."""
    still = [quantity("0 m/s")] * 3
    one = _raw.body(quantity("1 kg"), [quantity("0 m")] * 3, still)
    other = _raw.body(quantity("1 kg"), _a, still)
    return _raw.gravity(quantity("1 m^3 kg^-1 s^-2"))(one, other)


_W, _C = unknown("W"), unknown("C")  # Any two such numbers, with W >= C >= 0.


def _parts():
    """|u|^2 |a|^2 and (a.u)^2. The first is larger, by the squares of what is turned away."""
    along = sum(a * b for a, b in zip(_a, _u, strict=True))
    return sum(x**2 for x in _u) * _distance**2, along**2


@theorem
def a_pull_changes_by_at_most_2_over_the_cube():
    """Move the other body at the rate u. The pull then changes at a rate of at most 2 |u| / r^3."""
    with given(_distance > 0):
        moving = list(zip(_a, _u, strict=True))
        changes = sum(change(x / _UNIT, moving) ** 2 for x in _pull())
        both, along = _parts()
        steps = show(changes == (3 * along + both) / _distance**8) and show(
            both >= along, using=_turned()
        )
    with given(_W >= _C, _C >= 0):
        return steps and show(3 * _C + _W <= 4 * _W)


@theorem
def the_second_change_is_at_most_6_over_the_fourth():
    """So what a straight line leaves out is at most half of 6 |u|^2 / r^4."""
    with given(_distance > 0):
        moving = list(zip(_a, _u, strict=True))
        bends = sum(change(change(x / _UNIT, moving), moving) ** 2 for x in _pull())
        both, along = _parts()
        mix = 9 * both**2 - 18 * both * along + 45 * along**2
        steps = show(bends == mix / _distance**12) and show(both >= along, using=_turned())
    with given(_W >= _C, _C >= 0):
        return steps and show(9 * _W**2 - 18 * _W * _C + 45 * _C**2 <= 36 * _W**2)


@theorem
def a_matrix_is_no_larger_than_its_largest_row():
    """5: w is sqrt(m) |u| for each body, and k the 2 / r^3 of each pair, so k is not below zero.

    The root of each mass is the unknown here. `most` is at least what each row adds up to.
    """
    x, y, z = (unknown(f"w{i}") for i in (1, 2, 3))
    a, b, c = (unknown(f"sqrt(m{i})", above=0) for i in (1, 2, 3))
    one, two, three = (unknown(f"k{i}", above=0) for i in (12, 13, 23))
    most = unknown("most")
    rows = [
        one * (a**2 + b**2) + two * (a**2 + c**2),
        one * (a**2 + b**2) + three * (b**2 + c**2),
        two * (a**2 + c**2) + three * (b**2 + c**2),
    ]
    with given(*(row <= most for row in rows)):
        pulls = [
            (one * b**2 + two * c**2) * x + one * a * b * y + two * a * c * z,
            (one * a**2 + three * c**2) * y + one * a * b * x + three * b * c * z,
            (two * a**2 + three * b**2) * z + two * a * c * x + three * b * c * y,
        ]
        # A symmetric matrix is as large as the most that w.(matrix w) is, for a w of length 1.
        size = x * pulls[0] + y * pulls[1] + z * pulls[2]
        squares = [(x * a - y * b), (x * b - y * a), (x * a - z * c), (x * c - z * a)]
        squares += [(y * b - z * c), (y * c - z * b)]
        return show(size <= most * (x**2 + y**2 + z**2), using=squares)


# --- A power of a polynomial: `_power_gap`. ---


@theorem
def the_error_of_a_power_changes_as_said():
    """Q = W S^(odd/2) has Q' = S^(odd/2 - 1) (2 S W' + odd S' W) / 2, for the powers in use."""
    square, found = unknown("S", above=0), unknown("W")
    rate, other = unknown("S'"), unknown("W'")
    root, rates = sqrt(square), [(square, rate), (found, other)]
    return all(
        show(
            change(found * root**odd, rates)
            == root ** (odd - 2) * (2 * square * other + odd * rate * found) / 2
        )
        for odd in (3, 5)
    )


# --- Ellipsoids: `_push`, `_widen`, and `_rescale`. ---


@theorem
def two_ellipsoids_fit_in_a_third():
    """(a + b)^2 <= (1 + t) a^2 + (1 + 1/t) b^2, and `_widen` uses t = 1."""
    a, b, t = unknown("a"), unknown("b"), unknown("t", above=0)
    return show((a + b) ** 2 <= (1 + t) * a**2 + (1 + 1 / t) * b**2, using=[t * a - b])


@theorem
def a_cut_part_is_covered_by_the_diagonal():
    """Cut the part at i, j of a matrix by less than a unit. Then c.(matrix c) changes by at most

    half a unit times c_i^2 + c_j^2. Over rows of n parts, n units on the diagonal cover that.
    """
    c, d, cut = unknown("ci"), unknown("cj"), unknown("cut")
    with given(cut >= 0, cut <= 1):
        half = (c**2 + d**2) / 2
        return show(cut * c * d <= half, using=[c - d, c + d]) and show(
            cut * c * d >= -half, using=[c - d, c + d]
        )


# --- Products of things that are known roughly: `_bound_pulls`, 3, and `_tides`, 3. ---


@theorem
def a_product_is_off_by_at_most_this():
    """x y - X Y is at most |x - X| |y| + |X| |y - Y|, in either direction."""
    x, y, true_x, true_y = unknown("x"), unknown("y"), unknown("X"), unknown("Y")
    off, other, size, large = (unknown(n, above=0) for n in ("gx", "gy", "|y|", "|X|"))
    with given(
        *[x - true_x <= off, true_x - x <= off, y - true_y <= other, true_y - y <= other],
        *[y <= size, -y <= size, true_x <= large, -true_x <= large],
    ):
        most = off * size + large * other
        return show(x * y - true_x * true_y <= most) and show(true_x * true_y - x * y <= most)


# --- The mass norm: `_weigh`, and `_bound_pulls`, 4. ---


@theorem
def an_arrow_is_no_longer_than_the_mass_norm_allows():
    """|u12|^2 <= (m1 + m2) / (m1 m2) |u|^2, with both sides times m1 m2 M.

    This is for one direction. The squares of all directions add up.
    """
    m1, m2, m3 = (unknown(f"m{i}", above=0) for i in (1, 2, 3))
    one, two = unknown("u12"), unknown("u13")
    norm = (m1 * m2 * one**2 + m1 * m3 * two**2 + m2 * m3 * (two - one) ** 2) / (m1 + m2 + m3)
    pair, every = m1 + m2, m1 + m2 + m3
    return show(pair * every * norm >= m1 * m2 * every * one**2, using=[pair * two - m2 * one])


@theorem
def a_wrong_pull_counts_as_said():
    """A pull of one pair that is off by g moves body 1 by m2 g and body 2 by -m1 g.

    The sum of m |error|^2 is then m1 m2 (m1 + m2) g^2. The common centre does not move.
    """
    m1, m2, gap = unknown("m1", above=0), unknown("m2", above=0), unknown("g")
    first, second = m2 * gap, -m1 * gap
    still = show(m1 * first + m2 * second == 0)
    return still and show(m1 * first**2 + m2 * second**2 == m1 * m2 * (m1 + m2) * gap**2)
