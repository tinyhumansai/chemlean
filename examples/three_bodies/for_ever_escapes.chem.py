"""If one body leaves with speed to spare, the older solver finds it, after finitely many steps.

A part of `for_ever.chem.py`, about `three_body_fates`. `notes/2-every-escape-is-found.md` has the
same argument in words.

**A clean escape.** Bodies 1 and 2 are the pair, at a distance r from each other, and body 3 leaves.
R is its distance from the centre of the pair, R' how fast that grows, and V its whole velocity past
that centre. No two bodies ever meet, r stays at most some L, R grows past any number, and R' goes
to some v above 0. With no limits in the prover, the last two are said with numbers: for any `far`
and any e above 0, there is a time T from which on R >= far and v - e <= R' <= v + e.

**The claim.** Then `fate`, with no limit on steps and bits, stops after finitely many steps. If the
energy is at most 0, it says "thrown out". If the energy is above 0, it can say "flies apart", which
is true as well: it looks at the energy before each run. There is one exception. `fate` works out
the energy and its test with at most 3000 digits, and there are escapes that need more
(`three_thousand_digits_can_be_too_few` in `rare_starts`). So the claim is for starts for which
3000 digits are enough, and `the_test_passes_on_tight_bounds` says what is enough.

**The signs.** All but the first part is about plain numbers, in any fixed units.

    p = G m1 m2,  q = G m3 (m1 + m2),  g = G M, with M the mass of all three
    n = m3 (m1 + m2) / M, and mu = m1 m2 / (m1 + m2)
    E = the energy of all three, and H = mu |r'|^2 / 2 - p / r, that of the pair alone
    K = n v^2 / 2 - E, which is what binds the pair in the end

How the parts join is said in the docstrings, and no machine checks it.
"""

from chemlean import *

_raw = use("interacting_bodies")
_rules = use("for_ever_rules")
_time = use("for_ever_time")
_grown = use("proof_of_the_ellipsoid")


# --- 1. What gravity says, from the pulls of the library. ---

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_pair, _all = _m1 + _m2, _m1 + _m2 + _m3


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _size(arrow):
    return sqrt(_dot(arrow, arrow))


def _turned(one, other):
    """What is left of one arrow across the other: their cross product, but for signs."""
    (a, b, c), (x, y, z) = one, other
    return [a * y - b * x, a * z - c * x, b * z - c * y]


def _from(start, times, arrow):
    return [a + times * b for a, b in zip(start, arrow, strict=True)]


# The way from the centre of the pair to the leaver, and that within the pair over m1 + m2, as in
# `for_ever_after`. The centre itself stays at 0 here, as the laws are the same wherever it is.
_d, _s = _arrow("D", "m"), _arrow("s", "m/kg")
_dv, _sv = _arrow("D'", "m/s"), _arrow("s'", "m/kg/s")
_zero, _still = [quantity("0 m")] * 3, [quantity("0 m/s")] * 3
_one = _raw.body(_m1, _from(_zero, -_m2, _s), _from(_still, -_m2, _sv))
_two = _raw.body(_m2, _from(_zero, _m1, _s), _from(_still, _m1, _sv))
_three = _raw.body(_m3, _d, _dv)
_bodies = [_one, _two, _three]


def _away(one, other):
    return [a - b for a, b in zip(one.place, other.place, strict=True)]


_to_one, _to_two, _within = _away(_three, _one), _away(_three, _two), _away(_two, _one)
_d1, _d2, _near = _size(_to_one), _size(_to_two), _size(_within)
_within_pace = [_pair * a for a in _sv]


def _apart():
    return _near > 0, _d1 > 0, _d2 > 0


def _rates():
    """Newton's law, with the pulls of the library."""
    pull, gains = _raw.gravity(_strength), []
    for one in _bodies:
        pulls = [pull(one, other) for other in _bodies if other is not one]
        gains.append([sum(forces) / one.mass for forces in zip(*pulls, strict=True)])
    centre = [(_m1 * a + _m2 * b) / _pair for a, b in zip(gains[0], gains[1], strict=True)]
    leaver = [a - b for a, b in zip(gains[2], centre, strict=True)]
    within = [(b - a) / _pair for a, b in zip(gains[0], gains[1], strict=True)]
    return [
        *zip([*_d, *_s], [*_dv, *_sv], strict=True),
        *zip([*_dv, *_sv], [*leaver, *within], strict=True),
    ]


_example = [
    *[_strength == quantity("1 m^3 kg^-1 s^-2"), *(m == quantity("1 kg") for m in (_m1, _m2, _m3))],
    *[a == quantity(size) for a, size in zip(_d, ["9 m", "2 m", "6 m"], strict=True)],
    *[a == quantity(size) for a, size in zip(_s, ["1 m/kg", "0 m/kg", "0 m/kg"], strict=True)],
]
_share, _pair_share = _m3 * _pair / _all, _m1 * _m2 / _pair


def _pair_energy():
    """H, the energy of the pair alone."""
    moving = _pair_share * _dot(_within_pace, _within_pace) / 2
    return moving - _strength * _m1 * _m2 / _near


@theorem
def the_spin_never_changes():
    """n D x D' + mu r x r', the spin of all three seen from their common centre, in each part."""
    with given(*_apart(), example=_example):
        rates = _rates()
        outer, inner = _turned(_d, _dv), _turned(_within, _within_pace)
        return all(
            show(change(_share * a + _pair_share * b, rates) == 0)
            for a, b in zip(outer, inner, strict=True)
        )


def _own_energy():
    """E as `energy` in `three_body_fates` works it out, from pairs: seen from the common centre."""
    total = 0 * _pair_energy()
    for one, other, apart in ((_one, _two, _near), (_one, _three, _d1), (_two, _three, _d2)):
        both = one.mass * other.mass
        pace = [a - b for a, b in zip(one.velocity, other.velocity, strict=True)]
        total += both * _dot(pace, pace) / (2 * _all) - _strength * both / apart
    return total


@theorem
def the_energy_never_changes():
    """E stays as it was at the start, for as long as no two bodies meet."""
    with given(*_apart(), example=_example):
        return show(change(_own_energy(), _rates()) == 0)


@theorem
def the_energy_splits_in_three():
    """E = H + n |D'|^2 / 2 - G m1 m3 / d1 - G m2 m3 / d2."""
    with given(*_apart(), example=_example):
        outer = _share * _dot(_dv, _dv) / 2
        pulled = _strength * _m1 * _m3 / _d1 + _strength * _m2 * _m3 / _d2
        return show(_own_energy() == _pair_energy() + outer - pulled)


@theorem
def the_leaver_stays_away_from_both():
    """Each d_i is at least R - r. The arrow D is a - b, with a that from one of the pair to body 3.

    b is m2 s or -m1 s, the way from that one to the centre, so its length is at most r.
    """
    one, other = _arrow("a", "m"), _arrow("b", "m")
    long, along = _size(one) * _size(other), _dot(one, other)
    with given(_size(one) > 0, _size(other) > 0):
        steps = show(long**2 >= along**2, using=_turned(one, other))
    product, dot = unknown("|a| |b|", above=0), unknown("a . b")
    with given(product**2 >= dot**2):
        steps = steps and show(product + dot >= 0)
    far, near = unknown("R", above=0), unknown("r", above=0)
    first, second = unknown("|a|", above=0), unknown("|b|", above=0)
    with given(far**2 == first**2 - 2 * dot + second**2, first * second + dot >= 0):
        steps = steps and show((first + second) ** 2 >= far**2)
    with given((first + second) ** 2 >= far**2, second <= near):
        steps = steps and show(first + second >= far) and show(first >= far - near)
    return steps


@theorem
def the_pair_bends_as_its_energy_says():
    """mu (r^2)'' = 4 H + 2 G m1 m2 / r + 2 mu G m3 (a2 - a1), where a_i is r . d_i / |d_i|^3.

    Each a_i is at most r / d_i^2 in size, as r . d <= |r| |d|. So what body 3 does to the pair
    takes at most 2 mu G m3 r (1 / d1^2 + 1 / d2^2) from this.
    """
    with given(*_apart(), example=_example):
        rates = _rates()
        bend = change(change(_dot(_within, _within), rates), rates)
        tides = _dot(_within, _to_two) / _d2**3 - _dot(_within, _to_one) / _d1**3
        own = 4 * _pair_energy() + 2 * _strength * _m1 * _m2 / _near
        return show(_pair_share * bend == own + 2 * _pair_share * _strength * _m3 * tides)


@theorem
def an_arrow_splits_into_along_and_across():
    """|D|^2 |D'|^2 = (D . D')^2 + |D x D'|^2, so |V|^2 = R'^2 + (|D x V| / R)^2, and each part is

    at most the whole. With r for D, it also bounds |r x r'|^2 by r^2 |r'|^2.
    """
    across = _turned(_d, _dv)
    whole = _dot(_d, _d) * _dot(_dv, _dv)
    return show(whole == _dot(_d, _dv) ** 2 + _dot(across, across))


# --- 2. The pair ends up bound, by at least G m1 m2 / (4 L). ---

_p, _q, _g, _n, _mu, _most = (unknown(name, above=0) for name in ("p", "q", "g", "n", "mu", "L"))
_total, _left, _v, _e = unknown("E"), unknown("H"), unknown("v", above=0), unknown("e", above=0)
_r, _far, _leaving = unknown("r", above=0), unknown("R", above=0), unknown("R'")


@theorem
def the_spin_of_the_pair_stays_bounded():
    """(mu |r x r'|)^2 <= 2 mu (L^2 top + p L), with `top` at least 0 and at least E + q / L.

    `turn` is mu |r x r'|, and `moving` is mu |r'|^2 / 2 = H + p / r. From R = 2 L on, each d_i is
    at least L, and H is at most E plus the pulls of body 3, which add up to at most q / L.
    """
    turn, moving, top = unknown("turn"), unknown("moving"), unknown("top")
    with given(
        *[_r <= _most, turn**2 <= 2 * _mu * _r**2 * moving, moving == _left + _p / _r],
        *[_left <= top, top >= 0],
    ):
        return show(
            turn**2 <= 2 * _mu * (_most**2 * top + _p * _most),
            using=[
                _r**2 * moving == _r**2 * _left + _p * _r,
                *[_r**2 * _left <= _r**2 * top, _r**2 <= _most**2, _r**2 * top <= _most**2 * top],
                *[_p * _r <= _p * _most, _r**2 * moving <= _most**2 * top + _p * _most],
            ],
        )


@theorem
def the_leaver_moves_straight_out_in_the_end():
    """n |V|^2 <= n (v + e)^2 + S^2 / (n R^2), where S bounds the spin of the leaver.

    S is the whole spin and the most that the pair can have of it. `side` is |D x V| / R. The spin
    of the leaver, n |D x V|, is at most S. So `side` goes to 0.
    """
    side, speed, spin = unknown("side"), unknown("|V|"), unknown("S", above=0)
    with given(
        *[speed**2 == _leaving**2 + side**2, side >= 0, _n * _far * side <= spin],
        *[_leaving >= 0, _leaving <= _v + _e],
    ):
        return show(
            _n * speed**2 <= _n * (_v + _e) ** 2 + spin**2 / (_n * _far**2),
            using=[
                _n**2 * _far**2 * side**2 <= spin**2,
                _n * side**2 <= spin**2 / (_n * _far**2),
                _leaving**2 <= (_v + _e) ** 2,
                _n * _leaving**2 <= _n * (_v + _e) ** 2,
            ],
        )


@theorem
def a_loose_pair_would_fly_open():
    """Suppose that K <= p / (4 L). Then mu (r^2)'' is at least p / (2 L) at every late time.

    `outer` is n |V|^2 / 2. As E is H + `outer` less what body 3 stores, H is at least E - `outer`.
    `tides` is what body 3 does to the pair. Late means that R is so large, and e so small, that the
    last two in `given` hold. Both do from some time on, by the theorem before and as d_i >= R - L.
    """
    outer, tides, bend = unknown("outer"), unknown("tides"), unknown("mu (r^2)''")
    with given(
        *[_r <= _most, _left >= _total - outer, bend >= 4 * _left + 2 * _p / _r - tides],
        _n * _v**2 / 2 - _total <= _p / (4 * _most),
        *[outer <= _n * _v**2 / 2 + _p / (16 * _most), tides <= _p / (4 * _most)],
        example=[
            *[one == 1 for one in (_r, _most, _p, _n, _v)],
            *[outer == exact("1/2"), _total == exact("1/4"), _left == 0, tides == 0, bend == 2],
        ],
    ):
        return show(bend >= _p / (2 * _most), using=[_p / _r >= _p / _most])


@theorem
def a_square_that_bends_up_passes_any_bound():
    """If Q'' >= c from some time on, then Q >= Q0 + Q0' t + c t^2 / 2, with t counted from then.

    That is above L^2 once c t >= 4 |Q0'| and c t^2 >= 4 L^2. Here Q is r^2, which is at most L^2.
    So the pair is not loose: K > p / (4 L). `room` can be as small as one likes.
    """
    clock, square, pace, bend = unknown("t"), unknown("Q"), unknown("Q'"), unknown("Q''")
    first, start, least = unknown("Q0", above=0), unknown("Q0'"), unknown("c", above=0)
    room, size = unknown("room", above=0), unknown("|Q0'|")
    fast = lasts(
        [(clock, 1), (pace, bend)],
        always=[pace > start + least * clock - room],
        never_falls=[pace - start - least * clock >= 0],
        throughout=[bend >= least],
    )
    wide = lasts(
        [(clock, 1), (square, pace)],
        always=[square > first + start * clock + least * clock**2 / 2 - room],
        never_falls=[square - first - start * clock - least * clock**2 / 2 >= 0],
        throughout=[pace >= start + least * clock],
    )
    with given(
        *[size >= -start, clock > 0, least * clock >= 4 * size],
        *[least * clock**2 >= 4 * _most**2, square >= first + start * clock + least * clock**2 / 2],
    ):
        over = show(
            square > _most**2,
            using=[size * clock >= -start * clock, least * clock**2 >= 4 * size * clock],
        )
    return fast and wide and over


@theorem
def the_pair_ends_up_bound():
    """In a clean escape K = n v^2 / 2 - E is more than p / (4 L), and -K is the limit of H.

    That H goes to -K follows from E = H + n |V|^2 / 2 less the pulls of body 3, which go to 0.
    """
    return (
        the_spin_never_changes()
        and the_energy_splits_in_three()
        and the_energy_never_changes()
        and the_leaver_stays_away_from_both()
        and the_pair_bends_as_its_energy_says()
        and an_arrow_splits_into_along_and_across()
        and the_spin_of_the_pair_stays_bounded()
        and the_leaver_moves_straight_out_in_the_end()
        and a_loose_pair_would_fly_open()
        and a_square_that_bends_up_passes_any_bound()
    )


# --- 3. The test of `least_speed` holds from some time on, with room to spare. ---


@theorem
def the_room_in_the_test_is_this():
    """With A = R / 8, as tried first: r + 2 L <= A, A + 2 L <= R, R' >= v / 2, w^2 >= v^2 / 8,

    `bound` >= p / (8 L), and p / `bound` + 2 L <= A. That is so from the time on when R >= 80 L,
    e <= v / 2, and what is given last holds, as each of those goes to 0.
    """
    kept, bound = unknown("w^2"), unknown("bound")
    slowed = 2 * _g / (_far - _far / 8)
    with given(
        *[_r <= _most, _far >= 80 * _most, _leaving >= _v - _e, 2 * _e <= _v],
        *[kept >= _leaving**2 - slowed, slowed <= _v**2 / 8],
        example=[
            *[_r == 1, _most == 1, _far == 80, _v == 1, _leaving == 1, _e == exact("1/4")],
            *[_g == 1, kept == 1],
        ],
    ):
        wide = show(_r + 2 * _most <= _far / 8) and show(_far / 8 + 2 * _most <= _far)
        fast = show(_leaving >= _v / 2) and show(
            kept >= _v**2 / 8, using=[_leaving**2 >= _v**2 / 4]
        )
        least = show(kept >= _v**2 - 2 * _v * _e - slowed, using=[_leaving**2 >= (_v - _e) ** 2])
    binds = _n * _v**2 / 2 - _total
    with given(
        *[binds >= _p / (4 * _most), kept >= _v**2 - 2 * _v * _e - slowed],
        bound >= _n * kept / 2 - _q / (_far - _far / 8) - _total,
        *[_n * _v * _e <= _p / (32 * _most), _n * slowed / 2 <= _p / (32 * _most)],
        _q / (_far - _far / 8) <= _p / (32 * _most),
        example=[
            *[_n == 1, _v == 1, _total == 0, _p == 1, _most == 1, kept == 1, bound == 1],
            *[_e == exact("1/100"), _g == exact("1/100"), _far == 80, _q == 1],
        ],
    ):
        tied = show(
            bound >= _p / (8 * _most),
            using=[_n * kept >= _n * (_v**2 - 2 * _v * _e - slowed)],
        )
    with given(bound >= _p / (8 * _most), _far >= 80 * _most):
        short = show(
            _p / bound + 2 * _most <= _far / 8,
            using=[bound > 0, 8 * _most * bound >= _p, _p / bound <= 8 * _most],
        )
    return wide and fast and least and tied and short


@theorem
def the_leaver_stands_out():
    """`loner` asks that four times the square of one side is less than that of each other side.

    `side` is that of another side. It is at least R - r, so at least 79 L, and the pair at most L.
    The program has both within L / 4, if the errors are small.
    """
    side, seen, pair_seen = unknown("side"), unknown("side seen"), unknown("pair seen")
    with given(
        *[_r <= _most, _far >= 80 * _most, side >= _far - _r, seen >= side - _most / 4],
        *[pair_seen <= _r + _most / 4, pair_seen >= 0],
    ):
        return show(
            4 * pair_seen**2 < seen**2,
            using=[pair_seen <= 2 * _most, pair_seen**2 <= 4 * _most**2, seen**2 >= 25 * _most**2],
        )


@theorem
def the_test_holds_from_some_time_on():
    """In a clean escape the test with A = R / 8 holds at every late time, with a fixed room."""
    return the_pair_ends_up_bound() and the_room_in_the_test_is_this() and the_leaver_stands_out()


# --- 4. It also holds on bounds, if they are tight enough. ---
#
# A number of the program is a middle x with a reach dx, for a true number X. Say that both |x - X|
# and dx are at most `w`. What is worked out from such numbers is rounded by at most a share u of
# its size, and so |m - F| <= u (|F| + D) and reach <= D + u (|F| + D), where F and D are the exact
# middle and reach (`balls.py`, and `sqrt`). In each theorem u <= w <= 1, and B >= 1 is at least the
# size of each true number in use.

_w, _u, _b = unknown("w"), unknown("u"), unknown("B", above=0)
_x, _y, _true_x, _true_y = unknown("x"), unknown("y"), unknown("X"), unknown("Y")
_dx, _dy = unknown("dx"), unknown("dy")


def _tight(x, true, reach):
    return x - true <= _w, true - x <= _w, reach >= 0, reach <= _w


def _sized(true):
    return true <= _b, -true <= _b


def _small():
    return _w <= 1, _u >= 0, _u <= _w, _b >= 1


@theorem
def rounding_widens_by_a_fixed_number():
    """If F is within c w of the truth, D <= c w, and |F| <= f, then the result is within

    (2 c + f) w of the truth, and so is its reach. `found` is the rounded middle.
    """
    found, middle, true, reach = unknown("m"), unknown("F"), unknown("truth"), unknown("D")
    size, most, times, after = unknown("|F|"), unknown("f"), unknown("c"), unknown("reach")
    with given(
        *[_w >= 0, *_small(), middle - true <= times * _w, true - middle <= times * _w],
        *[reach >= 0, reach <= times * _w, size >= 0, size <= most, times >= 0],
        *[found - middle <= _u * (size + reach), middle - found <= _u * (size + reach)],
        after <= reach + _u * (size + reach),
    ):
        all_of_it = (2 * times + most) * _w
        steps = [
            _u * size <= _w * most,
            _u * reach <= reach,
            _u * (size + reach) <= _w * most + times * _w,
        ]
        return (
            show(found - true <= all_of_it, using=steps)
            and show(true - found <= all_of_it, using=steps)
            and show(after <= all_of_it, using=steps)
        )


@theorem
def a_sum_of_tight_numbers_is_tight():
    """Before it is rounded, a sum is within 2 w, and so is its reach. It is at most 2 B + 2."""
    with given(*_tight(_x, _true_x, _dx), *_tight(_y, _true_y, _dy)):
        return (
            show(_x + _y - (_true_x + _true_y) <= 2 * _w)
            and show(_true_x + _true_y - (_x + _y) <= 2 * _w)
            and show(_dx + _dy <= 2 * _w)
        )


@theorem
def a_product_of_tight_numbers_is_tight():
    """Before it is rounded, a product is within (2 B + 1) w, and its reach is at most (2 B + 3) w.

    The reach is |x| dy + (|y| + dy) dx, as in `balls.multiply`. `px` and `py` are |x| and |y|.
    """
    px, py = unknown("|x|"), unknown("|y|")
    off, other = _x - _true_x, _y - _true_y
    with given(
        *[*_small(), *_sized(_true_x), *_sized(_true_y)],
        *[_w >= 0, off <= _w, -off <= _w, other <= _w, -other <= _w],
    ):
        steps = [
            *[_true_x * other <= _b * _w, -_true_x * other <= _b * _w],
            *[_true_y * off <= _b * _w, -_true_y * off <= _b * _w],
            *[off * other <= _w**2, -off * other <= _w**2, _w**2 <= _w],
        ]
        gap = _x * _y - _true_x * _true_y
        near = show(gap <= (2 * _b + 1) * _w, using=steps)
        near = near and show(-gap <= (2 * _b + 1) * _w, using=steps)
    with given(
        *[*_small(), px >= 0, py >= 0, px <= _b + _w, py <= _b + _w],
        *[_dx >= 0, _dx <= _w, _dy >= 0, _dy <= _w],
    ):
        return near and show(
            px * _dy + (py + _dy) * _dx <= (2 * _b + 3) * _w,
            using=[
                *[px * _dy <= (_b + 1) * _dy, (_b + 1) * _dy <= (_b + 1) * _w],
                *[(py + _dy) * _dx <= (_b + 2) * _dx, (_b + 2) * _dx <= (_b + 2) * _w],
            ],
        )


_floor = unknown("b", above=0)


@theorem
def one_over_a_tight_number_is_tight():
    """If |X| >= b and 4 w <= b, then one over it is within 4 w / (3 b^2), and its reach at most

    8 w / (3 b^2). So the program does not refuse it. This is for X > 0, and the same holds below 0.
    """
    with given(*_tight(_x, _true_x, _dx), _true_x >= _floor, 4 * _w <= _floor):
        low = show(_x >= 3 * _floor / 4) and show(_x - _dx >= _floor / 2)
    with given(_true_x >= _floor, _x >= 3 * _floor / 4, _x - _dx >= _floor / 2):
        turned = show(1 / _x - 1 / _true_x == (_true_x - _x) / (_x * _true_x))
        turned = turned and show(_x * _true_x >= 3 * _floor**2 / 4)
        turned = turned and show(_x * (_x - _dx) >= 3 * _floor**2 / 8)
    # `gap` is the one or the other on top, and `area` what it is over.
    gap, area, part = unknown("gap"), unknown("area", above=0), unknown("part", above=0)
    with given(gap <= _w, _w >= 0, area >= part * _floor**2):
        share = show(gap / area <= _w / area) and show(_w / area <= _w / (part * _floor**2))
    return low and turned and share


@theorem
def the_root_of_a_tight_number_is_tight():
    """If X >= b^2 and 4 w <= b^2, then the root is within w / b, and its reach at most 2 w / b.

    `root` and `true` are the roots of x and X. The reach is dx / sqrt(x), as `sqrt` says.
    """
    root, true = unknown("root", above=0), unknown("true", above=0)
    with given(
        *[root**2 - true**2 <= _w, true**2 - root**2 <= _w, _dx >= 0, _dx <= _w],
        *[true >= _floor, root >= _floor / 2],
    ):
        near = show((root - true) * _floor <= _w, using=[(root - true) * (root + true) <= _w])
    with given(true**2 - root**2 <= _w, true >= _floor, 4 * _w <= _floor**2):
        low = show(root**2 >= _floor**2 / 4, using=[true**2 >= _floor**2])
    with given(_dx >= 0, _dx <= _w, root >= _floor / 2):
        return low and near and show(_dx / root <= 2 * _w / _floor, using=[_dx / root <= _w / root])


@theorem
def the_test_passes_on_tight_bounds():
    """If each number that goes into `least_speed` is within w of the truth, it finds the leaver.

    It is a fixed number of sums, products, quotients, and roots. Each makes w at most a fixed
    number of times as large, by the theorems above. These numbers depend on B and b: a ceiling for
    all that is worked out, and a floor for what it divides by or takes the root of. Over a closed
    stretch of time both are there: R and R' are bounded, and the distances have a floor
    (`distances_have_a_floor_up_to_any_time`). So after all of it a number is off by at most c w.
    Here `room` is what `the_room_in_the_test_is_this` leaves. If 2 c w < room, what is above `room`
    is surely above 0 for the program.

    This asks for a share u that is small enough too. With more bits, `fate` asks for more digits,
    but for no more than 3000. So 2 c 10^-3000 < room has to hold as well. It is so for every start
    that one would think of, but not for each (`three_thousand_digits_can_be_too_few`).
    """
    true, seen, reach = unknown("truth"), unknown("m"), unknown("reach")
    room, times = unknown("room", above=0), unknown("c", above=0)
    with given(
        *[true >= room, true - seen <= times * _w, reach <= times * _w, 2 * times * _w < room],
    ):
        passes = show(seen - reach > 0)
    return (
        passes
        and rounding_widens_by_a_fixed_number()
        and a_sum_of_tight_numbers_is_tight()
        and a_product_of_tight_numbers_is_tight()
        and one_over_a_tight_number_is_tight()
        and the_root_of_a_tight_number_is_tight()
    )


# --- 5. How long a step is, and how far bodies get in one. ---

_h, _d_now, _pull = unknown("h"), unknown("d", above=0), unknown("a")
_pace, _least = unknown("pace"), unknown("least", above=0)


@theorem
def distances_have_a_floor_up_to_any_time():
    """In a motion without a collision, up to any time, distances have a floor and a ceiling, and
    speeds a ceiling.

    Needed only for the older solver, in `steps_are_neither_short_nor_long`. Where a size d is
    given at which two bodies hit, as in `general_theorem`, no distance is below d before the
    hit, so d is the floor, and this is not needed. `a_clean_escape_is_found_by_the_faster_solver`
    is the claim that takes d as given, and the ceilings from the energy.
    """
    return sorry(
        "known: a continuous function has a least and a greatest value on a closed interval "
        "(Weierstrass). The distances are never 0 and change continuously, and so do the speeds"
    )


@theorem
def the_followed_bodies_have_a_floor_too():
    """If each body is followed to within least / 4, distances are at least half of their floor."""
    true, seen, off = unknown("true"), unknown("seen"), unknown("off")
    with given(true >= _least, seen >= true - 2 * off, 4 * off <= _least):
        return show(seen >= _least / 2)


@theorem
def a_step_has_a_least_length():
    """A step is at least d / (32 L), for a floor d of `near` and L as in `no_step_is_too_short`.

    There `reach` is at least F d / (2 L) - 1, in units of 1 / F, and each `//` takes off less than
    a unit. `one` is 1 / F, which is small enough for enough bits. Dropping the last digits of
    `reach // 4` leaves more than half of it.
    """
    reach, quarter, long = unknown("reach"), unknown("reach // 4"), unknown("L", above=0)
    one = unknown("1 / F", above=0)
    with given(
        *[reach >= _least / (2 * long) - one, quarter >= reach / 4 - one, _h >= quarter / 2],
        one <= _least / (20 * long),
    ):
        return _rules.no_step_is_too_short() and show(_h >= _least / (32 * long))


@theorem
def a_step_has_a_greatest_length():
    """While some pair is within D, no step is longer than `most`, if 138.24 k `most`^2 = D^3.

    k is G times the masses of that pair. `no_step_is_too_long` shows k h^2 <= d^3 / 138.24.
    """
    both, wide, most = unknown("k", above=0), unknown("D", above=0), unknown("most", above=0)
    with given(
        *[_d_now <= wide, _h >= 0, both * _h**2 <= _d_now**3 / exact("138.24")],
        both * most**2 >= wide**3 / exact("138.24"),
    ):
        cubes = [_d_now**2 <= wide**2, _d_now**3 <= wide * _d_now**2, _d_now**3 <= wide**3]
        squares = show(both * _h**2 <= both * most**2, using=cubes)
    with given(_h >= 0, both * _h**2 <= both * most**2):
        squares = squares and show(_h**2 <= most**2)
    with given(_h >= 0, _h**2 <= most**2):
        return _rules.no_step_is_too_long() and squares and show(_h <= most, using=[_h + most > 0])


@theorem
def steps_are_neither_short_nor_long():
    """Up to any time, in an escape: no step is below some length above 0, or above another."""
    return (
        distances_have_a_floor_up_to_any_time()
        and the_followed_bodies_have_a_floor_too()
        and a_step_has_a_least_length()
        and a_step_has_a_greatest_length()
    )


@theorem
def a_step_moves_bodies_by_a_sixteenth():
    """`reach` is the t with v t + a t^2 / 2 <= d / 4, and a step h is at most t / 4.

    So no distance changes by more than d / 16 in a step.
    """
    reach = unknown("t")
    with given(
        *[_pace >= 0, _pull >= 0, _h >= 0, 4 * _h <= reach],
        _pace * reach + _pull * reach**2 / 2 <= _d_now / 4,
    ):
        return show(
            _pace * _h + _pull * _h**2 / 2 <= _d_now / 16,
            using=[
                *[4 * _pace * _h <= _pace * reach, 16 * _h**2 <= reach**2, _pull * _h**2 >= 0],
                16 * _pull * _h**2 <= _pull * reach**2,
            ],
        )


@theorem
def a_distance_has_a_floor():
    """After k steps each distance is from (7/8)^k to (9/8)^k of what it was at the start, and each
    speed at most w + k (A + D + 1). This does not ask for a motion without a collision.

    What is rounded after a step has to be at most d / 16, which holds for enough bits. A is a
    ceiling on the pulls, from the floor of the distances, and D on a h^2, as that is at most d.
    What is rounded adds at most 1 to a speed. `w` is the greatest speed at the start.
    """
    now, after, low, high = unknown("d"), unknown("d after"), unknown("low"), unknown("high")
    first, quick = unknown("d at the start", above=0), unknown("w", above=0)
    far = repeats(
        [(now, after), (low, 7 * low / 8), (high, 9 * high / 8)],
        start=[(now, first), (low, first), (high, first)],
        keeps=[now >= low, now <= high, low >= 0],
        new=[after],
        each=[8 * after >= 7 * now, 8 * after <= 9 * now],
    )
    speed, faster, count, pull = unknown("v"), unknown("v after"), unknown("k"), unknown("a")
    length, most, wide = unknown("h"), unknown("A", above=0), unknown("D", above=0)
    fast = repeats(
        [(speed, faster), (count, count + 1)],
        start=[(speed, quick), (count, 0)],
        keeps=[speed <= quick + count * (most + wide + 1)],
        new=[faster, pull, length],
        each=[
            *[pull >= 0, pull <= most, length >= 0, pull * length**2 <= wide],
            faster <= speed + pull * length + 1,
        ],
        using=[pull * length <= pull + pull * length**2],
    )
    return a_step_moves_bodies_by_a_sixteenth() and far and fast


# --- 6. From one step to the whole run. ---


@theorem
def the_older_growth_is_safe():
    """`_grow`: its stand-ins for cosh and sinh are above the growth shown for the newer solver.

    The formulas with more terms are those of `proof_of_the_ellipsoid`, where time goes from 0 to 1
    over a step, so that `y` is s h^2 here. `_grow` checks that y <= 1/25.
    """
    y = unknown("y")
    with given(y >= 0, 25 * y <= 1):
        even, odd = 1 + y / 2 + y**2 / 23, 1 + y / 6 + y**2 / 117
        small = [y**3 <= y**2 / 25, y**4 <= y**2 / 625]
        return (
            _grown.the_guess_for_the_growth_is_consistent()
            and _grown.an_error_stays_below_the_guess()
            and show(1 + y / 2 + y**2 / 24 + y**3 / 720 + y**4 / 31680 <= even, using=small)
            and show(1 + y / 6 + y**2 / 120 + y**3 / 5040 + y**4 / 302400 <= odd, using=small)
            and show(1 + y / 6 + y**2 / 120 + y**3 * exact("8/31680") <= odd, using=small)
            and show(
                1 + y / 2 + y**2 / 24 + y**3 / 720 + y**4 * exact("9/302400") <= even, using=small
            )
        )


@theorem
def what_is_cut_off_is_counted():
    """`step`: the terms after `order` = N add up to at most 4/3 M 4^-(N + 1), and it allows 2 M.

    M is the greatest change within `reach`, so that term k is at most M 4^-k. Any number of them.
    """
    total, term, size, first = unknown("total"), unknown("M 4^-k"), unknown("term"), unknown("M'")
    with given(first >= 0):
        return repeats(
            [(total, total + size), (term, term / 4)],
            start=[(total, 0), (term, first)],
            keeps=[total <= 4 * (first - term) / 3, term >= 0, total <= 2 * first],
            new=[size],
            each=[size <= term],
        )


@theorem
def a_sum_is_at_least_a_root():
    """`_together`: weighted errors are added up, which is at least the root of their squares."""
    one, two, three = (unknown(f"w{i} e{i}", above=0) for i in (1, 2, 3))
    return show(one**2 + two**2 + three**2 <= (one + two + three) ** 2)


@theorem
def the_bounds_of_the_older_solver_hold():
    """After each step the true bodies are within `off` and `slip` of the numbers.

    By hand, for one step. The exact motion from the held numbers is off from what `step` ends with
    by the errors of the coefficients, by what is cut off, and by what is rounded. The true motion
    drifts from it by U' <= V and V' <= s U, as a pull changes by at most 2 / r^3, and the matrix of
    all of them is no larger than its largest row. Here r is at least 1 - 1/16 - 1/256 = 239/256 of
    each distance. The last part, 1/256, is what `_grow` checks at the end. Up to the first time at
    which it would fail, U stays below its bound at the end, so there is no such time.
    """
    return (
        1 - exact("1/16") - exact("1/256") == exact("239/256")
        and _rules.each_coefficient_follows_the_rules()
        and _rules.dropping_digits_adds_little()
        and _grown.a_pull_changes_by_at_most_2_over_the_cube()
        and _grown.a_matrix_is_no_larger_than_its_largest_row()
        and a_step_moves_bodies_by_a_sixteenth()
        and the_older_growth_is_safe()
        and what_is_cut_off_is_counted()
        and a_sum_is_at_least_a_root()
    )


@theorem
def steps_of_a_least_length_pass_any_time():
    """If each step takes at least `short` > 0, then after k steps the time is at least k `short`.

    So k >= T / `short` steps are past T. Their number does not depend on the bits.
    """
    time, count, length = unknown("time"), unknown("k"), unknown("length")
    short, late = unknown("short", above=0), unknown("T", above=0)
    adds = repeats(
        [(time, time + length), (count, count + 1)],
        start=[(time, 0), (count, 0)],
        keeps=[time >= count * short],
        new=[length],
        each=[length >= short],
    )
    with given(time >= count * short, count >= late / short):
        return adds and show(time >= late, using=[count * short >= late])


@theorem
def a_try_comes_within_eight_steps():
    """The test is tried after each 8 steps. There is such a try between T and T + 8 `long`.

    `time` starts at that of the first step that ends at T or later. The step before ended before T,
    so it is below T + `long`. Of this step and the 7 after it, one has a number that 8 divides.
    """
    time, more, length = unknown("time"), unknown("i"), unknown("length")
    late, long, first = unknown("T", above=0), unknown("long", above=0), unknown("first")
    with given(first >= late, first <= late + long):
        goes = repeats(
            [(time, time + length), (more, more + 1)],
            start=[(time, first), (more, 0)],
            keeps=[time >= late, time <= late + (1 + more) * long],
            new=[length],
            each=[length >= 0, length <= long],
        )
    with given(time <= late + (1 + more) * long, more <= 7):
        near = show(time <= late + 8 * long)
    return goes and near and all(any((k + i) % 8 == 0 for i in range(8)) for k in range(8))


@theorem
def more_bits_reach_any_time():
    """For enough bits a run gets to a try between T and T + 8 `long`, as tight as one likes.

    By hand: up to T + 9 `long` distances have a floor, if the errors stay below a quarter of it. So
    one `short`, one `long`, and one number of steps n = T / `short` + 8 do for all numbers of bits.
    With n fixed, the error after each of them is at most a fixed number over 2^(bits // 4), and for
    enough bits below what is asked, so that no check stops the run before.
    """
    return (
        steps_are_neither_short_nor_long()
        and the_bounds_of_the_older_solver_hold()
        and _rules.the_program_follows_the_rules()
        and steps_of_a_least_length_pass_any_time()
        and a_try_comes_within_eight_steps()
    )


@theorem
def every_run_of_an_escape_ends():
    """A run with a fixed number of bits has at most `near` / 256 steps, with `near` in last bits.

    `off` never gets smaller in `_grow`, as `even` is at least 1, and `_together` is at least 1 each
    time. Each of `lightness` is at least 1, as no strength in `pulls` is above 1, so `gap` is at
    least `off`. The check at the end of `_grow` stops the run once 256 `gap` > `near`. While it
    does not, the pair is off by at most `near` / 256. Its true distance is at most L, and so `near`
    is at most 256/255 L.
    """
    off, count, after = unknown("off"), unknown("k"), unknown("off after")
    grows = repeats(
        [(off, after), (count, count + 1)],
        start=[(off, 1), (count, 0)],
        keeps=[off >= count + 1],
        new=[after],
        each=[after >= off + 1],
    )
    gap, near, light = unknown("gap"), unknown("near"), unknown("l1 + l2")
    with given(off >= count + 1, count >= 0, light >= 1, gap >= off * light, 256 * count >= near):
        stops = show(256 * gap > near, using=[off * light >= off])
    with given(near <= _most + near / 256):
        return grows and stops and show(near <= exact("256/255") * _most)


@theorem
def bits_pass_any_number():
    """`fate` starts over with bits * 3 // 2, so with at least one more, and it starts at 192."""
    bits, count, after = unknown("bits"), unknown("restarts"), unknown("bits after")
    return repeats(
        [(bits, after), (count, count + 1)],
        start=[(bits, 192), (count, 0)],
        keeps=[bits >= 192 + count, count >= 0],
        new=[after],
        each=[after >= 3 * bits / 2 - exact("1/2")],
        example=[bits == 192, count == 0, after == 288],
    )


# --- 7. The goal. ---


@theorem
def every_clean_escape_is_found():
    """With `steps=None` and `most_bits=None`, `fate` answers every clean escape after finitely many
    steps, if 3000 digits are enough for its test. The top of this file says with what words.

    **This is about `fate` of `three_body_fates`, the older solver.** `any_start` follows the
    motion with `three_body_ellipsoid`, so `a_clean_escape_is_found_by_the_faster_solver` below is
    the claim for it. `general_theorem` should call that one.

    Each run ends: with an answer, or for lack of bits. Then the next has more. For enough bits a
    run gets to a try after the time from which on the test holds, with bounds so tight that it
    passes. A run before may answer earlier. Any answer is true (`for_ever_after`), so it is this
    one: no other body can leave, as the pair stays within L, and they do not stay together.
    """
    return (
        the_test_holds_from_some_time_on()
        and the_test_passes_on_tight_bounds()
        and more_bits_reach_any_time()
        and every_run_of_an_escape_ends()
        and bits_pass_any_number()
    )


@theorem
def a_limited_run_ends():
    """With a limit on the steps, `fate` starts over finitely often, even without `most_bits`.

    By `a_distance_has_a_floor` the floor and the ceilings depend on the start and on the number of
    steps, and not on the bits. So for enough bits no check stops a run before its last step. This
    holds for any start, whether bodies collide or not.
    """
    return (
        a_distance_has_a_floor()
        and _rules.the_program_follows_the_rules()
        and bits_pass_any_number()
    )


# --- 8. What a step costs. ---

_COST = exact("1.2371")  # Just below 2^0.307.
_KEPT = 2 * exact("256/239") ** 3 / exact("138.24")  # s h^2 for one pair that uses all its room.
_one_share, _other_share, _mean = unknown("a1"), unknown("a2"), unknown("mean")


def _growth(x):
    """`even` + x `odd`, where x is the root of `angle`."""
    return 1 + x + x**2 / 2 + x**3 / 6 + x**4 / 23 + x**5 / 117


@theorem
def the_cost_is_below_a_third_of_a_bit():
    """1.2371 <= 2^0.307, as 1.2371^1000 <= 2^307."""
    return _COST**1000 <= 2**307


@theorem
def a_pair_gets_stiffer_by_at_most_this():
    """A pair uses a share x = 138.24 k h^2 / d^3 of the room that a step has. x is from 0 to 1.

    The more it uses, the less it can move: the new distance is at least d (60 + 3 x) / 64. So
    k h^2 / d^3 grows at most by the cube of 64 / (60 + 3 x). `moved` is v h, and `bent` a h^2.
    """
    share, after, moved, bent = unknown("x"), unknown("d after"), unknown("v h"), unknown("a h^2")
    with given(
        *[share >= 0, 4 * moved + 8 * bent <= _d_now / 4, 32 * bent >= share * _d_now],
        after >= _d_now - moved - bent / 2,
    ):
        far = show(after >= _d_now * (60 + 3 * share) / 64)
    least, next_one = unknown("least", above=0), unknown("after", above=0)
    with given(next_one >= least):
        cubes = [next_one**2 >= least**2, next_one**3 >= least * next_one**2]
        return far and show(
            next_one**3 >= least**3, using=[*cubes, least * next_one**2 >= least**3]
        )


def _stiffer(x):
    return (64 / (60 + 3 * x)) ** 3


@theorem
def equal_shares_are_the_worst():
    """x times that cube is below its tangent at any u. Take u the mean of the two shares of a body.

    The tangents then add up to 2 u times the cube at u. So the stiffness of a body grows at most by
    the cube of 64 / (60 + 3 u).
    """
    x, u = unknown("x"), unknown("u")
    with given(x >= 0, x <= 1, u >= 0, u <= 1):
        line = u * (60 + 3 * u) + (x - u) * (60 - 6 * u)
        rest = 24000 + 1200 * x + 20 * x**2 - 80 * u * x - 2 * u * x**2 - u**2 * x
        gap = line * (60 + 3 * x) ** 3 - x * (60 + 3 * u) ** 4
        below = show(gap == 81 * (x - u) ** 2 * rest)
        below = below and show(rest >= 0, using=[u * x <= 1, u * x**2 <= 1, u**2 * x <= 1])
    with given(_one_share >= 0, _other_share >= 0):
        mean = (_one_share + _other_share) / 2
        tangents = sum(
            64**3 * (mean * (60 + 3 * mean) + (y - mean) * (60 - 6 * mean)) / (60 + 3 * mean) ** 4
            for y in (_one_share, _other_share)
        )
        return below and show(tangents == 2 * mean * _stiffer(mean))


@theorem
def less_stiff_is_worse():
    """The growth over x falls as x grows, up to 1/5. So of two bodies, take the less stiff."""
    x, y = unknown("x"), unknown("y")
    rest = x / 2 + x * (x + y) / 6 + x * (x**2 + x * y + y**2) / 23
    rest += x * (x + y) * (x**2 + y**2) / 117
    split = show(x * _growth(y) - y * _growth(x) == (x - y) * (1 - y * rest))
    with given(y >= 0, x >= y, 5 * x <= 1):
        steps = [x + y <= 1, x * (x + y) <= 1, x**2 + y**2 <= 1, x**2 + x * y + y**2 <= 1]
        parts = [x * (x**2 + x * y + y**2) <= 1, (x + y) * (x**2 + y**2) <= 1]
        parts += [x * (x + y) * (x**2 + y**2) <= 1]
        small = show(rest <= 1, using=[*steps, *parts])
    left = unknown("left")
    with given(y >= 0, 5 * y <= 1, left <= 1):
        small = small and show(1 - y * left >= 0, using=[y * left <= y])
    slack = unknown("slack")
    with given(x >= y, slack >= 0):
        return split and small and show((x - y) * slack >= 0)


@theorem
def a_body_costs_at_most_this():
    """With y^2 = `_KEPT` (x1 + x2), so that u = y^2 / (2 `_KEPT`), growth^2 (64 / (60 + 3 u))^3 is

    at most 1.2371^2. Here `_KEPT` is rounded up to 0.01778, which makes u smaller.
    """
    y = unknown("y")
    size = 60 + 3 * y**2 / exact("0.03556")
    most = exact("0.1886")
    with given(y >= 0, y <= most):
        simple = 1 + y + y**2 / 2 + exact("0.176") * y**3
        first = show(_growth(y) <= simple, using=[y**4 <= most * y**3, y**5 <= most**2 * y**3])
        return (
            first
            and 2 * _KEPT <= exact("0.03556") <= most**2
            and show(simple**2 * 64**3 <= _COST**2 * size**3)
        )


@theorem
def a_step_costs_a_third_of_a_bit():
    """Moving on by a step multiplies W = sqrt(s) U + V by at most 2^0.307.

    U and V are `off` and `slip`, and s is the stiffness before the step, and t after it. This is
    for any masses, distances, and speeds, with the formulas of `_grow` and a step that `_plan`
    allows. It leaves out what both round, and what the step adds afresh.

    `up` and `down` are the roots of t and s, and x is `down` h. If t <= s, the cost is `_growth` at
    0.1886 at most. If not, take the body with the stiffness t after. With y^2 its own stiffness
    before, times h^2, y <= x. The theorems before give (`up` h)^2 <= y^2 (64 / (60 + 3 u))^3. So
    `up` / `down` times the growth at x is at most the growth at y times the root of that cube.
    """
    up, down = unknown("sqrt(t)", above=0), unknown("sqrt(s)", above=0)
    off, slip, step = unknown("U", above=0), unknown("V", above=0), unknown("h", above=0)
    x = down * step
    even, odd = 1 + x**2 / 2 + x**4 / 23, 1 + x**2 / 6 + x**4 / 117
    new_off, new_slip = off * even + slip * step * odd, slip * even + off * down**2 * step * odd
    same = show(down * new_off + new_slip == _growth(x) * (down * off + slip))
    a, b = unknown("new off", above=0), unknown("new slip", above=0)
    with given(up >= down):
        turned = show(up * a + b <= up / down * (down * a + b))
    z = unknown("x", above=0)
    with given(z <= exact("0.1886")):
        flat = show(
            _growth(z) <= _COST,
            using=[
                *[z**2 <= exact("0.1886") * z, z**3 <= exact("0.1886") ** 2 * z],
                *[z**4 <= exact("0.1886") ** 3 * z, z**5 <= exact("0.1886") ** 4 * z],
            ],
        )
    # `ratio` is sqrt(t) / sqrt(s), so it is `later` / z, with `later` = sqrt(t) h.
    y, later, cube = unknown("y", above=0), unknown("later", above=0), unknown("cube", above=0)
    here, there = unknown("growth at x", above=0), unknown("growth at y", above=0)
    with given(y * here <= z * there, later**2 <= y**2 * cube, there**2 * cube <= _COST**2):
        last = show(
            (later * here) ** 2 <= (_COST * z) ** 2,
            using=[
                (y * here) ** 2 <= (z * there) ** 2,
                later**2 * here**2 <= y**2 * cube * here**2,
                cube * (y * here) ** 2 <= cube * (z * there) ** 2,
                z**2 * there**2 * cube <= z**2 * _COST**2,
            ],
        )
    return (
        same
        and turned
        and flat
        and last
        and the_cost_is_below_a_third_of_a_bit()
        and a_pair_gets_stiffer_by_at_most_this()
        and equal_shares_are_the_worst()
        and less_stiff_is_worse()
        and a_body_costs_at_most_this()
    )


# --- 9. The same for the faster solver, with the size of a hit given. ---
#
# `any_start` uses `three_body_ellipsoid` (through `settled_by`), and not `fate`. Nothing of
# `for_ever_rules` is on its way: that file is about the series of `fate`. The faster solver
# follows a polynomial that it holds, and bounds what it gets wrong in `for_ever_step`.


@theorem
def a_distance_has_a_ceiling_up_to_any_time():
    """A distance that changes by at most V a second is below r0 + V t + room at the time t.

    The room is any number above 0, as `always` is a strict claim: so r <= r0 + V t.

    `throughout` is the assumption: r' <= V. It is so for the distance of each pair, as `V` bounds
    the speed of a pair (`for_ever_time.energy_bounds_the_speeds`, and `settled_by_proof` for the
    case that the run is off by d / 2) and no distance changes faster than the speed
    (`settled_by_proof.a_rate_is_at_most_the_speed`). The leaver's distance R from the centre of the
    pair is a distance of an arrow that is a sum of such, so it has a V of its own, and the sizes
    of the speeds are bounded by V too. Which V is joined by hand. With it, a ceiling up to any
    time T is r0 + V T: nothing about a closed stretch (Weierstrass) is used.
    """
    time, far, rate = unknown("t"), unknown("r"), unknown("r'")
    start, fast, room = unknown("r0"), unknown("V"), unknown("room", above=0)
    return lasts(
        [(time, 1), (far, rate)],
        always=[far < start + fast * time + room],
        never_falls=[start + fast * time - far >= 0],
        throughout=[rate <= fast],
    )


@theorem
def a_try_comes_within_four_steps():
    """`any_start` tries `leaves_sooner` after each 4 steps. One try is between T and T + 4 `long`.

    As `a_try_comes_within_eight_steps`, for 4. `time` starts at that of the first step that ends
    at T or later. The step before ended before T, so it is below T + `long`. Of this step and the
    3 after it, one has a number that 4 divides. A step is at most `long`, which is a number of
    the start up to T, by `for_ever_time.a_taken_step_has_a_greatest_length` and the ceiling above.
    """
    time, more, length = unknown("time"), unknown("i"), unknown("length")
    late, long, first = unknown("T", above=0), unknown("long", above=0), unknown("first")
    with given(first >= late, first <= late + long):
        goes = repeats(
            [(time, time + length), (more, more + 1)],
            start=[(time, first), (more, 0)],
            keeps=[time >= late, time <= late + (1 + more) * long],
            new=[length],
            each=[length >= 0, length <= long],
        )
    with given(time <= late + (1 + more) * long, more <= 3):
        near = show(time <= late + 4 * long)
    return goes and near and all(any((k + i) % 4 == 0 for i in range(4)) for k in range(4))


@theorem
def a_clean_escape_is_found_by_the_faster_solver():
    """In a clean escape, with d the size of a hit, the faster solver finds the leaver some day.

    The claim: if no two bodies ever come within d, and the three are a clean escape (the top of
    this file), then for enough bits, one try of `leaves_sooner` after the time from which the test
    holds has bounds so tight that it says yes. A hit within d (1 + 1/100) is an answer too, and
    ends the run earlier. **No floor is taken from Weierstrass: d is the floor.**

    Parts, and how they join (by hand, as the unknowns are private to each theorem):

    1. `the_test_holds_from_some_time_on`: the test holds with room at every time from some T0 on.
       This is about the exact motion, and not about a solver.
    2. `a_distance_has_a_ceiling_up_to_any_time`, and the floor d: the B and b of
       `the_test_passes_on_tight_bounds` are from d and from V and r0 + V T.
    3. `for_ever_time.steps_reach_every_time_when_the_floor_is_given`: the run gets past T0, and a
       step is at most `long`, and so `a_try_comes_within_four_steps` gives a try before
       T0 + 4 `long`, where the test holds. More bits are asked for, and the bounds there are as
       tight as asked (`settled_by_proof.enough_bits_keep_every_error_below_any_margin`).
    4. `the_test_passes_on_tight_bounds`: bounds that tight give a yes, as a fixed number of sums,
       products, quotients and roots.

    Left to the callers: that the bounds of the solver are the `w` of part 4 (read in the code, as
    in `settled_by_proof`), and that the motion exists for ever (`settled_by_proof.
    a_motion_goes_on_while_it_stays_apart`, from `fact_the_motion_goes_on`). The limit of 3000
    digits is that of `fate`. `settled_by` has none, unless it is given a `budget`.
    """
    return (
        the_test_holds_from_some_time_on()
        and a_distance_has_a_ceiling_up_to_any_time()
        and a_try_comes_within_four_steps()
        and _time.steps_reach_every_time_when_the_floor_is_given()
        and the_test_passes_on_tight_bounds()
    )
