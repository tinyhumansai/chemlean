"""If one body leaves with speed to spare, the older solver finds it, after finitely many steps.

A part of `for_ever.chem.py`, about `three_body_fates`. It shows what `proof_stopping` took from
Lean. `notes/2-every-escape-is-found.md` has the same argument in words.

**A clean escape.** Bodies 1 and 2 are the pair, at a distance r from each other, and body 3 leaves.
R is its distance from the centre of the pair, R' how fast that grows, and V its whole velocity past
that centre. No two bodies ever meet, r stays at most some L, R grows past any number, and R' goes
to some v above 0. With no limits in the prover, the last two are said with numbers: for any `far`
and any e above 0, there is a time T from which on R >= far and v - e <= R' <= v + e.

**The claim.** Then `fate`, with no limit on steps and bits, stops after finitely many steps. If the
energy is at most 0, it says "thrown out". If the energy is above 0, it says "flies apart" before
the first step, which is true as well. There is one exception. `fate` works out the energy and its
test with at most 3000 digits, and there are escapes that need more
(`three_thousand_digits_can_be_too_few` in `proof_stopping`). So the claim is for starts for which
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
_after = use("for_ever_after")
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
# `proof_of_the_facts`. The centre itself stays at 0 here, as the laws are the same wherever it is.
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


@theorem
def the_energy_splits_in_three():
    """E = H + n |D'|^2 / 2 - G m1 m3 / d1 - G m2 m3 / d2. That E never changes is in
    `for_ever_after.the_energy_stays_the_same`, for the same sum over pairs.
    """
    with given(*_apart(), example=_example):
        total = 0 * _pair_energy()
        for one, other, apart in ((_one, _two, _near), (_one, _three, _d1), (_two, _three, _d2)):
            both = one.mass * other.mass
            pace = [a - b for a, b in zip(one.velocity, other.velocity, strict=True)]
            total += both * _dot(pace, pace) / (2 * _all) - _strength * both / apart
        outer = _share * _dot(_dv, _dv) / 2
        pulled = _strength * _m1 * _m3 / _d1 + _strength * _m2 * _m3 / _d2
        return show(total == _pair_energy() + outer - pulled)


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

    `turn` is mu |r x r'|, and `moving` is mu |r'|^2 / 2 = H + p / r. From R = 2 L on, each d_i is at
    least L, and H is at most E plus the pulls of body 3, which add up to at most q / L.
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
    """n |V|^2 <= n (v + e)^2 + S^2 / (n R^2), with S the whole spin and the most of that of the pair.

    `side` is |D x V| / R. The spin of the leaver, n |D x V|, is at most S. So `side` goes to 0.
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

    `outer` is n |V|^2 / 2, and `pulled` what body 3 stores, which is above 0. `tides` is what it
    does to the pair. Late means that R is so large, and e so small, that the last two in `given`
    hold. Both hold from some time on, by the theorem before and as d_i >= R - L.
    """
    outer, pulled, tides = unknown("outer"), unknown("pulled", above=0), unknown("tides")
    bend = unknown("mu (r^2)''")
    with given(
        *[_r <= _most, _total == _left + outer - pulled, bend >= 4 * _left + 2 * _p / _r - tides],
        _n * _v**2 / 2 - _total <= _p / (4 * _most),
        *[outer <= _n * _v**2 / 2 + _p / (16 * _most), tides <= _p / (4 * _most)],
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
        and _after.the_energy_stays_the_same()
        and _after.the_leaver_stays_away_from_both()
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
        *[kept == _leaving**2 - slowed, slowed <= _v**2 / 8],
    ):
        wide = show(_r + 2 * _most <= _far / 8) and show(_far / 8 + 2 * _most <= _far)
        fast = show(_leaving >= _v / 2) and show(
            kept >= _v**2 / 8, using=[_leaving**2 >= _v**2 / 4]
        )
        least = show(
            kept >= _v**2 - 2 * _v * _e - slowed, using=[_leaving**2 >= (_v - _e) ** 2]
        )
    binds = _n * _v**2 / 2 - _total
    with given(
        *[binds >= _p / (4 * _most), kept >= _v**2 - 2 * _v * _e - slowed],
        bound == _n * kept / 2 - _q / (_far - _far / 8) - _total,
        *[_n * _v * _e <= _p / (32 * _most), _n * slowed / 2 <= _p / (32 * _most)],
        _q / (_far - _far / 8) <= _p / (32 * _most),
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
    with given(*_small(), _w >= 0, off <= _w, -off <= _w, other <= _w, -other <= _w):
        with given(*_sized(_true_x), *_sized(_true_y)):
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
    with given(
        *_tight(_x, _true_x, _dx), _true_x >= _floor, _x >= 3 * _floor / 4, _x - _dx >= _floor / 2
    ):
        area = _x * _true_x
        steps = [area >= 3 * _floor**2 / 4, _w / area <= 4 * _w / (3 * _floor**2)]
        near = show((_true_x - _x) / area <= _w / area, using=steps[:1])
        near = near and show((_x - _true_x) / area <= _w / area, using=steps[:1])
        near = near and show(steps[1], using=steps[:1])
        square = _x * (_x - _dx)
        steps = [square >= 3 * _floor**2 / 8, _dx / square <= _w / square]
        return low and near and show(_dx / square <= 8 * _w / (3 * _floor**2), using=steps)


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
