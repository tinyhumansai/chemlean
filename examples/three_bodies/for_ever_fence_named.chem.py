"""One start, written in whole numbers, that has energy enough to part and never does.

In units where G = 1, two bodies of mass 1 are at (1/2, 0, 0) and (-1/2, 0, 0). They move at 11/10
along y, one each way. A third of mass 1/10 is in the middle and moves at 1/10 along z. So the three
have energy and spin enough for the third to leave for ever. This shows that **it never does**.

`for_ever_fence` shows that a closed curve stands around the middle that the motion never crosses,
but not how far out it is. Here one is found, with a bound on how far off it is.

1. The motion is watched each time that the two are nearest. Let P take one such moment to the next.
2. `_tube` bounds P for all starts up to a size, with complex numbers for the height and its speed.
   There P is a turn and a small rest.
3. `_WAVES` and `_SIZES` describe a curve K with P(K(t)) = K(t + w) up to an error. A search found
   them, and nothing here rests on that search: `_farthest_miss` bounds the error.
4. `an_almost_closed_curve_has_a_true_one_near` says that a true curve is near K, if the error is
   small enough. It is a known theorem with explicit numbers, and the one step that is not shown.
5. `the_miss_is_small_enough` puts our numbers in. The start is inside, so it stays inside.

**What rests on an argument in words.** The docstrings of `_tube`, `_farthest_miss`, and
`_second_number` say why their bounds hold. The prover checks the equations they start from.

**What it does not say.** Only mirrored motion is fenced. A push off the mirror, however small, is
another start, and nothing here is about it.
"""

from fractions import Fraction
from functools import cache as _cache
from math import isqrt as _isqrt
from operator import mul as _mul

from chemlean import *

_fence = use("for_ever_fence")

_ONE = quantity("1")

# --- 1. The start, and the clock. ---

_K = exact("1/20")  # M / (2 m)
_G = 1 + 8 * _K  # The middle of W, for a third that stays in the middle.
_GAP, _PACE, _PUSH = exact(1), exact("11/10"), exact("1/10")
_SPIN = 2 * _PACE * _GAP  # r^2 times the rate of the angle.
_NEAREST = _SPIN**2 / (2 * _GAP)  # W at the start.
_WEIGHT = 4 * _K / (1 + _K)
# At the start h = 0, so y = 0, and Y = W y' = W h' r / l.
_HIGH = _NEAREST * _PUSH * _GAP / _SPIN
_ENERGY = _NEAREST**2 - (2 + 16 * _K) * _NEAREST + _WEIGHT * _HIGH**2


@theorem
def the_start_could_part():
    """H is above -1, so the third has energy and spin enough to leave."""
    return _fence.above_this_energy_the_third_could_leave() and -1 < _ENERGY < 0


@theorem
def a_clock_that_ends_at_the_nearest():
    """Let W = g + z cos a and W' = -z sin a. Then z' = -b sin a and a' = 1 - b cos a / z.

    Here b = k (q - 8) is the pull that a third off the middle lacks, and g = 1 + 8 k. So by the
    clock a, each full turn ends where W' = 0 again, with W above g: where the two are nearest.
    """
    z, k, q = unknown("z", above=0), unknown("k", above=0), unknown("q")
    c, s = unknown("cos a"), unknown("sin a")
    b = k * (q - 8)
    pace = 1 - b * c / z
    rates = [(z, -b * s), (c, -s * pace), (s, c * pace)]
    more = c**2 + s**2 - 1  # It is 0, and stays so.
    return (
        show(change(z * c, rates) == -z * s)
        and show(change(-z * s, rates) == 1 + k * q - (1 + 8 * k + z * c) + b * more)
        and show(change(more, rates) == 0)
    )


@theorem
def the_rest_of_the_pull():
    """y'' by the clock a, less what it is in the middle, where W = W0 and q = 8.

    With u = a' and W = W0 + w, this is

        -y (1 + 7 / W0) (1 / u - 1) + y ((8 - q) / W + 7 w / (W0 W)) / u.

    `_tube` bounds the two parts one by one.
    """
    y, q, w = unknown("y"), unknown("q"), unknown("w")
    w0, u = unknown("W0", above=0), unknown("u", above=0)
    with given(w0 + w > 0):
        full = (-y + y * (1 - q) / (w0 + w)) / u
        plain = -y * (1 + 7 / w0)
        return show(
            full - plain
            == -y * (1 + 7 / w0) * (1 / u - 1)
            + y * ((8 - q) / (w0 + w) + 7 * w / (w0 * (w0 + w))) / u
        )


# --- 2. The return, for all starts up to a size. ---

_SCALE = exact("3.383399062896")  # x = X * _SCALE, y = Y / _SCALE: a turn is nearly a circle.
_UNIT = exact("0.000579825293100344")  # J = 1 stands for (x^2 + y^2) / 2 = _UNIT.
_SHARE = exact("0.7651118360643")  # The share of a turn for a start next to the middle.
_STEPS = 2000  # Of one turn of the clock.


def _up(x):
    """A short fraction that is at least x."""
    top = x if isinstance(x, (int, Fraction)) else x.most
    return Fraction(-((-top * 10**18) // 1), 10**18)


def _root(x):
    return _up(sqrt(x * _ONE))


def _wide(x, around):
    """All numbers within `around` of those that x may be."""
    low, high = x.least - around, x.most + around
    return Quantity.bounded((low + high) / 2, x.dimension, (high - low) / 2)


def _widest(x):
    return _up(abs(x))


def _linear_series(state, wave, swing, order):
    """The series of a, a', b, b', which obey y'' = -y (1 + 7 / W0) with W0 = g + swing cos."""
    cos_, sin_, share, rows = [wave[0]], [wave[1]], [], [[x] for x in state]
    least = _G + swing * wave[0]
    for n in range(order):
        before = sum((share[i] * cos_[n - i] for i in range(n)), 0 * _ONE)
        share.append(1 / least if n == 0 else -swing * before / least)
        for i in (0, 2):
            bent = sum((share[j] * rows[i][n - j] for j in range(n + 1)), 0 * _ONE)
            rows[i].append(rows[i + 1][n] / (n + 1))
            rows[i + 1].append((-rows[i][n] - 7 * bent) / (n + 1))
        cos_.append(-sin_[n] / (n + 1))
        sin_.append(cos_[n] / (n + 1))
    return rows


def _linear_steps(swing):
    """For each step: a box for a, a', b, b' all through it, and one for cos and sin. Then the end.

    Each number starts with `room` to spare in its box, and no rate in the box is above room / step.
    So none leaves its box within the step.
    """
    step, state, boxes = 2 * pi / _STEPS, [_ONE, 0 * _ONE, 0 * _ONE, _ONE], []
    for i in range(_STEPS):
        wave = (cos(i * step), sin(i * step))
        ahead = [_wide(x, step.most) for x in wave]
        rooms = [24 * step.most] * 4
        box = [_wide(x, r) for x, r in zip(state, rooms, strict=True)]
        rates = [row[1] for row in _linear_series(box, ahead, swing, 1)]
        moved = [_up(abs(x) * step) for x in rates]
        if not all(far <= room for far, room in zip(moved, rooms, strict=True)):
            raise ChemError("the steps are too long for these bounds")
        # A tighter box, as the rates in the first one bound how far each goes.
        box = [_wide(x, far) for x, far in zip(state, moved, strict=True)]
        boxes.append((box, ahead))
        near = _linear_series(state, wave, swing, 8)
        rest = _linear_series(box, ahead, swing, 9)
        state = [
            sum((c * step**n for n, c in enumerate([*row[:9], last[9]])), 0 * _ONE)
            for row, last in zip(near, rest, strict=True)
        ]
    return boxes, state


def _lacking(size, power):
    """(1 - 4 size^2)^(-power / 2) - 1, for power 1 or 3.

    It bounds (1 + 4 y^2)^(-power / 2) - 1 for all complex y up to this size, as it has the same
    powers of y^2, all with a plus.
    """
    inner = 1 - 4 * size**2
    if inner <= 0:
        raise ChemError("the third is too far out for these bounds")
    return _up(1 / (inner ** ((power - 1) // 2) * sqrt(inner * _ONE)) - 1)


def _tube(size):
    """How far P is from the plain turn by _SHARE, for |x|^2 + |y|^2 <= size^2, both complex.

    In the middle, W is W0 = g + swing cos a, and y and y' are a linear map of their start. Write
    them as that map of a start c that moves. With s = W0(0) / _SCALE for the unit of y / y', c
    starts at (x, y) but for a factor of 1 + w / W0, where w is what W has more than W0. Then c
    moves by what `the_rest_of_the_pull` leaves, and z by b sin a. Both are bounded step by step.

    - `early` bounds w at the start. w solves 2 swing w = -w^2 + 8 k W (s(y) - 2) - (4 k / (1 + k))
      Y^2, as H is fixed. The right side takes the disc of all |w| <= early into its inside, so one
      w in it solves this, and it has no jumps or corners in x and y (Earle and Hamilton).
    - `off` bounds z - swing, and `grown` the length of c. In a step no bound is passed for a first
      time, as the rates at the bounds times the step do not reach them.
    - A linear map with determinant 1 has an inverse with the same four numbers.

    The same argument, with no complex numbers, says that z > 0 and that a' is from 2/3 to 4/3 for a
    real start. So it does come back to W' = 0, and stays in these bounds on the way.

    Gives that distance, then `off` at the end, and a bound on |y| on the way.
    """
    swing = _G * sqrt(1 + _ENERGY / _G**2 * _ONE)
    low, first = swing.least, _G + swing
    unit = first / _SCALE
    boxes, end = _linear_steps(swing)
    step = _up(2 * pi / _STEPS)

    early = Fraction(0)
    for _ in range(60):
        place = _up(unit * size * (1 + early / first))
        pushed = 8 * _K * (first + early) * 2 * _lacking(place, 1)
        pushed += _WEIGHT * (first * size / unit) ** 2
        early = _up((early**2 + pushed) / (2 * swing)) + Fraction(1, 10**15)
    place = _up(unit * size * (1 + early / first))
    pushed = (
        8 * _K * (first + early) * 2 * _lacking(place, 1) + _WEIGHT * (first * size / unit) ** 2
    )
    if not (early**2 + pushed) / (2 * swing) < early:
        raise ChemError("no bound was found for the gap at the start")

    start_off = _up(early / (first - early))
    grown, off = size * (1 + start_off), early
    begun, tall = grown, Fraction(0)
    for (a, da, b, db), (c, s) in boxes:
        wide = _root((_widest(a) * unit) ** 2 + (_widest(b) / unit) ** 2)
        fast = _root((_widest(da) * unit) ** 2 + (_widest(db) / unit) ** 2)
        turned, other = _widest(c), _widest(s)
        plain = (_G + swing * c).least
        # Bounds for the whole step, tried a little above those at its start.
        tried, spread = _up(grown * exact("1.02")), _up(off * exact("1.02") + size**2 / 100)
        y, p = wide * tried, fast * tried
        lack = 8 * _lacking(_up(y), 3)
        left = low - spread
        slower = _K * lack * turned / left
        near = plain - spread * turned
        if not (slower < exact("1/3") and near > 0):
            raise ChemError("the third is too far out for these bounds")
        one = p * slower / (1 - slower)
        two = y * (1 + 7 / plain) * slower + y * (lack + 7 * spread * turned / plain) / near
        grown_to = _up(grown + step * (fast * one + wide * two / (1 - slower)))
        off_to = _up(off + step * _K * lack * other / (1 - slower))
        if not (grown_to <= tried and off_to <= spread):
            raise ChemError("the steps are too long for these bounds")
        grown, off, tall = grown_to, off_to, max(tall, _up(y))

    # What the linear map lacks of a turn by _SHARE, entry by entry.
    a, da, b, db = end
    angle = 2 * pi * _SHARE
    lacks = (a - cos(angle), b / unit**2 - sin(angle), da * unit**2 + sin(angle), db - cos(angle))
    lacks = _up(sum(abs(x) for x in lacks))
    last = _up(off / (first - off))
    rest = size * start_off + (grown - begun) + grown * (lacks + last * (1 + lacks))
    return _up(rest), off, tall


# --- 3. A curve that nearly comes back to itself. ---

# Found by a search. With t in turns, the curve has the angle t + sum u_i sin(4 pi i t), also in
# turns, and the size J = sum v_i cos(4 pi i t). All are in units of 10^-50.
_WAVES = (
    -24_916_530_651_370_137_682_440_815_902_479_633_680_857_883_902,
    -1_376_973_054_427_417_547_528_893_773_344_908_894_328_271_791,
    3_476_113_548_466_620_302_667_209_156_363_427_572_920_441,
    54_190_026_759_379_610_901_280_167_584_932_109_321_016,
    -293_377_864_375_188_236_361_151_876_738_899_164_215,
    -2_601_397_987_051_479_784_544_519_890_385_547_044,
    24_224_165_472_096_411_232_767_199_375_813_037,
    120_403_048_984_014_497_811_548_335_790_339,
    -1_943_682_195_894_060_186_125_068_285_929,
    -4_183_501_351_322_549_625_735_042_015,
    150_954_356_182_381_018_715_340_860,
    -36_636_189_557_548_587_095_417,
    -11_274_524_308_949_221_822_890,
    29_021_343_133_036_665_195,
    801_109_844_170_011_146,
    -4_139_888_146_271_035,
    -53_100_488_505_181,
    452_901_222_393,
    3_150_267_184,
    -43_747_142,
)
_SIZES = (
    99_999_999_999_999_991_469_870_462_558_882_516_861_537_969_478_711,
    156_650_370_835_089_882_459_356_446_781_553_237_283_091_169_268,
    17_490_809_484_546_673_451_093_104_188_812_131_818_657_528_960,
    -30_166_274_019_997_514_445_856_985_687_243_251_326_750_926,
    49_729_457_827_655_565_244_846_395_640_161_143_594_700,
    -83_962_061_332_610_994_127_803_410_768_248_665_742,
    145_757_008_930_299_070_668_966_377_385_291_154,
    -259_196_549_689_282_523_946_175_027_446_074,
    470_194_562_509_588_623_807_957_112_604,
    -867_091_676_938_706_134_480_452_588,
    1_621_047_616_790_349_488_537_313,
    -3_065_701_339_339_378_719_718,
    5_854_953_292_754_385_269,
    -11_276_689_328_663_859,
    21_878_767_402_790,
    -42_722_122_450,
    83_896_665,
    -165_373,
    463,
)
_TINY = Fraction(1, 10**50)

_FAR = exact("1/20")  # Angles with an imaginary part up to this many turns.
_BAND = exact("1/20")  # Sizes J within this of 1.
_STRIP = exact("1/125")  # K is bounded for t with an imaginary part up to this.
_POINTS = 301  # How many returns are worked out. It is odd.

_BITS = 200
_WHOLE = 1 << _BITS
_PART = (1 / _K).numerator  # k = 1 / _PART, and it is a whole number.
_ORDER = 66  # Powers of the angle in each step.


def _share():
    """w, the share of a turn that the curve turns by."""
    return (2749 - sqrt(5 * _ONE)) / 3602


# A ball (m, e) holds all numbers from (m - e) / 2^200 to (m + e) / 2^200. m and e are whole. Each
# step below drops less than 1 from m and from e for each shift or division, and adds it to e.


def _ball(x):
    low, high = x.least * _WHOLE // 1, -(-x.most * _WHOLE // 1)
    middle = (low + high) // 2
    return middle, high - middle


def _number(ball):
    return Quantity.bounded(Fraction(ball[0], _WHOLE), _ONE.dimension, Fraction(ball[1], _WHOLE))


class _Row:
    """The coefficients of a series, as balls, with the largest size of each kept beside them."""

    def __init__(self, *balls):
        self.m, self.e, self.most = [], [], []
        for m, e in balls:
            self.add(m, e)

    def add(self, m, e):
        self.m.append(m)
        self.e.append(e)
        self.most.append(abs(m) + e)


def _product(one, two, n, start=0):
    """The coefficient n of a product, without the first `start` terms of the first series."""
    left, right = slice(start, n + 1), slice(n - start, None, -1)
    m = sum(map(_mul, one.m[left], two.m[right]))
    # |a b - m m'| <= |a| e' + |m'| e, for a and b in their balls.
    e = sum(map(_mul, one.most[left], two.e[right])) + sum(map(_mul, one.e[left], two.most[right]))
    return m >> _BITS, (e >> _BITS) + 2


def _by(one, two):
    return (one[0] * two[0]) >> _BITS, (
        ((abs(one[0]) + one[1]) * two[1] + abs(two[0]) * one[1]) >> _BITS
    ) + 2


def _shared(ball, n):
    return ball[0] // n, ball[1] // n + 2


def _one_over(ball):
    m, e = ball
    if m - e <= 0:
        raise ChemError("the two may have come apart for ever")
    return _WHOLE**2 // m, e * _WHOLE**2 // (m * (m - e)) + 2


def _pull(ball):
    """x^(-3/2), which falls as x rises."""
    low, high = ball[0] - ball[1], ball[0] + ball[1]
    least, most = _isqrt(_WHOLE**5 // high**3), _isqrt(_WHOLE**5 // low**3) + 1
    middle = (least + most) // 2
    return middle, most - middle


def _motion_series(state, order):
    """The series in the angle of W, W', y, y', which obey `gravity_becomes_two_equations`."""
    w, dw, y, dy = (_Row(x) for x in state)
    inner, sloped, q, over, part = (_Row() for _ in range(5))
    for n in range(order):
        m, e = _product(y, y, n)
        inner.add(m + (_WHOLE // 4 if n == 0 else 0), e)  # 1/4 + y^2
        sloped.add(n * inner.m[n], n * inner.e[n])
        if n == 0:
            q.add(*_pull((inner.m[0], inner.e[0])))
            over.add(*_one_over(state[0]))
            most = _one_over((inner.m[0], inner.e[0]))
        else:
            # For q = x^(-3/2): x q' = -3/2 x' q, which gives q_n from those before it.
            q.add(0, 0)
            (a, ea), (b, eb) = _product(inner, q, n, 1), _product(sloped, q, n, 1)
            m, e = _shared(_by((2 * n * a + b, 2 * n * ea + eb), most), 2 * n)
            q.m[n], q.e[n], q.most[n] = -m, e, abs(m) + e
            over.add(0, 0)
            m, e = _by(_product(w, over, n, 1), (over.m[0], over.e[0]))
            over.m[n], over.e[n], over.most[n] = -m, e, abs(m) + e
        part.add((_WHOLE if n == 0 else 0) - q.m[n], q.e[n])  # 1 - q
        # (1 - q) / W, kept in `bent`, and then y times it.
        if n == 0:
            bent = _Row()
        bent.add(*_product(part, over, n))
        m, e = _product(y, bent, n)
        pulled = (_WHOLE if n == 0 else 0) + q.m[n] // _PART - w.m[n], q.e[n] // _PART + 2 + w.e[n]
        w.add(*_shared((dw.m[n], dw.e[n]), n + 1))
        dw.add(*_shared(pulled, n + 1))
        turned = _shared((m - y.m[n], e + y.e[n]), n + 1)
        y.add(*_shared((dy.m[n], dy.e[n]), n + 1))
        dy.add(*turned)
    return w, dw, y, dy


def _rates(state, rooms):
    """Bounds on the rates of the four numbers, if each is within its room of where it is.

    This holds for complex numbers too. All is in units of 2^-200.
    """
    w, _, y, dy = (abs(m) + e for m, e in state)
    fall = abs(state[1][0]) + state[1][1]
    least, high = w - 2 * state[0][1] - rooms[0], y + rooms[2]
    inner = _WHOLE // 4 - (high * high >> _BITS) - 1
    if least <= 0 or inner <= 0:
        return None
    pull = _isqrt(_WHOLE**5 // inner**3) + 1
    bent = (high * (_WHOLE + pull) // least) + 1
    return (
        fall + rooms[1],
        abs(_WHOLE - state[0][0]) + state[0][1] + rooms[0] + pull // _PART + 1,
        dy + rooms[3],
        high + bent,
    )


def _disc(state, far):
    """How far the four numbers can go for all complex angles up to `far` from here, or None.

    Say that each rate, with the numbers in these rooms, times `far` is below the room. Then there
    is no first moment, on any straight way out from here, at which a number leaves its room.
    """
    rooms = [0] * 4
    for _ in range(60):
        rates = _rates(state, rooms)
        if rates is None:
            return None
        moved = [(rate * far >> _BITS) + 1 for rate in rates]
        if all(go < room for go, room in zip(moved, rooms, strict=True)):
            return rooms
        rooms = [max(room, go * 33 // 32 + 1) for go, room in zip(moved, rooms, strict=True)]
    return None


def _widest_disc(state):
    """An angle up to which `_disc` finds rooms, and the rooms."""
    for parts in range(40, 2, -1):
        far = _WHOLE * parts // 64
        rooms = _disc(state, far)
        if rooms is not None:
            return far, rooms
    raise ChemError("the motion changes too fast for these bounds")


def _left_out(far, rooms, step):
    """For each number, a bound on all powers from _ORDER on, for an angle up to `step`.

    If a number goes at most `room` from where it is, for complex angles up to `far`, then its
    coefficient n is at most room / far^n (Cauchy). The rest is a geometric series.
    """
    if 2 * step > far:
        raise ChemError("the steps are too long for these bounds")
    share, power = -(-step * _WHOLE // far), _WHOLE
    for _ in range(_ORDER):
        power = (power * share >> _BITS) + 1
    return [(2 * room * power >> _BITS) + 1 for room in rooms]


def _after(row, far, left):
    """The sum of a series at the exact angle `far`, where `left` bounds what is left out."""
    m = e = 0
    size = abs(far)
    for a, b in zip(reversed(row.m), reversed(row.e), strict=True):
        m, e = ((m * far) >> _BITS) + a, ((e * size) >> _BITS) + b + 2
    return m, e + left


def _follow(state):
    """W, y, and y' when the two are nearest next, from such a moment.

    After a turn of the angle they are nearly nearest. W'' is below -1/2 for all angles close to
    that, so W' is 0 once there, at an angle within 2 |W'| of any that is tried. The clock of
    `a_clock_that_ends_at_the_nearest` is at a whole turn then. For by `_tube` it has gone between
    2/3 and 4/3 of one, and where it is at half a turn W'' is above 0.
    So this is for starts within a size that `_tube` covers. Those on K and next to it are.
    """
    ahead = (2 * pi).least * _WHOLE // 1
    while ahead:
        far, rooms = _widest_disc(state)
        step = min(far // 7, ahead)
        left = _left_out(far, rooms, step)
        rows = _motion_series(state, _ORDER - 1)
        state = [_after(row, step, rest) for row, rest in zip(rows, left, strict=True)]
        ahead -= step
    reach = _WHOLE >> 5
    rooms = _disc(state, reach)
    rates = None if rooms is None else _rates(state, rooms)
    if rates is None:
        raise ChemError("the two may not be nearest here")
    # W'' = 1 + k q - W, and q is never above 8.
    if _WHOLE + 8 * _WHOLE // _PART - (state[0][0] - state[0][1] - rooms[0]) > -_WHOLE // 2:
        raise ChemError("the two may not be nearest here")
    rows, when = _motion_series(state, _ORDER - 1), 0
    for _ in range(12):
        when += _after(rows[1], when, 0)[0] * _WHOLE // -rows[1].m[1]
    left = _left_out(*_widest_disc(state), abs(when) + 1)
    moved = [_after(row, when, rest) for row, rest in zip(rows, left, strict=True)]
    late = 2 * (abs(moved[1][0]) + moved[1][1])
    if abs(when) + late > reach:
        raise ChemError("the two may not be nearest here")
    return [(m, e + (rate * late >> _BITS) + 1) for (m, e), rate in zip(moved, rates, strict=True)]


def _at_the_start(x, y):
    """W, W', y, y' where W' = 0, from x and y, for the energy of our start.

    H rises with W there by at least 2 W - 2 - 16 k, which is above 1 for W >= 2. So if H is off
    by d at some W, the right one is within d of it.
    """
    high, speed = x / _SCALE, y * _SCALE

    def off(w):
        share = 1 / sqrt(exact("1/4") + (high * w) ** 2)
        return w**2 - 2 * w - 8 * _K * w * share + _WEIGHT * speed**2 - _ENERGY

    guess = exact("2.42") * _ONE
    for _ in range(25):
        middle = guess - off(guess) / (2 * guess - 2 - 16 * _K)
        guess = Quantity.bounded(
            (middle.least + middle.most) / 2 * 2**190 // 1 / Fraction(2**190),
            _ONE.dimension,
            Fraction(0),
        )
    miss = _up_fine(abs(off(guess)))
    if not (miss < exact("1/100") and guess > exact("2.1")):
        raise ChemError("no W has this energy here")
    w = _wide(guess, miss)
    return [_ball(w), (0, 0), _ball(high * w), _ball(speed / w)]


def _up_fine(x):
    return Fraction(-((-x.most * 2**220) // 1), 2**220)


def _return(x, y):
    """P(x, y), with bounds."""
    w, _, high, pace = (_number(b) for b in _follow(_at_the_start(x, y)))
    return high / w * _SCALE, pace * w / _SCALE


def _place(angle, size):
    """x and y, from the angle in turns and J."""
    out = sqrt(2 * _UNIT * size)
    return out * cos(2 * pi * angle), -out * sin(2 * pi * angle)


def _on_the_curve(t):
    """The angle and J of K(t)."""
    turn = 4 * pi * t
    angle = t + sum(u * sin((i + 1) * turn) for i, u in enumerate(_WAVES)) * _TINY
    return angle, sum(v * cos(i * turn) for i, v in enumerate(_SIZES)) * _TINY


def _miss(t):
    """A bound on both parts of P(K(t)) - K(t + w), for a real t.

    Say that two points are within d of each other in x and in y. Then u = x - i y goes from one to
    the other by a factor 1 + c with |c| <= s = 2 d / |u|. So the angle, in turns, moves by at most
    s / (2 pi (1 - s)), and J by a factor within (1 + s)^2 - 1 of 1. For s < 1/10 and J < 1.1 both
    are below 3 s.
    """
    there = _return(*_place(*_on_the_curve(t * _ONE)))
    meant = _place(*_on_the_curve(t + _share()))
    apart = max(_up_fine(abs(a - b)) for a, b in zip(there, meant, strict=True))
    part = 2 * apart / sqrt(2 * _UNIT * (1 - _BAND) * _ONE).least
    if part > exact("1/10"):
        raise ChemError("the curve does not come back to itself")
    return 3 * part


# --- 4. What the known theorem asks for. ---


def _growth(width, n=1):
    """e^(4 pi n width), from above: the most that a wave can grow within this strip."""
    return _up(exp(4 * pi * n * width))


@_cache
def _rest():
    """Bounds for the angle and for J on how far P is from the plain turn by _SHARE.

    They hold for all angles with an imaginary part up to _FAR, and J within _BAND of 1. There
    |x|^2 + |y|^2 = 2 J _UNIT cosh(4 pi Im) bounds the size, and |x - i y| and |x + i y| are at
    least sqrt(2 J _UNIT) e^(-2 pi _FAR). Each of those two moves by at most sqrt(2) times what the
    point does. So each changes by a factor 1 + c with |c| <= s.
    """
    wide = _growth(_FAR)
    size = _root(2 * _UNIT * (1 + _BAND) * (wide + 1 / wide) / 2)
    least = sqrt(2 * _UNIT * (1 - _BAND) * _ONE) / _root(wide)
    s = _up(sqrt(2 * _ONE) * _tube(size)[0] / least)
    if s >= 1:
        raise ChemError("the rest is too large for these bounds")
    angle = _up((s + s**2 / (2 * (1 - s))) / (2 * pi))  # At least -ln(1 - s) / (2 pi).
    return angle, _up((1 + _BAND) * ((1 + s) ** 2 - 1))


def _spread(width, rates=False):
    """How far K(t) is from (t, 1) within a strip: in the angle, and in J. Or so for its rates."""
    sizes_of = _SIZES[1:] + (0,) * (len(_WAVES) - len(_SIZES) + 1)  # As many as the waves.
    waves, sizes = Fraction(0), abs(_SIZES[0] * _TINY - 1) * (not rates)
    for i, (u, v) in enumerate(zip(_WAVES, sizes_of, strict=True), start=1):
        more = _growth(width, i) * (_up(4 * pi * i) if rates else 1)
        waves, sizes = waves + abs(u) * _TINY * more, sizes + abs(v) * _TINY * more
    return _up(waves), _up(sizes)


_WIDE = _FAR - exact("1/1000")  # For t in this strip, K(t) is where `_rest` holds.


def _beyond(most, n, width):
    """What sampling misses, for a function with period 1/2 that is at most `most` within _WIDE.

    Its wave i is at most most r^i, with r = e^(-4 pi _WIDE). From n samples in a period, each of
    the waves from -m to m, with n = 2 m + 1, comes out with those i + n, i - n, i + 2 n, ... added.
    So it is off by at most 2 most r^(n - i) / (1 - r^n). The rest are not seen at all. This adds
    up both, in a strip with this width, where wave i grows by x^i with x = e^(4 pi width).
    """
    m = n // 2
    r, x = _up(exp(-4 * pi * _WIDE)), _growth(width)
    unseen = 2 * most * (r * x) ** (m + 1) / (1 - r * x)
    mixed = 4 * most * r ** (n - m) * x**m / ((1 - r**n) * (1 - r / x))
    return unseen + mixed


@_cache
def _farthest_miss():
    """A bound on P(K(t)) - K(t + w) for all t with an imaginary part up to _STRIP.

    P takes (-x, -y) to minus what it takes (x, y) to, as gravity does not know up from down. So
    this has period 1/2. Each wave of the samples is at most the largest of them.
    """
    angle, size = _rest()
    waves, sizes = _spread(_WIDE)
    if not (waves <= exact("1/1000") and sizes <= _BAND):
        raise ChemError("the curve leaves the region of these bounds")
    turned = angle + _up(abs(_share() - _SHARE)) + 2 * waves
    most = max(turned, size + 2 * sizes)
    if turned >= exact("1/2"):  # Below it, angles that differ by whole turns are not mixed up.
        raise ChemError("the rest is too large for these bounds")
    with digits(60):
        worst = max(_miss(Fraction(j, 2 * _POINTS)) for j in range(_POINTS))
    seen = _POINTS * worst * _growth(_STRIP, _POINTS // 2)
    return seen + _beyond(most, _POINTS, _STRIP)


@_cache
def _second_number():
    """A lower bound on the size of the average of T(t) = s(t + w) s(t) d, over a turn.

    Here s is 1 over the rate of the angle of K, and d is how fast the angle that P gives changes
    with J. This is the twist. d is taken from J - 1/10^6 and J + 1/10^6. What that misses is a
    sixth of 10^-12 times the third derivative, which is at most 6 times the bound on the angle,
    over the cube of how far J may still go (Cauchy).
    """
    n, apart, total = 31, Fraction(1, 10**6), 0 * _ONE
    angle, _ = _rest()
    room = _BAND - _spread(_WIDE)[1] - apart
    off = apart**2 * angle / room**3

    def slow(t):
        turn = 4 * pi * t
        waves = sum(u * (i + 1) * cos((i + 1) * turn) for i, u in enumerate(_WAVES))
        return 1 / (1 + 4 * pi * waves * _TINY)

    for j in range(n):
        t = Fraction(j, 2 * n) * _ONE
        where, size = _on_the_curve(t)
        (a, b), (c, d) = (_return(*_place(where, size + x)) for x in (-apart, apart))
        sine = (c * b - d * a) / sqrt((a**2 + b**2) * (c**2 + d**2))
        # The angle between them is within |sine|^3 of its sine, as it is far below 1.
        bent = _wide(_wide(sine, _up(abs(sine) ** 3)) / (2 * pi) / (2 * apart), off)
        total += bent * slow(t) * slow(t + _share())
    steep = 1 / (1 - _spread(_WIDE, rates=True)[0])
    # Of the waves, only n, 2 n, and so on, either way, are mixed up with the average.
    mixed = _up(exp(-4 * pi * _WIDE)) ** n
    return (abs(total / n)).least - _up(2 * angle / room * steep**2 * mixed / (1 - mixed))


@theorem
def a_product_of_two_gaps():
    """Let w = (2749 - sqrt(5)) / 3602 and v the same with a plus. Then for whole k and l

        1801 (k w - l) (k v - l) = 1049 k^2 - 2749 k l + 1801 l^2, a whole number.

    It is not 0 for k > 0, as 4 * 1801 times it is (3602 l - 2749 k)^2 - 5 k^2, and no fraction has
    the square 5. So it is at least 1 in size.
    """
    k, whole, five = unknown("k"), unknown("l"), unknown("sqrt(5)")
    w, v = (2749 - five) / 3602, (2749 + five) / 3602
    number = 1049 * k**2 - 2749 * k * whole + 1801 * whole**2
    return (
        show(
            1801 * (k * w - whole) * (k * v - whole) - number == k**2 * (5 - five**2) / 7204,
        )
        and show(7204 * number == (3602 * whole - 2749 * k) ** 2 - 5 * k**2)
        and use("for_ever_staying").no_fraction_is_the_root_of_5()
    )


@theorem
def the_share_is_far_from_fractions():
    """|k w - l| >= 1 / (5 k) for all whole k > 0 and l.

    With t = |k w - l|, the other gap is at most t + (v - w) k, where v - w = sqrt(5) / 1801. So
    t (t + sqrt(5) k / 1801) >= 1 / 1801, by the theorem before. If t were below 1 / (5 k), that
    would be false for k from 12 up. For k below 12, the whole numbers next to k w are tried.
    """
    few = True
    for k in range(1, 12):
        turns = k * _share()
        low = turns.least // 1
        few = few and all((gap * 5 * k).least >= 1 for gap in (turns - low, low + 1 - turns))
    k, five = unknown("k", above=0), unknown("sqrt(5)", above=0)
    with given(k >= 12, five <= exact("2.2361")):
        small = show(1 / k**2 <= exact("1/144")) and show(
            1 / (5 * k) * (1 / (5 * k) + five * k / 1801) < exact("1/1801"),
            using=[1 / k**2 <= exact("1/144")],
        )
    return a_product_of_two_gaps() and few and sqrt(5 * _ONE) < exact("2.2361") and small


_GAMMA = exact("1/5")
_SHRINK, _END = 2, 10  # How fast the strips shrink, and how much of the first is left.
_RUSSMANN = exact("0.0905")


@theorem
def the_constant_of_russmann():
    """c = sqrt(2^(n - 3) zeta(2, 2^t) Gamma(2 t + 1)) / (2 pi)^t is below 0.0905 for n = t = 1.

    zeta(2, 2) is 1 / 4 + 1 / 9 + ... = pi^2 / 6 - 1.
    """
    return (pi**2 / 6 - 1) * 2 / 4 / (2 * pi) ** 2 < _RUSSMANN**2


def _asked():
    """What the theorem below makes of our map and curve.

    Gives how far K is from the edge of the region where P is bounded, the number that has to be
    below 1, and how close the true curve is then.

    The names are those of the paper, section 2.4, with n = 1, t = 1, and its constants unchanged. Where the list
    in its section on the implementation has a larger one (C8), that one is used.
    Our coordinates are the angle and J. The area is that of the plane, so its matrix is constant:
    it counts 1, and its rates 0. The direction N0 is that of J, so N0' Omega N0 = 0 and c_A = 0.
    """
    angle, size = _rest()
    waves, sizes = _spread(_STRIP)
    steep, steeper = _spread(_STRIP, rates=True)
    # P is bounded halfway out to where `_rest` holds, so Cauchy has the other half to work with.
    tilt, band = (_FAR + _STRIP) / 2, _BAND / 2
    far, high = _FAR - tilt, _BAND - band
    dist = min(tilt - _STRIP - waves, band - sizes)
    c_df = max(1 + angle / far + angle / high, 1 + size / far + size / high)
    c_d2f = max(2 * x / far**2 + 2 * x / (far * high) + 2 * x / high**2 for x in (angle, size))

    extra = exact("1/50")
    norm_dk, norm_dkt = max(1 + steep, steeper), 1 + steep + steeper
    norm_b, norm_t = 1 / (1 - steep), _up(1 / _second_number())
    s_dk, s_dkt, s_b, s_t = norm_dk + extra, norm_dkt + extra, norm_b + extra, norm_t * (1 + extra)

    a1, a2 = _SHRINK, _END
    a3 = 3 * Fraction(a1, a1 - 1) * Fraction(a2, a2 - 1)
    g, c_r, delta = _GAMMA, _RUSSMANN, _STRIP / a3
    gd = g * delta
    c_n = c_nt = s_b  # c_A = 0, c_N0 = 1.
    c_p, c_t = s_dk + c_n, c_nt * c_df * c_n
    beta1 = 4 * s_b**2
    beta5 = 2 * s_t**2 * (c_nt * c_n * c_d2f * delta + c_df * (c_nt * beta1 + c_n * beta1))
    worst = max(1 / extra, 2 / extra, beta1 / extra, beta5 / (norm_t * extra))
    c1 = s_dkt + 2 * c_df * s_dk
    c2 = c_r * c1
    c3 = c2
    c4 = c_nt * gd
    c5 = c2 + s_dkt * gd
    c6 = 2 * c_df * c_n * gd
    c7 = max(c4, c5 + c6)
    c8 = 2 * c_r * s_dkt
    c9 = c8 + s_t * (c_nt * gd + c_t * c8)
    c10 = c_r * (c_nt * gd + c_t * c9)
    hat2 = s_dk * c10 + c_n * c9 * gd
    c15 = (c3 + c7) * max(c9 * gd, c10) + 2 * gd**3
    hat5 = 2 * c_p * c15 * g + c_d2f * hat2**2 / 2
    late = 1 - Fraction(1, a1)
    first = max(
        2 * a3**2 * g**3 * _STRIP**2 * c3,
        (a1 * a3) ** 4 * hat5,
        worst * a3**3 * g**2 * _STRIP * hat2 / late,
        a3**2 * g**2 * _STRIP**2 * hat2 / (dist * (1 - Fraction(1, a1**2))),
    )
    miss = _farthest_miss()
    asked = first * miss / (g**4 * _STRIP**4)
    near = a3**2 * hat2 / late * miss / (g**2 * _STRIP**2)
    return dist, asked, near


# --- 5. The start never parts. ---


@theorem
def x_and_y_are_the_height_and_its_speed():
    """Where r' = 0, y / W is 2 G m h / l^2, and W y' is l h' / (2 G m). So area in x and y is kept.

    For h and its momentum belong together, and the return of a motion with a fixed energy keeps
    the area in such a pair (Siegel and Moser, Lectures on Celestial Mechanics, section 22). With
    r' = 0 at the start and the end, r and its momentum add nothing.
    """
    g, m = unknown("G", "m^3 kg^-1 s^-2", above=0), unknown("m", "kg", above=0)
    r, spin = unknown("r", "m", above=0), unknown("l", "m^2/s", above=0)
    h, speed = unknown("h", "m"), unknown("h'", "m/s")
    near = spin**2 / (2 * g * m * r)
    rate = change(h / r, [(h, speed), (r, quantity("0 m/s"))]) * r**2 / spin
    return show(h / r / near == 2 * g * m * h / spin**2) and show(
        near * rate == spin * speed / (2 * g * m)
    )


@theorem
def an_almost_closed_curve_has_a_true_one_near():
    """A KAM theorem with explicit numbers. This is the one step that is not shown.

    Let P keep area on a ring, without moving the ring in or out. Say that bounds on P and on a
    curve K are as in `_asked`, for complex numbers near the ring, and that K turns by a share that
    is as far from fractions as `the_share_is_far_from_fractions` says. If the number that has to
    be below 1 is below 1, then P has a closed curve that it turns by that share exactly. It is
    within the last number of K, in a strip of a tenth of the width.

    Ours is such a map: it keeps area by `x_and_y_are_the_height_and_its_speed`. It keeps the
    middle too, so it takes a closed curve round it to one with as much area inside.
    """
    return the_constant_of_russmann() and sorry(
        "known: J.-Ll. Figueras, A. Haro and A. Luque, Rigorous computer-assisted application of"
        " KAM theory: a modern approach, Found. Comput. Math. 17 (2017) 1123-1193, the KAM"
        " theorem of section 2, with the constants from its proof (arXiv:1601.00084)"
    )


@theorem
def the_miss_is_small_enough():
    """What that theorem wants below 1 is below 1/100, and the true curve is within 10^-15 of K."""
    dist, asked, near = _asked()
    return dist > 0 and asked < exact("1/100") and near < Fraction(1, 10**15)


@theorem
def the_start_is_inside():
    """J at the start is below J all along the true curve, and the curve goes round only once.

    The angle of the true curve rises all along. For K its rate is at least 1 less `_spread`. The
    difference has a rate of at most its size over the width of the strip that is left (Cauchy).
    """
    start = (_HIGH / _SCALE) ** 2 / (2 * _UNIT)
    _, _, near = _asked()
    return start < 1 - _spread(0)[1] - near and (
        _spread(0, rates=True)[0] + near / (_STRIP / _END) < 1
    )


@theorem
def one_start_never_parts():
    """Masses 1, 1, 1/10 with G = 1, at (1/2, 0, 0), (-1/2, 0, 0), and (0, 0, 0). Their speeds are
    (0, 11/10, 0), (0, -11/10, 0), and (0, 0, 1/10). They have energy enough to part, and never do.

    The two are never over 7 apart, and the third is never over 1 from the point between them.

    The middle of the masses moves, as the third does. So heights are measured from the middle of
    the two, where the third starts at h = 0 with h' = 1/10.

    **Why a fence is not crossed.** The true curve has one J for each angle, as its angle only
    rises. Take a start inside and the straight line to it from the middle. No point of the line is
    on the curve. P is one to one and takes the curve to all of itself, so no point of the line
    lands on it either. The middle stays where it is, and the line lands on a path without jumps
    from there. So its other end is inside too. Then it is for each return after that.

    Between two returns `_tube` bounds the motion. Each return takes a whole turn of the pair, and
    the two are never closer than some distance, so it takes at least some time. So the returns go
    on for ever.
    """
    _, off, tall = _tube(_root(2 * _UNIT * (1 + _BAND) * _ONE))
    swing = _G * sqrt(1 + _ENERGY / _G**2 * _ONE)
    widest = _SPIN**2 / 2 / (_G - swing - off)
    return (
        _fence.gravity_becomes_two_equations()
        and _fence.the_energy_by_the_angle()
        and the_start_could_part()
        and a_clock_that_ends_at_the_nearest()
        and the_rest_of_the_pull()
        and x_and_y_are_the_height_and_its_speed()
        and the_share_is_far_from_fractions()
        and the_miss_is_small_enough()
        and an_almost_closed_curve_has_a_true_one_near()
        and the_start_is_inside()
        and 0 < widest < 7
        and widest * tall < 1
    )


@main
def show_the_numbers():
    """How far off the curve is, and what the known theorem makes of it."""
    _, asked, near = _asked()
    print(f"H is {_ENERGY * _ONE}, and the third could leave above -1")
    print(f"the curve turns by {_share()} of a turn each time, with a twist of", end=" ")
    print(f"at least {_second_number() * _ONE}")
    print(f"it misses itself by at most {_farthest_miss() * 10**33 * _ONE} * 10^-33")
    print(f"this has to be below 1: {asked * _ONE}")
    print(f"a true curve is within {near * 10**20 * _ONE} * 10^-20")
