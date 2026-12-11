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
from math import isqrt as _isqrt
from operator import mul as _mul

from chemlean import *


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
    return -1 < _ENERGY < 0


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

    With u = a', and W = W0 + w, it is y (1 + 7 / W0) (u - 1) / u + y ((8 - q) / W - 7 w / (W0 W)) / u
    up to its sign. `_tube` bounds the two parts one by one.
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
_STEPS = 600  # Of one turn of the clock.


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

    The same argument, with no complex numbers, says that z > 0 and a' > 0 for a real start. So it
    does come back to W' = 0, and stays in these bounds on the way.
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
    pushed = 8 * _K * (first + early) * 2 * _lacking(place, 1) + _WEIGHT * (first * size / unit) ** 2
    if not (early**2 + pushed) / (2 * swing) < early:
        raise ChemError("no bound was found for the gap at the start")

    start_off = _up(early / (first - early))
    grown, off = size * (1 + start_off), early
    begun = grown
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
        if not (slower < 1 and near > 0):
            raise ChemError("the third is too far out for these bounds")
        one = p * slower / (1 - slower)
        two = y * (1 + 7 / plain) * slower + y * (lack + 7 * spread * turned / plain) / near
        grown_to = _up(grown + step * (fast * one + wide * two / (1 - slower)))
        off_to = _up(off + step * _K * lack * other / (1 - slower))
        if not (grown_to <= tried and off_to <= spread):
            raise ChemError("the steps are too long for these bounds")
        grown, off = grown_to, off_to

    # What the linear map lacks of a turn by _SHARE, entry by entry.
    a, da, b, db = end
    angle = 2 * pi * _SHARE
    lacks = (a - cos(angle), b / unit**2 - sin(angle), da * unit**2 + sin(angle), db - cos(angle))
    lacks = _up(sum(abs(x) for x in lacks))
    last = _up(off / (first - off))
    return _up(size * start_off + (grown - begun) + grown * (lacks + last * (1 + lacks)))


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
_POINTS = 301  # How many returns are worked out.

_BITS = 200
_WHOLE = 1 << _BITS
_ORDER, _PACES = 50, 160  # Powers of the angle in each step, and steps in a turn.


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
        pulled = (_WHOLE if n == 0 else 0) + q.m[n] // 20 - w.m[n], q.e[n] // 20 + 2 + w.e[n]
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
        abs(_WHOLE - state[0][0]) + state[0][1] + rooms[0] + pull // 20 + 1,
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


def _left_out(state, step, order):
    """For each number, a bound on all powers from `order` on, for an angle up to `step`.

    If a number goes at most `room` from where it is, for complex angles up to `far`, then its
    coefficient n is at most room / far^n (Cauchy). The rest is a geometric series.
    """
    for parts in range(20, 2, -1):
        far = _WHOLE * parts // 32
        rooms = _disc(state, far)
        if rooms is not None and 2 * step <= far:
            share = -(-step * _WHOLE // far)
            power = _WHOLE
            for _ in range(order):
                power = (power * share >> _BITS) + 1
            return [(2 * room * power >> _BITS) + 1 for room in rooms]
    raise ChemError("the steps are too long for these bounds")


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
    `a_clock_that_ends_at_the_nearest` is close to a whole turn there, as a' is close to 1.
    """
    far = (2 * pi).least * _WHOLE // _PACES
    for _ in range(_PACES):
        left = _left_out(state, far, _ORDER)
        rows = _motion_series(state, _ORDER - 1)
        state = [_after(row, far, rest) for row, rest in zip(rows, left, strict=True)]
    reach = _WHOLE >> 5
    rooms = _disc(state, reach)
    rates = None if rooms is None else _rates(state, rooms)
    if rates is None:
        raise ChemError("the two may not be nearest here")
    # W'' = 1 + k q - W, and q is never above 8.
    if _WHOLE + 8 * _WHOLE // 20 - (state[0][0] - state[0][1] - rooms[0]) > -_WHOLE // 2:
        raise ChemError("the two may not be nearest here")
    rows, when = _motion_series(state, _ORDER - 1), 0
    for _ in range(12):
        when += _after(rows[1], when, 0)[0] * _WHOLE // -rows[1].m[1]
    left = _left_out(state, abs(when) + 1, _ORDER)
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
    for _ in range(12):
        middle = guess - off(guess) / (2 * guess - 2 - 16 * _K)
        guess = Quantity.bounded((middle.least + middle.most) / 2 * 2**190 // 1 / Fraction(2**190),
                                 _ONE.dimension, Fraction(0))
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


@main
def look():
    import time
    with digits(60):
        state = _at_the_start(*_place(*_on_the_curve(0 * _ONE)))
        far = (2 * pi).least * _WHOLE // _PACES
        for i in range(_PACES):
            p = next((q for q in range(40, 2, -1) if _disc(state, _WHOLE * q // 32)), None)
            if i % 8 == 0: print(i, p, [round(Fraction(x[0], _WHOLE) * 1000) for x in state], [x[1].bit_length() - 200 for x in state])
            left = _left_out(state, far, _ORDER)
            rows = _motion_series(state, _ORDER - 1)
            state = [_after(row, far, rest) for row, rest in zip(rows, left, strict=True)]
