"""What becomes of three bodies, as `three_body_fates` finds it, with far less work.

    fate(bodies, strength, steps=2000, bits=160)

gives the same answers, and proves them from the laws of Newton alone in the same sense. Two ideas
make it fast. `notes/3-what-it-costs.md` has the measurements.

1. **One check at the end of a step** in place of an error for each coefficient. The Taylor
   polynomials are worked out with no care for rounding. Then a bound says how far they are from
   solving the equations of motion (a *defect*). That holds wherever the polynomials came from.
2. **An ellipsoid of errors** in place of a ball. A ball forgets which way an error points, so it
   must grow as fast as the worst error could, at each step. An ellipsoid is pushed along by the
   same linear map that moves the error itself, and nothing is lost in between.

**The proof, in short.** Let x be the true motion over a step and p the polynomials. All lengths of
errors are measured in the *mass norm*: |u|^2 is the sum over pairs of m1 m2 |u12|^2 / M, where u12
is the error of the arrow between the two and M is the mass of all. This is the sum of m |error|^2,
seen from the common centre. Time runs from 0 to 1 in a step of length h, and h v stands for a
velocity.

1. `_Run._bound_pulls`: p obeys the equations up to defects, whose size is worked out.
2. `_grown`: so x - p stays below a number, the *reach*. No distance is then off by over 1/256.
3. `_Run._tides` and `_Run._solve`: polynomials Y solve the linear equations for a small error, up
   to defects.
4. `_Run._one`: if e is the error at the start, then z = x - p - Y e starts at almost 0. It obeys
   the linear equations up to the defects of p, those of Y times |e|, and a part of the size of
   reach^2. So `_grown` bounds z as well.
5. `_Run._push`: the error at the end is Y e + z. This is in the sum of two ellipsoids, and that
   fits in a third.

**Nothing here has a fixed size.** Each pair is worked out in bits of its own distance. So rounding
does as much harm to two close bodies as to two far ones, and more bits help however close they are.

**What it leaves out** is what `three_body_fates` leaves out. Choices that only cost time are marked
as such: no mistake in one of those can make an answer wrong.
"""

from fractions import Fraction

from chemlean import *
from chemlean import balls

_fates = use("three_body_fates")
body = _fates.body
_PAIRS = ((0, 1), (0, 2), (1, 2))
_ROOM = 64  # How many bits a bound keeps. They are bits of its own size, however small it is.
_LEAST = 64  # The fewest bits to start with.
_SHARE = 13  # The ellipsoid grows by 2^-13 of itself at each step, to make room for what is new.
_times = int.__mul__


# --- Bounds. All are from above, so there is only one way to round. ---


def _root(n):
    """The square root of a whole number, rounded down (Newton's method, started from above)."""
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def _up(top, bottom):
    """Divide whole numbers, rounding up."""
    return -(-top // bottom)


def _cut(x, places):
    """The whole number x over 2^places, rounded down. It is exact if `places` is not above 0."""
    return x >> places if places >= 0 else x << -places


class _Most:
    """A number that another one, which is not below 0, cannot exceed: `whole` * 2^`power`.

    Sums, products, and roots are rounded up to 64 bits of their own size. Each of them grows with
    what goes in, so bounds on the parts give a bound on the result.
    """

    __slots__ = ("power", "whole")

    def __init__(self, whole, power=0):
        extra = whole.bit_length() - _ROOM
        if extra > 0:
            whole, power = -(-whole >> extra), power + extra
        self.whole, self.power = whole, power

    def __add__(self, other):
        low = min(self.power, other.power)
        one, two = self.whole << (self.power - low), other.whole << (other.power - low)
        return _Most(one + two, low)

    def __mul__(self, other):
        if isinstance(other, int):
            return _Most(self.whole * other, self.power)
        return _Most(self.whole * other.whole, self.power + other.power)

    def __lt__(self, other):
        low = min(self.power, other.power)
        return self.whole << (self.power - low) < other.whole << (other.power - low)

    def root(self):
        """A bound on the square root."""
        spare = 2 * _ROOM + (self.power & 1)  # It leaves an even power of 2.
        return _Most(_root(self.whole << spare) + 1, (self.power - spare) // 2)

    def root_of_power(self, odd):
        """A bound on this to the power odd / 2, for an odd number from 1 up."""
        result = self.root()
        for _ in range(odd // 2):
            result = result * self
        return result

    def scaled(self, power):
        """This times 2^power, exactly."""
        return _Most(self.whole, self.power + power)

    def units(self, bits):
        """A whole number of 2^-bits that is at least this."""
        return -_cut(-self.whole, -self.power - bits)

    def bits(self):
        """About the logarithm to the base 2. It only steers."""
        return self.whole.bit_length() + self.power


_NONE, _ONE = _Most(0), _Most(1)


def _nearest(top, bottom):
    """The whole number nearest to top / bottom, so off by half a unit at most. `bottom` is above 0.

    Rounding down would turn the smallest number below 0 into -1. Here it has to become 0: a long
    step multiplies what is left of a velocity, and -1 would look like a number that counts.
    """
    return (2 * top + bottom) // (2 * bottom)


def _ratio(top, bottom):
    """A bound on top / bottom, for whole numbers above 0."""
    shift = _ROOM + 2 + max(bottom.bit_length() - top.bit_length(), 0)
    return _Most(_up(top << shift, bottom), -shift)


def _share(x):
    """A bound on an exact number above 0."""
    return _ratio(x.numerator, x.denominator)


_NEARER = _ratio(256, 255)  # How much larger 1 / distance can be than along the polynomials.


class _Lost(ChemError):
    """The bounds are too wide to go on, and more bits would help."""


class _Long(Exception):
    """The step is too long, and a shorter one would help."""


# --- Polynomials on the times from 0 to 1. Coefficients are whole numbers of 2^-bits. ---


def _dropped(one, other, first, bits):
    """Bound the part of a product of two polynomials that has the orders from `first` up.

    At a time from 0 to 1 no power of it is above 1. So that part is at most the sum of |x_j| |y_l|
    over all j + l >= first. `after[l]` is the sum of |y| from l on.
    """
    after = [0] * (max(first + 1 - len(other), 0) + 1)
    for y in reversed(other):
        after.append(after[-1] + abs(y))
    after.reverse()
    # x_j meets the y from first - j on, and all of them once j is past `first`.
    meets = after[first::-1] + after[:1] * (len(one) - first - 1)
    return _Most(sum(map(_times, map(abs, one), meets)), -2 * bits)


def _inverse_power(square, odd, bits):
    """Coefficients close to those of S^(-odd/2), where S is the polynomial `square`.

    w = S^(-odd/2) obeys 2 S w' = -odd S' w, which gives each coefficient from those before.
    `_power_gap` bounds how far off they are.
    """
    first = square[0]
    if first <= 0:
        raise _Lost("two bodies are too close to tell apart")
    found = [_root((1 << (odd + 2) * bits) // first**odd)]
    for k in range(1, len(square)):
        weighted = map(_times, range(odd * k, 0, 2 - odd), found)
        found.append(-sum(map(_times, square[k:0:-1], weighted)) // (2 * k * first))
    return found


def _power_gap(square, found, odd, bits, least, most):
    """Bound how far `found` is from S^(-odd/2), at any time from 0 to 1.

    `least` and `most` are whole numbers of 2^-64 around S, with `least` above 0.

    **Why it holds.** Call the two polynomials S and W, and let Q = W S^(odd/2). Then
    Q' = S^(odd/2 - 1) R / 2, with R = 2 S W' + odd S' W. The bound is on |Q - 1| S^(-odd/2).

    1. W starts less than one unit below S^(-odd/2). So Q starts within S(0)^(odd/2) units of 1.
    2. If W were worked out without rounding, the orders of R below the last would be 0. W_k is off
       by less than one unit, which leaves at most 2 k S_0 units t^(k-1) in R. Over the step that
       adds up to 2 S_0 units, for each k.
    3. The orders that were never set to 0 are S_l W_j (2 j + odd l) t^(j+l-1) for j + l past the
       last. Over the step each adds up to at most odd |S_l| |W_j|.
    """
    floors = _Most(2 * (len(square) - 1) * square[0], -2 * bits)
    missing = floors + _dropped(square, found, len(square), bits) * odd
    start = _Most(square[0], -bits).root_of_power(odd).scaled(-bits)
    change = _Most(most, -_ROOM).root_of_power(odd - 2) * missing.scaled(-1)
    return _ratio(1 << _ROOM, least).root_of_power(odd) * (start + change)


def _range(series, bits):
    """Whole numbers of 2^-64 below and above a polynomial, at every time from 0 to 1.

    It is worked out at 9 times, 1/8 apart. Between two of them it is off the straight line by at
    most (1/8)^2 / 8 of its greatest second derivative, which is at most the sum of k (k-1) |c_k|.
    Cutting a coefficient loses less than one unit, and so does each product with i / 8. With n
    orders that adds up to less than n^3 units, so it is worked out with 3 log2(n) bits more.

    The units must suit the size of the polynomial, which is near 1 here. The prototype cut every
    square of a distance to 2^-60 of the unit of the whole start. For bodies at 2^-26 that left 8
    bits, so no step was ever short enough.
    """
    more = 3 * len(series).bit_length()
    short = [_cut(x, bits - _ROOM - more) for x in series]
    values = []
    for i in range(9):
        y = 0
        for x in reversed(short):
            y = (y * i >> 3) + x
        values.append(y)
    bend = _up(sum(k * (k - 1) * (abs(x) + 1) for k, x in enumerate(short)), 512)
    low, high = min(values) - bend, max(values) + bend + 2 * len(short)
    return low >> more, -(-high >> more)


def _grown(place, pace, stiff):
    """Bound an error within the step, from its size at the start and all that is added on the way.

    `place` counts the error of places at the start, and the total that is added to its rate over
    the step. `pace` does the same for h times the velocities. `stiff` is h^2 times the most that a
    unit of error changes the pull, and at most 12. It gives a bound on each, at any time up to 1.

    **Why it holds.** Let U and V be those sizes as time goes, and x^2 = stiff. Then U is at most
    place + (sum of V over time), and V at most pace + x^2 (sum of U over time). So they stay below
    the pair of functions for which both are equal:

        U <= place cosh(x) + pace sinh(x) / x,    V <= place x sinh(x) + pace cosh(x).

    sinh(x) is at most x cosh(x). So with c = cosh(x), U <= c (place + pace) and
    V <= c (x^2 place + pace). Last, c is at most 1 + x^2 / 2 + x^4 / 12 for x^2 up to 15: its later
    terms each fall by a factor of at least 30 / x^2 from x^4 / 24.
    """
    stretch = _ONE + stiff.scaled(-1) + stiff * stiff * _ratio(1, 12)
    return stretch * (place + pace), stretch * (stiff * place + pace)


# --- Choosing a step. Nothing here needs a proof, as each step is checked whatever it is. ---


def _log(x):
    """256 times the logarithm of a whole number to the base 2, to within 24."""
    n = x.bit_length()
    return 256 * (n - 2) + _cut(x, n - 9) if n else -(1 << 40)


def _rate(arrows, last):
    """256 times how many bits the coefficients gain with each order. It is below 0 if they fall."""
    worst = -(1 << 40)
    for arrow in arrows:
        sizes = [max(abs(x[k]) for x in arrow) for k in range(last + 1)]
        k = last
        while k > 3 and sizes[k].bit_length() < 24:  # Smaller ones are mostly rounding.
            k -= 1
        first = _log(sizes[0])
        worst = max(worst, *((_log(sizes[j]) - first) // j for j in range(max(k - 3, 2), k + 1)))
    return worst


def _as_step(log):
    """A step close to 2^(log / 256), as whole numbers `top` and `down` for top / 2^down."""
    whole, part = divmod(log, 256)
    top, down = 256 + part, 8 - whole
    return (top, down) if down >= 0 else (top << -down, 0)


def _short(x):
    """A number with few digits close to this one, which is above zero."""
    shift = x.numerator.bit_length() - x.denominator.bit_length() - 12
    whole = x / 2**shift if shift >= 0 else x * 2**-shift
    whole = whole.numerator // whole.denominator
    return exact(whole) * 2**shift if shift >= 0 else exact(whole) / 2**-shift


# --- Following the bodies. ---


class _Pair:
    """What is known of the arrow a between two bodies over one step.

    It is measured in a length of its own, 2^closer times shorter than that of the start, so that
    |a| is from 1/2 to 1 at first. A whole number then counts 2^-bits of that length, and it is the
    same whole number as before.
    """

    def __init__(self, arrow, bits, closer):
        self.arrow, self.bits, self.closer = arrow, bits, closer
        self.square, self.cube = [], []  # close to |a|^2 and 1 / |a|^3

    def next_pull(self, k, lift):
        """Coefficient k of the pull a / |a|^3 in each direction, times 2^lift.

        It needs coefficients up to k of the arrow, and puts those of `square` and `cube` in place.
        Each is the true sum over products of coefficients, rounded down once.
        """
        bits, half, square, cube = self.bits, (k + 1) // 2, self.square, self.cube
        total = 0
        for x in self.arrow:
            total += 2 * sum(map(_times, x[:half], x[k : k - half : -1]))
            if not k & 1:
                total += x[half] * x[half]
        square.append(total >> bits)
        if k == 0:
            first = square[0]
            cube.append(_root((1 << 5 * bits) // (first * first * first)))
        else:
            weighted = map(_times, range(3 * k, 0, -1), cube)  # as in `_inverse_power`
            total = -sum(map(_times, square[k:0:-1], weighted))
            cube.append(total // (2 * k * square[0]))
        back = cube[::-1]
        return [(sum(map(_times, x, back)) >> bits) << lift for x in self.arrow]


def _three(two):
    """The arrows of all three pairs, from those of the first body to each of the others."""
    return [*two, [b - a for a, b in zip(*two, strict=True)]]


class _Run:
    """Three bodies, followed by steps, with an ellipsoid that holds how far the true ones can be.

    `places` and `speeds` are two arrows, from the first body to each of the others, as whole
    numbers of 2^-bits. They are exact numbers: those of a made-up motion that jumps a tiny bit at
    each step.

    The error e of the true motion has these parts: the arrow from the first body to the second, the
    one from the centre of those two to the third, and then h times the velocities of both. Each is
    multiplied by `scales`. The symmetric matrix `errors`, in units of 2^-fine, holds e in this
    sense: (c.e)^2 <= c.errors c for every row of numbers c.
    """

    def __init__(self, bodies, strength, bits, like=None, thin=None, orders=None):
        """Take in an exact start. `like` is another run, to measure length and time as it does.

        `thin` is how many bits the linear part keeps, and `orders` how many coefficients to work
        out. Without them both are chosen here. They change what it costs and not what is true.
        """
        self.bits, self.orders = bits, orders
        # These grow with the bits too. Otherwise more bits would not help in the end.
        self.thin, self.guard = thin or max(64, 2 * bits // 5), bits // 4
        # Orders to work out past the last one that counts, and those of the linear part (`_tune`).
        self.later, self.few = 6, self.thin // 4 + 4
        if like is None:
            pairs = ((bodies[i].place, bodies[j].place) for i, j in _PAIRS)
            spread = (abs(b - a) for x, y in pairs for a, b in zip(x, y, strict=True))
            self.length = max(spread, key=lambda x: x.value)
            if not self.length.value > 0:
                raise ChemError("all the bodies are in one place")
            beat = sqrt(self.length**3 / (strength * sum(b.mass for b in bodies)))
            self.time = Quantity(_short(beat.value), beat.dimension)
        else:
            self.length, self.time = like.length, like.time
        self.bodies, self.directions = bodies, len(bodies[0].place)
        self.pulls = [(strength * b.mass * self.time**2 / self.length**3).value for b in bodies]
        first, others = bodies[0], bodies[1:]
        self.places = [self._whole(first.place, b.place, self.length) for b in others]
        pace = self.length / self.time
        self.speeds = [self._whole(first.velocity, b.velocity, pace) for b in others]
        self._weigh()
        self.steps, self.passed, self.next, self.h = 0, exact(0), None, (1, 0)
        self.fine = 2 * bits + _ROOM
        self.errors = [[0] * (4 * self.directions) for _ in range(4 * self.directions)]
        # Rounding the start down is off by less than one unit in each direction.
        self._widen(self.unit.scaled(-bits), self.unit.scaled(-bits))

    def _whole(self, start, end, size):
        """The arrow from one to the other in whole numbers of 2^-bits sizes, rounded down."""
        parts = [((b - a) / size).value for a, b in zip(start, end, strict=True)]
        return [(x.numerator << self.bits) // x.denominator for x in parts]

    def _weigh(self):
        """Work out, once, what depends on the masses alone."""
        one, two, three = self.pulls
        pair, every = one + two, one + two + three
        # The masses as whole numbers over a common one.
        self.common = one.denominator * two.denominator * three.denominator
        self.masses = [(x * self.common).numerator for x in self.pulls]
        # |u|^2 is the sum of `reduced` times the squares of the two arrows of the error. So with
        # `scales` near the roots of those, the plain length of e is close to its mass norm. It is
        # not above it, as they are rounded down, and `loose` times it is not below.
        reduced = one * two / pair, three * pair / every
        self.scales = []
        for x in reduced:
            shift = _ROOM + max(x.denominator.bit_length() - x.numerator.bit_length(), 0)
            self.scales.append(
                exact(_root((x.numerator << 2 * shift) // x.denominator)) / (1 << shift)
            )
        first, second = self.scales
        self.loose = max(
            _share(x / (g * g)) for x, g in zip(reduced, self.scales, strict=True)
        ).root()
        self.part = part = two / pair  # How far along its arrow the centre of the first two is.
        # The arrow of each pair, from the two scaled ones of e.
        self.shares = (
            (1 / first, exact(0)),
            (part / first, 1 / second),
            ((part - 1) / first, 1 / second),
        )
        # The same two, speeding up by the pull a / |a|^3 of each pair.
        drive = (
            (-first * pair, exact(0)),
            (-first * three, -second * one * every / pair),
            (first * three, -second * two * every / pair),
        )
        # The pull changes by -(3 a a^T / |a|^5 - 1 / |a|^3) for each unit of the arrow.
        self.tugs = [
            [[-x * y for y in share] for x in push]
            for push, share in zip(drive, self.shares, strict=True)
        ]
        # The mass norm, if both arrows from the first body are off by up to 1 in each direction.
        self.unit = _share(
            self.directions * (one * two + one * three + 4 * two * three) / every
        ).root()
        sums = [(self.pulls[i] + self.pulls[j], self.pulls[i] * self.pulls[j]) for i, j in _PAIRS]
        self.both = [_share(a) for a, _ in sums]  # m1 + m2
        self.light = [_share(a / b) for a, b in sums]  # (m1 + m2) / (m1 m2)
        self.force = [_share(a * b).root() for a, b in sums]  # sqrt(m1 m2 (m1 + m2))

    def _widen(self, place, pace):
        """Make room for an error in places and one in h * velocity, each with a bound on its size.

        For numbers a and b, (a + b)^2 <= 2 a^2 + 2 b^2. So if c = (c1, c2) meets an error with
        these two parts, (c.error)^2 <= 2 place^2 |c1|^2 + 2 pace^2 |c2|^2, which is what is added
        to the diagonal. Who calls this has made `errors` larger, as in `_push`, or it is 0.
        """
        half = len(self.errors) // 2
        for i in range(2 * half):
            size = place if i < half else pace
            self.errors[i][i] += (size * size * 2).units(self.fine)

    def _sizes(self):
        """Bounds on the mass norm of the error of places, and of h * velocities.

        |e|^2 is the sum of e_i^2, and each is at most the number on the diagonal.
        """
        half, diagonal = len(self.errors) // 2, [row[i] for i, row in enumerate(self.errors)]
        return [
            _Most(sum(x), -self.fine).root() * self.loose
            for x in (diagonal[:half], diagonal[half:])
        ]

    def step(self, h=None):
        """Move on by one step: the one given, as `top` and `down` for top / 2^down, or a good one.

        It ends. Each try takes a shorter step, and after enough of them it asks for more bits. So
        does a run of very many steps, as one with too few bits could go on with ever shorter ones.
        More bits allow more of both. So neither limit stands in the way of reaching a given time.
        """
        if h is not None:
            self._one(h)
            return
        if self.steps >= self.guard << 16:
            raise _Lost("so many steps need more bits")
        log = self._guess() if self.next is None else self.next
        for _ in range(40 + self.bits // 16):
            try:
                rate = self._one(_as_step(log))
            except _Long:
                log -= 160
                continue
            # Aim at 2.3 bits an order. Fewer make longer steps, and cost more digits.
            self.next = log + max(min(-600 - rate, 256), -256)
            return
        raise _Lost("no step is short enough with these bits")

    def _guess(self):
        """A first step: a part of the time in which two bodies could meet."""
        logs = []
        every = sum(self.pulls)
        pull = _log(every.numerator) - _log(every.denominator) + 256
        for arrow, speed in zip(*map(_three, (self.places, self.speeds)), strict=True):
            if max(map(abs, arrow)).bit_length() < 16:  # As `_expand` says, but before a tiny step.
                raise _Lost("two bodies are too close to tell apart")
            far, fast = (_log(sum(x * x for x in y)) // 2 - 256 * self.bits for y in (arrow, speed))
            logs.append(far - max(fast, (pull - far) // 2))
        return min(logs) - 512

    def _one(self, h):
        """Take a step of length h, and bound all that it adds to the error."""
        place, pace = self._rescale(h)
        self._shorten(place + pace)
        bits, length = self.bits, _Most(h[0], -h[1])
        pairs, speeds = self._expand(h)
        count = len(pairs[0].square)
        stiff, bend, pull_gap = self._bound_pulls(pairs, length * length)
        # Coefficients 1 to count + 1 of the places are rounded, and 1 to count of the velocities.
        # Each is off by less than a unit, and so is its term in the rate, summed over
        # the step. `_shorten` adds one more unit at the start.
        unit = self.unit.scaled(-bits)
        # By how many bits the gap is above the rounding. `_expand` stops after some small orders.
        # Larger ones may follow, and the gap counts them. If it is this large, work out more.
        pulls = pull_gap.bits() - unit.bits() - count.bit_length()
        if self.orders is None and pulls > self.guard // 2:
            self.later = max(self.later, 7 * bits // 24)
            raise _Long
        in_place, in_pace = unit * (count + 2), unit * length * (count + 1) + pull_gap
        # While no distance is off by 1/256 of its own, the bounds hold, and they say that it is off
        # by less. It starts below that and cannot jump, so it stays there.
        reach, _ = _grown(place + in_place, pace + in_pace, stiff)
        for pair, light in zip(pairs, self.light, strict=True):
            # |error of the arrow|^2 <= light * reach^2, over |a|^2, against 1 / 256^2.
            share = reach * reach * light * pair.inverse
            if not share.scaled(2 * pair.closer + 16) < _ONE:
                raise _Lost("the bounds grew too wide")
        start = (place * place + pace * pace).root()
        matrix, linear_place, linear_pace = self._solve(*self._tides(pairs, h))
        if not linear_place + linear_pace < _ONE:  # The linear part is off by as much as the error.
            raise _Long
        in_place += linear_place * start
        in_pace += linear_pace * start + bend * reach * reach
        self._tune(pulls, (linear_place + linear_pace).bits())
        self._push(matrix, *_grown(in_place, in_pace, stiff))
        self.places = [[sum(x) for x in pair.arrow] for pair in pairs[:2]]
        self.speeds = [[sum(x) for x in speed] for speed in speeds]
        self.passed += exact(h[0]) / (1 << h[1])
        self.steps += 1
        return _rate([pair.arrow for pair in pairs], count + 1)

    def _tune(self, pulls, linear):
        """Choose how many orders the next step works out, from what this one left out.

        `pulls` says by how many bits the defect is above the rounding of all orders, and `linear`
        how large the gap of the linear part is. A product of two long polynomials can still count
        at orders where the polynomials themselves do not. This is a matter of time only.
        """
        self.later = max(self.later + (2 if pulls > 14 else -1), 0)
        self.few = max(self.few + (2 if linear > -self.thin // 2 else -1), 8)

    def _rescale(self, h):
        """Measure velocities by a new h, and give the sizes of the errors.

        Each number is rounded down by less than one unit. A symmetric matrix with n rows and parts
        of at most 1 changes c.(matrix c) by at most n |c|^2. So n units on the diagonal cover it.
        """
        (top, down), (old, old_down) = h, self.h
        up, low = _cut(top, min(down - old_down, 0)), old << max(down - old_down, 0)
        errors, n = self.errors, len(self.errors)
        for i in range(n // 2, n):
            for j in range(i + 1):
                if j < n // 2:
                    errors[i][j] = errors[j][i] = errors[i][j] * up // low
                else:
                    errors[i][j] = errors[j][i] = errors[i][j] * up * up // (low * low)
        for i in range(n):
            errors[i][i] += n
        self.h = h
        return self._sizes()

    def _shorten(self, size):
        """Drop the digits that the error has made worthless, as they only cost time.

        How many is a matter of time only. What is dropped is less than one unit, and `_one` adds
        it to the error. If a step is tried twice, both cuts together are one cut.
        """
        less = self.bits - (self.guard + 8 + self.unit.bits() - size.bits())
        if less >= 8:
            self.bits -= less
            self.places = [[x >> less for x in arrow] for arrow in self.places]
            self.speeds = [[x >> less for x in arrow] for arrow in self.speeds]

    def _expand(self, h):
        """Taylor polynomials of the three arrows, their pulls, and the two velocities.

        This has the rules of the motion, but no bounds. It stops when the places get down to the
        rounding. The velocities may never: for close bodies, the rounding of a pull is many units
        of a velocity. It is small only times h.
        """
        bits, (step, down), (m0, m1, m2) = self.bits, h, self.masses
        speeds = [[[x] for x in speed] for speed in self.speeds]
        moves = [[v * step >> down for v in speed] for speed in self.speeds]
        pairs = []
        for arrow, move in zip(_three(self.places), _three(moves), strict=True):
            own = _root(sum(x * x for x in arrow)).bit_length()
            if own < 16:
                raise _Lost("two bodies are too close to tell apart")
            pairs.append(_Pair([list(x) for x in zip(arrow, move, strict=True)], own, bits - own))
        # A pull grows by 2^(2 closer), and its unit by 2^closer. All three are put on one scale.
        base = 3 * min(pair.closer for pair in pairs)
        top, bottom = step << max(base - down, 0), self.common << max(down - base, 0)
        most, quiet = self.orders or 2 * bits // 3 + 12, 0
        for k in range(most):
            pulls = [pair.next_pull(k, 3 * pair.closer - base) for pair in pairs]
            loud = 0
            for d, (one, two, last) in enumerate(zip(*pulls, strict=True)):
                # The first body is pulled by both others, and an arrow from it feels that too.
                changes = (
                    m2 * (last - two) - (m0 + m1) * one,
                    -(m0 + m2) * two - m1 * (last + one),
                )
                found = []
                for change, speed, pair in zip(changes, speeds, pairs[:2], strict=True):
                    v = _nearest(change * top, bottom * (k + 1))
                    x = _nearest(v * step, (k + 2) << down)
                    speed[d].append(v)
                    pair.arrow[d].append(x)
                    found.append(x)
                    loud |= abs(x)
                pairs[2].arrow[d].append(found[1] - found[0])
            quiet = 0 if loud >= 4 else quiet + 1
            if self.orders is None and quiet == 2 + self.later:
                break  # One order could be 0 because of a symmetry, but not two.
        else:
            if self.orders is None:
                raise _Long
        return pairs, speeds

    def _bound_pulls(self, pairs, squared):
        """Bound how the true pulls differ from the polynomials, and how fast they change.

        `squared` is h^2. The polynomials are S for |a|^2, W for 1 / |a|^3, and their product with a
        for the pull. All three leave out the orders from `count` on. Each pair gets `least`, below
        |a|^2 at all times in the step, and `inverse`, `longest`, `square_gap`, and `cube_gap`.

        1. S is off by a unit for each order, and by the products left out.
        2. W is off from S^(-3/2) as `_power_gap` says. S^(-3/2) is off from 1 / |a|^3 by at most
           (3/2) / least^(5/2) times the error of S.
        3. The pull is off by a unit for each order, the products left out, and |a| times the error
           of W.
        4. A pull that is off by g gives an error of sqrt(m1 m2 (m1 + m2)) g in the mass norm. This
           gives `pull_gap`.
        5. The pull of a pair changes by at most 2 / r^3 for each unit of the arrow. So for a body i
           it changes by at most the sum over the others of 2 m_j (|u_i| + |u_j|) / r^3. Put
           w = sqrt(m) |u|. Then this is a symmetric matrix, with 2 m_j / r^3 summed over j on the
           diagonal, and 2 sqrt(m_i m_j) / r^3 elsewhere. Its size is at most its largest sum along
           a row i, with each part times sqrt(m_i / m_j). That is the sum of 2 (m_i + m_j) / r^3
           over two pairs that share body i. This gives `stiff`.
        6. The second derivative of a / |a|^3 is at most 6 / r^4 in size. So what the linear part
           leaves out is at most 3 |u|^2 / r^4 for a pair, with |u|^2 up to `light` times the square
           of the mass norm. This gives `bend`.

        In 5 and 6, r is anywhere between the true distance and the one here, so it is at least
        255/256 of the latter (see `_one`).
        """
        stiffs, bend, pull_gap = [], _NONE, _NONE
        for pair, both, light, force in zip(pairs, self.both, self.light, self.force, strict=True):
            bits, count = pair.bits, len(pair.square)
            floors = _Most(count, -bits)
            low, high = _range(pair.square, bits)
            pair.square_gap = floors
            for x in pair.arrow:
                pair.square_gap += _dropped(x, x, count, bits)
            pair.least = low - pair.square_gap.units(_ROOM)
            if pair.least <= 0:
                raise _Long
            pair.inverse = inverse = _ratio(1 << _ROOM, pair.least)
            pair.cube_gap = _power_gap(pair.square, pair.cube, 3, bits, low, high)
            pair.cube_gap += inverse.root_of_power(5) * pair.square_gap * _Most(3, -1)
            pair.longest = (_Most(high, -_ROOM) + pair.square_gap).root()
            left = _NONE
            for x in pair.arrow:
                gap = floors + _dropped(x, pair.cube, count, bits)
                left += gap * gap
            gap = left.root() + pair.longest * pair.cube_gap
            pull_gap += squared * force * gap.scaled(2 * pair.closer)
            nearer = _NEARER * _NEARER * _NEARER
            cubed = inverse.root_of_power(3) * nearer  # 1 / r^3, and then 1 / r^4
            stiffs.append(squared * both * cubed.scaled(3 * pair.closer + 1))
            fourth = inverse * inverse * nearer * _NEARER
            bend += squared * force * light * 3 * fourth.scaled(4 * pair.closer)
        one, two, three = stiffs
        stiff = max(one + two, one + three, two + three)
        if not stiff < _Most(12):
            raise _Long
        return stiff, bend, pull_gap

    def _tides(self, pairs, h):
        """How the pulls change with the places, as a matrix of polynomials, and a bound on its gap.

        A small error e obeys (places)'' = h^2 A (places), with A the change of the pulls along the
        polynomials of the motion. Here A is worked out from T = 3 a a^T / |a|^5 - 1 / |a|^3 of each
        pair, in `thin` bits and fewer orders. `_solve` then finds how e moves.

        The gap is how far h^2 A can be from the matrix, in size, at any time in the step. It is the
        sum of these:

        1. Each a, S, and W is cut to `thin` bits and `count` orders. What is lost is a unit an
           order, and the sum of the later coefficients. The errors of S and W from before add up.
        2. |a|^-5 comes from the cut S by `_inverse_power`. Its error has the bound of `_power_gap`,
           and (5/2) / least^(7/2) times the error of S.
        3. Let x, y be close to X, Y. Then x y - X Y is at most |x - X| |y| + |X| |y - Y|. This is
           used for a |a|^-5, and then for a a^T |a|^-5. Both also lose a unit an order, and the
           products left out. A matrix is at most the root of the sum of its squares. Of a a^T
           only one half is worked out, and the other is its mirror image. That changes nothing in
           what is the same both ways. The rounding of a |a|^-5 is not, and a mirror image can make
           its squares add up to twice as much. So it counts 2 times before its root is taken.
        4. T goes into A times a 2 by 2 matrix c, from `tugs` and h^2. So an error t of T counts as
           |c| t. Each part of c is off by less than a unit, which counts as 2 units times the size
           of T, and that is 2 / |a|^3.
        5. The matrix is cut once more, which costs a unit an order for each of its n by n parts.
        """
        thin, step, down = self.thin, *h
        directions = range(self.directions)
        n = 2 * self.directions
        count = min(len(pairs[0].square), self.few)  # `_solve` adds what is left out to the bound.
        unit = _Most(1, -thin)
        floors = unit * count
        matrix = [[[0] * count for _ in range(n)] for _ in range(n)]
        gap = floors * n
        for pair, tug in zip(pairs, self.tugs, strict=True):

            def cut(series, bits=pair.bits):
                short = [_cut(x, bits - thin) for x in series[:count]]
                return short, _Most(sum(map(abs, series[count:])), -bits) + floors

            arrow, arrow_gap = [], _NONE
            for x in pair.arrow:
                short, lost = cut(x)
                arrow.append(short)
                arrow_gap += lost * lost
            arrow_gap = arrow_gap.root()
            (square, square_gap), (cube, cube_gap) = cut(pair.square), cut(pair.cube)
            square_gap += pair.square_gap
            cube_gap += pair.cube_gap
            least = pair.least - square_gap.units(_ROOM)
            if least <= 0:
                raise _Lost("two bodies are too close for the linear part")
            inverse, longest = _ratio(1 << _ROOM, least), pair.longest
            most = (longest * longest + square_gap).units(_ROOM)
            fifth = _inverse_power(square, 5, thin)
            fifth_gap = _power_gap(square, fifth, 5, thin, least, most)
            fifth_gap += inverse.root_of_power(7) * square_gap * _Most(5, -1)
            fifth_most = inverse.root_of_power(5)

            over, lost = [], _NONE  # a / |a|^5
            back = fifth[::-1]
            for x in arrow:
                over.append([sum(map(_times, x, back[-1 - k :])) >> thin for k in range(count)])
                one = floors + _dropped(x, fifth, count, thin)
                lost += one * one
            over_gap = (
                (lost * _Most(2, 0)).root()
                + arrow_gap * (fifth_most + fifth_gap)
                + longest * fifth_gap
            )

            tides, lost = {}, _NONE  # 3 a a^T / |a|^5 - 1 / |a|^3
            for j in directions:
                back = over[j][::-1]
                for i in range(j + 1):
                    x = arrow[i]
                    tide = [3 * (sum(map(_times, x, back[-1 - k :])) >> thin) for k in range(count)]
                    if i == j:
                        tide = [a - b for a, b in zip(tide, cube, strict=True)]
                    tides[i, j] = tides[j, i] = tide
                    one = floors + _dropped(x, over[j], count, thin)
                    lost += one * one * 2
            tide_gap = lost.root() + arrow_gap * (longest * fifth_most + over_gap)
            tide_gap = (tide_gap + longest * over_gap) * 3 + cube_gap

            size, power = _NONE, thin + 3 * pair.closer - 2 * down
            for a in (0, 1):
                for b in (0, 1):
                    exactly = tug[a][b]
                    if not exactly:
                        continue
                    top = exactly.numerator * step * step
                    c = _cut(top, min(-power, 0)) // (exactly.denominator << max(-power, 0))
                    part = _Most(abs(c) + 1, -thin)
                    size += part * part
                    for i in directions:
                        row = matrix[a * self.directions + i]
                        for j in directions:
                            at = b * self.directions + j
                            row[at] = [x + c * t for x, t in zip(row[at], tides[i, j], strict=True)]
            gap += size.root() * tide_gap + unit * 4 * inverse.root_of_power(3)
        return [[[x >> thin for x in part] for part in row] for row in matrix], gap

    def _solve(self, matrix, gap):
        """Solve Y' = Z, Z' = matrix Y from Y = (1, 0), Z = (0, 1), all as polynomials.

        It gives Y and Z at the end of the step, which is how an error moves, as whole numbers of
        2^-thin. It also bounds how far these polynomials are from solving the equations: first what
        is added to the rate of the places over the step for each unit of error, then the same for
        the velocities.

        1. Each coefficient is rounded down once, by less than a unit. Its term in a rate, summed
           over the step, is off by as much, and there are fewer than `count` of them. A matrix of n
           rows and 2 n columns with parts of at most 1 is at most `each` in size, the root of
           2 n^2.
        2. The products left out have the orders from count - 1 on. Summed over the step, such an
           order gives at most 1 / count of its coefficient.
        3. The true matrix is off from this one by up to `gap`, which counts times the size of Y.

        All the columns of a row of Y go into one long whole number, `wide` bits for each, as one
        long product is quicker than many short ones. This is the same sum as long as each part
        stays below half of its room. The last test checks this, with a bound on every part. If one
        was too large, then the first such one had right numbers before it, so the test sees it.
        """
        thin, n, count = self.thin, len(matrix), len(matrix[0][0])
        one, columns, wide = 1 << thin, range(2 * n), 2 * thin + 32
        half, mask = 1 << (wide - 1), (1 << wide) - 1
        shifts = [wide * c for c in columns]
        middle = sum(half << s for s in shifts)
        packed = [[one << shifts[i], one << shifts[n + i]] for i in range(n)]
        places = [[one * (c in (i, n + i)) for c in columns] for i in range(n)]
        paces = [[one * (c == n + i) for c in columns] for i in range(n)]
        tops = []
        for k in range(count - 1):
            backs, top = [y[k::-1] for y in packed], 0
            for row, y, place, pace in zip(matrix, packed, places, paces, strict=True):
                total = middle
                for part, back in zip(row, backs, strict=True):
                    total += sum(map(_times, part, back))
                found = [((total >> s & mask) - half) // ((k + 1) << thin) for s in shifts]
                pace[:] = map(int.__add__, pace, found)
                found = [x // (k + 2) for x in found]
                place[:] = map(int.__add__, place, found)
                y.append(sum(x << s for x, s in zip(found, shifts, strict=True)))
                top = max(top, max(found), -min(found))
            tops.append(top)
        sizes = [max(abs(part[k]) for row in matrix for part in row) for k in range(count)]
        if not n * sum(sizes) * max(one, *tops) < half:
            raise _Long
        each = _root(2 * n * n) + 1
        tops = [one, one, *(each * x for x in tops)]  # (1, 0) and (0, 1) have a size of 1.
        left = _dropped([n * x for x in sizes], tops, count - 1, thin) * _ratio(1, count)
        floors = _Most(each * count, -thin)
        return places + paces, floors, floors + left + gap * _Most(sum(tops), -thin)

    def _push(self, matrix, place, pace):
        """Move the ellipsoid by `matrix`, and make room for `place` and `pace`, all that is new.

        **Why it holds.** Call the matrix M, the ellipsoid P, the old error e, and the new one
        M e + z. For any row of numbers c, (c.M e)^2 <= c.(M P M^T) c, because c.M is a row of
        numbers too. For any t > 0 and numbers a, b, (a + b)^2 <= (1 + t) a^2 + (1 + 1/t) b^2, as
        the difference is (t a - b)^2 / t. So the new ellipsoid (1 + t) M P M^T + (1 + 1/t) Z
        holds it, if Z holds z. Here t = 2^-13, and `_widen` adds the second part.

        P is cut to a few more bits than M has. Each cut, here and at the end, takes less than one
        unit from each part, which n units on the diagonal cover, as in `_rescale`.
        """
        thin, n = self.thin, len(self.errors)
        less = max(row[i] for i, row in enumerate(self.errors)).bit_length() - 2 * thin - 16
        errors = [[_cut(x, less) for x in row] for row in self.errors]
        self.fine -= less
        for i in range(n):
            errors[i][i] += n
        half = [[sum(map(_times, row, x)) for x in errors] for row in matrix]
        for i in range(n):
            for j in range(i + 1):
                x = sum(map(_times, half[i], matrix[j])) >> 2 * thin
                errors[i][j] = errors[j][i] = x + (x >> _SHARE)
            errors[i][i] += 2 * n + 2
        self.errors = errors
        more = _Most((1 << _SHARE) + 1).root()
        self._widen(place * more, pace * more)

    def now(self):
        """The three bodies as they are now, with bounds that surely hold the true ones.

        Call it inside `with digits(...)`, or 48 digits are kept. The common centre moves in a
        straight line, which is known exactly. The place of a body from there is a sum c.(arrows)
        with known numbers c, so (c.e)^2 <= c.errors c bounds its error.
        """
        every, wide = sum(self.pulls), self.directions
        shares = [-x / every for x in self.pulls[1:]]
        pace, bodies = self.length / self.time, []
        for k, one in enumerate(self.bodies):
            # The place is first * (arrow to body 1) + second * (arrow to body 2).
            first, second = shares[0] + (k == 1), shares[1] + (k == 2)
            a, b = (first + second * self.part) / self.scales[0], second / self.scales[1]
            parts = []
            for at, arrows, size, unit in (
                (0, self.places, self.length, _ONE),
                (2 * wide, self.speeds, pace, _ratio(1, self.h[0]).scaled(self.h[1])),
            ):
                numbers = []
                for d in range(wide):
                    i, j, errors = at + d, at + wide + d, self.errors
                    square = a * a * errors[i][i] + 2 * a * b * errors[i][j] + b * b * errors[j][j]
                    gap = _share(square).scaled(-self.fine).root() * unit
                    gap = exact(gap.whole) * exact(2) ** gap.power
                    middle = (first * arrows[0][d] + second * arrows[1][d]) / (1 << self.bits)
                    middle += self._centre(at > 0)[d]
                    numbers.append(
                        Quantity.bounded(middle * size.value, size.dimension, gap * size.value)
                    )
                parts.append(tuple(numbers))
            bodies.append(thing("body", mass=one.mass, place=parts[0], velocity=parts[1]))
        return bodies

    def _centre(self, moving):
        """The place of the common centre, or its velocity, in the units used here."""
        every, pace = sum(b.mass for b in self.bodies), self.length / self.time

        def middle(name, unit):
            rows = [[b.mass * x / every / unit for x in getattr(b, name)] for b in self.bodies]
            return [sum(x).value for x in zip(*rows, strict=True)]

        speed = middle("velocity", pace)
        if moving:
            return speed
        start = middle("place", self.length)
        return [x + v * self.passed for x, v in zip(start, speed, strict=True)]

    def clock(self):
        """How much time has passed."""
        return self.passed * self.time

    def loner(self):
        """The body that is far from the other two, if the sizes suggest that one is."""
        sizes = {2 - k: sum(x * x for x in arrow) for k, arrow in enumerate(_three(self.places))}
        leaver = min(sizes, key=lambda i: sizes[i])
        others = [size for i, size in sizes.items() if i != leaver]
        return leaver if sizes[leaver] * 4 < min(others) else None


def follow(bodies, strength, steps, bits=160):
    """Give the bodies after each step, with their time, as bounds that hold the true motion.

    It raises `ChemError` when bodies come too close, or when the bounds are too wide to go on: they
    start at 2^-bits.
    """
    _check(bodies, strength, steps)
    run = _Run(bodies, strength, max(bits, _LEAST))
    for _ in range(steps):
        run.step()
        with _keep(bits):
            now = run.now()
        yield run.clock(), now


def _check(bodies, strength, steps):
    """Refuse what cannot be followed, as `three_body_fates` does."""
    if len(bodies) != 3:
        raise ChemError(f"this is about three bodies, not {len(bodies)}")
    if len({len(one.place) for one in bodies}) != 1:
        raise ChemError("every body needs the same number of directions")
    for one in bodies:
        # A body that came from a run has bounds on its place, and the middle of them is not exact.
        _fates.body(one.mass, one.place, one.velocity)
    if strength.error:
        raise ChemError(f"the strength of gravity must be exact here, and {strength} is not")
    if not strength > 0 * strength:
        raise ChemError(f"gravity must pull, so its strength is above zero, not {strength}")
    first = bodies[0]
    for one in bodies:
        alike = (x.dimension == first.place[0].dimension for x in one.place)
        paced = (v.dimension == first.velocity[0].dimension for v in one.velocity)
        fits = (strength * one.mass).dimension == (one.place[0] * one.velocity[0] ** 2).dimension
        if not (fits and all(alike) and all(paced)):
            raise ChemError(
                "gravity times a mass needs the unit of a place times a velocity squared"
            )
    if steps is not None and (not isinstance(steps, int) or steps < 1):
        raise ChemError(f"the number of steps is a whole number from 1 up, not {steps}")
    if any(bodies[i].place == bodies[j].place for i, j in _PAIRS):
        raise ChemError("two of the bodies start in the same place")


def _keep(bits):
    """Keep all the digits that a run with these bits knows, in a `with` block.

    `digits` would stop at 3000, as the series of some functions were argued up to that. Nothing
    here uses one of those. There are sums, products, quotients, and roots, and the bound on each of
    these holds for any number of digits.
    """
    return balls.Keeping(max(bits * 302 // 1000 + 10, 48) * 3322 // 1000 + 1)


def fate(bodies, strength, steps=2000, bits=160, most_bits=4096):
    """What becomes of three bodies, as far as `steps` steps can show it.

    The answer is that of `fate` in `three_body_fates`, which says what each part of it means. The
    tests of a fate are the same ones. Only the steps are others, and there are fewer of them. So
    `time` can differ, and `speed` with it, as they depend on when the test was made.

    It starts over with half as many bits again when the bounds grow too wide. `bits` is where it
    begins, and a good guess saves time but never changes what is true.

    **Why it ends.** Each try has at most `steps` steps, and each step at most 40 tries of its own.
    The bits grow until one gets through, or until `most_bits`, and then it is left undecided.

    **Why more bits help.** A step of length h is taken only if 2 h^2 (m1 + m2) / r^3 < 12 for every
    distance r in it. And each step is at least 2^-26 of the one before. So after n steps no
    distance has been below a bound that does not depend on the bits. What each step adds to the
    error falls towards 0 as the bits grow, as all that is cut is cut to a share of them. So some
    number of bits is enough for `steps` steps, however close the bodies come. It can be large.
    Both limits can be `None`. Then it goes on until it finds a fate, which may be never.
    """
    _check(bodies, strength, steps)
    still = 0 * _beat(bodies, strength)
    within = _fates.longest_reach(bodies, strength)
    if within is not None:
        why = "they mirror each other, and have too little energy to part"
        return _answer("stays together", why, still, within=within)
    bits, reason = max(bits, _LEAST), "the steps ran out"
    while True:
        with _keep(bits):
            total = _fates.energy(bodies, strength)
            if total.least > 0:
                why = "the energy is above zero, so they part unless they collide"
                return _answer("flies apart", why, still)
            try:
                run = _Run(bodies, strength, bits)
                while steps is None or run.steps < steps:
                    run.step()
                    if run.steps % 4 and run.steps != steps:
                        continue
                    leaver = run.loner()
                    if leaver is not None:
                        speed = _fates.least_speed(run.now(), strength, leaver, total)
                        if speed is not None:
                            why = "it cannot be pulled back unless the others collide"
                            return _answer(
                                "thrown out", why, run.clock(), run.steps, bits, leaver, speed
                            )
                return _answer("undecided", reason, run.clock(), run.steps, bits)
            except _Lost as problem:
                if most_bits is not None and bits * 3 // 2 > most_bits:
                    why = f"{problem}, and more than {most_bits} bits are needed"
                    return _answer("undecided", why, still, 0, bits)
        bits = bits * 3 // 2


def _beat(bodies, strength):
    """A time that has the right units."""
    apart = zip(bodies[0].place, bodies[1].place, strict=True)
    size = sqrt(sum((b - a) ** 2 for a, b in apart))
    return sqrt(size**3 / (strength * bodies[0].mass))


def _answer(verdict, reason, time, steps=0, bits=0, leaver=None, speed=None, within=None):
    return thing(
        "fate",
        verdict=verdict,
        reason=reason,
        time=time,
        steps=steps,
        bits=bits,
        leaver=leaver,
        speed=speed,
        within=within,
    )


# --- What was checked. ---

_m, _speed, _kg = quantity("1 m"), quantity("1 m/s"), quantity("1 kg")
_G = quantity("1 m^3 kg^-1 s^-2")  # Strong enough for small things to circle in seconds.


def _start(*rows):
    """Bodies in a plane, from rows of mass, place, and velocity."""
    return [
        body(
            exact(m) * _kg,
            [exact(x) * _m, exact(y) * _m],
            [exact(u) * _speed, exact(v) * _speed],
        )
        for m, x, y, u, v in rows
    ]


# A pair that circles, with a light third body that comes in from the side and is flung out again.
_visitor = ((1, "-1/2", 0, 0, "-7/10"), (1, "1/2", 0, 0, "7/10"), ("1/10", 3, 1, -1, 0))
_falling = ((1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 50, 0, 0, 0))
_passing = ((1, 0, 0, 0, 0), (1, 1, 0, 0, "1/1000"), (1, 50, 0, 0, 0))
_turning = ((1, -1, 0, 0, -1), (1, 0, 0, 0, 0), (1, 1, 0, 0, 1))


def _scaled(run, arrows):
    """Two arrows from the first body, in the parts that `errors` speaks of."""
    first, third = arrows
    centre = [b - run.part * a for a, b in zip(first, third, strict=True)]
    return [run.scales[0] * x for x in first] + [run.scales[1] * x for x in centre]


def _unscaled(run, parts):
    """The way back."""
    half = len(parts) // 2
    first = [exact(x) / run.scales[0] for x in parts[:half]]
    centre = [exact(x) / run.scales[1] for x in parts[half:]]
    return [first, [c + run.part * a for a, c in zip(first, centre, strict=True)]]


def _apart(run, true):
    """What the second run differs from the first by, in the parts that `errors` speaks of."""
    parts, h = [], exact(run.h[0]) / (1 << run.h[1])
    for mine, its, unit in ((run.places, true.places, 1), (run.speeds, true.speeds, h)):
        parts += _scaled(
            run,
            [
                [
                    unit * (exact(b) / (1 << true.bits) - exact(a) / (1 << run.bits))
                    for a, b in zip(*arrows, strict=True)
                ]
                for arrows in zip(mine, its, strict=True)
            ],
        )
    return parts


def _used(run, parts):
    """The size d.P^-1 d of an error d in the ellipsoid P of a run. Inside, it is at most 1.

    Each step of the elimination takes out one direction, and the matrix must be above 0 in all.
    """
    rows = [
        [exact(x) / exact(2) ** run.fine for x in row] + [d]
        for row, d in zip(run.errors, parts, strict=True)
    ]
    total = 0
    for i, row in enumerate(rows):
        if not row[i] > 0:
            raise ChemError("this is not an ellipsoid")
        total += row[-1] ** 2 / row[i]
        for other in rows[i + 1 :]:
            share = other[i] / row[i]
            other[i:] = [x - share * y for x, y in zip(other[i:], row[i:], strict=True)]
    return total


def _allow(run, true):
    """Stretch the ellipsoid to reach the known difference d at the start, and hardly beyond it.

    This is the rule of `_push` with d d^T for the first part. So d uses 1 / (1 + 2^-13) of it.
    """
    parts, n = _apart(run, true), len(run.errors)
    for i in range(n):
        for j in range(n):
            x = parts[i] * parts[j] * exact(2) ** run.fine
            x = x.numerator // x.denominator
            run.errors[i][j] = run.errors[i][j] * ((1 << _SHARE) + 1) + x + (x >> _SHARE)
        run.errors[i][i] += 2 * n


def _moved(rows, shift):
    """The same start, with the first body moved along x."""
    (m, x, *rest), *others = rows
    return _start((m, exact(x) + shift, *rest), *others)


def _sharp(run, bodies=None, strength=_G):
    """A run with half as many bits again, and orders for each, to stand for the true motion."""
    bits = run.bits * 3 // 2
    return _Run(bodies or run.bodies, strength, bits, like=run, orders=bits)


def _most_used(run, true, steps, h=None):
    """Follow both by the same steps, and give the largest share used of the first one's bounds."""
    found = []
    for _ in range(steps):
        run.step(h)
        true.step(run.h)
        if run.clock() != true.clock():
            raise ChemError("the two runs must have the same steps")
        found.append(_used(run, _apart(run, true)))
    return max(found)


def _value(series, time, bits):
    """A polynomial at a time, exactly."""
    result = exact(0)
    for x in reversed(series):
        result = result * time + x
    return result / (1 << bits)


def _number(most):
    """A bound as an exact number."""
    return most.whole * exact(2) ** most.power


_TIMES = [exact(i) / 16 for i in range(17)]


def _close(x, y, within):
    """Whether two numbers are surely no further apart than `within`."""
    return abs(x - y) <= within


@theorem
def what_a_product_drops_is_bounded():
    """With all coefficients above 0 the bound is the sum itself, at the end of the step."""
    one, two = [3, 1, 4, 1, 5, 9], [2, 7, 1, 8]
    for x, y in ((one, two), (two, one), (one, one)):
        for first in range(12):
            kept = [a * b for i, a in enumerate(x) for j, b in enumerate(y) if i + j >= first]
            if _number(_dropped(x, y, first, 3)) != exact(sum(kept)) / 64:
                return False
    return True


@theorem
def more_orders_do_not_blur_a_range():
    """A distance that stays the same is known as well with 4,000 orders as with 2.

    More digits need more orders. Cutting one coefficient of order k can add k (k-1) / 512 units, so
    the sum grows with the cube of their number. With 64 bits for any number of orders, a distance
    of 1 could have been 0 from about 2^25 orders on, and no step would have been short enough.
    """
    few, many = _range([1 << 200, 0], 200), _range([1 << 200] + [0] * 4000, 200)
    return all(abs(x - (1 << _ROOM)) <= 4 for x in (*few, *many))


@theorem
def a_range_holds_the_polynomial():
    """A dip between two of the nine times, and one with all its coefficients just above a cut."""
    unit = 1 << 64
    dip = [unit, -unit, 8 * unit]  # It is least at 1/16, where none of the nine is.
    cut = [(x << 16) - 1 for x in (unit, 5, 9, 2, 6, 5, 3)]
    for series, bits in ((dip, 64), ([-x for x in dip], 64), (cut, 80), ([-x for x in cut], 80)):
        low, high = _range(series, bits)
        if not all(low <= _value(series, t, bits) * unit <= high for t in _TIMES):
            return False
    return True


@theorem
def a_power_stays_within_its_gap():
    """The polynomial for S^(-odd/2), against that number itself at 17 times.

    With few digits the rounding is what counts: of the first coefficient alone, and then of 24 of
    them. With two or three orders it is what was left out.
    """
    cases = (
        [([first], 6) for first in range(20, 64, 3)]
        + [([255, *[1] * 23], 8), ([200, *[-1] * 23], 8)]
        + [([1 << 40, -1 << 39], 40), ([1 << 40, 1 << 39, -1 << 38], 40)]
    )
    for square, bits in cases:
        for odd in (3, 5):
            low, high = _range(square, bits)
            found = _inverse_power(square, odd, bits)
            gap = _number(_power_gap(square, found, odd, bits, low, high))
            for time in _TIMES:
                value = _value(square, time, bits)
                true = 1 / (sqrt(value) * value ** (odd // 2))
                if not _close(true, _value(found, time, bits), gap):
                    return False
    return True


@theorem
def an_error_grows_no_faster_than_said():
    """U' = V and V' = x^2 U solve what `_grown` is about, with every sum in its proof equal."""
    for tenths in (1, 5, 10, 20, 34):
        x = exact(tenths) / 10
        even, odd = (exp(x) + exp(-x)) / 2, (exp(x) - exp(-x)) / 2
        for place, pace in ((1, 0), (0, 1), (2, 3)):
            most = _grown(_Most(place), _Most(pace), _share(x * x))
            true = place * even + pace * odd / x, place * x * odd + pace * even
            if not all(a <= _number(b) for a, b in zip(true, most, strict=True)):
                return False
    return True


def _norm(masses, changes):
    """The square of the mass norm, for changes of the arrows from the first body to the others."""
    squares = (sum(x * x for x in change) for change in _three(changes))
    both = (masses[i] * masses[j] for i, j in _PAIRS)
    return sum(m * s for m, s in zip(both, squares, strict=True)) / sum(masses)


def _speeding(masses, arrows, change=None):
    """How fast the two arrows speed up, straight from Newton's law, or its rate of `change`."""
    pulls = []
    for arrow, move in zip(_three(arrows), _three(change or arrows), strict=True):
        square = sum(x * x for x in arrow)
        cube = square * sqrt(square)
        along = 3 * sum(x * u for x, u in zip(arrow, move, strict=True)) / square if change else 0
        pulls.append([(u - along * x) / cube for x, u in zip(arrow, move, strict=True)])
    m0, m1, m2 = masses
    return [
        [-(m0 + m1) * a + m2 * (c - b) for a, b, c in zip(*pulls, strict=True)],
        [-(m0 + m2) * b - m1 * (c + a) for a, b, c in zip(*pulls, strict=True)],
    ]


def _plus(one, other, share):
    return [[a + share * b for a, b in zip(*x, strict=True)] for x in zip(one, other, strict=True)]


@theorem
def pulls_change_no_faster_than_said():
    """Two bodies close together, each pair in turn, and three in a row with the middle one moved.

    One body is pushed straight at another by 1/260 of their distance, with their centre at rest.
    No other push of that size changes the pulls as much. The change must be within `stiff`, and
    what is left of it after the part that is in line with the push within `bend`.
    """
    for rows, one, other in (
        (((1, 0, 0, 0, 0), (2, 1, 0, 0, 0), (3, 50, 0, 0, 0)), 0, 1),
        (((1, 0, 0, 0, 0), (3, 50, 0, 0, 0), (2, 1, 0, 0, 0)), 0, 2),
        (((3, 50, 0, 0, 0), (1, 0, 0, 0, 0), (2, 1, 0, 0, 0)), 1, 2),
        (((1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 2, 0, 0, 0)), 1, None),
        (((1, 1, 0, 0, 0), (1, 0, 0, 0, 0), (1, 2, 0, 0, 0)), 0, None),
        (((1, 0, 0, 0, 0), (1, 2, 0, 0, 0), (1, 1, 0, 0, 0)), 2, None),
    ):
        run = _Run(_start(*rows), _G, 200)
        pairs, _ = run._expand((1, 60))
        stiff, bend, _ = (x.scaled(40) for x in run._bound_pulls(pairs, _ONE.scaled(-40)))
        masses, places = run.pulls, [[exact(x) / (1 << run.bits) for x in a] for a in run.places]
        near = sqrt(min(sum(x * x for x in a) for a in _three(places)))
        push = [exact(0)] * 3
        push[one] = masses[other] if other is not None else exact(1)
        if other is not None:
            push[other] = -masses[one]
        size = sum(abs(x) for x in push) * 260 / near
        change = [[(push[k] - push[0]) / size, exact(0)] for k in (1, 2)]
        here = _speeding(masses, places)
        for side in (1, -1):
            there = _speeding(masses, _plus(places, change, side))
            moved = _norm(masses, _plus(there, here, -1))
            if not moved <= _number(stiff * stiff) * _norm(masses, change):
                return False
        # The two sides leave out the same second order, so their sum has it twice.
        both = _plus(_plus(there, here, -2), _speeding(masses, _plus(places, change, 1)), 1)
        if not _norm(masses, both) <= 4 * _number(bend * bend) * _norm(masses, change) ** 2:
            return False
    return True


@theorem
def the_polynomials_obey_newton_up_to_the_defect():
    """With few orders much is left out. The speeds must still change as the places say they do."""
    for rows in (_visitor, _turning, ((1, 0, 0, 0, 0), (2, 1, 0, 0, 0), (3, 2, 1, 0, 0))):
        for orders, h in ((1, (1, 5)), (2, (1, 4)), (3, (1, 4)), (6, (1, 3))):
            run = _Run(_start(*rows), _G, 200, orders=orders)
            pairs, speeds = run._expand(h)
            length = exact(h[0]) / (1 << h[1])
            _, _, gap = run._bound_pulls(pairs, _share(length * length))
            for time in _TIMES[::4]:
                places = [[_value(x, time, run.bits) for x in p.arrow] for p in pairs[:2]]
                change = [
                    [
                        length * _value([k * v for k, v in enumerate(x)][1:], time, run.bits)
                        for x in speed
                    ]
                    for speed in speeds
                ]
                off = _plus(change, _speeding(run.pulls, places), -length * length)
                if not _norm(run.pulls, off) <= _number(gap * gap):
                    return False
    return True


@theorem
def the_matrix_of_the_tides_stays_within_its_gap():
    """With few bits or few orders it is rough. It is held against Newton's law, in 8 directions."""
    for rows in (_visitor, ((1, 0, 0, 0, 0), (2, 1, 0, 0, 0), (3, 2, 1, 0, 0))):
        for thin, few, orders, h in (
            (40, 1, 12, (1, 4)),
            (40, 3, 12, (1, 4)),
            (200, 3, 3, (1, 4)),
            (6, 8, 12, (1, 5)),
            (12, 8, 12, (1, 5)),
        ):
            run = _Run(_start(*rows), _G, 200, thin=thin, orders=orders)
            run.few = few
            pairs, _ = run._expand(h)
            length = exact(h[0]) / (1 << h[1])
            run._bound_pulls(pairs, _share(length * length))
            matrix, gap = run._tides(pairs, h)
            for time in _TIMES[::4]:
                places = [[_value(x, time, run.bits) for x in p.arrow] for p in pairs[:2]]
                for push in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, 1, 1)):
                    found = [
                        sum(_value(x, time, thin) * p for x, p in zip(row, push, strict=True))
                        for row in matrix
                    ]
                    true = _scaled(run, _speeding(run.pulls, places, _unscaled(run, push)))
                    off = [a - length * length * b for a, b in zip(found, true, strict=True)]
                    allowed = _number(gap * gap) * sum(p * p for p in push)
                    if not sum(x * x for x in off) <= allowed:
                        return False
    return True


@theorem
def a_linear_motion_is_solved_within_its_gap():
    """Y'' = g Y has cosh and sinh for an answer. The matrix is g, or it is off and says so.

    A matrix too large for its room in the long numbers is refused, as its answer would be wrong.
    """
    run = _Run(_start(*_visitor), _G, 200)
    for thin, count, extra in ((8, 16, 0), (40, 4, 0), (40, 6, 0), (40, 30, 1)):
        run.thin, x = thin, 1 + exact(extra) / 4
        one = 1 << thin
        matrix = [[[one * (i == j)] + [0] * (count - 1) for j in range(4)] for i in range(4)]
        gap = _share(x * x - 1) if extra else _NONE
        found, place, pace = run._solve(matrix, gap)
        places, paces = _grown(place, pace, _share(x * x))
        even, odd = (exp(x) + exp(-x)) / 2, (exp(x) - exp(-x)) / 2
        for start in range(2):
            # The column of one part of the start, in the rows for its place and for its pace.
            column = [exact(row[4 * start]) / one for row in found]
            true = [(even, odd * x), (odd / x, even)][start]
            for value, right, most in zip(
                (column[0], column[4]), true, (places, paces), strict=True
            ):
                if not _close(value, right, _number(most)):
                    return False
    try:
        run._solve([[[one << 34] * 2 for _ in range(4)] for _ in range(4)], _NONE)
    except _Long:
        return True
    return False


@theorem
def bounds_are_rounded_up():
    """Sums, products, roots, and shares, against the numbers themselves."""
    numbers = [exact(3) ** 50, exact(7) / 3**60, exact(10**30 + 1), exact(1) / 3]
    for a in numbers:
        x = _share(a)
        if not a <= _number(x) or not a <= _number(x.root()) ** 2:
            return False
        if not a <= exact(x.units(70)) / (1 << 70):
            return False
        for b in numbers:
            y = _share(b)
            p, q = _number(x), _number(y)
            if not p + q <= _number(x + y) or not p * q <= _number(x * y) or (x < y) != (p < q):
                return False
    return True


@theorem
def the_ellipsoid_is_moved_and_widened_enough():
    """The worst case of `_push`: an old error, and a new one that points the same way.

    The new one is 2^-13 of the old one after it moved, and as large as allowed in both its parts.
    Then the sum lies right on the edge, so any less room would be too little. First the numbers
    are large. Then they are small, with nothing new, and the rounding is what counts.
    """
    run = _Run(_start(*_visitor), _G, 200)
    run.thin, n = 30, 8
    matrix = [[(i * i + 3 * j + i * j * j) % 17 - 8 << 30 for j in range(n)] for i in range(n)]
    for size, share in ((1 << 40, 1), (3**8, 0), (3**40, 0)):
        error = [size + 5 * k * k for k in range(n)]
        run.fine, run.errors = 0, [[a * b for b in error] for a in error]
        moved = [sum(a * b for a, b in zip(row, error, strict=True)) for row in matrix]
        moved = [exact(x) / (1 << run.thin) for x in moved]
        added = [share * x / (1 << _SHARE) for x in moved]
        squares = [sum(x * x for x in part) for part in (added[:4], added[4:])]
        run._push(matrix, *(_share(x).root() if share else _NONE for x in squares))
        if not _used(run, [a + b for a, b in zip(moved, added, strict=True)]) <= 1:
            return False
    return True


@theorem
def measuring_velocities_anew_keeps_the_error_inside():
    """The same for `_rescale`, and for the rounding of a start at a third of a metre."""
    run = _Run(_start(*_visitor), _G, 200)
    error = [3**9 + 5 * k * k for k in range(8)]
    run.fine, run.errors, run.h = 0, [[a * b for b in error] for a in error], (7, 3)
    run._rescale((11, 5))
    parts = error[:4] + [x * exact(11) / 7 / 4 for x in error[4:]]
    start = _start((1, "1/3", "1/7", "1/3", 0), (2, 1, 0, 0, 0), (3, 2, "1/9", 0, "2/7"))
    rough = _Run(start, _G, 64)
    return _used(run, parts) <= 1 and _used(rough, _apart(rough, _sharp(rough))) <= 1


@theorem
def three_in_a_turning_line_stay_inside_the_bounds():
    """Euler (1767) solved one case: three equal bodies in a line that turns, with G m = 4/5 here.

    The outer ones are at (cos t, sin t) and the opposite place. The motion is not stable, so the
    bounds must grow. They still hold the true place after a turn, to 1e-45 m, which is as well as
    `cos` is known here.
    """
    for time, (left, middle, right) in follow(_start(*_turning), _G * 4 / 5, 16, 256):
        angle = (time / quantity("1 s")).value
        for sign, one in ((-1, left), (0, middle), (1, right)):
            true = (sign * cos(angle) * _m, sign * sin(angle) * _m)
            pairs = zip(one.place, true, strict=True)
            if not all(agrees(x, y, within=_m / 10**45) for x, y in pairs):
                return False
    return time > quantity("6.2832 s")


@theorem
def more_digits_land_inside_the_bounds_of_fewer():
    """The visitor, with 160 and with 240 bits in the same steps, past its closest approach."""
    run = _Run(_start(*_visitor), _G, 160)
    return _most_used(run, _sharp(run), 36) <= 1


@theorem
def a_slightly_wrong_gravity_is_caught():
    """A change of one part in 10^36 takes the motion out of the bounds within a step."""
    run = _Run(_start(*_visitor), _G, 160)
    return _most_used(run, _sharp(run, strength=_G * (1 + exact(10) ** -36)), 1) > 1


@theorem
def a_known_offset_stays_inside_the_ellipsoid():
    """One start is moved by a known bit, and the ellipsoid of the other reaches just that far.

    So the offset must stay within 1/8192 of the edge at each step, with nothing to spare but the
    room that each step adds. Rounding is far below. The second case falls from rest to 2^-25 of its
    first distance. The last two offsets are so large that the error does not move as a line says,
    and only the part for that can keep it inside.
    """
    for rows, shift, steps in (
        (_visitor, exact(10) ** -20, 24),
        (_falling, exact(10) ** -20, 60),
        (_visitor, exact(10) ** -4, 5),
        (_falling, exact(10) ** -6, 12),
    ):
        run = _Run(_start(*rows), _G, 160)
        true = _sharp(run, _moved(rows, shift))
        _allow(run, true)
        if not exact("0.999") < _used(run, _apart(run, true)) <= 1:
            return False
        if not _most_used(run, true, steps) <= 1:
            return False
    return True


@theorem
def a_rough_linear_part_is_made_up_for():
    """The same with 20 bits for the linear part. What it gets wrong is far above all rounding."""
    run = _Run(_start(*_visitor), _G, 200, thin=20)
    true = _sharp(run, _moved(_visitor, exact(10) ** -20))
    _allow(run, true)
    return _most_used(run, true, 12) <= 1


@theorem
def left_out_orders_are_made_up_for():
    """With 10 orders, what the motion leaves out is far above all rounding."""
    run = _Run(_start(*_visitor), _G, 160, orders=10)
    return _most_used(run, _sharp(run), 4, (1, 5)) <= 1


@theorem
def the_places_given_out_hold_a_known_offset():
    """Two bodies are moved apart, so that the common centre stays. `now` must hold the true ones.

    The ellipsoid reaches no further than the offset, so half of this bound would be too little.
    """
    (m, x, *rest), (k, y, *more), third = _visitor
    shift = exact(10) ** -20
    run = _Run(_start(*_visitor), _G, 160)
    apart = _start((m, exact(x) - shift, *rest), (k, exact(y) + shift, *more), third)
    true = _sharp(run, apart)
    _allow(run, true)
    _most_used(run, true, 8)
    with digits(100):
        for a, b in zip(run.now(), true.now(), strict=True):
            for x, y in zip(a.place + a.velocity, b.place + b.velocity, strict=True):
                if not (x.least <= y.least and y.most <= x.most):
                    return False
    return True


@theorem
def the_bounds_overlap_with_those_of_the_old_solver():
    """`follow` of `three_body_fates` gives bounds too, found in another way. Both hold the truth.

    This one takes one step for five of the old ones, so that both speak of the same times.
    """
    start = _start(*_visitor)
    run = _Run(start, _G, 160)
    for count, (time, theirs) in enumerate(_fates.follow(start, _G, 80, bits=192), 1):
        if count % 5:
            continue
        h = (time / run.time).value - run.passed
        run.step((h.numerator, h.denominator.bit_length() - 1))
        if run.clock() != time:
            return False
        with digits(70):
            mine = run.now()
        for a, b in zip(mine, theirs, strict=True):
            for one, other, unit in (
                (a.place, b.place, _m),
                (a.velocity, b.velocity, _speed),
            ):
                pairs = zip(one, other, strict=True)
                if not all(agrees(x, y, within=unit / 10**25) for x, y in pairs):
                    return False
    return True


@theorem
def steps_grow_as_the_bodies_part():
    """Three that fly apart are past 10^6 s after 150 steps, as each step can be longer.

    When the smallest numbers below 0 were rounded down to -1, steps stopped growing at about 200 s,
    and 150 steps came to about 10^4 s.
    """
    run = _Run(_start((1, 0, 0, 0, 0), (1, 1, 0, 0, 3), (1, 0, 1, -3, 0)), _G, 160)
    for _ in range(150):
        run.step()
    return run.clock() > 1000000 * quantity("1 s")


@theorem
def two_that_are_too_close_ask_for_more_bits_at_once():
    """Two at 2e-60 m from each other are in one place with 160 bits. That is seen before a step.

    It used to choose a step of 2^-(2^31), and work for minutes on that.
    """
    rows = ((1, 0, 0, 0, 0), (1, "2e-60", 0, 0, 0), (1, 3, 0, 0, 0))
    try:
        _Run(_start(*rows), _G, 160).step()
    except _Lost:
        return True
    return False


@theorem
def more_than_3000_digits_are_kept_if_there_are_bits_for_them():
    """With 11000 bits, the bounds on a place are below 1e-3100 after one short step."""
    run = _Run(_start((1, 0, 0, 0, 0), (1, 1, 0, 0, 1), (1, 0, 3, 1, 0)), _G, 11000)
    run.step((1, 400))  # So short that few orders count.
    with _keep(11000):
        return all(x.most - x.least < Fraction(1, 10**3100) for one in run.now() for x in one.place)


@theorem
def a_visitor_is_thrown_out():
    """A light body comes in at 1 m/s, passes a heavier pair, and leaves for ever at over 1.2.

    The old solver finds the same, with the same body, in 264 steps in place of 44.
    """
    start = _start(*_visitor)
    new, old = fate(start, _G), _fates.fate(start, _G, 400, bits=192)
    return (
        new.verdict == old.verdict == "thrown out"
        and new.leaver == old.leaver == 2
        and new.speed > exact("1.2") * _speed
        and new.steps * 4 < old.steps
    )


@theorem
def the_other_answers_are_the_same_too():
    """Too much energy, a mirror with too little, and a calm orbit that nothing is shown about."""
    fast = _start((1, 0, 0, 0, 0), (1, 1, 0, 0, 3), (1, 0, 1, -3, 0))
    calm = _start((1, "-1/2", 0, 0, "-7/10"), (1, "1/2", 0, 0, "7/10"), ("1/1000", 10, 0, 0, "4/9"))
    for start, strength, verdict in (
        (fast, _G, "flies apart"),
        (_start(*_turning), _G * 4 / 5, "stays together"),
        (calm, _G, "undecided"),
    ):
        new, old = fate(start, strength, 16), _fates.fate(start, strength, 16)
        if not new.verdict == old.verdict == verdict or new.within != old.within:
            return False
    return True


@theorem
def close_bodies_get_an_answer():
    """Two that pass each other at 2^-27.6 of the size of the start, and two that start at 2^-20.

    The prototype of this program stopped at the first one, with any number of bits.
    """
    run = _Run(_start(*_passing), _G, 160)
    nearest = run.length
    for _ in range(170):
        run.step()
        x, y = (exact(a) / (1 << run.bits) for a in run.places[0])
        nearest = min(nearest, sqrt(x * x + y * y) * run.length, key=lambda a: a.value)
    tiny = exact(2) ** -21
    close = _start((1, tiny, 0, 0, 700), (1, -tiny, 0, 0, -700), (1, 1, 0, 10, 0))
    answer = fate(close, _G, 200)
    return (
        nearest < run.length / exact(2) ** 27
        and run.clock() > quantity("0.786 s")
        and answer.verdict == "thrown out"
        and answer.leaver == 2
    )


@theorem
def a_fall_into_a_collision_ends_undecided():
    """Two at rest, 1 m apart with G m = 1 each, meet after pi / 4 s, or a little later here.

    The third body, 50 m away, pulls them apart by a few parts in a million. With 64 bits it must
    start over, and that ends as well.
    """
    answer = fate(_start(*_falling), _G, 200, bits=64)
    return (
        answer.verdict == "undecided"
        and answer.bits > 64
        and quantity("0.7854 s") < answer.time < quantity("0.7855 s")
    )


def _refused(bodies, strength):
    for ask in (lambda: fate(bodies, strength, 8), lambda: next(follow(bodies, strength, 8))):
        try:
            ask()
        except ChemError:
            continue
        return False
    return True


@theorem
def a_start_that_is_not_exact_is_refused():
    """The state after some steps has bounds, and its middle must not be taken as exact."""
    start = _start(*_visitor)
    _, later = list(follow(start, _G, 2))[-1]
    odd = [body(b.mass, b.place, [v / quantity("1 s") for v in b.velocity]) for b in start]
    return _refused(later, _G) and _refused(start, _G * sqrt(2)) and _refused(odd, _G)
