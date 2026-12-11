"""What becomes of three bodies that pull on each other, with a proof or with no answer.

No formula gives the motion of three bodies. This program follows them instead, from a start that
is known exactly, and keeps a proven bound on how far the true motion can be from the one it
worked out. It stops as soon as the fate is certain:

- *flies apart*: the energy is above zero, so the three part, unless they collide first;
- *thrown out*: one body is so far out, and leaves so fast, that the other two can never pull it
  back (`keeps_leaving`);
- *stays together*: the start has a symmetry, and too little energy to part (`longest_reach`);
- *undecided*: none was shown in the steps allowed. This is not a claim that they stay together.

**What it costs.** Moving on by a step costs at most 0.31 bits, and about 0.1 in the runs we looked
at, because a step is short where bodies are close. So `n` steps need a number of bits that grows as
`n`, plus a part that depends on how close the bodies come, and a time that grows as a power of `n`.
That is the only sense in which it is fast. A start that takes `k` digits to write can need over
10^k steps. The file `notes/3-what-it-costs.md` has the proofs.

**What it leaves out.** Bodies are points in the gravity of Newton. A thrown-out body is certain
until the other two collide, if they ever do. Motion that stays together is recognised only with the
symmetry above, and a body that leaves with no speed to spare never is.
"""

from chemlean import *

_COARSE = 32  # How many bits of a number are kept to work out the error of a product.
_PAIRS = ((0, 1), (0, 2), (1, 2))


def body(mass_, place, velocity):
    """A body for `fate`: an exact mass, and a place and velocity with a number per direction."""
    if len(place) != len(velocity) or not place:
        raise ChemError("a place and a velocity need the same number of directions")
    for size in (mass_, *place, *velocity):
        if size.error:
            raise ChemError(f"the start must be known exactly, and {size} is not")
    if not mass_ > 0 * mass_:
        raise ChemError(f"a body needs a mass above zero, not {mass_}")
    return thing("body", mass=mass_, place=tuple(place), velocity=tuple(velocity))


# --- The two tests of a fate. ---


def _length(parts):
    """The length of an arrow with these parts."""
    return sqrt(sum(x**2 for x in parts))


def _between(one, other):
    """The arrow from the first place or velocity to the second."""
    return [b - a for a, b in zip(one, other, strict=True)]


def energy(bodies, strength):
    """The energy of the bodies as seen from their common centre, with gravity `strength`.

    The energy of motion about the centre is the sum over pairs of m1 m2 v^2 / (2 M), where v is
    how fast the two move past each other and M is the mass of all.
    """
    every = sum(one.mass for one in bodies)
    total = []
    for i, one in enumerate(bodies):
        for other in bodies[i + 1 :]:
            both = one.mass * other.mass
            passing = sum(v**2 for v in _between(one.velocity, other.velocity))
            apart = _length(_between(one.place, other.place))
            total.append(both * passing / (2 * every) - strength * both / apart)
    return sum(total)


def _pair_and_leaver(bodies, leaver):
    """The distance within the pair, then the distance to the leaver and how fast that grows."""
    one, other = (b for i, b in enumerate(bodies) if i != leaver)
    third, pair = bodies[leaver], one.mass + other.mass

    def from_centre(a, b, c):
        return [z - (one.mass * x + other.mass * y) / pair for x, y, z in zip(a, b, c, strict=True)]

    away = from_centre(one.place, other.place, third.place)
    pace = from_centre(one.velocity, other.velocity, third.velocity)
    far = _length(away)
    leaving = sum(x * v for x, v in zip(away, pace, strict=True)) / far
    return _length(_between(one.place, other.place)), far, leaving


def least_speed(bodies, strength, leaver, total=None):
    """A speed that the body numbered `leaver` keeps for ever as it leaves, or `None`.

    `None` says that this test does not show that it leaves. `total` is the energy, if it is known
    better than these places and velocities give it.

    **Why it is certain.** Let r be the distance within the pair, R the distance from its centre
    to the leaver, and M the mass of all three. Choose a length A with r < A < R.

    1. While r < A, each of the pair is more than R - A from the leaver. So R'' is at least
       -G M / (R - A)^2. Multiplied by R' > 0, this says that R'^2 / 2 - G M / (R - A) never falls.
       So R' stays above w, where w^2 = R'^2 - 2 G M / (R - A) as things are now, if that is
       above 0. Then R only grows.
    2. The energy E is the energy of motion of the pair and of the leaver, less G m1 m2 / r, less
       the pull of the leaver on the pair. So G m1 m2 / r is at least
       K = n w^2 / 2 - G m3 (m1 + m2) / (R - A) - E, with n = m3 (m1 + m2) / M.
       If K is above 0, then r is at most G m1 m2 / K.
    3. If G m1 m2 / K < A, then r cannot reach A while it is below A. So it never does, and both
       steps hold for ever.

    This also finds every body that leaves with speed to spare from a pair that stays bound. As R
    grows, K goes to the binding energy of the pair, and G m1 m2 / K to the longest that an ellipse
    of this energy can be, whatever its shape. So a part of R is soon long enough to be A.
    """
    near, far, leaving = _pair_and_leaver(bodies, leaver)
    if not near.most < far.least or not leaving.least > 0:
        return None
    total = energy(bodies, strength) if total is None else total
    third = bodies[leaver].mass
    pair = [b.mass for i, b in enumerate(bodies) if i != leaver]
    inner, every = pair[0] + pair[1], pair[0] + pair[1] + third
    for part in (8, 4, 2):
        reach = far / part
        if not near.most < reach.least:
            continue
        room = far - reach
        kept = leaving**2 - 2 * strength * every / room
        if not kept.least > 0:
            continue
        bound = third * inner / every * kept / 2 - strength * third * inner / room - total
        if bound.least > 0 and (strength * pair[0] * pair[1] / bound).most < reach.least:
            return sqrt(kept)
    return None


def _is_thrown_out(bodies, strength, leaver, time, later):
    """The body is so far out and so fast that `least_speed` finds a speed it never goes below."""
    return time.least >= 0 and least_speed(bodies, strength, leaver) is not None


@law(when=_is_thrown_out)
def keeps_leaving(bodies, strength, leaver, time, later):
    """A body that is thrown out gets further from the centre of the other two for ever.

    After any `time` its distance, `later`, has grown by at least `least_speed` times that time.
    This follows from the laws of Newton alone, with no approximation, until the two that stay
    behind collide.
    """
    _, far, _ = _pair_and_leaver(bodies, leaver)
    return later >= far + least_speed(bodies, strength, leaver) * time


def flies_apart(bodies, strength):
    """Whether the energy is surely above zero, so that the three part, unless they collide.

    Let I be the sum of m x^2, about the common centre. For gravity, I'' = 2 T + 2 E, where T is the
    energy of motion (Lagrange and Jacobi). If E is above zero, I'' stays above 2 E, so I grows
    without end, unless bodies collide. All three can meet, if they have no spin.
    It does not say which body leaves.
    """
    return energy(bodies, strength).least > 0


def longest_reach(bodies, strength):
    """The furthest that a body between two equal ones can ever be from each, or `None`.

    It needs two bodies of equal mass m that mirror each other through an axis, as after half a turn
    around it, and a third on the axis that moves along it. `None` says that the start is not like
    this, or that it has too much energy for this argument.

    **Why it is certain.** Let q be the arrow from the axis to one of the two, c = 2 m |q x q'|
    their spin, d the distance of the third body from each, and E the energy seen from the common
    centre.

    1. Gravity keeps the symmetry, and so c stays the same.
    2. The energy of the turning motion is at least c^2 / (4 m |q|^2), and the pull between the two
       is G m^2 / (2 |q|). Together they are at least -G^2 m^5 / (4 c^2), whatever |q| is.
    3. The rest of the energy is at least the pull of the third body, -2 G m m3 / d. So
       E >= -G^2 m^5 / (4 c^2) - 2 G m m3 / d.
    4. If E is below -G^2 m^5 / (4 c^2), then d is at most 2 G m m3 over the difference, for ever.

    No two can collide either. The spin keeps q away from 0, and d is never less than |q|.
    """
    for k in range(3):
        one, other = (b for i, b in enumerate(bodies) if i != k)
        if one.mass != other.mass:
            continue
        out, turn = _between(one.place, other.place), _between(one.velocity, other.velocity)
        rise = [
            2 * z - x - y for x, y, z in zip(one.place, other.place, bodies[k].place, strict=True)
        ]
        lift = [
            2 * z - x - y
            for x, y, z in zip(one.velocity, other.velocity, bodies[k].velocity, strict=True)
        ]
        # `out` is 2 q, `turn` is 2 q', and the other two are twice the place and speed on the axis.
        square = _area_squared(out, turn)
        across = (_along(a, b) for a in (rise, lift) for b in (out, turn))
        if any(x != 0 * x for x in across) or _area_squared(rise, lift) != 0 * square:
            continue
        if square == 0 * square:
            continue
        mass_ = one.mass
        spin = mass_**2 * square / 4  # c^2
        room = -energy(bodies, strength) - strength**2 * mass_**5 / (4 * spin)
        if room.least > 0:
            return 2 * strength * mass_ * bodies[k].mass / room
    return None


def _along(one, other):
    return sum(x * y for x, y in zip(one, other, strict=True))


def _area_squared(one, other):
    """The square of the area that two arrows span. It is 0 if they lie on one line."""
    return _along(one, one) * _along(other, other) - _along(one, other) ** 2


# --- Following the bodies. Numbers here are whole numbers of 2^-bits, in units of the start. ---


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


class _Series:
    """The Taylor coefficients of one number over a step, each with a bound on its error.

    Coefficient k is multiplied by the step to the power k.
    """

    def __init__(self):
        self.numbers, self.errors = [], []

    def add(self, number, error):
        self.numbers.append(number)
        self.errors.append(error)


class _Factor(_Series):
    """A series to multiply by others.

    `sizes` holds each number once more, rounded up to a whole number of 2^drop. That is all the
    error of a product needs, if every error is below 2^drop. One that is not stops the run. `drop`
    leaves about 32 bits of the largest number, however small that is. A fixed one would let the
    rounding drown the numbers of bodies that are close, and more digits would not help.
    """

    def __init__(self):
        super().__init__()
        self.sizes, self.drop = [], None

    def scale(self, largest):
        """Say how large the numbers get. Any answer is safe, and a wrong one wastes bits."""
        self.drop = max(largest.bit_length() - _COARSE, 0)

    def add(self, number, error):
        if self.drop is None:
            self.scale(number)
        if error >> self.drop:
            raise _Lost("the numbers are too short for bodies this close")
        super().add(number, error)
        self.sizes.append((abs(number) >> self.drop) + 1)


def _dot(one, other, count):
    """Coefficient `count - 1` of a product, times 2^bits, and half of a bound on its error."""
    back = slice(count - 1, None, -1)
    middle = sum(map(int.__mul__, one.numbers, other.numbers[back]))
    # |(x + s)(y + t) - x y| <= |x||t| + |y||s| + |s||t|. An error is below 2^drop, and a size is at
    # least 1 of those. So the last term is at most what the others count, and doubling covers it.
    error = sum(map(int.__mul__, one.sizes, other.errors[back])) << one.drop
    error += sum(map(int.__mul__, one.errors, other.sizes[back])) << other.drop
    return middle, error


class _Pull:
    """The arrow between two bodies over its length cubed, coefficient by coefficient."""

    def __init__(self, bits, directions):
        self.bits = bits
        self.away = [_Factor() for _ in range(directions)]
        self.square, self.cube = _Factor(), _Factor()

    def next(self, parts):
        """Take in the next coefficient of the arrow, and give that of the pull, with errors."""
        bits, count = self.bits, len(self.square.numbers) + 1
        if count == 1:
            # One part of the arrow can be 0 now and not later, so all are measured by the longest.
            longest = max((number for number, _ in parts), key=abs)
            for series in self.away:
                series.scale(longest)
        for series, (number, error) in zip(self.away, parts, strict=True):
            series.add(number, error)
        found = [_dot(s, s, count) for s in self.away]
        spread = sum(e for _, e in found)
        self.square.add(sum(m for m, _ in found) >> bits, (2 * spread >> bits) + 2)
        self.cube.add(*(self._first() if count == 1 else self._later(count - 1)))
        pulls = []
        for series in self.away:
            middle, error = _dot(series, self.cube, count)
            pulls.append((middle >> bits, (2 * error >> bits) + 2))
        return pulls

    def _first(self):
        """1 / length^3, between its values at the two ends of the bounds on length^2."""
        bits, square, error = self.bits, self.square.numbers[0], self.square.errors[0]
        low, high = square - error, square + error
        if low <= 0:
            raise _Lost("two bodies are too close to tell apart")
        most = _up(1 << (3 * bits), low * _root(low << bits))
        least = (1 << (3 * bits)) // (high * (_root(high << bits) + 1))
        return (most + least) // 2, (most - least) // 2 + 1

    def _later(self, k):
        """w = s^(-3/2) obeys 2 s w' = -3 s' w, which gives each coefficient from those before."""
        back = slice(k, 0, -1)
        factors = [-3 * (k - j) - 2 * j for j in range(k)]
        squares, cubes = self.square, self.cube
        scaled = list(map(int.__mul__, factors, cubes.numbers))
        middle = sum(map(int.__mul__, squares.numbers[back], scaled))
        # As in `_dot`, with a factor of at most 3 k.
        error = sum(map(int.__mul__, squares.sizes[back], cubes.errors)) << squares.drop
        error += sum(map(int.__mul__, squares.errors[back], cubes.sizes)) << cubes.drop
        first, doubt = squares.numbers[0], squares.errors[0]
        result = middle // (2 * k * first)
        spread = _up(6 * k * error, 2 * k * (first - doubt))
        return result, spread + _up((abs(result) + 1) * doubt, first - doubt) + 2


class _Run:
    """Three bodies, followed by steps, with a bound on how far the true ones can be.

    The places and speeds held here are exact numbers: those of a made-up motion that jumps a tiny
    bit after each step. `off` and `slip` bound how far the true motion is from it, as the root of
    the sum of G m |difference|^2, over places and over velocities.
    """

    def __init__(self, bodies, strength, bits, like=None):
        """Take in an exact start. `like` is another run, to measure length and time as it does."""
        self.bits = self.unit = bits
        # Sizes of steps and distances are worked out to 2^-fine of the size of the start. It grows
        # with the bits, so that more of them help however close two bodies are.
        self.fine = max(96, bits // 4)
        # A length, and a time with a short exact value, that make the numbers close to 1.
        self.length = max(
            (abs(x) for i, j in _PAIRS for x in _between(bodies[i].place, bodies[j].place)),
            key=lambda x: x.value,
        )
        if not self.length.value > 0:
            raise ChemError("all the bodies are in one place")
        if like is not None:
            self.length = like.length
        every = strength * sum(b.mass for b in bodies)
        beat = sqrt(self.length**3 / every)
        self.time = Quantity(_short(beat.value), beat.dimension)
        self.pulls = [(strength * b.mass * self.time**2 / self.length**3).value for b in bodies]
        pace = self.length / self.time
        self.places = [[self._whole((x / self.length).value) for x in b.place] for b in bodies]
        self.speeds = [[self._whole((v / pace).value) for v in b.velocity] for b in bodies]
        self.bodies, self.passed, self.steps = bodies, 0, 0
        fine, mass_ = self.fine, [(p.numerator, p.denominator) for p in self.pulls]
        light = [(top << 2 * fine) // bottom for top, bottom in mass_]
        if not all(light):
            raise _Lost("one of the bodies is too light next to the others")
        # sqrt(G m) and 1 / sqrt(G m), both rounded up, in units of 2^-fine.
        self.weights = [_root(_up(top << 2 * fine, bottom)) + 1 for top, bottom in mass_]
        self.lightness = [_up(1 << 2 * fine, _root(p)) for p in light]
        # Rounding the start down is off by less than one unit in each direction.
        self.off = self.slip = self._together([len(b.place) for b in bodies])

    def _whole(self, x):
        return (x.numerator << self.bits) // x.denominator

    def _together(self, errors):
        """The weighted size of these errors, one for each body. A sum is at least a root."""
        return (
            sum(_up(e * w, 1 << self.fine) for e, w in zip(errors, self.weights, strict=True)) + 1
        )

    def _plan(self, longest=None):
        """How long the next step is, and bounds on distances, speeds, and pulls over it.

        The step is at most `longest`, if that is given.

        Let time be a complex number for a moment. While each arrow between two bodies has changed
        by at most a quarter of its length d, its square, the sum of the squares of its parts, is at
        least (1 - 1/2 - 1/16) d^2 in size and never 0. So an arrow over its length cubed is at most
        (5/4) / (7/16)^(3/2) = 4.3196 over d^2, and 4.32 is used. If `reach` is so short that v
        reach + a reach^2 / 2 <= d / 4 for each pair, with a from that bound, then no arrow can have
        changed by more within it. So the motion is a power series that converges there, and by
        Cauchy its k-th coefficient is at most its greatest change over reach^k.
        """
        fine, down = self.fine, self.bits - self.fine
        near, pace = {}, {}
        for i, j in _PAIRS:
            apart = _between(self.places[i], self.places[j])
            near[i, j] = near[j, i] = _root(sum(x * x for x in apart)) >> down
            past = _between(self.speeds[i], self.speeds[j])
            pace[i, j] = (_root(sum(v * v for v in past)) >> down) + 2
        if min(near.values()) < 1 << (fine // 2):
            raise _Lost("two bodies are too close to follow")
        pulls = []
        for i in range(3):
            total = 0
            for j in range(3):
                if i != j:
                    top = self.pulls[j].numerator * 432 << (3 * fine)
                    total += _up(top, self.pulls[j].denominator * 100 * near[i, j] ** 2)
            pulls.append(total)
        reach = None
        for i, j in _PAIRS:
            # The positive root of v t + a t^2 / 2 = d / 4, written so that rounding makes it
            # smaller.
            v, a, d = pace[i, j], pulls[i] + pulls[j], near[i, j]
            top = d << fine
            bottom = 2 * (v + _root(v * v + _up(a * d, 2)) + 1)
            reach = top // bottom if reach is None else min(reach, top // bottom)
        step = reach // 4
        if longest is not None:
            step = min(step, longest.numerator * (1 << fine) // longest.denominator)
        spare = max(step.bit_length() - 24, 0)  # A short number is quicker to multiply by.
        step = step >> spare << spare
        if step < 1 << 24:
            raise _Lost("two bodies are too close to follow")
        return near, pulls, reach, step

    def _grow(self, near, step):
        """Bound how far the true motion can drift from this one within a step.

        Let U and V be `off` and `slip`. The pull of a body at distance r changes by at most 2 G m /
        r^3 for each unit that its place changes. So with the weights used here, U' <= V and V' <= s
        U, where s is the largest sum, over the two others, of 2 G (m1 + m2) / r^3. So U and V are
        at most what they would be if these were equal, which is U cosh(x) + V sinh(x) / sqrt(s) for
        U, and V cosh(x) + U sqrt(s) sinh(x) for V, with x = sqrt(s) t.

        Within `reach` an arrow changes by at most v t + a t^2 / 2, which is at most 1/4 of its
        length. So in a step, a quarter of `reach`, it changes by at most 1/16. The two motions
        differ by at most 1/256 of it, or the run is given up. So r is at least 239/256 of the
        distance now, all the way between the two motions.
        """
        fine = self.fine
        one = 1 << fine
        stiff = 0
        for i in range(3):
            total = 0
            for j in range(3):
                if i != j:
                    both = self.pulls[i] + self.pulls[j]
                    top = 2 * both.numerator * 256**3 << (4 * fine)
                    total += _up(top, both.denominator * 239**3 * near[i, j] ** 3)
            stiff = max(stiff, total)
        angle = _up(stiff * step * step, one * one)  # s t^2, which is at most 1/25
        if angle * 25 > one:
            raise _Lost("a step came out too long")  # it is at most 0.0356, before rounding
        squared = _up(angle * angle, one)
        # cosh x <= 1 + x^2/2 + x^4/23, and sinh x <= x (1 + x^2/6 + x^4/117), for x up to 1.
        even = one + _up(angle, 2) + _up(squared, 23)
        odd = one + _up(angle, 6) + _up(squared, 117)
        wait = _up(step * odd, one)
        off = _up(self.off * even + self.slip * wait, one)
        slip = _up(self.slip * even + self.off * _up(stiff * wait, one), one)
        for i, j in _PAIRS:
            gap = _up(off * (self.lightness[i] + self.lightness[j]), one)
            if gap * 256 > near[i, j] << (self.unit - fine):
                raise _Lost("the bounds grew too wide")
        return off, slip

    def step(self, longest=None):
        """Move on by one step, and bound the error of everything that was cut off or rounded."""
        near, pulls, reach, step = self._plan(longest)
        off, slip = self._grow(near, step)
        bits, fine, down = self.bits, self.fine, self.bits - self.fine
        order = bits // 2 + 2
        places, speeds = self._series(step, order)
        place_errors, speed_errors = [], []
        for i in range(3):
            # What is cut off is at most (greatest change) (1/4)^(order + 1) / (1 - 1/4).
            pace = (_root(sum(v * v for v in self.speeds[i])) >> down) + 2
            turn = _up(pulls[i] * reach, 1 << fine)
            moved = _up((pace + turn) * reach, 1 << fine)
            cut = [(2 * (x + 1) << down >> (2 * order + 2)) + 1 for x in (moved, turn)]
            place_errors.append(cut[0] + sum(sum(s.errors) + 1 for s in places[i]))
            speed_errors.append(cut[1] + sum(sum(s.errors) + 1 for s in speeds[i]))
            self.places[i] = [sum(s.numbers) for s in places[i]]
            self.speeds[i] = [sum(s.numbers) for s in speeds[i]]
        scale = self.unit - bits
        self.off = off + (self._together(place_errors) << scale)
        self.slip = slip + (self._together(speed_errors) << scale)
        self.passed += step
        self.steps += 1
        self._shorten(near)

    def _series(self, step, order):
        """The Taylor coefficients of every place and speed, up to `order`."""
        bits, directions = self.bits, len(self.places[0])
        # The step has few digits before its zeros, so it is used without them.
        zeros = min((step & -step).bit_length() - 1, self.fine)
        step, shift = step >> zeros, self.fine - zeros
        places = [[_Series() for _ in range(directions)] for _ in range(3)]
        speeds = [[_Series() for _ in range(directions)] for _ in range(3)]
        for i in range(3):
            for k in range(directions):
                places[i][k].add(self.places[i][k], 0)
                speeds[i][k].add(self.speeds[i][k], 0)
        pulls = {pair: _Pull(bits, directions) for pair in _PAIRS}
        masses = [(p.numerator, p.denominator) for p in self.pulls]
        for n in range(order):
            drawn = {}
            for i, j in _PAIRS:
                drawn[i, j] = pulls[i, j].next(
                    [
                        (b.numbers[n] - a.numbers[n], a.errors[n] + b.errors[n])
                        for a, b in zip(places[i], places[j], strict=True)
                    ]
                )
            for i in range(3):
                for k in range(directions):
                    speed = speeds[i][k]
                    number = speed.numbers[n] * step // ((n + 1) << shift)
                    error = _up(speed.errors[n] * step, (n + 1) << shift) + 1
                    places[i][k].add(number, error)
                    total = doubt = 0
                    for j in range(3):
                        if i != j:
                            size, spread = drawn[min(i, j), max(i, j)][k]
                            top, bottom = masses[j]
                            total += (size if i < j else -size) * top // bottom
                            doubt += _up(spread * top, bottom) + 1
                    speed.add(
                        total * step // ((n + 1) << shift),
                        _up(doubt * step, (n + 1) << shift) + 1,
                    )
        return places, speeds

    def _shorten(self, near):
        """Drop the digits that the error has made worthless, as they only cost time.

        Rounding adds an error to each step that grows with closeness, as d^-6.5, and with the range
        of distances and masses. So digits for that are kept below the error as well. How many is a
        matter of time only: what is dropped is added to the bounds.
        """
        close = max(self.fine + 1 - min(near.values()).bit_length(), 0)
        wide = max(max(near.values()).bit_length() - self.fine, 0)
        light = max(max(self.lightness).bit_length() - self.fine, 0)
        spare = _COARSE + 7 * close + 5 * wide + 4 * light + self.unit.bit_length()
        worth = self.unit - min(self.off, self.slip).bit_length() + spare
        bits = min(self.bits, max(worth, 2 * self.fine))
        if bits < self.bits:
            less = self.bits - bits
            self.places = [[x >> less for x in place] for place in self.places]
            self.speeds = [[v >> less for v in speed] for speed in self.speeds]
            self.bits = bits
            lost = self._together([len(place) for place in self.places]) << (self.unit - bits)
            self.off, self.slip = self.off + lost, self.slip + lost

    def now(self):
        """The three bodies as they are now, with bounds that surely hold the true ones.

        Call it inside `with digits(...)`, or 48 digits are kept.
        """
        pace, bodies = self.length / self.time, []
        for i, one in enumerate(self.bodies):
            parts = []
            for numbers, gap, size in (
                (self.places[i], self.off, self.length),
                (self.speeds[i], self.slip, pace),
            ):
                error = exact(_up(gap * self.lightness[i], 1 << self.fine)) / (1 << self.unit)
                parts.append(
                    tuple(
                        Quantity.bounded(
                            exact(x) / (1 << self.bits) * size.value,
                            size.dimension,
                            error * size.value,
                        )
                        for x in numbers
                    )
                )
            bodies.append(thing("body", mass=one.mass, place=parts[0], velocity=parts[1]))
        return bodies

    def clock(self):
        """How much time has passed."""
        return exact(self.passed) / (1 << self.fine) * self.time

    def loner(self):
        """The body that is far from the other two, if the sizes suggest that one is."""
        sizes = {}
        for i, j in _PAIRS:
            apart = _between(self.places[i], self.places[j])
            sizes[3 - i - j] = sum(x * x for x in apart)
        leaver = min(sizes, key=lambda i: sizes[i])
        others = [size for i, size in sizes.items() if i != leaver]
        return leaver if sizes[leaver] * 4 < min(others) else None


class _Lost(ChemError):
    """The bounds are too wide to go on, and more digits would help."""


def _short(x):
    """A number with few digits close to this one, which is above zero."""
    shift = x.numerator.bit_length() - x.denominator.bit_length() - 12
    whole = x / 2**shift if shift >= 0 else x * 2**-shift
    whole = whole.numerator // whole.denominator
    return exact(whole) * 2**shift if shift >= 0 else exact(whole) / 2**-shift


def follow(bodies, strength, steps, bits=256):
    """Give the bodies after each step, with their time, as bounds that hold the true motion.

    It raises `ChemError` when bodies come too close, or when the bounds are too wide to go on: they
    start at 2^-bits.
    """
    _check(bodies, strength, steps)
    run = _Run(bodies, strength, max(bits, 2 * 96))
    for _ in range(steps):
        run.step()
        with digits(_enough(bits)):
            now = run.now()
        yield run.clock(), now


def _check(bodies, strength, steps):
    """Refuse what cannot be followed."""
    if len(bodies) != 3:
        raise ChemError(f"this is about three bodies, not {len(bodies)}")
    if len({len(one.place) for one in bodies}) != 1:
        raise ChemError("every body needs the same number of directions")
    for one in bodies:
        # A body that came from a run has bounds on its place, and the middle of them is not exact.
        body(one.mass, one.place, one.velocity)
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
    for i, j in _PAIRS:
        if bodies[i].place == bodies[j].place:
            raise ChemError("two of the bodies start in the same place")


def _enough(bits):
    """How many digits keep all that a run with these bits knows, as far as `digits` goes."""
    return min(max(bits * 302 // 1000 + 10, 48), 3000)


def fate(bodies, strength, steps=2000, bits=256, most_bits=4096):
    """What becomes of three bodies, as far as `steps` steps can show it.

    The answer has a `verdict`, which is "flies apart", "thrown out", "stays together", or
    "undecided". For a body that is thrown out, `leaver` is its number in the list, from 0, and
    `speed` is one at which it keeps leaving the centre of the other two for ever. For bodies that
    stay together, `within` is the furthest that one of them can be from each of the others' places.
    `time` is when the fate became certain, or how far the motion was followed. `steps` and `bits`
    say what it took, and `reason` says why in words.

    It starts over with half as many bits again when the bounds grow too wide. `bits` is where it
    begins, and a good guess saves time but never changes what is true.

    **Why it ends.** A distance changes by at most 1/16 in a step. So in `steps` steps no two bodies
    can come closer than a fixed share of where they began, and some number of bits is enough for
    that. It can be a large number, so a run that needs over `most_bits` is left undecided. Both
    limits can be `None`. It then goes on until it finds a fate, which may be never.
    """
    _check(bodies, strength, steps)
    still = 0 * _beat(bodies, strength)
    within = longest_reach(bodies, strength)
    if within is not None:
        why = "they mirror each other, and have too little energy to part"
        return _answer("stays together", why, still, within=within)
    bits, reason = max(bits, 2 * 96), "the steps ran out"
    while True:
        with digits(_enough(bits)):
            total = energy(bodies, strength)
            if total.least > 0:
                why = "the energy is above zero, so they part unless they collide"
                return _answer("flies apart", why, still)
            try:
                run = _Run(bodies, strength, bits)
                while steps is None or run.steps < steps:
                    run.step()
                    if run.steps % 8 and run.steps != steps:
                        continue
                    leaver = run.loner()
                    if leaver is not None:
                        speed = least_speed(run.now(), strength, leaver, total)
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
    size = _length(_between(bodies[0].place, bodies[1].place))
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
_raw = use("interacting_bodies")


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


def _refused(bodies, strength):
    for ask in (lambda: fate(bodies, strength, 8), lambda: next(follow(bodies, strength, 8))):
        try:
            ask()
        except ChemError:
            continue
        return False
    return True


# A pair that circles, with a light third body that comes in from the side and is flung out again.
_visitor = _start((1, "-1/2", 0, 0, "-7/10"), (1, "1/2", 0, 0, "7/10"), ("1/10", 3, 1, -1, 0))
_leaving = _start((1, "-1/2", 0, 0, "-7/10"), (1, "1/2", 0, 0, "7/10"), (1, 20, 0, 1, 0))


@theorem
def three_in_a_turning_line_stay_inside_the_bounds():
    """Euler (1767) solved one case: three equal bodies in a line that turns, with G m = 4/5 here.

    The outer ones are at (cos t, sin t) and the opposite place. The motion is not stable, so the
    bounds must grow. They still hold the true place after a turn, to 1e-45 m, which is as well as
    `cos` is known here.
    """
    line = _start((1, -1, 0, 0, -1), (1, 0, 0, 0, 0), (1, 1, 0, 0, 1))
    for time, (left, middle, right) in follow(line, _G * 4 / 5, 190):
        angle = (time / quantity("1 s")).value
        for sign, one in ((-1, left), (1, right)):
            true = (sign * cos(angle) * _m, sign * sin(angle) * _m)
            pairs = zip(one.place, true, strict=True)
            if not all(agrees(x, y, within=_m / 10**45) for x, y in pairs):
                return False
        if not all(agrees(x, 0 * _m, within=_m / 10**45) for x in middle.place):
            return False
    return time > quantity("6.2832 s")


@theorem
def more_digits_land_inside_the_bounds_of_fewer():
    """The same visitor, followed with 192 and with 320 bits, in the same steps."""
    rough, sharp = follow(_visitor, _G, 80, bits=192), follow(_visitor, _G, 80, bits=320)
    for (time, one), (same, other) in zip(rough, sharp, strict=True):
        if time != same:
            return False
        for a, b in zip(one, other, strict=True):
            for x, y in zip(a.place + a.velocity, b.place + b.velocity, strict=True):
                if not (x.least <= y.least and y.most <= x.most):
                    return False
    return True


@theorem
def a_wrong_motion_is_caught():
    """The same line, followed with gravity stronger by a millionth, leaves the true places."""
    line = _start((1, -1, 0, 0, -1), (1, 0, 0, 0, 0), (1, 1, 0, 0, 1))
    stronger = _G * 4 / 5 * exact("1.000001")
    time, (_, _, right) = list(follow(line, stronger, 40))[-1]
    true = cos((time / quantity("1 s")).value) * _m
    return not agrees(right.place[0], true, within=_m / 10**45)


@theorem
def energy_stays_the_same_inside_the_bounds():
    """Nothing in the steps knows about energy, and the bounds on it still hold the first value."""
    first = energy(_visitor, _G)
    _, now = list(follow(_visitor, _G, 60))[-1]
    return agrees(energy(now, _G), first, within=abs(first) / 10**40)


@theorem
def a_body_that_is_far_and_fast_never_comes_back():
    """It is 20 times as far as the pair is wide, and leaves at 1 m/s, of which it keeps 0.77.

    Steps that know nothing of this rule agree with it for 20 seconds.
    """
    speed = least_speed(_leaving, _G, 2)
    moving = [_raw.body(b.mass, b.place, b.velocity) for b in _leaving]
    path, tick = _raw.follow(moving, _raw.gravity(_G), quantity("0.02 s")), quantity("0.02 s")
    for count in range(1, 1001):
        now = next(path)
        if count % 100 == 0:
            _, far, _ = _pair_and_leaver(now, 2)
            if not keeps_leaving(_leaving, _G, 2, count * tick, far):
                return False
    return exact("0.77") * _speed < speed < exact("0.78") * _speed


@theorem
def a_slow_body_or_one_that_comes_closer_is_not_called_thrown_out():
    """At 0.3 m/s it would fall back, and at -1 m/s it is still on its way in."""
    pair = ((1, "-1/2", 0, 0, "-7/10"), (1, "1/2", 0, 0, "7/10"))
    return all(
        least_speed(_start(*pair, (1, 20, 0, speed, 0)), _G, 2) is None for speed in ("3/10", -1)
    )


@theorem
def fast_bodies_fly_apart():
    """With an energy above zero there is nothing to follow."""
    fast = _start((1, 0, 0, 0, 0), (1, 1, 0, 0, 3), (1, 0, 1, -3, 0))
    return fate(fast, _G).verdict == "flies apart" and not flies_apart(_visitor, _G)


@theorem
def a_visitor_is_thrown_out():
    """A light body comes in at 1 m/s, passes a heavier pair, and leaves for ever at over 1.2."""
    answer = fate(_visitor, _G, 400, bits=192)
    return (
        answer.verdict == "thrown out"
        and answer.leaver == 2
        and answer.speed > exact("1.2") * _speed
    )


@theorem
def bodies_in_a_calm_orbit_are_left_undecided():
    """A far light body circles a pair. It may do so for ever, and no answer is given."""
    calm = _start((1, "-1/2", 0, 0, "-7/10"), (1, "1/2", 0, 0, "7/10"), ("1/1000", 10, 0, 0, "4/9"))
    return fate(calm, _G, 100).verdict == "undecided"


@theorem
def a_run_never_gets_past_a_collision():
    """Two at rest, 1 m apart with G m = 1 each, meet after pi / 4 s, or a little later here.

    The third body, 50 m away, pulls them apart by a few parts in a million.
    """
    falling = _start((1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 50, 0, 0, 0))
    *_, (last, _) = follow(falling, _G, 400)
    return quantity("0.785 s") < last < quantity("0.7855 s")


@theorem
def a_start_that_is_not_exact_is_refused():
    """The state after some steps has bounds. Its middle was once taken as exact, without a word."""
    _, later = list(follow(_visitor, _G, 8))[-1]
    return _refused(later, _G) and _refused(_visitor, _G * sqrt(2))


@theorem
def wrong_units_are_refused():
    """A velocity in m/s^2 was once read as one in m/s."""
    odd = [body(b.mass, b.place, [v / quantity("1 s") for v in b.velocity]) for b in _visitor]
    return _refused(odd, _G) and _refused(_visitor, quantity("1 m^3 kg^-1"))


@theorem
def a_close_pair_next_to_a_far_body_gets_an_answer():
    """These once started over for ever, as sizes were rounded to a share of the whole start."""
    tiny = exact(2) ** -21
    close = _start((1, tiny, 0, 0, 700), (1, -tiny, 0, 0, -700), (1, 1, 0, 10, 0))
    far = _start((1, "-1/2", 0, 0, "-7/10"), (1, "1/2", 0, 0, "7/10"), (1, 10**6, 0, 1, 0))
    answers = [fate(close, _G, 200), fate(far, _G, 200)]
    return all(a.verdict == "thrown out" and a.leaver == 2 and a.bits <= 432 for a in answers)


@theorem
def a_fall_into_a_collision_ends_undecided():
    """More bits follow the fall further, and it still ends when the steps run out."""
    falling = _start((1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 50, 0, 0, 0))
    answer = fate(falling, _G, 200)
    return answer.verdict == "undecided" and quantity("0.785 s") < answer.time < quantity("0.786 s")


@theorem
def a_known_offset_stays_inside_the_bounds():
    """One start is moved by a known bit, and the bounds of the other are told so and must hold it.

    Rounding is far below this offset, so only the rule for how an error grows can keep it inside.
    """
    for rows, shift in (
        (((1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 50, 0, 0, 0)), exact(10) ** -20),
        (
            ((1, "-1/2", 0, 0, "-7/10"), (1, "1/2", 0, 0, "7/10"), (1, 3, 1, -1, 0)),
            exact(10) ** -12,
        ),
    ):
        one, other = _start(*rows), _start(*rows)
        x, y = other[0].place
        other[0] = body(other[0].mass, (x + shift * _m, y), other[0].velocity)
        run = _Run(one, _G, 256)
        true = _Run(other, _G, 384, like=run)
        offset = (shift * _m / run.length).value
        run.off += run._together([_up(offset.numerator << run.unit, offset.denominator), 0, 0])
        for _ in range(40):
            # Both take the same step, which is short enough for each and has few digits.
            longest = min(exact(r._plan()[3]) / (1 << r.fine) for r in (run, true))
            longest = _short(longest * exact("0.99"))
            run.step(longest)
            true.step(longest)
            if run.clock() != true.clock():
                return False
            for i in range(3):
                for mine, its, gap in (
                    (run.places[i], true.places[i], run.off + true.off),
                    (run.speeds[i], true.speeds[i], run.slip + true.slip),
                ):
                    allowed = exact(gap * run.lightness[i]) / (1 << (run.fine + run.unit))
                    for a, b in zip(mine, its, strict=True):
                        if abs(exact(a) / (1 << run.bits) - exact(b) / (1 << true.bits)) > allowed:
                            return False
    return True


# Two that circle, and a third that swings up and down through the middle of them.
_mirrored = [
    body(_kg, [x * _m for x in place], [v * _speed for v in velocity])
    for place, velocity in (
        ((1, 0, 0), (0, 1, 0)),
        ((-1, 0, 0), (0, -1, 0)),
        ((0, 0, 0), (0, 0, exact("1/2"))),
    )
]


@theorem
def bodies_that_mirror_each_other_stay_together():
    """Here E = -17/12 and c = 2, so the third is never further than 96/65 m from the others.

    Followed for 200 steps, it stays inside that, and gets over two thirds as far.
    """
    answer = fate(_mirrored, _G)
    furthest = 0 * _m
    for _, (one, _, third) in follow(_mirrored, _G, 200):
        away = _length(_between(one.place, third.place))
        if not away < answer.within:
            return False
        furthest = away if furthest < away else furthest
    return (
        answer.verdict == "stays together"
        and agrees(answer.within, exact("96/65") * _m)
        and furthest > exact("2/3") * answer.within
    )


@theorem
def nearly_mirrored_or_too_lively_bodies_are_not_called_together():
    """A nudge of one part in 10^30 breaks the mirror, and at 3 m/s the third one has too much."""
    one, other, third = _mirrored
    nudged = body(_kg, [_m * (1 + exact(10) ** -30), 0 * _m, 0 * _m], one.velocity)
    fast = body(_kg, third.place, [0 * _speed, 0 * _speed, 3 * _speed])
    still = body(_kg, one.place, [0 * _speed] * 3), body(_kg, other.place, [0 * _speed] * 3)
    return all(
        longest_reach(start, _G) is None
        for start in ([nudged, other, third], [one, other, fast], [*still, third])
    )


# --- Inside a step. ---


def _numbers_of(run, bits):
    """Every series of the next step of `run`, from the same numbers but worked out with `bits`."""
    finer = _Run(run.bodies, _G, run.unit)
    finer.bits, finer.fine, more = bits, run.fine, bits - run.bits
    finer.places = [[x << more for x in place] for place in run.places]
    finer.speeds = [[v << more for v in speed] for speed in run.speeds]
    order = run.bits // 2 + 2
    places, speeds = finer._series(run._plan()[3], order)
    found = [series for parts in places + speeds for series in parts]
    for i, j in _PAIRS:
        pull = _Pull(bits, len(places[0]))
        for n in range(order):
            pull.next(
                [
                    (b.numbers[n] - a.numbers[n], a.errors[n] + b.errors[n])
                    for a, b in zip(places[i], places[j], strict=True)
                ]
            )
        found += [pull.square, pull.cube]
    return found


def _some_states():
    """Runs at moments that are calm, close, and fast, with masses that are alike and not."""
    falling = ((1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 50, 0, 0, 0))
    uneven = ((1, 0, 0, 0, 0), ("1/1000", 1, 0, 0, 1), ("1/7", "-5/3", 2, "1/3", "-1/5"))
    fast = ((1, 0, 0, 5, 1), (1, 1, 0, -5, 0), (3, 0, 4, 0, -7))
    for rows, counts in ((falling, (0, 30)), (uneven, (0, 8)), (fast, (0, 4))):
        run = _Run(_start(*rows), _G, 192)
        for count in range(counts[-1] + 1):
            if count in counts:
                yield run
            run.step()


@theorem
def each_coefficient_is_within_its_error():
    """The same numbers are expanded with 192 bits and with 400 more, and every coefficient agrees.

    They are those of the places, the speeds, the square of each distance, and 1 / distance^3. A
    bound on one of them that is too small is far below the bounds after the step, so the other
    theorems do not see it.
    """
    for run in _some_states():
        more = 400
        pairs = zip(_numbers_of(run, run.bits), _numbers_of(run, run.bits + more), strict=True)
        for rough, sharp in pairs:
            for x, e, y, f in zip(
                rough.numbers, rough.errors, sharp.numbers, sharp.errors, strict=True
            ):
                if abs((x << more) - y) > (e << more) + f:
                    return False
    return True


@theorem
def no_coefficient_is_above_the_bound_of_cauchy():
    """Coefficient k of a place or a speed is at most (greatest change within `reach`) / reach^k.

    What is cut off at the end of a step is bounded by this. A `reach` that is 4 times too long is
    caught here. One that is twice too long is not, as the bound has room.
    """
    for run in _some_states():
        _, pulls, reach, step = run._plan()
        fine, down = run.fine, run.bits - run.fine
        series = run._series(step, run.bits // 2 + 2)
        for i in range(3):
            pace = (_root(sum(v * v for v in run.speeds[i])) >> down) + 2
            turn = _up(pulls[i] * reach, 1 << fine)
            moved = _up((pace + turn) * reach, 1 << fine)
            for parts, change in zip((series[0][i], series[1][i]), (moved, turn), strict=True):
                allowed = exact(change << down)
                for k in range(1, len(parts[0].numbers)):
                    allowed = allowed * step / reach
                    size = _root(sum(s.numbers[k] ** 2 for s in parts))
                    if size > allowed + sum(s.errors[k] for s in parts):
                        return False
    return True


def _weighted(run, mine, its, true):
    """The square of what `off` or `slip` bounds, in their units, between two runs."""
    total = 0
    for p, a, b in zip(run.pulls, mine, its, strict=True):
        for x, y in zip(a, b, strict=True):
            gap = exact(x) / (1 << run.bits) - exact(y) / (1 << true.bits)
            total += p * (gap * (1 << run.unit)) ** 2
    return total


@theorem
def an_offset_of_a_closing_pair_stays_inside_the_bounds():
    """Two equal bodies rush together. In the second run each starts, or moves, a known bit apart.

    This is the worst case of the rule for how an error grows. It takes the distance to be up to
    17/256 shorter than at the start of the step, and the pair does come closer. So a bound that
    leaves that out, or a term of cosh or sinh, is caught here.
    """
    rows = ((1, 0, 0, 2, 0), (1, 1, 0, -2, 0), ("1/1000", 50, 0, 0, 0))
    bit = exact(10) ** -20
    for push, kick in ((bit, 0), (0, bit)):
        one, other = _start(*rows), _start(*rows)
        for k, sign in ((0, -1), (1, 1)):
            (x, y), (u, v) = other[k].place, other[k].velocity
            place, velocity = (x + sign * push * _m, y), (u + sign * kick * _speed, v)
            other[k] = body(other[k].mass, place, velocity)
        run = _Run(one, _G, 256)
        true = _Run(other, _G, 384, like=run)
        far = _weighted(run, run.places, true.places, true)
        fast = _weighted(run, run.speeds, true.speeds, true)
        run.off += _root(_up(far.numerator, far.denominator)) + 1
        run.slip += _root(_up(fast.numerator, fast.denominator)) + 1
        for _ in range(4):
            longest = min(exact(r._plan()[3]) / (1 << r.fine) for r in (run, true))
            longest = _short(longest * exact("0.99"))
            run.step(longest)
            true.step(longest)
            far = _weighted(run, run.places, true.places, true)
            fast = _weighted(run, run.speeds, true.speeds, true)
            if far > (run.off + true.off) ** 2 or fast > (run.slip + true.slip) ** 2:
                return False
    return True
