"""Three tests that need no time limit: all part, one leaves a loose pair, and a pair never hits.

A part of `general_theorem.chem.py`. Each test looks at one moment of the motion. A yes is for ever,
and each is shown here for every case. `leaves_sooner` of `tree_escapes_sooner.chem.py` covers a
body that leaves two that are bound to each other. What was missing:

| Test | What a yes says | Which motions it is for |
| --- | --- | --- |
| `all_part` | Every distance grows for ever, so no two ever hit. | All three fly apart. |
| `leaves_a_loose_pair` | One leaves for good, unless two of them hit. | Two that hardly hold. |
| `never_this_near` | After one has left, the other two never come within d. | Two that are bound. |

**Why each is found some day.** Far apart, gravity is weak, and what it can still take adds up to
less and less. Each test compares that with what there is to spare. So when the motion has something
to spare, the test says yes from some time on: see the theorems that end in `found_some_day`.

**What is joined by hand,** by reading: that the code computes these formulas, and that the facts in
`throughout` are Newton's gravity, for which each docstring gives the few lines that it takes.
"""

from fractions import Fraction

from chemlean import *

_fates = use("three_body_fates")
_sooner = use("tree_escapes_sooner")

_PAIRS = ((0, 1), (0, 2), (1, 2))

# --- The tests, as code. All arithmetic is on bounds, and each is made for the worst ends. ---


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def _arrow(a, b):
    return [y - x for x, y in zip(a, b, strict=True)]


def all_part(bodies, strength):
    """The speeds at which the three distances will always grow, or `None` if this does not show it.

    With r and s the length of a pair and how fast it grows, and w = s / 2, it asks for each pair

        s > w + G (m1 + m2) / (w r) + G m3 / (w' r') + G m3 / (w'' r'')

    where m3 is the other body, and ' and '' are the two pairs that it is in.
    """
    sizes, slow = [], []
    for i, j in _PAIRS:
        apart = _arrow(bodies[i].place, bodies[j].place)
        pace = _arrow(bodies[i].velocity, bodies[j].velocity)
        size = sqrt(_dot(apart, apart))
        growing = _dot(apart, pace) / size
        if not growing.least > 0:
            return None
        sizes.append(size)
        slow.append(growing / 2)
    share = [1 / (w * r) for w, r in zip(slow, sizes, strict=True)]
    for k, (i, j) in enumerate(_PAIRS):
        third = bodies[3 - i - j].mass
        others = sum(x for n, x in enumerate(share) if n != k)
        lost = strength * ((bodies[i].mass + bodies[j].mass) * share[k] + third * others)
        if not (slow[k] - lost).least > 0:
            return None
    return tuple(slow)


def _seen(bodies, leaver):
    """The masses m1, m2, and m3, the arrows r and v of the pair, and R and R' of the leaver."""
    one, other = (b for i, b in enumerate(bodies) if i != leaver)
    third, pair = bodies[leaver], one.mass + other.mass

    def out(name):
        x, y, z = (getattr(b, name) for b in (one, other, third))
        return [c - (one.mass * a + other.mass * b) / pair for a, b, c in zip(x, y, z, strict=True)]

    away, pace = out("place"), out("velocity")
    far = sqrt(_dot(away, away))
    apart = _arrow(one.place, other.place)
    passing = _arrow(one.velocity, other.velocity)
    return (one.mass, other.mass, third.mass), apart, passing, far, _dot(away, pace) / far


def leaves_a_loose_pair(bodies, strength, leaver, total):
    """A speed that `leaver` keeps as it leaves, though the other two may part too, or `None`.

    The pair is held below A + u t, for a u that the energy allows, and the leaver outruns that. For
    a share of R' as w, with B = E - n w^2 / 2 or 0 if that is less, and m = m1 m2 / (m1 + m2):

        u^2 = 2 (B + G m1 m2 / A) / m,   u < w,   R'^2 >= w^2 + 2 (w / (w - u)) G M / (R - A)
    """
    (m1, m2, m3), apart, _, far, leaving = _seen(bodies, leaver)
    near, inner = sqrt(_dot(apart, apart)), m1 + m2
    if not near.most < far.least or not leaving.least > 0:
        return None
    every, light = inner + m3, m1 * m2 / inner
    share = m3 * inner / every
    for reach in (far / 4, far / 16, far / 64, near * 2, near * 9 / 8):
        if not (near.most < reach.least and reach.most < far.least):
            continue
        for k in range(1, 8):
            # The nearer w is to R', the less the pair can have. How near it has to be depends on
            # how light the pair is, which is why the step is in units of m / (m + n).
            slow = leaving * (1 - light / (light + share) / 2**k)
            spare = total - share * slow**2 / 2
            held = strength * m1 * m2 / reach
            spread = sqrt(2 * (held + spare if spare.least > 0 else held + _above(spare)) / light)
            if not spread.most < slow.least:
                continue
            lost = 2 * slow / (slow - spread) * strength * every / (far - reach)
            if (leaving**2 - slow**2 - lost).least > 0:
                return slow
    return None


def _above(x):
    """A bound from 0 up to the most that `x` can be, or 0 if `x` can not be above 0."""
    if x.most <= 0:
        return Quantity(Fraction(0), x.dimension)
    half = x.most / 2
    return Quantity.bounded(half, x.dimension, half)


def never_this_near(bodies, strength, leaver, size, total):
    """A length that the two that stay never get past, if they never come within `size`, or `None`.

    For an A and a w of `leaves_sooner`, with L = R - A, g = G (m1 + m2), and c and h the spin and
    the energy of the pair for each unit of its mass, it works out what they can become:

        c is never below  p = c - G m3 A^2 / (w L^2)
        h is never above  q = h + G m3 sqrt(2 g A) / (w L^2)

    and asks for p > 0, q < 0, and 2 q d^2 + 2 g d < p^2. It asks for L > d too, for the leaver.
    """
    (m1, m2, m3), apart, passing, far, _ = _seen(bodies, leaver)
    near, pull = sqrt(_dot(apart, apart)), strength * (m1 + m2)
    if not near.least > size.value:
        return None
    level = _dot(passing, passing) / 2 - pull / near
    turn = _dot(apart, apart) * _dot(passing, passing) - _dot(apart, passing) ** 2
    if not turn.least > 0 or not level.most < 0:
        return None
    spin = sqrt(turn)
    for reach, slow in _sooner.every_hold(bodies, strength, leaver, total):
        room = far - reach
        fading = strength * m3 / (slow * room**2)
        least = spin - fading * reach**2
        most = level + fading * sqrt(2 * pull * reach)
        if not (room.least > size.value and least.least > 0 and most.most < 0):
            continue
        if (2 * most * size**2 + 2 * pull * size - least**2).most < 0:
            return reach
    return None


# --- 1. All three part. ---

_r = [unknown(f"r{k}", "m") for k in (1, 2, 3)]
_s = [unknown(f"s{k}", "m/s") for k in (1, 2, 3)]
_a = [unknown(f"a{k}", "m/s^2") for k in (1, 2, 3)]
_w = [unknown(f"w{k}", "m/s", above=0) for k in (1, 2, 3)]
_first = [unknown(f"r{k} at the start", "m", above=0) for k in (1, 2, 3)]
_own = [unknown(f"G (m + m') of {k}", "m^3 s^-2", above=0) for k in (1, 2, 3)]
_other = [unknown(f"G m'' of {k}", "m^3 s^-2", above=0) for k in (1, 2, 3)]


_parting = [
    x == quantity(f"{n} {unit}")
    for rows, n, unit in (
        (_r, 10, "m"),
        (_first, 10, "m"),
        (_s, 3, "m/s"),
        (_w, 1, "m/s"),
        (_a, 0, "m/s^2"),
        (_own, 1, "m^3 s^-2"),
        (_other, 1, "m^3 s^-2"),
    )
    for x in rows
]


def _two(k):
    return [n for n in range(3) if n != k]


@theorem
def distances_that_outrun_gravity_grow_for_ever():
    """If `all_part` says yes at some moment, each distance grows faster than its w from then on.

    For a pair with the arrow x, r'' = |x'|^2 / r - (x.x')^2 / r^3 + x.x'' / r, and the first two
    are at least 0 together. x'' is the pull of the two on each other, G (m + m') / r^2, and that of
    the third on each, G m'' / r'^2 and G m'' / r''^2. So r'' is at least minus the sum of the
    sizes. That is what `throughout` says.

    While r' > w, the term G (m + m') / (w r) shrinks at least as fast as the pull slows r'. So
    s less the three terms never falls. It is above w at the start, and so for ever.
    """
    with given(*[r > 0 for r in _r]):
        fading = [
            _s[k] - _own[k] / (_w[k] * _r[k]) - sum(_other[k] / (_w[n] * _r[n]) for n in _two(k))
            for k in range(3)
        ]
        pulls = [
            _a[k] + _own[k] / _r[k] ** 2 + sum(_other[k] / _r[n] ** 2 for n in _two(k))
            for k in range(3)
        ]
        return lasts(
            [(_r[k], _s[k]) for k in range(3)] + [(_s[k], _a[k]) for k in range(3)],
            always=[r > 0 for r in _r] + [s > w for s, w in zip(_s, _w, strict=True)],
            never_falls=[r >= f for r, f in zip(_r, _first, strict=True)]
            + [x >= w for x, w in zip(fading, _w, strict=True)],
            throughout=[p >= 0 for p in pulls],
            example=_parting,
        )


# --- 2. One leaves a loose pair. ---

_pull = unknown("G M", "m^3 s^-2", above=0)
_inner = unknown("G m1 m2", "kg m^3 s^-2", above=0)
_share, _light = unknown("n", "kg", above=0), unknown("m", "kg", above=0)
_energy, _more = unknown("E", "kg m^2 s^-2"), unknown("B", "kg m^2 s^-2")
_speed, _gain = unknown("R'", "m/s"), unknown("R''", "m/s^2")
# How far the leaver is ahead of the cover z: R - z, so that R is the sum of the two.
_ahead, _cover = unknown("R - z", "m"), unknown("z", "m")
_within, _within_rate = unknown("r", "m"), unknown("r'", "m/s")
_gap = unknown("e", "m")
_slow, _spread = unknown("w", "m/s", above=0), unknown("u", "m/s", above=0)
_reach, _times = unknown("A", "m", above=0), unknown("k", above=0)
_ahead_first = unknown("R - A at the start", "m", above=0)
_ring_first = unknown("A^2 - r^2 at the start", "m^2", above=0)
_loose = [
    x == quantity(text)
    for x, text in (
        (_ahead, "98 m"),
        (_speed, "3 m/s"),
        (_gain, "0 m/s^2"),
        (_cover, "2 m"),
        (_spread, "0.5 m/s"),
        (_within, "1 m"),
        (_within_rate, "0 m/s"),
        (_gap, "99 m"),
        (_slow, "1 m/s"),
        (_reach, "2 m"),
        (_times, "2"),
        (_pull, "1 m^3 s^-2"),
        (_ahead_first, "98 m"),
        (_ring_first, "3 m^2"),
    )
]


@theorem
def the_cover_outgrows_the_pair():
    """(r r')^2 <= (2 / m) (B r^2 + G m1 m2 r), r <= z, z >= A, and u^2 as tested: r r' <= z u.

    So z^2 - r^2 never falls while r <= z, where z = A + u t.
    """
    r, z, q = unknown("r", "m", above=0), unknown("z", "m", above=0), unknown("r r'", "m^2/s")
    with given(
        _more >= 0,
        r <= z,
        z >= _reach,
        _light * _spread**2 / 2 >= _more + _inner / _reach,
        _light * q**2 / 2 <= _more * r**2 + _inner * r,
    ):
        wide = show(_inner * z <= _inner / _reach * z**2)
        flat = show(
            _more * r**2 + _inner * r <= _more * z**2 + _inner * z,
            using=[_more * r**2 <= _more * z**2],
        )
        square = show(
            _light * q**2 / 2 <= _light * (z * _spread) ** 2 / 2,
            using=[
                _inner * z <= _inner / _reach * z**2,
                _more * r**2 + _inner * r <= _more * z**2 + _inner * z,
                z**2 * (_light * _spread**2 / 2) >= z**2 * (_more + _inner / _reach),
            ],
        )
        return wide and flat and square and show(q <= z * _spread)


@theorem
def a_leaver_that_outruns_the_cover_gains_on_it():
    """R' > w and k (w - u) >= w give k (R' - u) >= R'. So 2 k G M / (R - z) pays for the pull."""
    with given(_speed >= _slow, _times * (_slow - _spread) >= _slow, _times >= 1):
        return show(_times * (_speed - _spread) >= _speed)


@theorem
def a_leaver_outruns_a_loose_pair_for_ever():
    """If `leaves_a_loose_pair` says yes, then R' > w and r < A + u t from then on.

    `throughout`, from `for_ever_after` (e is the distance to the nearer one of the pair):
    R'' >= -G M / e^2 and e >= R - r. And r r' <= z u, which is `the_cover_outgrows_the_pair`. Its
    bound on r r' is the energy: m r'^2 / 2 <= E - n R'^2 / 2 + n G M / e + G m1 m2 / r, where
    R'^2 >= w^2 + 2 k G M / (R - z) with k >= 1 and e >= R - z make the first three at most
    E - n w^2 / 2, and so at most B. That uses only what is kept here up to that moment.
    """
    with given(
        _ahead > 0,
        _gap > 0,
        _slow > _spread,
        _times * (_slow - _spread) >= _slow,
        _times >= 1,
        example=_loose,
    ):
        return lasts(
            [
                (_ahead, _speed - _spread),
                (_speed, _gain),
                (_cover, _spread),
                (_within, _within_rate),
            ],
            always=[_ahead > 0, _speed > _slow, _within < _cover],
            never_falls=[
                _ahead >= _ahead_first,
                _speed**2 - 2 * _times * _pull / _ahead >= _slow**2,
                _cover**2 - _within**2 >= _ring_first,
                _cover >= _reach,
            ],
            throughout=[
                _within > 0,
                _gap >= _ahead + _cover - _within,
                _gain + _pull / _gap**2 >= 0,
                _within * _within_rate <= _cover * _spread,
            ],
            using=[
                _times * (_speed - _spread) >= _speed,
                _gap >= _ahead,
                _pull / _ahead**2 >= _pull / _gap**2,
                _gain + _pull / _ahead**2 >= 0,
                _speed * (_gain + _pull / _ahead**2) >= 0,
                _times * (_speed - _spread) * (_pull / _ahead**2) >= _speed * (_pull / _ahead**2),
            ],
            example=_loose,
        )


@theorem
def the_energy_leaves_the_pair_at_most_B():
    """E - n R'^2 / 2 + n G M / e <= B, from R'^2 >= w^2 + 2 k G M / L with k >= 1 and e >= L."""
    room, gap = unknown("L", "m", above=0), unknown("e", "m", above=0)
    with given(
        _times >= 1,
        gap >= room,
        _more >= _energy - _share * _slow**2 / 2,
        _speed**2 >= _slow**2 + 2 * _times * _pull / room,
    ):
        return show(
            _energy - _share * _speed**2 / 2 + _share * _pull / gap <= _more,
            using=[
                _share * _speed**2 >= _share * (_slow**2 + 2 * _times * _pull / room),
                _share * _pull / gap <= _share * _pull / room,
                _share * _pull / room <= _times * _share * _pull / room,
            ],
        )


# --- 3. The pair that is left never hits. ---

_third = unknown("G m3", "m^3 s^-2", above=0)
_hold = unknown("g", "m^3 s^-2", above=0)
_spin, _spin_rate = unknown("c", "m^2/s"), unknown("c'", "m^2 s^-2")
_level, _level_rate = unknown("h", "m^2 s^-2"), unknown("h'", "m^2 s^-3")
_room, _room_rate = unknown("L", "m"), unknown("L'", "m/s")
_root = unknown("S", "m^2/s", above=0)
_low, _high = unknown("p", "m^2/s", above=0), unknown("-q", "m^2 s^-2", above=0)
_near = unknown("d", "m", above=0)


@theorem
def the_spin_and_energy_of_the_pair_settle():
    """After `leaves_sooner` said yes with A and w: c >= p and h <= q for ever, with p and q tested.

    The leaver pulls the two of the pair almost alike. The difference f is at most 2 G m3 r / L^3:
    the pull G m3 / y^2 changes with place by at most 2 G m3 / y^3, and all places between the two
    are at least L = R - A from the leaver. And r < A, L' >= w for ever, by `the_sooner_tests_last`.

    - c = |x x x'| changes by at most r |f|, so c' >= -2 G m3 A^2 / L^3.
    - h = |x'|^2 / 2 - g / r changes by x'.f, at most |x'| r 2 G m3 / L^3. While h < 0,
      (r |x'|)^2 = 2 h r^2 + 2 g r is below 2 g A = S^2. So h' <= 2 G m3 S / L^3.

    Those are the facts in `throughout`. The second asks that h < 0, which is kept here.
    """
    with given(_room > 0):
        return lasts(
            [(_spin, _spin_rate), (_level, _level_rate), (_room, _room_rate)],
            always=[_room > 0, _level < 0],
            never_falls=[
                _room >= unknown("L at the start", "m", above=0),
                _spin - _third * _reach**2 / (_slow * _room**2) >= _low,
                -_level - _third * _root / (_slow * _room**2) >= _high,
            ],
            throughout=[
                _room_rate >= _slow,
                _spin_rate + 2 * _third * _reach**2 / _room**3 >= 0,
                -_level_rate + 2 * _third * _root / _room**3 >= 0,
            ],
        )


@theorem
def a_pair_with_this_much_spin_is_never_d_apart():
    """(r r')^2 = 2 h r^2 + 2 g r - c^2. At r = d that would be below 0, if the last test says yes.

    So r is never d. It is above d at the start and has no jumps, so it stays above.
    """
    with given(_spin >= _low, _level <= -_high, 2 * _hold * _near < _low**2 + 2 * _high * _near**2):
        return show(
            2 * _level * _near**2 + 2 * _hold * _near - _spin**2 < 0,
            using=[_spin**2 >= _low**2, _level * _near**2 <= -_high * _near**2],
        )


@theorem
def the_square_of_r_r_is_what_is_said():
    """(x.x')^2 = r^2 |x'|^2 - |x x x'|^2, in three directions. And r^2 |x'|^2 = 2 h r^2 + 2 g r."""
    x = [unknown(f"x{k}", "m") for k in range(3)]
    v = [unknown(f"v{k}", "m/s") for k in range(3)]
    turn = sum((x[a] * v[b] - x[b] * v[a]) ** 2 for a, b in _PAIRS)
    r = unknown("r", "m", above=0)
    pace = unknown("|x'|^2", "m^2 s^-2")
    h = pace / 2 - _hold / r
    return show(_dot(x, v) ** 2 == _dot(x, x) * _dot(v, v) - turn) and show(
        r**2 * pace == 2 * h * r**2 + 2 * _hold * r
    )


# --- 4. Each test says yes some day, if there is something to spare. ---


@theorem
def three_that_part_are_found_some_day():
    """If each distance grows at b or more, and is b t / 2 or more, `all_part` says yes in the end.

    The three lengths grow as a straight line in time, with three speeds above 0, so some b will do
    for all from some time on. Then w = s / 2 is at least b / 2, and w r at least b^2 t / 4. With C
    for the sum of the three pulls, what is lost is at most 4 C / (b^2 t). From t = 8 C / b^3 on it
    is below w.
    """
    b, t, c = (
        unknown("b", "m/s", above=0),
        unknown("t", "s", above=0),
        unknown("C", "m^3 s^-2", above=0),
    )
    with given(b**3 * t > 8 * c):
        return show(b / 2 - 4 * c / (b**2 * t) > 0)


@theorem
def a_leaver_of_a_loose_pair_is_found_some_day():
    """If the pair has no speed to spare, `leaves_a_loose_pair` says yes in the end.

    The leaver tends to a speed V, which is 1 here, as all speeds can be measured by it. The pair
    grows slower than time, and slows down to nothing. So E = n / 2 exactly. Take w = R' (1 - e)
    with e = (m / (m + n)) / 32, which is k = 5 in the test. From some time on R' is within e / 4 of
    1, and for A = R / 64 the pull G m1 m2 / A is at most m / 128, and r < A.

    Then B is at most m / 24, so u^2 is below w^2 / 4, and w / (w - u) below 2. And R'^2 - w^2 is at
    least e, while 4 G M / (R - A) falls below that.
    """
    m, n = unknown("m", above=0), unknown("n", above=0)
    e, speed = unknown("e", above=0), unknown("R'", above=0)
    w = speed * (1 - e)
    with given(e <= Fraction(1, 32), speed >= 1 - e / 4, speed <= 1 + e / 4):
        slow = show(speed * (1 - e) >= 1 - 5 * e / 4)
        low = show(w**2 >= 1 - 5 * e / 2, using=[speed * (1 - e) >= 1 - 5 * e / 4])
        some = show(speed**2 - w**2 >= e, using=[speed**2 >= 1 - e / 2, 2 - e >= Fraction(63, 32)])
    with given(32 * e * (m + n) <= m, w**2 >= 1 - 5 * e / 2):
        spare = show(n / 2 - n * w**2 / 2 <= m / 24, using=[n * w**2 >= n * (1 - 5 * e / 2)])
    spread, square = unknown("u^2"), unknown("w^2")
    with given(m * spread <= 2 * (m / 24 + m / 128), e <= Fraction(1, 32), square >= 1 - 5 * e / 2):
        held = show(spread < square / 4, using=[spread <= Fraction(19, 192)])
    return slow and low and some and spare and held


@theorem
def what_a_far_leaver_can_still_do_is_as_small_as_asked():
    """G m3 A^2 / (w L^2) is below any margin above 0 once L is great enough, for a bounded A.

    That is all that is shown here: a number G m3 A^2 / w, and an L that grows. So p and q come as
    near to c and h as asked, **if A stays below some size as R grows**.

    **Which A.** `never_this_near` does not keep one A. At each check `every_hold` gives it A afresh,
    and for A = j R / 32 the loss G m3 A^2 / (w L^2) tends to G m3 (j / (32 - j))^2 / w, and not to
    0. Only A = k r / 8, with k up to 32, stays bounded as R grows, and it is at most 4 r.

    **What is still missing,** by reading. Once one has left two that are bound, they tend to an
    ellipse with a semi-major axis a, and the greatest distance 2 a (1 + something small). A has to
    be above that, or r < A would not last. A = 4 r is, only at a moment with 4 r > 2 a. The pair
    is at r > a / 2 for more than half of each turn, so there are such moments in every turn. But
    that the check is made at one of them is not shown: checks come every few steps, and nothing
    here bounds the length of a step by a part of a turn. If it is made, and the test passes
    (it also asks for K > G m1 m2 / A, which is the same as A > 2 a up to small terms), then c and h
    tend to numbers, with 2 h d^2 + 2 g d < c^2 for those, which has something to spare, and is
    found. A change of the code that makes it plain is a trial length that depends on the pair's
    own energy: A just above g / (-h), as 2 a = g / (-h).
    """
    size, margin = unknown("G m3 A^2 / w", above=0), unknown("margin", above=0)
    room = unknown("L", above=0)
    with given(room >= 1, room * margin > size):
        return show(size / room**2 < margin, using=[room**2 * margin >= room * margin])


# --- 5. Some starts. ---

_m, _s, _kg = quantity("1 m"), quantity("1 s"), quantity("1 kg")
_G = quantity("1 m^3 kg^-1 s^-2")


def _start(*rows):
    return [
        _fates.body(
            exact(mass) * _kg, [exact(x) * _m for x in place], [exact(v) * _m / _s for v in pace]
        )
        for mass, place, pace in rows
    ]


@theorem
def three_fast_ones_part_and_slow_ones_may_not():
    """Corners of a triangle 10 m wide, outward at 2 m/s or at 1/2 m/s, or inward."""

    def corners(v):
        return _start((1, (0, 10), (0, v)), (1, (9, -5), (v, -v / 2)), (1, (-9, -5), (-v, -v / 2)))

    found = all_part(corners(exact(2)), _G)
    return (
        found is not None
        and min(x.least for x in found) > 1
        and all_part(corners(exact("1/2")), _G) is None
        and all_part(corners(exact(-2)), _G) is None
    )


def _loose_pair(v, pace):
    """Two of mass 1 that part with a speed of `pace`, 10 m apart, and one at 5000 m, at v."""
    return _start((1, (0, -5), (0, -pace / 2)), (1, (0, 5), (0, pace / 2)), (1, (5000, 0), (v, 0)))


@theorem
def a_loose_pair_is_outrun_only_by_a_fast_one():
    """2 / 10 = v^2 / 4 is a pair with no speed to spare, so v is about 0.632. Here it has 0.633.

    `leaves_sooner` wants a pair that is bound, and finds nothing. At 1/10 m/s the third is too slow
    for either.
    """

    def ask(v, test):
        bodies = _loose_pair(exact(v), exact("0.633"))
        return test(bodies, _G, 2, _fates.energy(bodies, _G))

    return (
        ask(3, leaves_a_loose_pair) is not None
        and ask(3, _sooner.leaves_sooner) is None
        and ask("1/10", leaves_a_loose_pair) is None
    )


@theorem
def the_pair_that_is_left_is_judged_by_its_nearest_point():
    """Two of mass 1 at 1 m and 1 m/s across: e = 1/2, so they come as near as 1/3 m.

    With a third at 1000 m they never come within 0.33 m, and that is found. For 0.34 m it is not.
    """
    bodies = _start(
        (1, (0, "-1/2"), ("-1/2", 0)), (1, (0, "1/2"), ("1/2", 0)), (1, (1000, 0), (3, 0))
    )
    total = _fates.energy(bodies, _G)
    ask = lambda size: never_this_near(bodies, _G, 2, exact(size) * _m, total)  # noqa: E731
    return ask("0.33") is not None and ask("0.34") is None
