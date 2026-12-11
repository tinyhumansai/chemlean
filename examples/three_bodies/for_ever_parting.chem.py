"""Three tests that need no time limit: all part, one leaves a loose pair, and a pair never hits.

A part of `general_theorem.chem.py`. Each test looks at one moment of the motion. A yes is for ever,
and each is shown here for every case. `leaves_sooner` of `tree_escapes_sooner.chem.py` covers a
body that leaves two that are bound to each other. What was missing:

| Test | What a yes says | Which motions it is for |
| --- | --- | --- |
| `all_part` | Every distance grows for ever, so no two ever hit. | All three fly apart. |
| `leaves_a_loose_pair` | One leaves for good, unless the other two hit. | Two that hardly hold. |
| `never_this_near` | After one has left, the other two never come within d. | Two that are bound. |

**Why each is found some day.** Far apart, gravity is weak, and what it can still take adds up to
less and less. Each test compares that with what there is to spare. So when the motion has something
to spare, the test says yes from some time on: see the theorems `..._is_found_some_day`.

**What is joined by hand,** by reading: that the code computes these formulas, and that the facts in
`throughout` are Newton's gravity, for which each docstring gives the few lines that it takes.
"""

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
    """`x` if it may be above 0, with its lower end cut at 0, and 0 if it can not be."""
    if x.most <= 0:
        return 0 * x
    return abs(x)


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
    """If `leaves_a_loose_pair` says yes, then R' >= w and r < A + u t from then on.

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
            always=[_ahead > 0, _speed > _spread, _within < _cover],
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
                _speed**2 >= _slow**2,
                _speed >= _slow,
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
