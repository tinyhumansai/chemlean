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

**Every join in this file, and how it is made.** "Checked" means that a prover checked that the
second theorem is given what the first one shows (`show(..., using=[theorem])`, or `joined`).

| # | What is used | Where it is needed | How |
| --- | --- | --- | --- |
| 1 | `the_energy_that_the_leaver_leaves_the_pair_is_at_most_B` | given of `the_pair_moves_at_most_as_fast_as_the_energy_allows` | checked, in `the_invariants_give_r_r_prime_at_most_z_u` |
| 2 | `the_pair_moves_at_most_as_fast_as_the_energy_allows` | given of `the_cover_outgrows_the_pair` | checked, in the same |
| 3 | `the_cover_outgrows_the_pair`: r r' <= z u | `throughout` of `a_leaver_outruns_a_loose_pair_for_ever` | **the circle**, below |
| 4 | the facts of gravity of 1 to 3, and the facts that `lasts` keeps | givens of the lemmas in 1 to 3 | checked: both are made from `_loose_claims` |
| 5 | `a_leaver_that_outruns_the_cover_gains_on_it` | `using` of the same `lasts` | by reading: the same formula is written there |
| 6 | the three theorems on |f| | `the_leaver_pulls_the_two_of_the_pair_almost_alike` | checked |
| 7 | `the_leaver_pulls_the_two_of_the_pair_almost_alike` | `throughout` of `the_spin_and_energy_of_the_pair_settle` | by reading: `lasts` takes claims in `using`, and not theorems |
| 8 | `tree_escapes_sooner.the_sooner_tests_last`: r < A, R'^2 >= w^2 + ... | `throughout` of the same: r < A and L' >= w | by reading, see below |
| 9 | `the_spin_and_energy_of_the_pair_settle`: c >= p, h <= q | given of `a_pair_with_this_much_spin_is_never_d_apart` | checked by `joined`, in `the_pair_that_is_left_is_never_d_apart_by_what_settles` |
| 10 | `the_square_of_r_r_is_what_is_said`, and 9 | that r never is d | by reading: r has no jumps, so a path from r > d to r < d meets d |
| 11 | `the_length_from_the_energy_passes_in_the_end` | that `every_hold` of `tree_escapes_sooner` finds A | by reading: the code computes these formulas |
| 12 | the tests as code | the formulas in the theorems | by reading |
| 13 | `distances_that_outrun_gravity_grow_for_ever` | its facts about pulls | by reading, see below |

**The circle (3).** `a_leaver_outruns_a_loose_pair_for_ever` takes r r' <= z u as true at every
moment, and that follows from what it keeps true. `lasts` uses its `throughout` only up to the
first moment at which something that it keeps fails, and up to there each of those holds. So
nothing is circular. A prover cannot see it, as `lasts` takes claims in `using`, and not theorems,
and a proof of the claims in a `lasts` that has so many of them did not come within eleven
minutes. What is checked is 4: the lemma is given only claims that the `lasts` keeps or assumes, and
the same ones. What is by reading is that this is the argument of `lasts`.

**Where the facts of gravity come from, and what is not shown.** In `throughout` of each `lasts`
here. Shown in `for_ever_after`, for every case: R'' >= -G M / e^2, e >= R - r, and the energy of
the pair, in the form without its own motion. Not shown, as they need arrows in three directions,
and a norm of a cross product: (r r')^2 m <= 2 r^2 K, with K the pair's own motion (that is
`the_square_of_r_r_is_what_is_said`, shown); the energy with K kept; c' >= -r |f|; h' <= |x'| |f|;
|d1 - d2| <= r; d1, d2 >= e; and |f| as a formula. 13 needs r'' >= -(the three pulls) for each
pair, and is of the same kind as `for_ever_after.the_pull_on_the_leaver_is_bounded`, for the pair
and not for the leaver. It is not shown here.

**Why 8 is by reading.** The unknowns of `tree_escapes_sooner` are its own: another file cannot name
them, and `use` hands over only what has no `_`. A copy of its theorem would be another theorem. I
tried to reach them with `chemlean.library.check_once`, and the join of `the_sooner_tests_last` with
the rest did not finish in 45 minutes of CPU. So r < A, and L' >= w, which follow from it, are
assumed in `throughout`, and `--evidence` lists them.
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
        (_light, "40 kg"),
        (_share, "1 kg"),
        (_inner, "0.1 kg m^3 s^-2"),
        (_more, "4.5 kg m^2 s^-2"),
        (_energy, "5 kg m^2 s^-2"),
    )
]


def _left_over():
    """E - n R'^2 / 2 + n G M / e: what the pair can have, at most, of the energy E, as written.

    Call it inside `given(e > 0)`, as it divides by e.
    """
    return _energy - _share * _speed**2 / 2 + _share * _pull / _gap


def _loose_claims():
    """The claims of the one `lasts` below, and of the lemma that closes its circle.

    They are built once, here, and both theorems take them from this list. That is how it is checked
    that the lemma is given what the `lasts` keeps true, and nothing else. Call it inside
    `given(R - z > 0, e > 0, r > 0)`, as they divide by those.

    Gives `always` and `kept` (what the `lasts` shows), `nature` (what it takes as a fact of
    gravity), and `fact` (what it takes as true at every moment, and what the lemma shows).
    """
    always = [_ahead > 0, _speed > _slow, _within < _cover]
    kept = [
        _ahead >= _ahead_first,
        _speed**2 - 2 * _times * _pull / _ahead >= _slow**2,
        _cover**2 - _within**2 >= _ring_first,
        _cover >= _reach,
    ]
    nature = [
        _within > 0,
        _gap >= _ahead + _cover - _within,
        _gain + _pull / _gap**2 >= 0,
        2 * _within**2 * _left_over()
        + 2 * _inner * _within
        - _light * (_within * _within_rate) ** 2
        >= 0,
    ]
    return always, kept, nature, _within * _within_rate <= _cover * _spread


def _loose_constants():
    """What `leaves_a_loose_pair` tests, and does not change: the speeds w and u, and B."""
    return [
        _slow > _spread,
        _times * (_slow - _spread) >= _slow,
        _times >= 1,
        _more >= 0,
        _more >= _energy - _share * _slow**2 / 2,
        _light * _spread**2 / 2 >= _more + _inner / _reach,
    ]


@theorem
def the_energy_that_the_leaver_leaves_the_pair_is_at_most_B():
    """E - n R'^2 / 2 + n G M / e <= B, from R'^2 >= w^2 + 2 k G M / L with k >= 1 and e >= L.

    L is R - z. The pair has no more than the energy E less what the leaver has, and the leaver has
    at least n w^2 / 2 + k n G M / L of it, while the pull that it feels is at most n G M / e.
    """
    with (
        given(_ahead > 0, _gap > 0),
        given(
            _gap >= _ahead,
            _times >= 1,
            _more >= _energy - _share * _slow**2 / 2,
            _speed**2 - 2 * _times * _pull / _ahead >= _slow**2,
            example=_loose,
        ),
    ):
        return show(
            _left_over() <= _more,
            using=[
                _share * _speed**2 >= _share * (_slow**2 + 2 * _times * _pull / _ahead),
                _share * _pull / _gap <= _share * _pull / _ahead,
                _share * _pull / _ahead <= _times * _share * _pull / _ahead,
            ],
        )


@theorem
def the_pair_moves_at_most_as_fast_as_the_energy_allows():
    """m (r r')^2 <= 2 (B r^2 + G m1 m2 r), given E - n R'^2 / 2 + n G M / e <= B.

    Let K be the energy of the pair's motion, m |x'|^2 / 2. Then m (r r')^2 / 2 <= r^2 K, which is
    Cauchy and Schwarz, (x.x')^2 <= r^2 |x'|^2, and K <= E - n R'^2 / 2 + n G M / e + G m1 m2 / r,
    the energy of the three, as in
    `for_ever_after.the_pair_is_bound_by_at_least_this` but with the part K kept, and they are given
    together in `throughout` of `a_leaver_outruns_a_loose_pair_for_ever`. Here that is multiplied
    by r^2 and put next to E - n R'^2 / 2 + n G M / e <= B.
    """
    with (
        given(_within > 0, _gap > 0),
        given(
            _left_over() <= _more,
            2 * _within**2 * _left_over()
            + 2 * _inner * _within
            - _light * (_within * _within_rate) ** 2
            >= 0,
            example=_loose,
        ),
    ):
        return show(
            _light * (_within * _within_rate) ** 2 <= 2 * (_more * _within**2 + _inner * _within),
            using=[_within**2 * _left_over() <= _within**2 * _more],
        )


@theorem
def the_cover_outgrows_the_pair():
    """(r r')^2 m <= 2 (B r^2 + G m1 m2 r), r <= z, z >= A, and u^2 as tested: r r' <= z u.

    So z^2 - r^2 never falls while r <= z, where z = A + u t.
    """
    with (
        given(_within > 0),
        given(
            _more >= 0,
            _within <= _cover,
            _cover >= _reach,
            _light * _spread**2 / 2 >= _more + _inner / _reach,
            _light * (_within * _within_rate) ** 2 <= 2 * (_more * _within**2 + _inner * _within),
            example=_loose,
        ),
    ):
        wide = show(_inner * _cover <= _inner / _reach * _cover**2)
        flat = show(
            _more * _within**2 + _inner * _within <= _more * _cover**2 + _inner * _cover,
            using=[_more * _within**2 <= _more * _cover**2],
        )
        square = show(
            _light * (_within * _within_rate) ** 2 <= _light * (_cover * _spread) ** 2,
            using=[
                _inner * _cover <= _inner / _reach * _cover**2,
                _more * _within**2 + _inner * _within <= _more * _cover**2 + _inner * _cover,
                _cover**2 * (_light * _spread**2 / 2) >= _cover**2 * (_more + _inner / _reach),
            ],
        )
        return wide and flat and square and show(_within * _within_rate <= _cover * _spread)


@theorem
def the_invariants_give_r_r_prime_at_most_z_u():
    """At each moment at which the invariants of the cover hold, r r' <= z u.

    This closes the circle of `a_leaver_outruns_a_loose_pair_for_ever`, which takes r r' <= z u as
    true at every moment. It follows at each moment from what that theorem keeps true, so that no
    moment is the first at which it fails. It is given only claims that the theorem shows or takes
    as facts of gravity, and the same ones: they come from `_loose_claims`, and not one is written
    twice. It is not joined to the theorem by `joined`, as that goes through theorems in order and
    this one is needed by the one before it. `lasts` takes claims in `using`, and not theorems.

    The steps are the three theorems that are used, in order.

    1. The energy that the leaver leaves the pair is at most B, from
       `R'^2 - 2 k G M / (R - z) >= w^2`, `e >= R - z` and k >= 1.
    2. So the pair moves at most as fast as that allows.
    3. And the cover z, which grows at u from A, outgrows that, as u is what the test lets the
       pair spend at A.
    """
    with given(_ahead > 0, _gap > 0, _within > 0):
        always, kept, nature, _ = _loose_claims()
        constants = _loose_constants()
        with given(
            *constants,
            always[2],
            kept[1],
            kept[3],
            nature[1],
            nature[3],
            example=_loose,
        ):
            return show(
                _within * _within_rate <= _cover * _spread,
                using=[
                    the_energy_that_the_leaver_leaves_the_pair_is_at_most_B,
                    the_pair_moves_at_most_as_fast_as_the_energy_allows,
                    the_cover_outgrows_the_pair,
                ],
            )


@theorem
def a_leaver_that_outruns_the_cover_gains_on_it():
    """R' > w and k (w - u) >= w give k (R' - u) >= R'. So 2 k G M / (R - z) pays for the pull."""
    with given(_speed >= _slow, _times * (_slow - _spread) >= _slow, _times >= 1):
        return show(_times * (_speed - _spread) >= _speed)


@theorem
def a_leaver_outruns_a_loose_pair_for_ever():
    """If `leaves_a_loose_pair` says yes, then R' > w and r < A + u t from then on.

    Here z = A + u t, L = R - z, and e is the distance to the nearer one of the pair.
    **Assumed at every moment (`throughout`)**, as facts of gravity from `for_ever_after`:

    - R'' >= -G M / e^2, and e >= R - r = L + z - r.
    - 2 r^2 (E - n R'^2 / 2 + n G M / e) + 2 G m1 m2 r >= m (r r')^2. It is (r r')^2 <= r^2 |x'|^2
      and m |x'|^2 / 2 <= E - n R'^2 / 2 + n G M / e + G m1 m2 / r, the energy of the three
      with the pair's own motion kept on the left and the leaver's pull on the pair bounded by e.
    - r r' <= z u. **This one is not a fact of gravity.** It follows from the others and from what
      is kept true here, at each moment, as `the_invariants_give_r_r_prime_at_most_z_u` shows with
      the same claims. So no moment is the first at which it fails: `lasts` uses it only up to the
      first moment at which something it keeps fails, and there all of that holds.

    The test gives k >= 1, w > u, k (w - u) >= w, B >= 0, B >= E - n w^2 / 2, and
    m u^2 / 2 >= B + G m1 m2 / A, which are `given`.
    """
    with given(_ahead > 0, _gap > 0, _within > 0), given(*_loose_constants(), example=_loose):
        always, kept, nature, fact = _loose_claims()
        return lasts(
            [
                (_ahead, _speed - _spread),
                (_speed, _gain),
                (_cover, _spread),
                (_within, _within_rate),
            ],
            always=always,
            never_falls=kept,
            throughout=[*nature, fact],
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


# --- 3. The pair that is left never hits. ---

_third = unknown("G m3", "m^3 s^-2", above=0)
_hold = unknown("g", "m^3 s^-2", above=0)
_spin, _spin_rate = unknown("c", "m^2/s"), unknown("c'", "m^2 s^-2")
_level, _level_rate = unknown("h", "m^2 s^-2"), unknown("h'", "m^2 s^-3")
_room, _room_start = unknown("R - A", "m"), unknown("R - A at the start", "m", above=0)
_root = unknown("S", "m^2/s", above=0)
_low, _high = unknown("p", "m^2/s", above=0), unknown("-q", "m^2 s^-2", above=0)
_near = unknown("d", "m", above=0)
# How far the leaver pulls the two of the pair differently: the size of f, and the speed |x'|.
_tide, _pace = unknown("|f|", "m s^-2"), unknown("|x'|", "m/s")
_one, _two = unknown("d1", "m", above=0), unknown("d2", "m", above=0)
_tide_case = [
    _one == quantity("3 m"),
    _two == quantity("3 m"),
    _room == quantity("2 m"),
    _within == quantity("1 m"),
    _third == quantity("1 m^3 s^-2"),
    _tide == exact("1/27") * quantity("1 m s^-2"),
]


def _tide_is():
    """|f|^2 = (G m3)^2 |y2 / |y2|^3 - y1 / |y1|^3|^2, with y1, y2 from the two of the pair.

    With d1 = |y1|, d2 = |y2|, r = |y2 - y1|, and 2 y1.y2 = d1^2 + d2^2 - r^2, it is the formula.
    """
    return _tide**2 == _third**2 * (
        1 / _one**4 + 1 / _two**4 - (_one**2 + _two**2 - _within**2) / (_one**3 * _two**3)
    )


@theorem
def the_pulls_of_the_leaver_differ_by_at_most_this():
    """|f|^2 d1^4 d2^4 <= (G m3)^2 r^2 (d1 + d2)^2, from |d1 - d2| <= r.

    The numerator of |f|^2 is (d1 - d2)^2 (d1^2 + d1 d2 + d2^2) + d1 d2 r^2, and (d1 - d2)^2 is at
    most r^2.
    """
    with given((_one - _two) ** 2 <= _within**2, _tide >= 0, _tide_is(), example=_tide_case):
        big = show(
            _tide**2 * (_one**4 * _two**4)
            == _third**2 * (_two**4 + _one**4 - _one * _two * (_one**2 + _two**2 - _within**2)),
        )
        return big and show(
            _tide**2 * (_one**4 * _two**4) <= _third**2 * _within**2 * (_one + _two) ** 2,
            using=[
                (_one - _two) ** 2 * (_one**2 + _one * _two + _two**2)
                <= _within**2 * (_one**2 + _one * _two + _two**2)
            ],
        )


@theorem
def two_places_far_from_the_leaver_are_too_far_apart_to_square():
    """(d1 + d2)^2 L^6 <= 4 d1^4 d2^4, if d1 and d2 are at least L. As d1 d2 >= L max(d1, d2)."""
    with given(_room > 0), given(_one >= _room, _two >= _room, example=_tide_case):
        low = show((_one + _two) * _room**3 <= 2 * _one**2 * _two**2)
        return low and show(
            ((_one + _two) * _room**3) ** 2 <= 4 * _one**4 * _two**4,
            using=[(_one + _two) * _room**3 <= 2 * _one**2 * _two**2],
        )


@theorem
def the_tide_by_division():
    """|f| L^3 <= 2 G m3 r, from the last two, by dividing by d1^4 d2^4 and taking the root."""
    with (
        given(_room > 0, _within > 0),
        given(
            _tide >= 0,
            _tide**2 * (_one**4 * _two**4) <= _third**2 * _within**2 * (_one + _two) ** 2,
            ((_one + _two) * _room**3) ** 2 <= 4 * _one**4 * _two**4,
            example=_tide_case,
        ),
    ):
        a1 = show(_tide**2 <= _third**2 * _within**2 * (_one + _two) ** 2 / (_one**4 * _two**4))
        a2 = show(
            _tide**2 * _room**6 <= 4 * _third**2 * _within**2,
            using=[
                _tide**2 <= _third**2 * _within**2 * (_one + _two) ** 2 / (_one**4 * _two**4),
                _room**6 * _third**2 * _within**2 * (_one + _two) ** 2
                <= 4 * _third**2 * _within**2 * _one**4 * _two**4,
            ],
        )
        return (
            a1
            and a2
            and show(
                _tide * _room**3 <= 2 * _third * _within,
                using=[_tide**2 * _room**6 <= 4 * _third**2 * _within**2],
            )
        )


@theorem
def the_leaver_pulls_the_two_of_the_pair_almost_alike():
    """The difference f of the pulls of the leaver on the two of the pair has |f| <= 2 G m3 r / L^3.

    That is the three theorems above, in order, joined by `show(..., using=[...])`: each is given
    what the one before it shows. The formula for |f| is the pull G m3 y / |y|^3 at the two
    places, and the bound needs no integral: only |d1 - d2| <= r. d1 and d2, the distances of the
    two from the leaver, are at least L = R - A, as e >= R - r and r < A. And |d1 - d2| <= r is
    the triangle
    inequality. Both are facts of gravity and place, and are given here.
    """
    with (
        given(_room > 0, _within > 0),
        given(
            _one >= _room,
            _two >= _room,
            (_one - _two) ** 2 <= _within**2,
            _tide >= 0,
            _tide_is(),
            example=_tide_case,
        ),
    ):
        return show(
            _tide * _room**3 <= 2 * _third * _within,
            using=[
                the_pulls_of_the_leaver_differ_by_at_most_this,
                two_places_far_from_the_leaver_are_too_far_apart_to_square,
                the_tide_by_division,
            ],
        )


_settle_case = [
    _room == quantity("10 m"),
    _within == quantity("1 m"),
    _reach == quantity("2 m"),
    _speed == quantity("3 m/s"),
    _slow == quantity("1 m/s"),
    _third == quantity("1 m^3 s^-2"),
    _tide == exact("1/1000") * quantity("1 m s^-2"),
    _pace == quantity("0.5 m/s"),
    _hold == quantity("1 m^3 s^-2"),
    _root == quantity("2 m^2/s"),
    _spin_rate == quantity("0 m^2 s^-2"),
    _level_rate == quantity("0 m^2 s^-3"),
    _room_start == quantity("10 m"),
    _spin == quantity("1 m^2/s"),
    _low == quantity("0.5 m^2/s"),
    _level == quantity("-0.5 m^2 s^-2"),
    _high == quantity("0.4 m^2 s^-2"),
]


_settle_motion = [
    (_spin, _spin_rate),
    (_level, _level_rate),
    (_room, _speed),
    (_within, _within_rate),
]
_settle_case_near = [*_settle_case, _near == quantity("0.1 m")]


def _settle_throughout():
    """The facts that `the_spin_and_energy_of_the_pair_settle` takes as true at every moment."""
    return [
        _within > 0,
        _reach > _within,
        _speed >= _slow,
        _tide >= 0,
        _pace >= 0,
        2 * _third * _within - _tide * _room**3 >= 0,
        _spin_rate + _within * _tide >= 0,
        -_level_rate + _pace * _tide >= 0,
        2 * _level * _within**2 + 2 * _hold * _within - _within**2 * _pace**2 >= 0,
    ]


@theorem
def the_spin_and_energy_of_the_pair_settle():
    """After `leaves_sooner` said yes with A and w: c >= p and h <= q for ever, with p and q tested.

    S^2 >= 2 g A is what the test computes. With L = R - A, what the test says is that
    c - G m3 A^2 / (w L^2) >= p and -h - G m3 S / (w L^2) >= q at the start. They do not fall:
    c' >= -2 G m3 A^2 / L^3 and -h' >= -2 G m3 S / L^3, while L' >= w. These are derived here, in
    `using`, from the facts of gravity in `throughout`:

    - r < A and L' >= w. **They are `the_sooner_tests_last`** (r < A, R' > 0 and R'^2 >= w^2 + ...,
      so R' > w), joined by reading: `tree_escapes_sooner` keeps its unknowns to itself, so that
      `joined` cannot be used.
    - |f| L^3 <= 2 G m3 r, by `the_leaver_pulls_the_two_of_the_pair_almost_alike`, joined by reading
      (`lasts` takes claims in `using`, and not theorems).
    - c' >= -r |f|. The spin c = |x x x'| of the pair changes at (x x x') . (x x f) / c, as the
      pair's own pull is along x, and |x x f| <= r |f|. A fact of gravity: arrows, not shown.
    - h' <= |x'| |f|. The energy h = |x'|^2 / 2 - g / r changes by x'.f, as the pair's own pull does
      not change it. A fact of gravity: arrows, not shown.
    - r^2 |x'|^2 = 2 h r^2 + 2 g r, `the_square_of_r_r_is_what_is_said`.

    So c' >= -r |f| >= -2 G m3 r^2 / L^3 >= -2 G m3 A^2 / L^3, as r < A. And while h < 0,
    (r |x'|)^2 <= 2 g r < 2 g A <= S^2, so h' <= |x'| |f| <= 2 G m3 r |x'| / L^3 <= 2 G m3 S / L^3.
    The second asks that h < 0, which is kept here.
    """
    with given(_room > 0, _within > 0), given(_root**2 >= 2 * _hold * _reach, example=_settle_case):
        return lasts(
            _settle_motion,
            always=[_room > 0, _level < 0],
            never_falls=[
                _room >= _room_start,
                _spin - _third * _reach**2 / (_slow * _room**2) >= _low,
                -_level - _third * _root / (_slow * _room**2) >= _high,
            ],
            throughout=_settle_throughout(),
            using=[
                _within**2 <= _reach**2,
                _within * _tide <= 2 * _third * _within**2 / _room**3,
                2 * _third * _within**2 / _room**3 <= 2 * _third * _reach**2 / _room**3,
                _spin_rate + 2 * _third * _reach**2 / _room**3 >= 0,
                (_speed - _slow) * (2 * _third * _reach**2 / _room**3) >= 0,
                (_within * _pace) ** 2 <= 2 * _hold * _within,
                2 * _hold * _within <= 2 * _hold * _reach,
                (_within * _pace) ** 2 <= _root**2,
                _within * _pace <= _root,
                _pace * _tide <= 2 * _third * (_within * _pace) / _room**3,
                2 * _third * (_within * _pace) / _room**3 <= 2 * _third * _root / _room**3,
                -_level_rate + 2 * _third * _root / _room**3 >= 0,
                (_speed - _slow) * (2 * _third * _root / _room**3) >= 0,
            ],
            example=_settle_case,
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
def the_pair_that_is_left_is_never_d_apart_by_what_settles():
    """c >= p and h <= q hold at every moment from the start, and so 2 h d^2 + 2 g d - c^2 < 0.

    A join, checked by `joined`: `the_spin_and_energy_of_the_pair_settle` keeps
    c - G m3 A^2 / (w L^2) >= p and -h - G m3 S / (w L^2) >= q, and the two terms taken off are
    at least 0, so c >= p and h <= q at every moment. Then
    `a_pair_with_this_much_spin_is_never_d_apart` is given just that, and 2 g d < p^2 + 2 q d^2,
    which is the last test of `never_this_near`.

    What it **assumes** and `--evidence` lists: what `the_spin_and_energy_of_the_pair_settle`
    assumes at every moment (see there where each comes from), what it needs at the start, and
    the test 2 g d < p^2 + 2 q d^2. It does not show that r never is d: for that, see
    `the_square_of_r_r_is_what_is_said`, and the step that r has no jumps, which is in words.
    """
    with (
        given(_room > 0, _within > 0),
        given(
            _root**2 >= 2 * _hold * _reach,
            2 * _hold * _near < _low**2 + 2 * _high * _near**2,
            example=_settle_case_near,
        ),
    ):
        return joined(
            [the_spin_and_energy_of_the_pair_settle, a_pair_with_this_much_spin_is_never_d_apart],
            _settle_motion,
            always=[2 * _level * _near**2 + 2 * _hold * _near - _spin**2 < 0],
            start=[
                _room > 0,
                _level < 0,
                _room >= _room_start,
                _spin - _third * _reach**2 / (_slow * _room**2) >= _low,
                -_level - _third * _root / (_slow * _room**2) >= _high,
            ],
            throughout=[_room > 0, *_settle_throughout()],
            using=[
                _third * _reach**2 / (_slow * _room**2) >= 0,
                _third * _root / (_slow * _room**2) >= 0,
                _spin >= _low,
                _level <= -_high,
            ],
            example=_settle_case_near,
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

    **Which A.** `never_this_near` does not keep one A. At each check `every_hold` gives A afresh.
    For A = j R / 32 the loss G m3 A^2 / (w L^2) tends to G m3 (j / (32 - j))^2 / w, and not to 0.
    The lengths A = k r / 8, with k up to 32, stay bounded, but pass only when 4 r is above the
    greatest distance of the pair. The length that does not depend on where the pair is in its turn
    is A = 5 I / (4 S), with I = G m1 m2 and S = n R'^2 / 2 - E, which tends to the number
    5 I / (4 (n V^2 / 2 - E)) as the leaver goes. `the_length_from_the_energy_passes_in_the_end`
    shows that this A passes the test at every late moment, wherever the pair is. So A stays
    bounded as R grows, and the loss tends to 0. Then c and h tend to two numbers, and the test of
    `never_this_near` to 2 h d^2 + 2 g d < c^2 for those. If that is true, it has something to
    spare, and is found.
    """
    size, margin = unknown("G m3 A^2 / w", above=0), unknown("margin", above=0)
    room = unknown("L", above=0)
    with given(room >= 1, room * margin > size):
        return show(size / room**2 < margin, using=[room**2 * margin >= room * margin])


@theorem
def the_length_from_the_energy_passes_in_the_end():
    """For A = 5 I / (4 S), the test of `leaves_sooner` holds, and r < A, at every late moment.

    Here I = G m1 m2, and S = n R'^2 / 2 - E, which is above 0 for a leaver that goes out. Two
    things are late: n G M / (R - A) is at most S / 10, and w^2 = R'^2 - 2 G M / (R - A) is above
    0. The first holds once R is great, as A tends to a number and S to n V^2 / 2 - E. The second
    is asked by the test too, and holds there, as R' tends to V > 0 and G M / (R - A) to 0.

    - K = n w^2 / 2 - E is S - n G M / (R - A), which is at least 9 S / 10. That is above
      I / A = 4 S / 5, which is 6c of `tree_escapes_sooner`.
    - `for_ever_after.the_pair_is_bound_by_at_least_this` says I / r >= n R'^2 / 2 - o - E = S - o,
      with o = n G M / e. As e >= R - r, o is at most S / 10 for a late R. Then I / r >= 9 S / 10,
      so r <= 10 I / (9 S), which is below 5 I / (4 S), as 10 / 9 < 5 / 4. That is 6a.

    Neither holds only at some moments of the turn of the pair. The test of `every_hold` that uses
    this A is the one that is made at each of them. (That `o` is at most S / 10, and that the code
    computes these formulas, are joined by reading.)
    """
    spare = unknown("n R'^2 / 2 - E", "kg m^2 s^-2", above=0)
    back = unknown("n G M / (R - A)", "kg m^2 s^-2", above=0)
    cost = unknown("o", "kg m^2 s^-2", above=0)
    near = unknown("r (late)", "m", above=0)
    reach = 5 * _inner / (4 * spare)
    with given(back <= spare / 10):
        holds = show(spare - back > _inner / reach)
    with given(_inner / near >= spare - cost, cost <= spare / 10):
        inside = show(near < reach, using=[near * (9 * spare / 10) <= _inner])
    return holds and inside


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


@theorem
def a_pair_at_its_nearest_point_is_judged_by_a_length_from_the_energy():
    """Two of mass 1 at their nearest point, 1/10 m apart, the third far: 0.09999 m yes, 0.11 no.

    The pair is at (0, -1/20) and (0, 1/20) with the speeds (-3.12, 0) and (3.12, 0), the third at
    100000 m with 3 m/s. Of the lengths that `every_hold` once tried, none passed here, as 4 r is
    below the greatest distance of the pair. A = 5 G m1 m2 / (4 S) does, wherever the pair is. A
    pair that comes within 0.11 m is not called one that does not.
    """
    bodies = _start(
        (1, (0, "-1/20"), ("-312/100", 0)),
        (1, (0, "1/20"), ("312/100", 0)),
        (1, (100000, 0), (3, 0)),
    )
    total = _fates.energy(bodies, _G)
    ask = lambda size: never_this_near(bodies, _G, 2, exact(size) * _m, total)  # noqa: E731
    return ask("0.09999") is not None and ask("0.11") is None
