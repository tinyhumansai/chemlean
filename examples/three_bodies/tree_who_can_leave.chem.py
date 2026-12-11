"""Question 6, from the side of the NO: which of the three can never leave?

A branch of `for_ever_cases.chem.py`. Question 6 asks "does one ever leave with speed to spare?".
A run can only find a yes. A NO has to be a fact that holds for ever, and the one used here is
**Hill stability**. A start has an energy E < 0 and a spin c, and both are kept for ever. Make one
number of them, K = -2 E c^2. Then at every time, for every shape of the three,

    U^2 I >= K,    U = the stored energy,    I = the sum of m |x|^2 about the centre.

If all lengths grow alike, U^2 I does not change, so it is a number of the *shape* alone. It is
small near a Lagrange or an Euler shape, and large when two bodies are close. So K keeps the
three away from the shapes where it is small, for ever.

```text
6.   Does one ever leave with speed to spare?
6.1  Is K = -2 E c^2 above 4 G^2 P^3 / M? (P = m1 m2 + m1 m3 + m2 m3, M = all mass; exact)
     yes: the widest distance is more than twice the narrowest, at every time      shown
          so the closest pair never changes (a step by hand, see 6 below)          shown, by hand
          so body 1 and body 2 never leave if they are the closest pair            NO for two bodies
          so only the closest pair can ever collide, and it stays within
          G P / (-E) of each other                                                 NO for two bodies
          does the body outside the closest pair leave?                            OPEN
     no:  the same holds if K is above (G^2 / M) (S + C / 2)^2 (S + 4 C) for the
          two pairs that are not the closest. C is the weight m_i m_j of that
          pair, and S that of the other two                                        shown, by hand
          no to that too: the closest pair may change                              OPEN
6.2  Does energy stop a given body from leaving, if there is no Hill test?
     E alone: no. A pair can bind as tightly as it likes, if it has little spin    shown (floor)
     E and the spin s of the pair: E < -(G m1 m2)^2 mu / (2 s^2) stops the third   shown, but the
          from leaving. Nothing here says that the pair keeps a spin               pair spin is OPEN
```

**What is a NO to question 6, and what is not.** 6.1 gives a no for two of the three bodies, and
6.2 a no for one body if its pair keeps a spin. Neither is a no to question 6, which still asks
about the third body, and about starts that do not pass the test. The first test is rough.
For three equal masses K has to be above 36. `the_sharp_test_keeps_the_closest_pair` lowers it to
12.5, the greatest U^2 I at which the closest pair can change.

**How the theorems join.** The machine checks each theorem, and not that one is about what the next
one uses. So here are the names that match.

1. `the_energy_stays_the_same` and `the_spin_stays`: E and the three parts of the spin vector
   c do not change. c is the sum over pairs of m_i m_j / M times (x_j - x_i) x (v_j - v_i), and
   `the_spin_is_that_about_the_centre` shows that this is the spin about the centre.
2. `a_turn_is_at_most_the_product_of_sizes` and `a_sum_of_turns_is_at_most_the_product_of_sums`
   give c^2 <= I (2 T). With u_p = a_p x b_p, a_p = x_j - x_i, b_p = v_j - v_i, A_p = |a_p| = d_p,
   B_p = |b_p|, mu_p = m_i m_j / M: the sum of mu_p A_p^2 is I, and that of mu_p B_p^2 is 2 T.
3. `the_stored_energy_squared_times_the_size_is_at_least_K` (Sundman's inequality): c^2 <= 2 I T and
   T = U - w, with w = -E, give U^2 I >= 2 w c^2 = K.
4. `the_widest_squared_is_at_least_K_over_this_times_the_narrowest_squared` and
   `the_widest_is_more_than_twice_the_narrowest`: with all distances between m and L, K M m^2 <=
   G^2 W^3 L^2 and then L > 2 m. W = P, the weights are w_p = m_i m_j, x = G^2 W^3.
5. `the_triangle_holds_for_the_distances` and `the_middle_is_farther_than_the_narrowest`: with
   the triangle, L > 2 m gives mid > m, at every time.
6. `the_closest_pair_is_the_same_for_ever`: **by hand**, the first-time argument. The distances
   change without a jump. If the closest pair changed, there would be a first time at which the two
   smallest are equal, and by 5 that never happens. So the closest pair of the start is the closest
   pair at every time, as long as the motion goes on.

**What is assumed.** `--evidence` lists the `given` of each theorem. They are claims about the
numbers of the next step, such as `c^2 <= 2 I T`, and none is the claim that is shown. In
`a_sum_of_turns_is_at_most_the_product_of_sums` most of them were shown by the theorem itself just
before, and are only given to the last step. There is no
`lasts` here, as it would need the order of the distances to hold at every moment, and it holds
only until the order changes. That is why the first-time step is by hand.

**Not shown.** That the motion goes on for ever, up to a collision: this is the one step that
`for_ever_after.chem.py` leaves open too. Also not needed: a triple collision needs c = 0 (Sundman).
"""

from chemlean import *

_raw = use("interacting_bodies")

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_masses = (_m1, _m2, _m3)
_all = _m1 + _m2 + _m3
_pairs_sum = _m1 * _m2 + _m1 * _m3 + _m2 * _m3
_PAIRS = ((0, 1), (0, 2), (1, 2))


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


def _size(arrow):
    return sqrt(sum(a**2 for a in arrow))


def _less(one, other):
    return [a - b for a, b in zip(one, other, strict=True)]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _cross(one, other):
    (a, b, c), (x, y, z) = one, other
    return [b * z - c * y, c * x - a * z, a * y - b * x]


_places = [_arrow(f"x{i}", "m") for i in (1, 2, 3)]
_speeds = [_arrow(f"v{i}", "m/s") for i in (1, 2, 3)]
_three = [_raw.body(m, x, v) for m, x, v in zip(_masses, _places, _speeds, strict=True)]
_apart = [_size(_less(_places[j], _places[i])) for i, j in _PAIRS]


def _pulled(bodies):
    """How fast each velocity changes, with the pulls of the library."""
    pull = _raw.gravity(_strength)
    gains = []
    for one in bodies:
        pulls = [pull(one, other) for other in bodies if other is not one]
        gains.append([sum(forces) / one.mass for forces in zip(*pulls, strict=True)])
    return gains


def _motion():
    """Newton's law for the three, as rates."""
    rates = []
    for place, speed, gain in zip(_places, _speeds, _pulled(_three), strict=True):
        rates += [*zip(place, speed, strict=True), *zip(speed, gain, strict=True)]
    return rates


def _energy():
    """E: the energy of motion about the centre, as a sum over pairs, less the stored energy."""
    total = 0
    for i, j in _PAIRS:
        both = _masses[i] * _masses[j]
        passing = _dot(_less(_speeds[j], _speeds[i]), _less(_speeds[j], _speeds[i]))
        apart = _size(_less(_places[j], _places[i]))
        total = total + both * passing / (2 * _all) - _strength * both / apart
    return total


def _spin():
    """c, as the sum over pairs of m_i m_j / M times (x_j - x_i) x (v_j - v_i)."""
    total = [0, 0, 0]
    for i, j in _PAIRS:
        turn = _cross(_less(_places[j], _places[i]), _less(_speeds[j], _speeds[i]))
        total = [t + _masses[i] * _masses[j] / _all * a for t, a in zip(total, turn, strict=True)]
    return total


def _centre_spin():
    """The sum of m (x - centre) x (v - speed of the centre)."""
    centre = [sum(m * x[k] for m, x in zip(_masses, _places, strict=True)) / _all for k in range(3)]
    drift = [sum(m * v[k] for m, v in zip(_masses, _speeds, strict=True)) / _all for k in range(3)]
    total = [0, 0, 0]
    for m, x, v in zip(_masses, _places, _speeds, strict=True):
        turn = _cross(_less(x, centre), _less(v, drift))
        total = [t + m * a for t, a in zip(total, turn, strict=True)]
    return total


# --- What stays the same. ---


@theorem
def the_energy_stays_the_same():
    """E, as `_energy` writes it, does not change while no two bodies meet.

    The same is shown in `for_ever_after.chem.py`; here it keeps this program on its own.
    """
    with given(*(d > 0 for d in _apart)):
        return show(change(_energy(), _motion()) == 0)


@theorem
def the_spin_stays():
    """Each of the three parts of c does not change while no two bodies meet."""
    with given(*(d > 0 for d in _apart)):
        rates = _motion()
        return all([show(change(part, rates) == 0) for part in _spin()])


@theorem
def the_spin_is_that_about_the_centre():
    """The sum over pairs is the spin about the common centre, part by part."""
    with given(_all > 0):
        return all([show(a == b) for a, b in zip(_spin(), _centre_spin(), strict=True)])


# --- c^2 <= 2 I T. ---


@theorem
def a_turn_is_at_most_the_product_of_sizes():
    """|a x b| <= |a| |b|, since |a|^2 |b|^2 - |a x b|^2 = (a.b)^2 (Lagrange)."""
    a, b = _arrow("a", "m"), _arrow("b", "m/s")
    big, one, other = _size(_cross(a, b)), _size(a), _size(b)
    equal = [one**2 == _dot(a, a), other**2 == _dot(b, b)]
    for claim in equal:
        show(claim)
    lagrange = (one * other) ** 2 - _dot(_cross(a, b), _cross(a, b)) == _dot(a, b) ** 2
    show(lagrange, using=equal)
    return show(big <= one * other, using=[*equal, lagrange, _dot(a, b)])


@theorem
def a_sum_of_turns_is_at_most_the_product_of_sums():
    """|sum of mu_p u_p|^2 <= (sum of mu_p A_p^2) (sum of mu_p B_p^2), if |u_p| <= A_p B_p.

    Three terms, as there are three pairs. With u_p = a_p x b_p the first theorem gives the
    condition. Each cross term is at most (A_p^2 B_q^2 + A_q^2 B_p^2) / 2 times mu_p mu_q.
    """
    turns = [[unknown(f"u{p}{k}") for k in "xyz"] for p in "123"]
    big = [unknown(f"A{p}", above=0) for p in "123"]
    small = [unknown(f"B{p}", above=0) for p in "123"]
    mu = [unknown(f"mu{p}", above=0) for p in "123"]
    sizes = [_size(u) for u in turns]
    with given(*[sizes[p] <= big[p] * small[p] for p in range(3)]):
        claims = []
        for p in range(3):
            claims.append(
                mu[p] ** 2 * _dot(turns[p], turns[p]) <= mu[p] ** 2 * big[p] ** 2 * small[p] ** 2
            )
        for p, q in ((0, 1), (0, 2), (1, 2)):
            both = _dot(turns[p], turns[q])
            equal = [
                sizes[p] ** 2 == _dot(turns[p], turns[p]),
                sizes[q] ** 2 == _dot(turns[q], turns[q]),
            ]
            lagrange = (sizes[p] * sizes[q]) ** 2 - _dot(
                _cross(turns[p], turns[q]), _cross(turns[p], turns[q])
            ) == both**2
            ab_p, ab_q = big[p] * small[p], big[q] * small[q]
            for claim in equal:
                show(claim)
            show(lagrange, using=equal)
            first = both <= sizes[p] * sizes[q]
            second = sizes[p] * sizes[q] <= ab_p * ab_q
            third = 2 * ab_p * ab_q <= big[p] ** 2 * small[q] ** 2 + big[q] ** 2 * small[p] ** 2
            cross = 2 * mu[p] * mu[q] * both <= mu[p] * mu[q] * (
                big[p] ** 2 * small[q] ** 2 + big[q] ** 2 * small[p] ** 2
            )
            show(first, using=[*equal, lagrange, both])
            show(
                second,
                using=[
                    sizes[p] <= ab_p,
                    sizes[q] <= ab_q,
                    sizes[p] * (ab_q - sizes[q]) >= 0,
                    (ab_p - sizes[p]) * ab_q >= 0,
                ],
            )
            show(third, using=[big[p] * small[q] - big[q] * small[p]])
            show(cross, using=[first, second, third, mu[p] * mu[q] > 0])
            claims.append(cross)
        spin = [sum(mu[p] * turns[p][k] for p in range(3)) for k in range(3)]
        wide = sum(mu[p] * big[p] ** 2 for p in range(3))
        fast = sum(mu[p] * small[p] ** 2 for p in range(3))
        with given(*claims):
            return show(_dot(spin, spin) <= wide * fast)


@theorem
def the_spin_squared_is_at_most_twice_the_size_times_the_motion():
    """c^2 <= I (2 T): the two theorems above, with the names in the docstring of this program."""
    return (
        a_turn_is_at_most_the_product_of_sizes() and a_sum_of_turns_is_at_most_the_product_of_sums()
    )


@theorem
def the_stored_energy_squared_times_the_size_is_at_least_K():
    """U^2 I >= 2 w c^2 = -2 E c^2, from c^2 <= 2 I T and T = U - w, with w = -E above 0.

    2 I U >= c^2 + 2 I w, then square both, and (c^2 - 2 I w)^2 >= 0 gives 4 I^2 U^2 >= 8 I w c^2.
    """
    size, motion, stored = unknown("I", above=0), unknown("T", above=0), unknown("U", above=0)
    spare, spin = unknown("w", above=0), unknown("c2", above=0)
    with given(spin <= 2 * size * motion, motion == stored - spare):
        first = 2 * size * stored >= spin + 2 * size * spare
        show(first)
        higher = spin + 2 * size * spare
        second = (2 * size * stored) ** 2 >= higher**2
        show(second, using=[first, higher, 2 * size * stored - higher])
        third = higher**2 >= 8 * size * spare * spin
        show(third, using=[spin - 2 * size * spare])
        fourth = 4 * size**2 * stored**2 >= 8 * size * spare * spin
        show(fourth, using=[second, third])
        return show(size * stored**2 >= 2 * spare * spin, using=[fourth, size > 0])


# --- The widest of the three distances. ---


@theorem
def the_widest_squared_is_at_least_K_over_this_times_the_narrowest_squared():
    """K M m^2 <= G^2 W^3 L^2, if every distance d_p is between m and L and U^2 I >= K.

    W is the sum of the three weights m_i m_j, U = G times the sum of w_p / d_p, and M I the sum of
    w_p d_p^2. `e_p` stands for 1 / d_p. Each step is shown from those before it.
    """
    g, mass, total, kept = (unknown(n, above=0) for n in ("G", "M", "W", "K"))
    w = [unknown(f"w{p}", above=0) for p in "123"]
    d = [unknown(f"d{p}", above=0) for p in "123"]
    e = [unknown(f"e{p}", above=0) for p in "123"]
    m, far = unknown("m", above=0), unknown("L")
    stored, size = unknown("U"), unknown("I")
    case = [
        *[g == 1, mass == 3, total == 3, kept == 40, *[x == 1 for x in w]],
        d[0] == exact("1/4"), d[1] == 4, d[2] == 4,
        e[0] == 4, e[1] == exact("1/4"), e[2] == exact("1/4"),
        m == exact("1/4"), far == 4, stored == exact("9/2"), size == exact("171/16"),
    ]  # fmt: skip
    with given(
        total == sum(w),
        *[m <= x for x in d],
        *[x <= far for x in d],
        *[x * y == 1 for x, y in zip(d, e, strict=True)],
        stored == g * sum(a * b for a, b in zip(w, e, strict=True)),
        size * mass == sum(a * b**2 for a, b in zip(w, d, strict=True)),
        stored**2 * size >= kept,
        example=case,
    ):
        pull, held = g * total, (g * total) ** 2
        chain = [
            *[(d[p] - m) * e[p] >= 0 for p in range(3)],
            *[m * e[p] <= 1 for p in range(3)],
            stored > 0,
            size > 0,
            *[g * w[p] * (1 - m * e[p]) >= 0 for p in range(3)],
            stored * m <= pull,
            *[w[p] * (far**2 - d[p] ** 2) >= 0 for p in range(3)],
            size * mass <= total * far**2,
            pull + stored * m > 0,
            (stored * m) ** 2 <= held,
            (held - (stored * m) ** 2) * (size * mass) >= 0,
            held * (total * far**2 - size * mass) >= 0,
            (stored * m) ** 2 * (size * mass) <= held * total * far**2,
            (stored**2 * size - kept) * mass * m**2 >= 0,
        ]
        return show(kept * mass * m**2 <= g**2 * total**3 * far**2, using=chain)


@theorem
def the_widest_is_more_than_twice_the_narrowest():
    """If K M m^2 <= x L^2 and K M > 4 x, with x = G^2 W^3 above 0, then L > 2 m.

    So K M > 4 G^2 P^3, which is -E c^2 > 2 G^2 P^3 / M, is the test of 6.1. W is P here.
    """
    x, far, m = unknown("x", above=0), unknown("L", above=0), unknown("m", above=0)
    kept, mass = unknown("K", above=0), unknown("M", above=0)
    with given(kept * mass * m**2 <= x * far**2, kept * mass > 4 * x):
        bigger = x * (far**2 - 4 * m**2) > 0
        show(bigger, using=[(kept * mass - 4 * x) * m**2 > 0])
        square = far**2 > 4 * m**2
        show(square, using=[bigger, x])
        return show(far > 2 * m, using=[square, far + 2 * m])


@theorem
def the_middle_is_farther_than_the_narrowest():
    """With m <= mid <= L, L <= m + mid (the triangle) and L > 2 m: mid > m, by at least L - 2 m."""
    narrow, middle, wide = unknown("m", above=0), unknown("mid"), unknown("L")
    with given(narrow <= middle, middle <= wide, wide <= narrow + middle, wide > 2 * narrow):
        return show(middle - narrow >= wide - 2 * narrow) and show(middle > narrow)


@theorem
def the_triangle_holds_for_the_distances():
    """|u + v| <= |u| + |v|. With u = x2 - x1 and v = x3 - x2 that is the triangle of the places."""
    one, other = _arrow("u", "m"), _arrow("v", "m")
    both = [a + b for a, b in zip(one, other, strict=True)]
    first, second, sum_size = _size(one), _size(other), _size(both)
    equal = [
        first**2 == _dot(one, one),
        second**2 == _dot(other, other),
        sum_size**2 == _dot(both, both),
    ]
    for claim in equal:
        show(claim)
    across = _dot(one, other)
    lagrange = (first * second) ** 2 - _dot(_cross(one, other), _cross(one, other)) == across**2
    show(lagrange, using=equal[:2])
    cauchy = across <= first * second
    show(cauchy, using=[*equal[:2], lagrange, across, first * second])
    return show(sum_size <= first + second, using=[*equal, cauchy, first + second])


# --- 6.1: what follows if the widest is more than twice the narrowest at every time. ---


@theorem
def the_closest_pair_is_the_same_for_ever():
    """If K M > 4 G^2 P^3 at the start, no two of the three distances that are smallest ever tie.

    E and c are those of the start at every time, by `the_energy_stays_the_same` and
    `the_spin_stays`, so K is the same. Take the three distances at any time, in order
    m <= mid <= L. Then:
    - `the_widest_is_more_than_twice_the_narrowest`, with the steps before it, says L > 2 m.
    - The triangle (`the_triangle_holds_for_the_distances`) says L <= m + mid.
    - `the_middle_is_farther_than_the_narrowest` says mid > m.

    So at every time one pair is strictly the closest. **By hand:** the distances change without a
    jump, so if the closest pair were another at a later time, there would be a first time at which
    two of them are equal and smallest, and that is mid = m. It never happens, so the closest pair
    at the start is the closest at every time, until a collision ends the motion.
    """
    return (
        the_energy_stays_the_same()
        and the_spin_stays()
        and the_spin_is_that_about_the_centre()
        and the_spin_squared_is_at_most_twice_the_size_times_the_motion()
        and the_stored_energy_squared_times_the_size_is_at_least_K()
        and the_widest_squared_is_at_least_K_over_this_times_the_narrowest_squared()
        and the_widest_is_more_than_twice_the_narrowest()
        and the_triangle_holds_for_the_distances()
        and the_middle_is_farther_than_the_narrowest()
    )


@theorem
def the_other_two_never_leave_and_never_collide():
    """If 1 and 2 are the closest pair at every time, then body 1 never leaves, nor body 2.

    "Body 1 leaves" is: it is at least R from both others, while 2 and 3 are within r < R of each
    other. The closest pair is 1 and 2, so d12 < d23 <= r < R, and d12 is below R. The same for
    body 2, with d12 < d13. A collision of 1 and 3 would be d13 = 0, but d13 > d12 >= 0.

    Which pair is the closest is read off the start. Any numbering of the three is the same, as
    the masses are any, so this is the case for each choice of the closest pair.
    """
    near_pair, one_three, two_three = unknown("d12", above=0), unknown("d13"), unknown("d23")
    reach, apart = unknown("r"), unknown("R")
    with given(near_pair < one_three, near_pair < two_three, two_three <= reach, reach < apart):
        first = show(near_pair < apart, using=[near_pair < reach])
    with given(near_pair < one_three, near_pair < two_three, one_three <= reach, reach < apart):
        second = show(near_pair < apart, using=[near_pair < reach])
    with given(near_pair < one_three, near_pair < two_three):
        third = show(one_three > 0) and show(two_three > 0)
    return first and second and third


_g, _w, _m = unknown("G", above=0), unknown("W", above=0), unknown("m", above=0)
_stored, _spare = unknown("U", above=0), unknown("w", above=0)


@theorem
def the_stored_energy_is_at_most_G_W_over_the_narrowest():
    """U m <= G W, if each distance is at least m. Weights w_p add up to W; e_p = 1 / d_p."""
    w = [unknown(f"w{p}", above=0) for p in "123"]
    d = [unknown(f"d{p}", above=0) for p in "123"]
    e = [unknown(f"e{p}", above=0) for p in "123"]
    with given(
        _w == sum(w),
        *[_m <= x for x in d],
        *[x * y == 1 for x, y in zip(d, e, strict=True)],
        _stored == _g * sum(a * b for a, b in zip(w, e, strict=True)),
        example=[
            *[x == 1 for x in (_g, _m, *w)],
            _w == 3,
            *[x == 1 for x in d],
            *[x == 1 for x in e],
            _stored == 3,
        ],
    ):
        smalls = [_m * x <= 1 for x in e]
        for p in range(3):
            show(smalls[p], using=[(d[p] - _m) * e[p] >= 0])
        return show(
            _stored * _m <= _g * _w,
            using=[*smalls, *[_g * w[p] * (1 - _m * e[p]) >= 0 for p in range(3)]],
        )


@theorem
def the_closest_pair_stays_within_G_P_over_minus_E():
    """m <= G P / (-E), at every time: E = T - U with T >= 0 makes U >= -E, and U m <= G W.

    Without the Hill test the smallest distance is also that small, so some pair is always
    within G P / (-E). With it, that pair is the same for ever, so the closest pair never drifts
    apart farther than that. W is P here, the sum of m_i m_j.
    """
    motion = unknown("T")
    with given(motion >= 0, _stored == motion + _spare, _stored * _m <= _g * _w):
        return the_stored_energy_is_at_most_G_W_over_the_narrowest() and show(
            _spare * _m <= _g * _w, using=[_spare * _m <= _stored * _m]
        )


# --- 6.1: a start that passes the test, and one that does not. ---


def _hill_numbers(gap, far, speed_in, speed_out):
    """K, 4 G^2 P^3 / M and U^2 I, exactly, for masses 1 and G = 1.

    A pair sits at x = -gap/2 and gap/2, and a third at far.

    The pair moves along y with speeds -speed_in and speed_in, the third with speed_out. These are
    sums over pairs, as `_energy` and `_spin` write them, with the distances worked out by hand as
    the places are on one line.
    """
    places = [-exact(gap) / 2, exact(gap) / 2, exact(far)]
    speeds = [-exact(speed_in), exact(speed_in), exact(speed_out)]
    energy, spin, stored, size = 0, 0, 0, 0
    for i, j in _PAIRS:
        across, passing = places[j] - places[i], speeds[j] - speeds[i]
        energy += passing**2 / 6 - 1 / abs(across)
        spin += across * passing / 3
        stored += 1 / abs(across)
        size += across**2 / 3
    return -2 * energy * spin**2, exact(4 * 27) / 3, stored**2 * size


@theorem
def a_wide_start_passes_the_test_and_a_close_one_does_not():
    """Three bodies of mass 1 with G = 1: a pair 1 apart, and a third at 40, or at 10, going at 1/4.

    At 40 the test is passed (K = 80.04 against 36), and at 10 it is not (K = 8.73). K is also below
    U^2 I of the start in both, as Sundman's inequality says. Not passing is no claim: the test
    is only enough, and the sharp number for the shape of the Euler gate is lower.
    """
    wide, bound, shape_wide = _hill_numbers(1, 40, exact("1/2"), exact("1/4"))
    close, _, shape_close = _hill_numbers(1, 10, exact("1/2"), exact("1/4"))
    return (
        wide > bound
        and close < bound
        and shape_wide >= wide
        and shape_close >= close
        and exact("80.03") < wide < exact("80.04")
        and exact("8.72") < close < exact("8.73")
    )


# --- 6.1 again, with the greatest U^2 I that a change of the closest pair allows. ---


@theorem
def a_tie_has_a_shape_number_of_this_form():
    """With two distances m and the widest x m, U^2 (M I) = G^2 (S + C / x)^2 (S + C x^2).

    C is the weight m_i m_j of the widest pair, and S the sum of the other two. m is gone, as U^2 I
    is a number of the shape alone.
    """
    g, rest, other = (unknown(n, above=0) for n in ("G", "S", "C"))
    near, ratio = unknown("m", above=0), unknown("x", above=0)
    stored = g * (rest / near + other / (ratio * near))
    size = rest * near**2 + other * (ratio * near) ** 2
    return show(stored**2 * size == g**2 * (rest + other / ratio) ** 2 * (rest + other * ratio**2))


@theorem
def a_tie_is_worst_when_the_widest_is_twice_the_others():
    """(S + C / x)^2 (S + C x^2) <= (S + C / 2)^2 (S + 4 C) for every x from 1 to 2.

    Times x^2, the right side less the left one is S C (2 - x) (S x (x^2 + 2 x - 1) + C (2 x^2 - x /
    4 - 1 / 2)), and no factor is below 0 for x from 1 to 2. The triangle allows no more than 2.
    """
    rest, other = unknown("S", above=0), unknown("C", above=0)
    x = unknown("x", above=0)
    with given(x >= 1, x <= 2):
        one = x**2 + 2 * x - 1 >= 0
        show(one, using=[x - 1])
        two = 2 * x**2 - x / 4 - exact("1/2") >= 0
        show(two, using=[x - 1])
        first = x * (x**2 + 2 * x - 1)
        second = 2 * x**2 - x / 4 - exact("1/2")
        parts = rest * first + other * second
        good = parts >= 0
        show(good, using=[one, two, rest * x * (x**2 + 2 * x - 1) >= 0, other * second >= 0])
        most = (rest + other / 2) ** 2 * (rest + 4 * other)
        least = (rest * x + other) ** 2 * (rest + other * x**2)
        same = most * x**2 - least == rest * other * (2 - x) * parts
        show(same)
        less = least <= most * x**2
        show(less, using=[same, rest * other * (2 - x) * parts >= 0, good])
        as_drawn = (rest + other / x) ** 2 * (rest + other * x**2) * x**2 == least
        show(as_drawn)
        return show((rest + other / x) ** 2 * (rest + other * x**2) <= most, using=[less, as_drawn])


@theorem
def the_sharp_number_is_never_above_the_rough_one():
    """(S + C / 2)^2 (S + 4 C) < 4 (S + C)^3, so every start that passes 4 G^2 P^3 / M passes it."""
    rest, other = unknown("S", above=0), unknown("C", above=0)
    return show((rest + other / 2) ** 2 * (rest + 4 * other) < 4 * (rest + other) ** 3)


@theorem
def the_sharp_test_keeps_the_closest_pair():
    """If K M > G^2 (S + C / 2)^2 (S + 4 C) for both pairs but the closest, it stays the closest.

    C is the weight m_i m_j of such a pair, and S the sum of the other two weights. This is the
    condition of Hill stability, and the number is that of three on a line with the last pair twice
    as wide. For three equal masses K has to be above 12.5 and not 36.

    **By hand**, as in `the_closest_pair_is_the_same_for_ever`: if the closest pair changed, there
    would be a first time at which it ties with another pair, both at a distance m > 0. The widest
    is then a pair C that is not the closest of the start, at x m, with x from 1 to 2 by the
    triangle. By `a_tie_has_a_shape_number_of_this_form` and
    `a_tie_is_worst_when_the_widest_is_twice_the_others`, M U^2 I is at most the number above for
    this C, and so below K M. But U^2 I >= K at every time, by
    `the_stored_energy_squared_times_the_size_is_at_least_K`. So there is no such time. m is above 0
    as K > 0 needs a spin, and with a spin the three never meet at one point (Sundman, 1909), which
    is `a_triple_collision_is_not_needed_here`.
    """
    return (
        the_energy_stays_the_same()
        and the_spin_stays()
        and the_stored_energy_squared_times_the_size_is_at_least_K()
        and the_triangle_holds_for_the_distances()
        and a_tie_has_a_shape_number_of_this_form()
        and a_tie_is_worst_when_the_widest_is_twice_the_others()
        and a_start_passes_the_sharp_test_only()
        and the_other_two_never_leave_and_never_collide()
        and the_closest_pair_stays_within_G_P_over_minus_E()
        and a_triple_collision_is_not_needed_here()
    )


def sharp_number(rest, other):
    """(S + C / 2)^2 (S + 4 C), for G = 1. K M has to be above it."""
    return (rest + exact(other) / 2) ** 2 * (rest + 4 * other)


@theorem
def a_start_passes_the_sharp_test_only():
    """Masses 1 and G = 1, with the third at 15 in place of 40 or 10: K is between 12.5 and 36."""
    kept, rough, shape = _hill_numbers(1, 15, exact("1/2"), exact("1/4"))
    return sharp_number(2, 1) / 3 == exact("25/2") and exact("25/2") < kept < rough and kept < shape


# --- 6.2: what energy alone, and energy with the spin of the pair, can say. ---


@theorem
def a_pair_with_spin_cannot_bind_below_a_floor():
    """E12 >= -(G m1 m2)^2 mu / (2 c12^2), for a pair with spin c12 and reduced mass mu.

    The energy of motion is at least c12^2 / (2 mu r^2): it has at least the part across the line,
    which `a_turn_is_at_most_the_product_of_sizes` gives. With x = 1 / r, 2 mu c12^2 E12 is at least
    (c12^2 x - mu gamma)^2 - (mu gamma)^2, with gamma = G m1 m2.
    """
    mu, r, c2, gamma = (unknown(n, above=0) for n in ("mu", "r", "c12^2", "gamma"))
    x, kin, energy = unknown("x", above=0), unknown("kin"), unknown("E12")
    with given(x * r == 1, kin * 2 * mu >= c2 * x**2, energy == kin - gamma * x):
        step = 2 * mu * c2 * energy >= c2**2 * x**2 - 2 * mu * c2 * gamma * x
        show(step, using=[c2 * (kin * 2 * mu - c2 * x**2) >= 0])
        return show(2 * mu * c2 * energy >= -((gamma * mu) ** 2), using=[step, c2 * x - mu * gamma])


@theorem
def a_circle_reaches_the_floor_and_so_a_pair_binds_as_tightly_as_it_likes():
    """On a circle, E12 = -gamma / (2 r) and c12^2 = mu gamma r: the floor is met at any r.

    For any depth D there is an r with E12 below -D, and its spin goes down with r. So no number
    puts the energy of a pair above a floor, unless its spin is bounded below: **E alone gives no
    reason that a body cannot leave**. That shows no start where one does leave, and none is
    used here.
    """
    mu, r, c2, gamma, depth = (unknown(n, above=0) for n in ("mu", "r", "c12^2", "gamma", "D"))
    energy = unknown("E12")
    with given(c2 == mu * gamma * r, energy == -gamma / (2 * r)):
        floor = show(2 * mu * c2 * energy == -((gamma * mu) ** 2))
    with given(energy == -gamma / (2 * r), r * 2 * depth < gamma):
        deep = show(energy < -depth, using=[gamma - 2 * depth * r > 0])
    return floor and deep


@theorem
def a_leaver_needs_the_pair_to_be_no_tighter_than_the_floor():
    """If the third is gone, E = E12 + (what it carries off, at least 0). So E >= E12 >= the floor.

    With a spin s^2 <= c12^2 that the pair has at that time, 2 mu s^2 E >= -(gamma mu)^2. So if
    2 mu s^2 E < -(gamma mu)^2 the third body cannot leave. **That is a no only for a pair that
    keeps a spin**, and nothing here shows that one does: the spin of the pair is not kept, and the
    leaver can carry any of it off. It is `sorry` below.
    """
    mu, s2, c2, gamma = (unknown(n, above=0) for n in ("mu", "s^2", "c12^2", "gamma"))
    total, pair = unknown("E"), unknown("E12")
    with given(
        total >= pair,
        c2 >= s2,
        2 * mu * c2 * pair >= -((gamma * mu) ** 2),
    ):
        return show(
            2 * mu * s2 * total >= -((gamma * mu) ** 2),
            using=[2 * mu * s2 * pair >= -((gamma * mu) ** 2)],
        )


# --- The branch. ---


@theorem
def two_of_the_three_never_leave_when_the_test_is_passed():
    """6.1, yes: K M > 4 G^2 P^3 at the start. Shown for every start that passes, and one does."""
    return (
        the_closest_pair_is_the_same_for_ever()
        and the_other_two_never_leave_and_never_collide()
        and the_closest_pair_stays_within_G_P_over_minus_E()
        and a_wide_start_passes_the_test_and_a_close_one_does_not()
    )


@theorem
def the_third_body_is_still_open():
    """6.1, yes, after that: does the body outside the closest pair ever leave with speed to spare?

    The test keeps the closest pair, and says that the three are never close to a Lagrange or an
    Euler shape. It does not say that the third stays: a tight pair with a distant body on a wide
    ellipse
    passes it, and the body may leave or come back.
    """
    return sorry(
        "open: for a start that passes the test, whether the body outside the closest pair is ever "
        "thrown out; no argument is known here that settles it either way"
    )


@theorem
def a_triple_collision_is_not_needed_here():
    """Collisions of two bodies are covered above: only the closest pair can collide."""
    return sorry(
        "known, not needed here: a triple collision needs the spin c to be 0 (Sundman, 1909)"
    )


@theorem
def energy_with_the_spin_of_the_pair_is_open_for_the_pair_spin():
    """6.2: the pair keeps a spin s > 0 at every time, from the start, so the floor is a bound."""
    return (
        a_pair_with_spin_cannot_bind_below_a_floor()
        and a_circle_reaches_the_floor_and_so_a_pair_binds_as_tightly_as_it_likes()
        and a_leaver_needs_the_pair_to_be_no_tighter_than_the_floor()
        and sorry(
            "open: from the start, a number s > 0 with s^2 <= (spin of the pair)^2 at every time "
            "that the third could be gone. The pair and the third trade spin, so it may be 0"
        )
    )


@theorem
def question_6_is_split_into_what_is_a_no_and_what_is_open():
    """The NO is for two bodies when the test is passed, or for one given body with a spin floor.

    Not a NO to question 6: it still asks about the third, and about starts that do not pass.
    """
    return (
        two_of_the_three_never_leave_when_the_test_is_passed()
        and the_third_body_is_still_open()
        and the_sharp_test_keeps_the_closest_pair()
        and the_sharp_number_is_never_above_the_rough_one()
        and a_triple_collision_is_not_needed_here()
        and energy_with_the_spin_of_the_pair_is_open_for_the_pair_spin()
    )
