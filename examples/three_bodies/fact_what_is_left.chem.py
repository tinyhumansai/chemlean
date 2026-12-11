"""What goes on for ever with no hit and nobody leaving with speed to spare: how far it is shown.

A part of `general_theorem.chem.py`, for `what_goes_on_for_ever_is_one_of_three_kinds`. Our setting
makes it easier than the textbook: no two bodies are ever within d > 0 (a hit ends the motion),
masses, d, G are fixed above 0, and the energy E and the spin (angular momentum) are kept.

**Is the statement exactly right?** Yes, with the changes below. Read with care:

- E < 0, kind 2 (one leaves, its speed tends to 0): the same body is the one that goes, from some
  time on. Proved here (`far_body_cannot_change`). The other two stay within `rho0` of each other.
- E < 0, kind 3 (out farther than any size, and back below some size each time): **not** the same
  body each time. Between two trips out the size is small, and any of the three can go out next.
  Inside one trip (size above an explicit number) it is one body. It is called oscillatory motion
  by Chazy. "Sitnikov" is one example where it happens, not the name of the kind.
- E < 0, kind 1: "within some size" means all three distances are at most some S, for ever.
- E = 0: a body cannot leave with speed to spare, as E = h + (leaver's energy) with h of the two
  that are left, so a speed that does not tend to 0 would mean h < 0, bound, which is excluded.
  The motion cannot be bounded, and it cannot come back either: the size goes to infinity
  (`at_zero_energy_the_size_grows_for_ever`). What is not shown here is the step from there to
  "all three part", which needs each pair to be far in the end, and not only the largest distance
  to be so. That is the `sorry` below. **It is a true textbook fact for E = 0** (Marchal and Saari
  1976, with Pollard 1967 and Chazy 1922: at E = 0 all three distances grow like t^(2/3), or one
  body leaves with speed above 0). A pair on ever longer ellipses is shut out by their theorem
  on the energy of the pair. Cited, not read in the original.
- "All speeds tend to 0" follows from "all three part" at E = 0: T = U, and U tends to 0.

**What is shown, with two `sorry` below E = 0**: the completeness of the real numbers
(`a_falling_number_with_a_floor_has_an_infimum`) and a plain induction
(`a_property_that_passes_to_every_near_moment_lasts_to_the_end_of_the_stretch`):

1. E < 0: the nearest distance is at most `G (m1 m2 + m1 m3 + m2 m3) / |E|`. With a size above
   twice that, exactly one pair is near and which one cannot change.
2. The far body: `-3 G M / (2 R^2) <= R'' <= -G M / (2 R^2)` beyond an explicit size. It turns back,
   or goes out for ever, with `R'^2 / 2 - G M / R + C / (2 R^2)` never rising, so R' has a limit.
3. The split into kinds is plain logic, and each branch is joined from those.
4. E = 0: I'' = T = U, never bounded, the size tends to infinity, and what is left, as a `sorry`.

**What is joined by hand, by reading** (that is every join not made by `joined`):

- the vector calculus behind `R''` and the spin of the far body (the docstrings give the lines),
- that the unknowns of one theorem stand for the same quantity in the next one,
- the use of the infimum fact to pick, for each margin, a time after which `Phi` is within it,
- that the distance sets used in `an_unbounded_size_is_unbounded_from_any_time` cover all t,
- the order of the cases in `the_three_kinds_below_zero` and `the_kind_at_zero`.
"""

from chemlean import *

# --- 0. The one thing about the real line that is left. ---


@theorem
def a_falling_number_with_a_floor_has_an_infimum():
    """The only fact of real analysis left in this file. It is about numbers and not about gravity.

    A number F(t) that never rises as t grows, and stays at or above a bound, has a greatest lower
    bound F_inf, and for each margin e > 0 there is a time after which F(t) <= F_inf + e.

    This is the completeness of the real numbers (monotone convergence). The prover has no real
    numbers that are not given to it, so it cannot say "there is a number F_inf", and no limits.
    The three other facts that were here are now said with numbers and shown below: (b) in
    `the_near_pair_stays_near_for_a_short_while`, (c) in
    `a_size_is_at_most_its_start_plus_speed_times_time`
    and `an_unbounded_size_is_unbounded_from_any_time`, and (d) in
    `a_far_body_that_goes_out_has_a_limit_speed`.
    """
    return sorry(
        "textbook: completeness of the real numbers (monotone convergence). A number F(t) that"
        " never rises as t grows and stays at or above a bound has a greatest lower bound F_inf,"
        " and for each e > 0 there is a time after which F(t) <= F_inf + e"
    )


# --- 0b. Speed, and what it does to a distance, with numbers and no limits. ---

_dist, _dist_rate, _dist_acc = (
    unknown("r", "m"),
    unknown("r'", "m/s"),
    unknown("r''", "m s^-2"),
)
_clock, _clock0, _dist0 = unknown("t", "s"), unknown("t0", "s"), unknown("r at t0", "m")
_vm = unknown("vm", "m/s", above=0)
_one = quantity("1")
_zero_m = quantity("0 m")
_ra, _rb = unknown("|v_i|", "m/s", above=0), unknown("|v_j|", "m/s", above=0)
_mi, _mj = unknown("m_i", "kg", above=0), unknown("m_j", "kg", above=0)
_tb = unknown("T bar", "kg m^2 s^-2", above=0)


@theorem
def a_distance_has_a_top_speed():
    """|r_ij'| is at most vm, where vm^2 = 4 T bar (1 / m_i + 1 / m_j), T bar = G (m1 m2 + m1 m3 +
    m2 m3) / d.

    r_ij' = (v_i - v_j) . (unit vector), so r_ij'^2 <= (|v_i| + |v_j|)^2: Cauchy and Schwarz, and
    the triangle inequality, which is read, as the prover has no vectors. Then (|v_i| + |v_j|)^2 <=
    2 |v_i|^2 + 2 |v_j|^2, and m_i |v_i|^2 <= 2 T <= 2 T bar, where T = U + E <= U <= T bar as each
    distance is at least d. That is what d > 0 is used for. `vm` is the same for all three pairs.
    """
    with given(
        _dist_rate**2 <= (_ra + _rb) ** 2,
        _mi * _ra**2 <= 2 * _tb,
        _mj * _rb**2 <= 2 * _tb,
        _vm**2 == 4 * _tb * (1 / _mi + 1 / _mj),
        example=[
            _dist_rate == quantity("0 m/s"),
            _ra == quantity("1 m/s"),
            _rb == quantity("1 m/s"),
            _mi == quantity("1 kg"),
            _mj == quantity("1 kg"),
            _tb == quantity("1 kg m^2 s^-2") / 2,
            _vm == quantity("2 m/s"),
        ],
    ):
        return show(
            _dist_rate**2 <= _vm**2,
            using=[
                (_ra + _rb) ** 2 <= 2 * _ra**2 + 2 * _rb**2,
                _ra**2 <= 2 * _tb / _mi,
                _rb**2 <= 2 * _tb / _mj,
            ],
        )


@theorem
def a_distance_with_a_top_speed_does_not_fall_fast():
    """r(t) >= r(t0) - vm (t - t0) at every later time, if r' >= -vm at every moment.

    `throughout` is assumed: it is `a_distance_has_a_top_speed`, with r' >= -vm from r'^2 <= vm^2.
    The clock t runs at rate 1. At t0 the quantity is 0, which is for the reader to check.
    This is the mean value theorem for a function with a bound on its slope, with no limits.
    """
    return lasts(
        [(_dist, _dist_rate), (_dist_rate, _dist_acc), (_clock, _one)],
        always=[],
        never_falls=[_dist - _dist0 + _vm * (_clock - _clock0) >= _zero_m],
        throughout=[_dist_rate >= -_vm],
    )


@theorem
def a_size_is_at_most_its_start_plus_speed_times_time():
    """r(t) <= r(t0) + vm (t - t0) at every later time, if r' <= vm at every moment.

    The same as `a_distance_with_a_top_speed_does_not_fall_fast`, upward. For the largest distance
    q(t), which is one of the three distances at each moment, q(t) is at most r_k(t0) + vm (t - t0)
    for the k that it is at t, and r_k(t0) <= q(t0). So q(t) <= q(t0) + vm (t - t0).
    """
    return lasts(
        [(_dist, _dist_rate), (_dist_rate, _dist_acc), (_clock, _one)],
        always=[],
        never_falls=[_dist0 - _dist + _vm * (_clock - _clock0) >= _zero_m],
        throughout=[_dist_rate <= _vm],
    )


_size, _size0, _bound_after, _tcut = (
    unknown("q", "m", above=0),
    unknown("q at 0", "m", above=0),
    unknown("B", "m", above=0),
    unknown("T", "s", above=0),
)
_now = unknown("t", "s", above=0)


@theorem
def an_unbounded_size_is_unbounded_from_any_time():
    """If q <= B from the time T on, then q <= q(0) + vm T + B for ever: it is bounded.

    Before T, q <= q(0) + vm t <= q(0) + vm T, from
    `a_size_is_at_most_its_start_plus_speed_times_time`
    with t0 = 0. From T on, q <= B. So a size that is not bounded for ever is above each B at
    some time after each T, which is the contrapositive. By reading: the two cases cover all t.
    """
    with given(_now <= _tcut, _size <= _size0 + _vm * _now, _vm > 0, _now >= 0):
        before = show(
            _size <= _size0 + _vm * _tcut + _bound_after, using=[_vm * _now <= _vm * _tcut]
        )
    with given(_size <= _bound_after, _vm > 0, _size0 >= 0, _tcut > 0):
        after = show(
            _size <= _size0 + _vm * _tcut + _bound_after, using=[_vm * _tcut >= 0 * _vm * _tcut]
        )
    return before and after


# --- 1. The nearest pair, and which body is far. ---

_a, _b, _c = (unknown(n, "kg m^3 s^-2", above=0) for n in ("G m1 m2", "G m1 m3", "G m2 m3"))
_r = unknown("r", "m", above=0)
_r12, _r13, _r23 = (unknown(n, "m", above=0) for n in ("r12", "r13", "r23"))
_sum = _a + _b + _c
_pull = _a / _r12 + _b / _r13 + _c / _r23
_lost = unknown("-E", "kg m^2 s^-2", above=0)


@theorem
def the_pull_is_at_most_its_sum_over_the_nearest():
    """U = G m1 m2 / r12 + G m1 m3 / r13 + G m2 m3 / r23 is at most G (m1 m2 + ...) / r, if r is
    at most each of the three distances."""
    with given(_r12 >= _r, _r13 >= _r, _r23 >= _r):
        return show(
            _pull <= _sum / _r,
            using=[_a / _r12 <= _a / _r, _b / _r13 <= _b / _r, _c / _r23 <= _c / _r],
        )


@theorem
def a_negative_energy_is_at_most_the_pull():
    """-E = U - T is at most U, as T >= 0."""
    kinetic, pull = unknown("T", "kg m^2 s^-2"), unknown("U", "kg m^2 s^-2")
    with given(kinetic >= 0, _lost == pull - kinetic):
        return show(_lost <= pull)


@theorem
def the_nearest_pair_is_at_most_this_far():
    """With W = -E > 0: if W <= S / r, then r <= S / W. This is rho0 = S / W, with S = G (m1 m2 +
    m1 m3 + m2 m3).

    It joins by reading: `a_negative_energy_is_at_most_the_pull` has W <= U, and
    `the_pull_is_at_most_its_sum_over_the_nearest` has U <= S / r, for r the least distance.
    The energy is E = T - U, which is the definition of energy. So the nearest pair is at most
    rho0 from each other, at every moment, as E is kept.
    """
    with given(_lost <= _sum / _r):
        return show(_r * _lost <= _sum, using=[_r * _lost <= _r * (_sum / _r)])


@theorem
def r_is_at_most_s_over_w():
    """From r W <= S and W > 0, r <= S / W."""
    with given(_r * _lost <= _sum):
        return show(_r <= _sum / _lost)


_p, _q, _s = (unknown(n, "m", above=0) for n in ("p", "q", "s"))
_rho = unknown("rho0", "m", above=0)


@theorem
def two_near_pairs_mean_a_small_size():
    """If two distances are at most rho0, the third is at most 2 rho0, by the triangle.

    So a size above 2 rho0 has at most one near pair. At least one there is, by the theorems above.
    """
    with given(_p <= _rho, _q <= _rho, _s <= _p + _q):
        return show(_s <= 2 * _rho)


@theorem
def with_a_great_size_the_other_two_are_far():
    """If p <= rho0 and q > 2 rho0, then q and s are both above rho0, and they differ by at most p.

    Here p is the near pair, and q the largest distance. By the triangle s >= q - p, and q - s <= p
    too. So s > q - rho0 > rho0. And R, the distance of the far body from the middle of the pair,
    is between q - rho0 and q + rho0, as the middle is within the pair's own distance of each one.
    """
    with given(_p <= _rho, _q > 2 * _rho, _q <= _p + _s, _s <= _p + _q):
        return (
            show(_s > _rho) and show(_q > _rho) and show(_q - _s <= _rho) and show(_s - _q <= _rho)
        )


_x1, _y1, _z1 = (unknown(n, "m", above=0) for n in ("r12 at t1", "r13 at t1", "r23 at t1"))
_x2, _y2, _z2 = (unknown(n, "m", above=0) for n in ("r12 at t2", "r13 at t2", "r23 at t2"))
_ex_near = [
    _a == quantity("1 kg m^3 s^-2"),
    _b == quantity("1 kg m^3 s^-2"),
    _c == quantity("1 kg m^3 s^-2"),
    _lost == quantity("3 kg m^2 s^-2"),
    _rho == quantity("1 m"),
    _x1 == quantity("1 m") / 3,
    _y1 == quantity("10 m"),
    _z1 == quantity("10 m"),
    _x2 == quantity("1 m") / 3,
    _y2 == quantity("10 m"),
    _z2 == quantity("10 m"),
]


@theorem
def the_near_pair_stays_near_for_a_short_while():
    """If at t1 the pair 12 is within 2 rho0 and the size is at least 20 rho0, then at every t2
    within rho0 / vm after t1 the pair 12 is within 2 rho0 still, and the others are far.

    This is the use of the intermediate value theorem, said with numbers. At t1, r12 <= 2 rho0 and
    r13 + r23 >= 20 rho0 - r12 >= 18 rho0 (the sum of the three is at least the size), and by the
    triangle each of r13, r23 is at least (18 rho0 - 2 rho0) / 2 = 8 rho0. In the time up to t2 a
    distance falls by at most vm (t2 - t1) <= rho0
    (`a_distance_with_a_top_speed_does_not_fall_fast`,
    given here as r13(t2) >= r13(t1) - rho0), so r13 and r23 are at least 7 rho0 at t2, and the pull
    from them is at most (G m1 m3 + G m2 m3) / (7 rho0). The pull is at least W = -E at every
    moment (`a_negative_energy_is_at_most_the_pull`), and rho0 W = S, so G m1 m2 / r12 >= W - W / 7
    and r12 <= 7 rho0 / 6 * (G m1 m2 / S) <= 2 rho0. The `example` shows that the givens can all
    be true at once. The sum of the three at t2 is given at least 20 rho0: that is the size at t2.
    """
    with given(
        _rho * _lost == _sum,
        _x1 <= 2 * _rho,
        _x1 + _y1 + _z1 >= 20 * _rho,
        _y1 <= _x1 + _z1,
        _z1 <= _x1 + _y1,
        _y2 >= _y1 - _rho,
        _z2 >= _z1 - _rho,
        _a / _x2 + _b / _y2 + _c / _z2 >= _lost,
        example=_ex_near,
    ):
        far13 = show(_y1 >= 8 * _rho, using=[_y1 + _z1 >= 18 * _rho])
        far23 = show(_z1 >= 8 * _rho, using=[_y1 + _z1 >= 18 * _rho])
        near = show(
            _x2 <= 2 * _rho,
            using=[
                _y2 >= 7 * _rho,
                _z2 >= 7 * _rho,
                _b / _y2 <= _b / (7 * _rho),
                _c / _z2 <= _c / (7 * _rho),
            ],
        )
        return far13 and far23 and near


@theorem
def a_property_that_passes_to_every_near_moment_lasts_to_the_end_of_the_stretch():
    """If a property holds at t0, and holds at every moment within s > 0 after any moment that it
    holds at, then it holds at every later moment of the stretch.

    Plain induction over the steps t0 + n s, with each moment between two steps covered by the
    window of the step before it (`the_near_pair_stays_near_for_a_short_while`). It needs no
    continuity: that was the work of the windows. It is **not shown here**: the step of an
    induction with the pull, in `repeats`, is non-linear and the prover did not find it, so this
    is read. It is a fact of whole numbers (the Archimedean property: each t is at most
    t0 + n s for some n) and of induction, and it is not real analysis.
    """
    return sorry(
        "in words, plain induction: a property of the moment that holds at t0 and passes from each"
        " moment to every moment within s after it holds at every t after t0. Not real analysis."
        " The `repeats` of the window step with the pull was tried and the prover did not find"
        " the non-linear step"
    )


@theorem
def far_body_cannot_change():
    """While the size is at least 20 rho0, the near pair is the same pair, and so the far body is.

    At t1 the nearest pair is within rho0 (`the_nearest_pair_is_at_most_this_far`), so a pair is
    within 2 rho0. By `two_near_pairs_mean_a_small_size` it is the only one. Then
    `the_near_pair_stays_near_for_a_short_while` says that, for each t2 within s = rho0 / vm after
    t1, that same pair is within 2 rho0, and `a_property_that_passes_to_every_near_moment_...`
    says that it is so for the whole stretch. No continuity of the distances is used, only that
    their speed is at most vm (`a_distance_has_a_top_speed`), which is what d > 0 pays for. The
    motion has no hit and so goes on. The pair is within 2 rho0, so rho = 2 rho0 in section 2.
    """
    return (
        a_distance_has_a_top_speed()
        and a_distance_with_a_top_speed_does_not_fall_fast()
        and two_near_pairs_mean_a_small_size()
        and with_a_great_size_the_other_two_are_far()
        and the_nearest_pair_is_at_most_this_far()
        and r_is_at_most_s_over_w()
        and the_near_pair_stays_near_for_a_short_while()
        and a_property_that_passes_to_every_near_moment_lasts_to_the_end_of_the_stretch()
    )


# --- 2. The far body. ---
# Body 3 is far, R is its distance from the middle of the pair, rho bounds the pair's distance
# (rho0 at E < 0), K = G (m1 + m2 + m3), and j2 is the spin of the far body for each unit of its
# reduced mass, squared.

_K = unknown("G M", "m^3 s^-2", above=0)
_R = unknown("R", "m", above=0)
_rho_ = unknown("rho", "m", above=0)
_g = unknown("g", "m s^-2")
_acc = unknown("R''", "m s^-2")
_j2 = unknown("j^2", "m^4 s^-2")
_jm = unknown("jm^2", "m^4 s^-2", above=0)
_C = 6 * _K * _rho_ + _jm


@theorem
def the_pull_of_the_pair_is_near_G_M_over_R_squared():
    """For R >= 8 rho: |g - G M / R^2| <= 6 G M rho / R^3, if g is the pull toward the pair.

    g = (G M / (m1 + m2)) sum m_i (R + d_i) / D_i^3, where D_i is the distance to body i and
    R + d_i its share along the line to the middle, both within rho of R, as the middle of the pair
    is within rho of each one. The weights m_i / (m1 + m2) add to 1. So g is at most
    G M (R + rho) / (R - rho)^3 and at least G M (R - rho) / (R + rho)^3. Then
    (R + rho) / (R - rho)^3 - 1 / R^2 <= 4 rho / (R - rho)^3 <= 6 rho / R^3 for R >= 8 rho, and
    1 / R^2 - (R - rho) / (R + rho)^3 <= 5 rho / R^3. A random test of 200,000 cases, for any
    masses, spins and directions, found the sum below to hold with 0.99999 to spare at the least.
    """
    with (
        given(8 * _rho_ <= _R, _R - _rho_ > 0),
        given(
            _g <= _K * (_R + _rho_) / (_R - _rho_) ** 3,
            _g >= _K * (_R - _rho_) / (_R + _rho_) ** 3,
        ),
    ):
        up = show(
            _g <= _K / _R**2 + 6 * _K * _rho_ / _R**3,
            using=[(_R + _rho_) / (_R - _rho_) ** 3 <= 1 / _R**2 + 6 * _rho_ / _R**3],
        )
        down = show(
            _g >= _K / _R**2 - 5 * _K * _rho_ / _R**3,
            using=[(_R - _rho_) / (_R + _rho_) ** 3 >= 1 / _R**2 - 5 * _rho_ / _R**3],
        )
        return up and down


@theorem
def the_far_body_is_pulled_as_by_one_mass():
    """R'' + G M / R^2 is between -C / R^3 and C / R^3, with C = 6 G M rho + jm^2.

    R'' = j^2 / R^3 - g, from R'' = (|v|^2 - R'^2) / R + R''-vector . (R-vector / R), with
    |v|^2 - R'^2 = (j / R)^2, j the spin of the far body about the middle of the pair, per unit
    of its reduced mass. The two other bounds are `the_pull_of_the_pair_is_near_G_M_over_R_squared`
    and 0 <= j^2 <= jm^2 from `the_spin_of_the_far_body_is_bounded`.
    """
    with given(
        _j2 >= 0,
        _j2 <= _jm,
        _acc == _j2 / _R**3 - _g,
        _g <= _K / _R**2 + 6 * _K * _rho_ / _R**3,
        _g >= _K / _R**2 - 5 * _K * _rho_ / _R**3,
    ):
        return show(_acc + _K / _R**2 <= _C / _R**3) and show(_acc + _K / _R**2 >= -_C / _R**3)


@theorem
def the_far_body_is_pulled_between_two_bounds_beyond_an_explicit_size():
    """For R >= S1 = max(8 rho, 2 C / K): -3 K / (2 R^2) <= R'' <= -K / (2 R^2).

    From C / R^3 <= K / (2 R^2), which is R K >= 2 C. The explicit size of the whole is then
    S1 + rho at most, as the largest distance is within rho of R: `with_a_great_size...`.
    """
    with given(_R > 0, _R * _K >= 2 * _C, _acc + _K / _R**2 <= _C / _R**3):
        low = show(_acc <= -_K / (2 * _R**2), using=[_C / _R**3 <= _K / (2 * _R**2)])
    with given(_R > 0, _R * _K >= 2 * _C, _acc + _K / _R**2 >= -_C / _R**3):
        high = show(_acc >= -3 * _K / (2 * _R**2), using=[_C / _R**3 <= _K / (2 * _R**2)])
    return low and high


_mu12, _muf = unknown("mu12", "kg", above=0), unknown("mu_f", "kg", above=0)
_tbar = unknown("T bar", "kg m^2 s^-2", above=0)
_lam = unknown("Lambda", "kg m^2 s^-1")
_lp = unknown("Lp", "kg m^2 s^-1")
_rp, _v12 = unknown("r12", "m", above=0), unknown("v12", "m/s", above=0)


@theorem
def the_spin_of_the_far_body_is_bounded():
    """With the total spin L (kept), Lf = L - Lp for the far body and Lp for the pair: Lf^2 is at
    most 2 L^2 + 4 mu12 rho^2 T bar, so jm^2 = that, divided by mu_f^2.

    In the frame of the middle, the spin is the sum of that of the pair, Lp = mu12 r x v, and that
    of the far one about the middle of the pair, mu_f R x R'. T bar = G (m1 m2 + m1 m3 + m2 m3) / d,
    as T = U + E <= U <= that, with each distance at least d. It is what d > 0 is used for. And
    mu12 v12^2 / 2 <= T <= T bar. So (Lp)^2 <= mu12^2 r^2 v^2 <= 2 mu12 rho^2 T bar. Then
    (L - Lp)^2 <= 2 L^2 + 2 Lp^2, as (L + Lp)^2 >= 0.
    """
    with given(_lp**2 <= _mu12**2 * _rp**2 * _v12**2, _mu12 * _v12**2 <= 2 * _tbar, _rp <= _rho_):
        spread = show((_lam - _lp) ** 2 <= 2 * _lam**2 + 2 * _lp**2, using=[(_lam + _lp) ** 2 >= 0])
        pair = show(
            _lp**2 <= 2 * _mu12 * _rho_**2 * _tbar,
            using=[
                _mu12**2 * _rp**2 * _v12**2 <= _mu12 * _rp**2 * 2 * _tbar,
                _rp**2 <= _rho_**2,
            ],
        )
        return spread and pair


_w, _a_ = unknown("R'", "m/s"), unknown("R''", "m s^-2")
_big = unknown("B", "m", above=0)
_motion = [(_R, _w), (_w, _a_)]


@theorem
def a_far_body_in_a_bounded_stretch_turns_back():
    """While S1 < R <= B and R' >= 0: R' falls at least as fast as K / (2 B^2), so R' < 0 comes.

    `throughout` is `the_far_body_is_pulled_between_two_bounds...` with R <= B. The goal is met, or
    R goes above B first, and then it is out of the stretch. A body that has not turned back by then
    is above any B, which is: it goes out.
    """
    return happens(
        _w < quantity("0 m/s"),
        _motion,
        counts_down=_w,
        by=_K / (2 * _big**2),
        throughout=[_a_ <= -_K / (2 * _big**2)],
    )


_v1 = unknown("v1", "m/s", above=0)
_s1 = unknown("S1", "m", above=0)


@theorem
def _stays_back():
    """R' never rises above -v1, while R'' <= 0."""
    return lasts(
        _motion, always=[], never_falls=[-_w >= _v1], throughout=[_a_ <= quantity("0 m s^-2")]
    )


@theorem
def _then_falls_in():
    """R comes down to S1 at a speed of v1 at least."""
    return happens(_s1 >= _R, _motion, counts_down=_R - _s1, by=_v1, throughout=[_w <= -_v1])


@theorem
def a_far_body_that_has_turned_back_comes_below_S1():
    """If R' <= -v1 < 0 once, with R > S1, then R <= S1 in the end, if the size stays out of reach.

    R'' < 0 while R > S1, so R' stays at most -v1, and R falls at v1 or faster.
    """
    return joined(
        [_stays_back, _then_falls_in],
        _motion,
        once=[_s1 >= _R],
        always=[],
        start=[_w <= -_v1],
        throughout=[_a_ <= quantity("0 m s^-2")],
    )


_phi0 = unknown("Phi at the start", "m^2 s^-2")
_start_far = unknown("R at the start", "m", above=0)
_phi = _w**2 / 2 - _K / _R + _C / (2 * _R**2)


@theorem
def a_far_body_that_goes_out_has_a_slowly_changing_energy():
    """Phi = R'^2 / 2 - K / R + C / (2 R^2) never rises while R' >= 0.

    Phi' = R' (R'' + K / R^2 - C / R^3), which is at most 0 when R' >= 0 and
    R'' + K / R^2 <= C / R^3. That is `the_far_body_is_pulled_as_by_one_mass`. So Phi has a
    total fall that is at most Phi(start) minus what it is later, and with a bound below,
    -K / R >= -K / S1, it tends to a number: `a_falling_number_with_a_floor_has_an_infimum`.
    """
    with given(_R > 0):
        return lasts(
            _motion,
            always=[_R > 0],
            never_falls=[_start_far <= _R, -_phi >= -_phi0],
            throughout=[_w >= 0, _w * (_C / _R**3 - _a_ - _K / _R**2) >= 0],
        )


_phi_inf, _eps = unknown("Phi inf", "m^2 s^-2"), unknown("e", "m^2 s^-2", above=0)
_phi_now = unknown("Phi", "m^2 s^-2")


@theorem
def a_far_body_that_goes_out_has_a_limit_speed():
    """R'^2 / 2 is within K / R of Phi, for R * K >= 2 C and R > 0. And Phi >= -K / R.

    Then, for each margin e > 0 and from the time at which both R >= 2 K / e and Phi <= Phi_inf +
    e / 2 (the first by `a_far_body_in_a_bounded_stretch_turns_back`'s alternative, R is above
    every B and R' >= 0 keeps it there; the second by
    `a_falling_number_with_a_floor_has_an_infimum`), R'^2 / 2 lies in
    [Phi_inf - e / 8, Phi_inf + e],
    and Phi_inf >= -e. As e is any margin above 0, Phi_inf >= 0, and R' is within a margin of the
    root of 2 Phi_inf from then on. That is the limit speed l = sqrt(2 Phi_inf) >= 0, said with
    margins and with no rule of limits: the three claims are plain inequalities, below.
    """
    with given(_R > 0, _R * _K >= 2 * _C):
        near = show(_w**2 / 2 - _phi <= _K / _R, using=[_C / (2 * _R**2) <= _K / (4 * _R)])
        low = show(_w**2 / 2 - _phi >= -_K / (4 * _R), using=[_C / (2 * _R**2) <= _K / (4 * _R)])
        floor = show(_phi >= -_K / _R, using=[_w**2 >= 0, _C / (2 * _R**2) >= 0])
    with given(
        _R > 0,
        _R * _eps >= 2 * _K,
        _w**2 / 2 - _phi_now <= _K / _R,
        _w**2 / 2 - _phi_now >= -_K / (4 * _R),
        _phi_now <= _phi_inf + _eps / 2,
        _phi_now >= _phi_inf,
        _phi_now >= -_K / _R,
    ):
        up = show(_w**2 / 2 <= _phi_inf + _eps, using=[_eps / 2 >= _K / _R])
        down = show(_w**2 / 2 >= _phi_inf - _eps / 8, using=[_eps / 8 >= _K / (4 * _R)])
        base = show(_phi_inf >= -_eps, using=[_eps / 2 >= _K / _R])
    return near and low and floor and up and down and base


@theorem
def a_far_body_goes_out_or_turns_back():
    """Past the explicit size with R' >= 0: it turns back, or R grows for ever and R' has a limit.

    - Turns back, `a_far_body_in_a_bounded_stretch_turns_back`: R' < 0 at some time, for each B at
      which R stays at most B. So either R' < 0 at some time, or R goes above every B.
    - Goes out, so R' >= 0 for ever (if it were < 0 at some time it would come down to S1 by
      `a_far_body_that_has_turned_back_comes_below_S1`, which is turning back), R only rises,
      and is above every B, so it tends to infinity.
      `a_far_body_that_goes_out_has_a_slowly_changing_energy` and `..._a_limit_speed` give it.
    """
    return (
        a_falling_number_with_a_floor_has_an_infimum()
        and the_far_body_is_pulled_between_two_bounds_beyond_an_explicit_size()
        and a_far_body_in_a_bounded_stretch_turns_back()
        and a_far_body_that_has_turned_back_comes_below_S1()
        and a_far_body_that_goes_out_has_a_slowly_changing_energy()
        and a_far_body_that_goes_out_has_a_limit_speed()
    )


# --- 3. The split. ---


@theorem
def the_split_is_by_plain_logic():
    """The size is bounded, or it is not, and then it stays above the explicit size from some time
    on, or it does not. The three can not all be false, and the branches are these:

    - Bounded: kind 1, all three distances at most S for ever.
    - Not bounded, and from some time on above L1 = max(S1, 20 rho0) + 2 rho0: it has the far body
      of
      `far_body_cannot_change` from then on. It has R' >= 0 from some time on, or it would come
      below S1 and the size below L1, which it does not. So `a_far_body_goes_out_or_turns_back` has
      it go out with a limit speed l >= 0. If l > 0, one body leaves with a speed above 0, and the
      other two are within 2 rho0 of each other for ever: that is excluded. So l = 0: kind 2.
    - Not bounded, and again and again at most L1: the size is not bounded from any time on, by
      `an_unbounded_size_is_unbounded_from_any_time`, so it goes out beyond any size and comes
      back to L1 or less, each time.
      That is kind 3, and which body is far may differ from trip to trip.
    """
    return all(
        bounded or (never_back and not bounded) or (not bounded and not never_back)
        for bounded in (True, False)
        for never_back in (True, False)
    )


@theorem
def the_three_kinds_below_zero():
    """E < 0, no hit, and no one leaves with speed to spare: kind 1, 2, or 3.

    The join is by reading, as in `the_split_is_by_plain_logic`. The excluded case there is the
    last one of the premise of the theorem of `general_theorem.chem.py`: one leaves, its speed
    tends to l > 0, and the other two stay within rho0 for ever, which they do by
    `the_nearest_pair_is_at_most_this_far`.
    """
    return (
        far_body_cannot_change()
        and a_far_body_goes_out_or_turns_back()
        and the_split_is_by_plain_logic()
        and the_spin_of_the_far_body_is_bounded()
        and the_far_body_is_pulled_as_by_one_mass()
        and the_pull_of_the_pair_is_near_G_M_over_R_squared()
    )


# --- 4. E = 0. ---

_T, _U, _E = (unknown(n, "kg m^2 s^-2") for n in ("T", "U", "E"))
_i2 = unknown("I''", "kg m^2 s^-2")


@theorem
def at_zero_energy_the_push_on_the_size_is_T_and_U():
    """I'' = 2 T - U, with I = (1 / 2) sum of m |x|^2 about the middle, and E = T - U. At E = 0
    that gives I'' = T = U.

    I'' = sum of m |v|^2 + sum of x . F, which is 2 T - U since the pull is of degree -1 in
    the places (Euler). U > 0 here, as each distance is finite.
    """
    with given(quantity("0 kg m^2 s^-2") == _E, _E == _T - _U, _i2 == 2 * _T - _U):
        return show(_i2 == _U) and show(_T == _U)


_n = unknown("n", "kg", above=0)
_nn = [unknown(f"n{k}", "kg", above=0) for k in range(3)]
_i0 = unknown("I0", "kg m^2", above=0)
_s0 = unknown("S0", "m", above=0)
_ds = [unknown(f"r{k}", "m", above=0) for k in range(3)]


@theorem
def a_size_that_is_at_most_I0_is_bounded():
    """I = (1 / 2) sum of n_ij r_ij^2, n_ij = m_i m_j / M, so I <= I0 gives r_ij^2 <= 2 I0 / n,
    for n the least of the three. Then r_ij <= S0 when S0^2 >= 2 I0 / n, and U >= S / S0.
    """
    n, i0, s0 = _n, _i0, _s0
    moment = sum(m * r**2 for m, r in zip(_nn, _ds, strict=True)) / 2
    with given(moment <= i0, s0**2 * n >= 2 * i0, *[x >= n for x in _nn]):
        return all(
            [
                show(r**2 <= s0**2, using=[m * r**2 <= 2 * i0, m * r**2 >= n * r**2])
                for m, r in zip(_nn, _ds, strict=True)
            ]
        )


@theorem
def a_bounded_size_has_a_least_pull():
    """If each distance is at most S0, U >= (G m1 m2 + G m1 m3 + G m2 m3) / S0 > 0."""
    s0 = unknown("S0", "m", above=0)
    with given(_r12 <= s0, _r13 <= s0, _r23 <= s0):
        return show(
            _pull >= _sum / s0,
            using=[_a / _r12 >= _a / s0, _b / _r13 >= _b / s0, _c / _r23 >= _c / s0],
        )


_q, _qd, _qdd = (
    unknown("q", "m^2"),
    unknown("q'", "m^2/s"),
    unknown("q''", "m^2 s^-2"),
)
_least = unknown("c", "m^2 s^-2", above=0)
_p0 = unknown("p0", "m^2/s", above=0)
_top = unknown("B", "m^2")
_pushed = [(_q, _qd), (_qd, _qdd)]


@theorem
def _speeds_up():
    """q' reaches p0 if q'' >= c at every moment."""
    return happens(
        _qd >= _p0, _pushed, counts_down=_p0 - _qd, by=_least, throughout=[_qdd >= _least]
    )


@theorem
def _stays_fast():
    """q' stays at p0 or more, if q'' >= c."""
    return lasts(_pushed, always=[], never_falls=[_qd >= _p0], throughout=[_qdd >= _least])


@theorem
def _gets_there():
    """q reaches B if q' >= p0 at every moment."""
    return happens(_q >= _top, _pushed, counts_down=_top - _q, by=_p0, throughout=[_qd >= _p0])


@theorem
def a_quantity_pushed_by_at_least_c_goes_past_every_bound():
    """If q'' >= c > 0 at every moment, then for each B some time has q >= B.

    q' reaches any p0 above 0, keeps it, and q then grows by p0 each second at least. Three
    theorems, joined by `joined`: each join is checked.
    """
    return joined(
        [_speeds_up, _stays_fast, _gets_there],
        _pushed,
        once=[_q >= _top],
        always=[_qd >= _p0],
        start=[],
        throughout=[_qdd >= _least],
    )


@theorem
def a_zero_energy_size_that_never_grows_is_pushed_by_at_least_c():
    """If I' <= 0 for ever, then I <= I0, so by `a_size_that_is_at_most_I0_is_bounded` each distance
    is at most S0, and by `a_bounded_size_has_a_least_pull` U >= S / S0 = c. So I'' = U >= c, and I'
    reaches 0 and goes above it, at the rate c at least. That I' <= 0 for ever is then false.
    """
    return happens(
        _qd > quantity("0 m^2/s"),
        _pushed,
        counts_down=-_qd,
        by=_least,
        throughout=[_qdd >= _least],
    )


_p1 = unknown("p1", "m^2/s", above=0)
_pos = unknown("U at least", "m^2 s^-2")


@theorem
def _keeps_going():
    """q' stays at p1 or more if q'' >= 0."""
    return lasts(
        _pushed, always=[], never_falls=[_qd >= _p1], throughout=[_qdd >= quantity("0 m^2 s^-2")]
    )


@theorem
def _past_every_bound():
    """q reaches B if q' >= p1."""
    return happens(_q >= _top, _pushed, counts_down=_top - _q, by=_p1, throughout=[_qd >= _p1])


@theorem
def a_size_that_grows_once_grows_for_ever():
    """If I' >= p1 > 0 at some time, then I' >= p1 from then on (I'' = U >= 0), and I passes B."""
    return joined(
        [_keeps_going, _past_every_bound],
        _pushed,
        once=[_q >= _top],
        always=[_qd >= _p1],
        start=[_qd >= _p1],
        throughout=[_qdd >= quantity("0 m^2 s^-2")],
    )


@theorem
def at_zero_energy_the_size_grows_for_ever():
    """E = 0, no hit: the largest distance tends to infinity, so it is never bounded and does not
    come back.

    I'' = U > 0 (`at_zero_energy_the_push_on_the_size_is_T_and_U`). Either I' <= 0 for
    ever, which is false by `a_zero_energy_size_that_never_grows_is_pushed_by_at_least_c`, as
    I <= I0 then bounds the distances (`a_size_that_is_at_most_I0_is_bounded`) so U >= c > 0, and
    joined as that theorem says. Or I' > 0 at some time, taken as p1, and then
    `a_size_that_grows_once_grows_for_ever`: I is past any B, and
    stays past it, as I' >= p1 > 0. And I <= (1 / 2) sum of n_ij S^2 for S the largest distance,
    so S tends to infinity with I.

    By reading: the p1 of the second theorem is the value of I' at the moment that the first one
    reaches. A bounded motion is one case of the first (I <= I0 for all time).
    """
    return (
        at_zero_energy_the_push_on_the_size_is_T_and_U()
        and a_size_that_is_at_most_I0_is_bounded()
        and a_bounded_size_has_a_least_pull()
        and a_zero_energy_size_that_never_grows_is_pushed_by_at_least_c()
        and a_quantity_pushed_by_at_least_c_goes_past_every_bound()
        and a_size_that_grows_once_grows_for_ever()
    )


_small = unknown("r nearest", "m", above=0)
_m_i = unknown("m_i", "kg", above=0)
_v_i = unknown("v_i", "m/s")


@theorem
def at_zero_energy_all_speeds_shrink_with_the_distances():
    """T = U <= S / r (`the_pull_is_at_most_its_sum_over_the_nearest`), so m_i v_i^2 / 2 <= S / r.

    If every distance is at least r, each speed is at most sqrt(2 S / (m_i r)), which tends to 0
    as r goes to infinity.
    """
    with given(_sum / _small >= _T, _m_i * _v_i**2 <= 2 * _T, _T >= 0):
        return show(_m_i * _v_i**2 <= 2 * _sum / _small)


@theorem
def what_is_left_at_zero_energy():
    """E = 0, no hit, no one leaves with speed to spare: each distance tends to infinity.

    **The statement is true, and it is a textbook fact.** Shown here: the largest distance does,
    and the motion is never bounded. The rest rests on one `sorry`, with its sources.

    Why the worry was not a counterexample. A pair on longer and longer ellipses with bounded
    spin has size a = g / (2 |h|) growing, and its nearest point can stay bounded. But its
    energy h(t) does not just tend to 0 from below, it settles at a rate: Marchal and Saari
    (1976) show that for a cluster A of a motion, H_A(t) = h_A + O(t^(-5/3)), with h_A <= 0, and
    that if h_A = 0 then every distance in A is of the order t^(2/3) (so, above c t^(2/3) for
    some c > 0, and goes to infinity), and if h_A < 0 the least distance in A is bounded. Here
    the three bodies are one cluster when the limit velocity a is 0 (by Pollard 1967, the least
    distance is at least d, so the largest is O(t), and they give x(t) = a t + O(t^(2/3))). Its
    energy is E = 0, so h_A = 0, and all three distances are of the order t^(2/3). If a is not 0,
    then some body has a relative velocity that does not tend to 0, which is a body that leaves
    with speed to spare, and that is excluded. So no pair returns within a size again and again.
    Chazy (1922) has the same for three bodies: at h = 0 the motion is parabolic (all three
    distances of order t^(2/3)) or hyperbolic-elliptic (one body leaves at speed above 0).

    **Cited, not read.** The statements of Marchal and Saari (J. Differential Equations 20
    (1976) 150-186, Theorem 1, Theorem 2 on page 165, Corollaries 4 and 5 on page 166) and of
    Pollard (1967) are as quoted in D. Polimeni and S. Terracini, Invent. Math. (2024),
    arXiv:2310.06360, Theorems 1.2 to 1.4, and in the survey arXiv:2002.06153. The text of
    Chazy (Ann. Sci. Ecole Norm. Sup. 39 (1922) 29-130, the end of the chapter on h = 0) was
    read in a search snippet. The original papers of Marchal and Saari and of Pollard were not
    read. Theorem and corollary numbers are as those papers quote them.

    What our setting does show by itself: a pair that stays within a size for ever cannot go with
    a third body at E = 0 (its energy would tend to 0, so (r^2 / 2)'' >= G (m1 + m2) / (2 rho) in
    the end, and r^2 / 2 would pass rho^2 / 2 by
    `a_quantity_pushed_by_at_least_c_goes_past_every_bound`).
    A pair that returns again and again is what it does not shut out by itself.
    """
    return at_zero_energy_the_size_grows_for_ever() and sorry(
        "textbook (true, cited and not read in the original): Marchal and Saari 1976, J."
        " Differential Equations 20, 150-186, Theorem 2 (the energy H_A of a cluster is h_A +"
        " O(t^(-5/3)), h_A <= 0) with Corollary 4 (h_A = 0 gives r_ij of the order t^(2/3) for"
        " all i, j in A), and Pollard 1967 (distances at least d give a largest distance of O(t)),"
        " for three bodies with E = 0, no hit, and no one leaving with speed to spare: each of the"
        " three distances tends to infinity. Chazy 1922 has it too"
    )


@theorem
def at_zero_energy_all_three_part_and_the_speeds_tend_to_0():
    """E = 0: all three part, and all speeds tend to 0. Rests on `what_is_left_at_zero_energy`."""
    return what_is_left_at_zero_energy() and at_zero_energy_all_speeds_shrink_with_the_distances()


# --- The theorem. ---


@theorem
def what_goes_on_for_ever_is_one_of_three_kinds():
    """The sorry of `general_theorem.chem.py`, with its parts shown. E < 0: kind 1, 2, or 3. E = 0:
    all three part, and all speeds tend to 0. Below E < 0 two `sorry` are left:
    `a_falling_number_with_a_floor_has_an_infimum` and the
    induction in `a_property_that_passes_to_every_near_moment_lasts_to_the_end_of_the_stretch`.
    For E = 0 also the step in `what_is_left_at_zero_energy`.

    The statement there is right if "one goes out" in kind 3 is read as a body for each trip.
    """
    return the_three_kinds_below_zero() and at_zero_energy_all_three_part_and_the_speeds_tend_to_0()
