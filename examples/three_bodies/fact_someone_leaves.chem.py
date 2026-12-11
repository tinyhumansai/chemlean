"""One of the three tests says yes some day, when E > 0 and no two bodies are ever within d.

A part of `general_theorem.chem.py`: the open step of `above_zero_energy_someone_leaves`. In
the setting here two things are fixed. The masses, G, and d are above 0. And no distance r_ij
is below d, at any time from 0 on, as a hit ends the motion. That makes every pull at most
G m / d^2, and every speed at most V, with V^2 = 2 (E + U_max) / m_least, by `speeds_are_bounded`.

**What is shown, and what is not.** The size, the speeds, the pulls of far bodies, and the
test that a bound pair has to pass are shown below, for every case. What is not shown is one
fact of the textbook, `each_place_is_a_speed_times_time`. Everything after it is a short
argument that is joined by reading, which `a_test_says_yes_some_day` lists step by step.

**Why not more.** The brief was to show that the pair that is close cannot change over and
over. This is what was found. It cannot be shown here, and d does not help.

1. Take s small and the phases "all distances above s t / 4" (far) and "one distance below
   s t" (close). The widest distance is at least a t, so for s below a / 3 at most one
   distance is below s t, and the other two are above (a - s) t, by `the_two_far_ones_are_far`.
   A far body pulls at most K / t^2, so its speed moves by at most K / t0 after t0, by
   `a_pull_of_at_most_K_over_t_squared_moves_the_speed_by_at_most_K_over_t`.
2. A change of the close pair means a body goes from the near of one to the near of
   another. At a time between, all three are far (continuity, at most one is near). So every
   change goes through a far phase.
3. In a far phase all speeds are almost fixed, and so r / t cannot fall by more than K / t1
   after it did not fall at t1, by `a_ratio_that_does_not_fall_does_not_fall_much`. So a pair that
   leaves the close phase upward does not come back by sinking slowly. All three pairs can be
   followed this way, and the close phase of a pair ends for good, or it never ends.
4. What is left is a body that leaves the pair, flies free, and comes near the third, with
   a flyby, again and again. Each flyby needs the straight line of the two to pass within
   about d of each other, at a time t_k that grows. The speed of the flyby sets the angle of
   the line after it, so a chain of such flybys is a chain of aims that gets finer as t_k
   grows. **Nothing here, and nothing about d, shuts it out.** A flyby at distance d or more
   is allowed. What shuts it out is Marchal and Saari (1976), through the sum of the
   energy of the pair and the time. So the direct argument was not found, and the theorem
   of the textbook stays as the one `sorry`, in its smallest form that gives the rest.

**The tree of `each_place_is_a_speed_times_time`** (round 2). Each leaf is marked shown, textbook,
in words, or open.

    A test says yes some day
    |- the pattern of near and far settles (smaller than x_i / t settles; no limit in it)
    |   `the_pattern_of_near_and_far_settles`: textbook (Chazy 1922; Marchal and Saari 1976), the
    |   `sorry` that is left. It is a consequence of `each_place_is_a_speed_times_time`.
    |   |- speeds are bounded, so R / t is bounded (no superhyperbolic motion): shown
    |   |- P = E t^2 - t I' + I never rises, P' = - t U: shown, `fact_someone_scaled`
    |   |- S = U + P / t^2, so S <= U + P0 / t^2 from t0 on: shown, `fact_someone_scaled`
    |   `- no chain of flybys, the nearest pair changing at times that grow: textbook, not read;
    |      open for a direct proof, and P and S do not give it
    |- (F) all three far for ever: r' >= s / 2 in the end, so `all_part`: shown in numbers
    |   (`a_distance_that_is_far_for_ever_has_a_speed_in_the_end`,
    |   `three_far_for_ever_give_all_part`)
    `- (C) one pair near for ever: as steps 2, 2a, 2b, 2c of `a_test_says_yes_some_day`. Shown:
        the energy of the pair settles, `r (-H) <= g`, the leaver's test. In words, and with a
        limit: H tends to a number, and the sign of it; at H = 0 that r / t tends to 0.

**What the scaled energy gives, and does not.** P never rises. It is the Lagrange-Jacobi law in
the scaled places x / t. In the final motion P / t^2 would tend to the sum of the energies of the
bound pairs, so S - U = P / t^2 has no sign of its rate, and S does not tend to 0 for a bound pair.
So P gives S <= U + P0 / t^2, and no limit. A rough count, not shown, says that a flyby of two
bodies at speed w costs P only about t log t, while P <= c t^2 is all that the bound on the
speeds gives. So a chain of flybys is not shut out by P. The textbook does it, by the part of
Marchal and Saari (1976) that was not read here.

**Joined by hand,** by reading, and all in `a_test_says_yes_some_day`:

- that the unknowns of `lasts` here are the quantities of the three bodies. The time t has
  the rate 1, and K / t is the same as the 1 / t of a pull that falls like t^-2;
- the vector facts: the speeds and places are taken one coordinate at a time, with
  |a_k| at most the size of the pull, and the sums of the three coordinates for the lengths;
- the limits, which the prover does not have: a speed with a change of at most K / t0 after
  t0 is a Cauchy sequence, so it has a limit, and `x / t` tends to that limit;
- round 2: that `the_pattern_of_near_and_far_settles` follows from
  `each_place_is_a_speed_times_time`
  (the A_i with equal values are the near pair), and that case (F) gives `all_part`: the vector
  fact r'' >= - K / t^2 for each pair, in `three_far_for_ever_give_all_part`;
- that the code of the three tests computes the formulas that are named for them.
"""

from chemlean import *

_scaled = use("fact_someone_scaled")

# --- 1. The size of the three grows like t^2, and so does the widest distance. ---

_t = unknown("t", "s")
_i, _j = unknown("I", "kg m^2"), unknown("I'", "kg m^2/s")
_u, _du = unknown("U", "kg m^2 s^-2"), unknown("U'", "kg m^2 s^-3")
_e = unknown("E", "kg m^2 s^-2", above=0)
_j0, _i0 = unknown("I' at the start", "kg m^2/s"), unknown("I at the start", "kg m^2")
_t0 = unknown("t at the start", "s")


@theorem
def the_size_grows_like_time_squared():
    """With I the sum of m_i |x_i|^2 / 2 and E = T - U, I'' = 2 T - U = 2 E + U, so I'' >= 2 E.

    That is a fact of the energy, and not of this motion, as T = E + U. So from the start
    I' - 2 E t does not fall, and I - E t^2 - (I' - 2 E t) t at the start does not fall. U is the
    sum of G m_i m_j / r_ij, at least 0. E does not change, as the energy is kept.
    """
    with given(_u >= 0 * _u):
        return lasts(
            [(_t, quantity("1")), (_i, _j), (_j, 2 * _e + _u), (_u, _du)],
            always=[],
            never_falls=[
                _j - 2 * _e * _t >= _j0 - 2 * _e * _t0,
                _i - _e * _t**2 - (_j0 - 2 * _e * _t0) * _t
                >= _i0 - _e * _t0**2 - (_j0 - 2 * _e * _t0) * _t0,
            ],
            throughout=[_u >= 0 * _u],
        )


@theorem
def the_size_is_above_half_E_t_squared_in_the_end():
    """From I >= E t^2 + c t + e on, with p and q above -c and -e, I >= E t^2 / 2 once t is great.

    Great is: E t >= 4 p and E t^2 >= 4 q. Here c = I' - 2 E t and e come from the start, as in
    `the_size_grows_like_time_squared`, so p and q can be taken from the start alone.
    """
    big, slope, rest = unknown("I", "kg m^2"), unknown("c", "kg m^2/s"), unknown("e", "kg m^2")
    p, q = unknown("p", "kg m^2/s", above=0), unknown("q", "kg m^2", above=0)
    with given(
        _t > 0,
        big >= _e * _t**2 + slope * _t + rest,
        p >= -slope,
        q >= -rest,
        _e * _t >= 4 * p,
        _e * _t**2 >= 4 * q,
    ):
        return show(big >= _e * _t**2 / 2, using=[(_e * _t - 4 * p) * _t >= 0])


_w = [unknown(f"n{k}", "kg", above=0) for k in (1, 2, 3)]
_r = [unknown(f"r{k}", "m", above=0) for k in (1, 2, 3)]
_far = unknown("R", "m", above=0)


@theorem
def the_widest_distance_grows_at_least_like_time():
    """I = the sum of n_k r_k^2 with n_k = m_i m_j / (2 M), the centre of mass at rest at 0.

    So I is at most W R^2, for W the sum of the n_k and R the widest r_k. With I >= E t^2 / 2
    that is W R^2 >= E t^2 / 2, so R is at least a t, with a^2 = E / (2 W).
    """
    size = sum(n * r**2 for n, r in zip(_w, _r, strict=True))
    total = sum(_w)
    with given(*[_far >= r for r in _r], _e * _t**2 / 2 <= size):
        return show(
            2 * total * _far**2 >= _e * _t**2,
            using=[(_far**2 - r**2) * n >= 0 for n, r in zip(_w, _r, strict=True)],
        )


# --- 2. The speeds are at most V, and a far body pulls at most K / t^2. ---

_m = [unknown(f"m{k}", "kg", above=0) for k in (1, 2, 3)]
_speed = [unknown(f"v{k}", "m/s") for k in (1, 2, 3)]
_pull = [unknown(f"G m m' of {k}", "kg m^3 s^-2", above=0) for k in (1, 2, 3)]
_least = unknown("d", "m", above=0)


@theorem
def a_pair_pulls_at_most_g_over_d():
    """G m m' / r <= G m m' / d, as r >= d. Each term of U is so, and U is their sum."""
    g, r = unknown("G m m'", "kg m^3 s^-2", above=0), unknown("r", "m", above=0)
    with given(r >= _least):
        return show(g / r <= g / _least, using=[g * (r - _least) >= 0])


@theorem
def a_speed_is_bounded_by_the_energy():
    """T = E + U and U <= U_max, as no distance is below d. And m v^2 / 2 is a part of T.

    So no body is faster than V with m V^2 = 2 (E + U_max), at any time, where U_max is the sum
    of G m m' / d over the three pairs. Two bodies are at most 2 V apart in speed.
    """
    moving, pull, most = (unknown(x, "kg m^2 s^-2") for x in ("T", "U", "U_max"))
    rest, mass, speed = unknown("rest of T", "kg m^2 s^-2"), _m[0], _speed[0]
    with given(
        rest >= 0 * rest,
        moving == mass * speed**2 / 2 + rest,
        moving == _e + pull,
        pull <= most,
    ):
        return show(mass * speed**2 <= 2 * (_e + most))


_x, _v, _a = unknown("x", "m"), unknown("v", "m/s"), unknown("a", "m s^-2")
_x0, _v0 = unknown("x at the start", "m"), unknown("v at the start", "m/s")
_k = unknown("K", "m", above=0)


@theorem
def a_pull_of_at_most_K_over_t_squared_moves_the_speed_by_at_most_K_over_t():
    """From t0 on, |v - v0| <= K / t0, and x stays within K (t - t0) / t0 of the free line.

    `throughout`: |a| <= K / t^2, for a coordinate of a body that feels only far pulls, as in
    `a_far_body_pulls_at_most_K_over_t_squared`. Then v - K / t and - v - K / t do not fall,
    and with them x - (v0 - K / t0) t and (v0 + K / t0) t - x. So v has a limit, and
    x / t tends to it. K is fixed, as in the unknowns of `lasts`: it is the one K for all t >= t0.
    """
    with given(_t0 > 0, _t > 0):
        return lasts(
            [(_t, quantity("1")), (_x, _v), (_v, _a)],
            always=[_t > 0],
            never_falls=[
                _v - _k / _t >= _v0 - _k / _t0,
                -_v - _k / _t >= -_v0 - _k / _t0,
                _x - (_v0 - _k / _t0) * _t >= _x0 - (_v0 - _k / _t0) * _t0,
                -_x + (_v0 + _k / _t0) * _t >= -_x0 + (_v0 + _k / _t0) * _t0,
            ],
            throughout=[_a + _k / _t**2 >= 0, _k / _t**2 - _a >= 0],
        )


_s = unknown("s", "m/s", above=0)


@theorem
def a_far_body_pulls_at_most_K_over_t_squared():
    """If r >= s t then G m / r^2 <= K / t^2 with K = G m / s^2, which is a length.

    So a body that is at least s t from the other two feels at most K / t^2 from each, with K the
    sum of the two, and a pair at least s t apart feels that of each other. This is the
    `throughout` of
    the speed theorem above and of the ones for the ratio and the energy below, for a given s.
    """
    pull, gap = unknown("G m", "m^3 s^-2", above=0), unknown("r", "m", above=0)
    with given(_t > 0, gap >= _s * _t):
        return show(pull / gap**2 <= pull / (_s**2 * _t**2), using=[gap**2 >= _s**2 * _t**2])


@theorem
def the_two_far_ones_are_far():
    """If r12 is at most l, and the widest, r13, is at least R, then r23 is at least R - l.

    The triangle: r13 <= r12 + r23. So if l is below R / 2, the third body is more than R / 2
    from each of the pair. At most one distance is below R / 2, as two of them make r >= the third.
    """
    a, b, c = (unknown(x, "m") for x in ("r12", "r13", "r23"))
    short, wide = unknown("l", "m"), unknown("R", "m")
    with given(b <= a + c, a <= short, b >= wide):
        return show(c >= wide - short)


# --- 3. A ratio that does not fall, hardly falls: what a far phase does to r / t. ---

_rr, _p, _b = unknown("r", "m"), unknown("r'", "m/s"), unknown("r''", "m s^-2")
_r1, _p1, _t1 = (unknown(f"{x} at t1", u) for x, u in (("r", "m"), ("r'", "m/s"), ("t", "s")))


@theorem
def a_ratio_that_does_not_fall_does_not_fall_much():
    """From t1 on, r' - K / t does not fall, so r >= r1 + (r1' - K / t1) (t - t1).

    `throughout`: r'' >= - K / t^2. For two bodies with the vector x, r'' = (|x'|^2 - r'^2) / r +
    x.x'' / r, the first part is at least 0, and x'' is at most K / t^2 in size when all pulls on
    both are, which the theorem above gives while the three are far. Then if r1' t1 >= r1, so that
    r / t does not fall at t1, `r_over_t_stays_near` gives r >= (r1 / t1 - K / t1) t.
    """
    with given(_t1 > 0, _t > 0):
        return lasts(
            [(_t, quantity("1")), (_rr, _p), (_p, _b)],
            always=[_t > 0],
            never_falls=[
                _t >= _t1,
                _p - _k / _t >= _p1 - _k / _t1,
                _rr - (_p1 - _k / _t1) * _t >= _r1 - (_p1 - _k / _t1) * _t1,
            ],
            throughout=[_b + _k / _t**2 >= 0],
        )


@theorem
def r_over_t_stays_near():
    """r >= r1 + (r1' - K / t1) (t - t1) and r1' t1 >= r1 give r / t >= r1 / t1 - K / t1."""
    with given(
        _t1 > 0,
        _t >= _t1,
        _p1 * _t1 >= _r1,
        _rr * _t1 >= _r1 * _t1 + (_p1 * _t1 - _k) * (_t - _t1),
    ):
        return show(
            _rr * _t1 >= (_r1 - _k) * _t,
            using=[(_p1 * _t1 - _r1) * (_t - _t1) >= 0],
        )


# --- 4. What the pair that is left does, when two are near and the third is far. ---

_h, _hr = unknown("H", "kg m^2 s^-2"), unknown("H'", "kg m^2 s^-3")
_h0 = unknown("H at the start", "kg m^2 s^-2")
_c = unknown("C", "kg m^2 s^-1", above=0)


@theorem
def the_energy_of_the_pair_settles():
    """If |H'| <= C / t^2 from t0 on, H stays within C / t0 of H0, so H has a limit.

    `throughout`: H' = mu x'.f, where f is the pull of the far one on the second of the pair,
    less that on the first. It is at most 2 G m3 r / L^3 in size, for L the least distance to the
    far one, and |x'| <= 2 V by `a_speed_is_bounded_by_the_energy`. Here r <= t, and L >= a t / 2,
    from `the_widest_distance_grows_at_least_like_time` and `the_two_far_ones_are_far`. So
    C = 2 mu V 2 G m3 8 / a^3 is one number. It needs no use of how small r / t is.
    """
    with given(_t0 > 0, _t > 0):
        return lasts(
            [(_t, quantity("1")), (_h, _hr)],
            always=[_t > 0],
            never_falls=[
                _t >= _t0,
                _h - _c / _t >= _h0 - _c / _t0,
                -_h - _c / _t >= -_h0 - _c / _t0,
            ],
            throughout=[_hr + _c / _t**2 >= 0, _c / _t**2 - _hr >= 0],
        )


_q, _qp, _qpp = unknown("r^2", "m^2"), unknown("(r^2)'", "m^2/s"), unknown("(r^2)''", "m^2 s^-2")
_lift = unknown("c", "m^2 s^-2", above=0)
_q0, _qp0 = unknown("r^2 at the start", "m^2"), unknown("(r^2)' at the start", "m^2/s")


@theorem
def a_pair_with_energy_above_zero_is_not_small_next_to_time():
    """If (r^2)'' >= c from t0 on, with c above 0, then r^2 >= c t^2 / 2 + a line in t.

    So r / t does not tend to 0. For a pair with x the arrow between, (r^2)'' / 2 =
    |x'|^2 + x.x'', and with the energy h per unit of reduced mass, |x'|^2 = 2 h + 2 g / r, and
    x.x'' = - g / r + x.f. So (r^2)'' = 4 h + 2 g / r + 2 x.f >= 4 h - 2 r |f|. With r <= t and
    |f| <= C' / t^3, r |f| <= C' / t^2. So if h is at least h1 above 0 from t0 on, (r^2)'' >= 2 h1
    for t >= sqrt(C' / h1): c = 2 h1. The same steps as `the_size_grows_like_time_squared`.
    """
    with given(_t0 > 0):
        return lasts(
            [(_t, quantity("1")), (_q, _qp), (_qp, _qpp)],
            always=[],
            never_falls=[
                _qp - _lift * _t >= _qp0 - _lift * _t0,
                _q - _lift * _t**2 / 2 - (_qp0 - _lift * _t0) * _t
                >= _q0 - _lift * _t0**2 / 2 - (_qp0 - _lift * _t0) * _t0,
            ],
            throughout=[_qpp >= _lift],
        )


_gp = unknown("G m1 m2", "kg m^3 s^-2", above=0)
_lev, _hh = unknown("P", "kg m^2 s^-2"), unknown("hh", "kg m^2 s^-2", above=0)
_kk, _sm = unknown("K", "kg m^2 s^-2"), unknown("small", "kg m^2 s^-2")
_pr, _big_a = unknown("r", "m", above=0), unknown("A", "m", above=0)


@theorem
def a_bound_pair_passes_the_test_of_leaves_sooner():
    """With P = -H at least hh > 0 and A = 2 g / hh, r < A and K = P - small is above g / A.

    r P <= g, as H = (kinetic part) - g / r is at least - g / r. And small is what is lost of the
    energy to the far one: the term E - n R'^2 / 2 - H of the cross energy, at most
    G m3 M / (R - r) in size, and n G M / (R - A), with
    n w^2 / 2 - E = - H - cross - n G M / (R - A)
    for `leaves_sooner`. Both tend to 0 as R grows, with A fixed, so small <= hh / 4 in the end.
    """
    with given(
        _lev >= _hh,
        _pr * _lev <= _gp,
        _big_a * _hh == 2 * _gp,
        _kk >= _lev - _sm,
        _sm <= _hh / 4,
    ):
        return show(_pr < _big_a, using=[_pr * _hh <= _pr * _lev]) and show(
            _kk * _big_a > _gp, using=[(_kk - _hh / 2) * _big_a >= 0]
        )


# --- 5. The one fact of the textbook, and the join. ---


@theorem
def each_place_is_a_speed_times_time():
    """E > 0, no hit, and no distance below d: each place x_i(t) is A_i t + o(t) as t grows.

    That is, x_i / t tends to a limit A_i in the frame of the centre of mass. It is the part of
    Marchal and Saari (1976) that is used here, and of Chazy (1922) for three bodies. The source is
    the one in `above_zero_energy_someone_leaves`, which says A_i t + O(t^(2/3)). Not read again
    here. d does not make it easier, as step 4 of the top of this file says.
    """
    return sorry(
        "textbook: J. Chazy, Ann. Sci. Ecole Norm. Sup. 39 (1922) 29-130, and C. Marchal and"
        " D. G. Saari, J. Differential Equations 20 (1976) 150-186: for three bodies with energy"
        " above 0 and no collision, x_i(t) / t tends to a limit A_i as t grows (they give"
        " A_i t + O(t^(2/3))). Open here: a proof that uses d > 0 to shut out a chain of flybys"
        " at times that grow"
    )


@theorem
def the_pattern_of_near_and_far_settles():
    """E > 0 and no two within d: from some time on, the same of these holds at every time.

    With s above 0 and the widest distance at least a t, (F) all three r_ij are at least s t, or
    (C) one fixed pair has r < s t and the other two are at least s t. This is `each_place_is_a_
    speed_times_time` with no limit in it, and is weaker: if x = A t + o(t), take s below half of
    every |A_i - A_j| that is not 0. The A_i are not all equal, as the widest distance is at least
    a t. The pairs with equal A_i are the near ones, and for three bodies there is at most one.
    What it shuts out is a chain of flybys, with the nearest pair changing at times that grow.
    Not read in the source: that is what Marchal and Saari (1976) show, in the form x = A t +
    O(t^(2/3)).
    """
    return sorry(
        "textbook, a consequence of Chazy (1922) and Marchal and Saari (1976, J. Differential"
        " Equations 20, 150-186), cited and not read: for E > 0 and no two within d there are s > 0"
        " and T such that for every t >= T either all three r_ij >= s t, or for one fixed pair"
        " r < s t and the other two are >= s t. Open here: a proof that uses d > 0 to shut out a"
        " body that flies between the other two for ever, with passes at times that grow. Only a"
        " part is shown: `fact_someone_scaled` (P = E t^2 - t I' + I never rises, S <= U + P0 /"
        " t^2, and r' >= s / 2 in the end for a distance far for ever)"
    )


@theorem
def three_far_for_ever_give_all_part():
    """(F) of the pattern: the three speeds are at least s / 2 from some time on, with no limit.

    For each pair, `a_distance_that_is_far_for_ever_has_a_speed_in_the_end` of `fact_someone_
    scaled`, with the same K for the three (the sum of the pulls of the third on the two, at most
    G M / (s t)^2 each, `a_far_body_pulls_at_most_K_over_t_squared`) gives r' >= s / 2
    from some time on, for each of the three, and so for all from the last of those times on. With
    b = s / 2, r' >= b and r >= s t >= b t / 2. Then
    `three_that_part_are_found_some_day` (in `for_ever_parting`) says yes for `all_part`.
    Joined by reading: that r'' >= - K / t^2 for each pair, the vector fact that
    `a_ratio_that_does_not_fall_does_not_fall_much` takes too. There is no such bound from above.
    """
    return _scaled.a_distance_that_is_far_for_ever_has_a_speed_in_the_end()


@theorem
def a_test_says_yes_some_day():
    """E > 0, all distances above d for all time: one of `all_part`, `leaves_sooner`,
    `leaves_a_loose_pair` says yes at some time.

    Rests on one `sorry`, `each_place_is_a_speed_times_time`. The steps below are joined by reading,
    and some of them take a limit (of a speed, and of the energy H), with the centre of mass at 0
    and M the sum of the masses:

    0. The unknowns above are the quantities of the three bodies: the speeds are bounded by V,
       and I = sum of m_i |x_i|^2 / 2 is at least E t^2 / 2 from some time on, by the first two
       theorems. So x_i / t cannot all tend to 0, as then I would be o(t^2): the A_i are not all
       equal, as I / t^2 tends to sum of m_i |A_i|^2 / 2 > 0 (this is the widest distance of
       `the_widest_distance_grows_at_least_like_time`, with a = |A_i - A_j| at its greatest).
    1. All three A_i differ. Each r_ij is at least alpha t / 2 from some time on, alpha the least
       |A_i - A_j|. By `a_far_body_pulls_at_most_K_over_t_squared` every acceleration is at most
       K / t^2, so by `a_pull_of_at_most_K_over_t_squared_moves_the_speed_by_at_most_K_over_t`
       each speed tends to a limit, and it is A_i, as x_i / t tends to both. So r_ij' = (arrow
       of the pair) . (relative speed) tends to |A_i - A_j|, which is at least alpha. Take b =
       alpha / 2. Then each r_ij' >= b and r_ij >= b t / 2 from some time on, and
       `three_that_part_are_found_some_day` gives yes for `all_part`, with C the sum of three
       pulls, each at most G M / (alpha t / 2)^2 in the time of the test (the fixed K above).
    2. Two of the A_i are equal, say 1 and 2, and A_3 differs. The pair is the nearest two,
       r_12 = o(t), and r_13 and r_23 are at least alpha t / 2 from some time on. The leaver is
       3, as `loner` names the one with no other near. By the same speed theorem the speeds of 3
       and of the centre of the pair tend to limits, so R' tends to alpha = |A_3 - A_1| > 0.
       The pair energy H tends to a limit H1, by `the_energy_of_the_pair_settles`. Then
       E = n alpha^2 / 2 + H1, as the cross energy is at most G m3 M / (R - r), which tends to 0.
    2a. H1 > 0 is not possible: then r^2 grows like t^2, by
        `a_pair_with_energy_above_zero_is_not_small_next_to_time`, and r = o(t) is false.
    2b. H1 < 0: take hh = -H1 / 2. Then -H >= hh from some time on, and r (-H) <= G m1 m2 as the
        kinetic part of H is at least 0. `a_bound_pair_passes_the_test_of_leaves_sooner` with
        A = 2 G m1 m2 / hh gives r < A and K > G m1 m2 / A, for small <= hh / 4, and small is
        the sum of two terms that tend to 0 with A fixed. R' tends to alpha > 0 and R to
        infinity, so w^2 = R'^2 - 2 G M / (R - A) > 0. These are the four tests of
        `leaves_sooner`, which says yes.
    2c. H1 = 0: then E = n alpha^2 / 2, so the pair has no speed to spare, and the pair grows slower
        than time. This is the setting of `a_leaver_of_a_loose_pair_is_found_some_day`, whose
        proof only uses E = n V^2 / 2, R' tending to V = alpha, and r = o(t): so
        `leaves_a_loose_pair` says yes.
    """
    return (
        the_size_grows_like_time_squared()
        and the_size_is_above_half_E_t_squared_in_the_end()
        and the_widest_distance_grows_at_least_like_time()
        and a_speed_is_bounded_by_the_energy()
        and a_far_body_pulls_at_most_K_over_t_squared()
        and a_pull_of_at_most_K_over_t_squared_moves_the_speed_by_at_most_K_over_t()
        and the_energy_of_the_pair_settles()
        and a_pair_with_energy_above_zero_is_not_small_next_to_time()
        and a_bound_pair_passes_the_test_of_leaves_sooner()
        and each_place_is_a_speed_times_time()
    )
