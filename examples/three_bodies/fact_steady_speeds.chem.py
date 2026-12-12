"""Three bodies with E > 0 that never hit: each place is a speed times the time, in the end.

A part of `general_theorem.chem.py`, and the last step of what was open in
`fact_someone_leaves.chem.py`. `fact_steady_pairs.chem.py` shows that from some time on one fixed
pair is near for ever, or all three are far for ever. Here that gives the limits: for each body
there is one A, with x / t as near to it as you like from some moment on. If one pair is
near, its two bodies have the same A for x / t, and A is also the limit of the speed of their
centre. Their own speeds need not settle, as they may go round each other.

**The tree.** Each leaf is marked shown, textbook, in words, or open. No leaf is open.

    x_i / t tends to a limit A_i, for each of the three
    |- (F) all three far for ever, r >= s t for some s above 0
    |   |- each coordinate is pulled at most K / t^2: shown, the sum over two bodies too
    |   `- then x / t and v settle at one number: shown, all of it put together by `joined`
    |- (C) one pair near for ever, with r / t settling at 0, and the other two far
    |   |- the third, and the centre of the pair, are pulled at most K / t^2: shown
    |   |- so for both x / t and v settle: the same theorem
    |   `- a body of the pair is at most r from its centre, so x / t has the same limit: shown
    `- one of the two: `fact_steady_pairs`, where the choice is in words

**Joined by reading:**

- that the coordinates, the pulls, and r are those of one motion, with Newton's second law, and
  that the pulls of the two of a pair on each other add up to 0 for the centre;
- the choice of case, and that L = 0 or L > 0 in `fact_steady_pairs`;
- that "for each margin e from some moment on within e" is what a limit is;
- that the number of the moment is not known, and that the three coordinates of the three bodies
  are nine uses of one theorem, each with its own limit.

**Where it comes from.** This is the statement of C. Marchal and D. G. Saari, J. Differential
Equations 20 (1976) 150-186, for three bodies and E > 0. As quoted by E. Maderna and A. Venturelli
(Annals of Mathematics 192, 2020, arXiv 1908.09252) it says: either R / t tends to infinity and the
least distance to 0, or x(t) = t a + O(t^(2/3)). The proof here was found for this file. The paper
of 1976 and Chazy's of 1922 were not read, so nothing is said of how they do it.
"""

from chemlean import *

_pairs = use("fact_steady_pairs")

# --- 1. A far body pulls each coordinate by at most K / t^2. ---

_t = unknown("t", "s", above=0)
_s = unknown("s", "m/s", above=0)
_part, _r = unknown("X", "m"), unknown("r", "m", above=0)
_gm = unknown("G m", "m^3 s^-2", above=0)


@theorem
def a_far_body_pulls_a_coordinate_by_at_most_K_over_t_squared():
    """a = G m X / r^3 with |X| <= r and r >= s t: |a| t^2 <= K, for K = G m / s^2."""
    pull, most = _gm * _part / _r**3, _gm / _s**2
    with given(_part <= _r, -_part <= _r, _r >= _s * _t):
        far = show(_gm * _t**2 / _r**2 <= most, using=[_r**2 >= _s**2 * _t**2])
        up = show(pull <= _gm / _r**2, using=[_gm * (_r - _part) >= 0])
        down = show(-pull <= _gm / _r**2, using=[_gm * (_r + _part) >= 0])
    size = unknown("G m / r^2", "m s^-2")
    one, top = unknown("a", "m s^-2"), unknown("K", "m", above=0)
    with given(one <= size, size * _t**2 <= top):
        both = show(one * _t**2 <= top, using=[one * _t**2 <= size * _t**2])
    return far and up and down and both


@theorem
def two_pulls_add_up():
    """Two far bodies pull by at most K1 / t^2 and K2 / t^2, so by at most (K1 + K2) / t^2."""
    a, b = (unknown(x, "m s^-2") for x in ("a1", "a2"))
    one, two = (unknown(x, "m") for x in ("K1", "K2"))
    with given(a * _t**2 <= one, b * _t**2 <= two):
        return show((a + b) * _t**2 <= one + two)


@theorem
def the_centre_of_a_pair_is_pulled_no_more_than_its_two_bodies():
    """(m1 a1 + m2 a2) / (m1 + m2), with a1 and a2 the pulls of the third, is at most K / t^2."""
    m1, m2 = unknown("m1", "kg", above=0), unknown("m2", "kg", above=0)
    a, b, k = unknown("a1", "m s^-2"), unknown("a2", "m s^-2"), unknown("K", "m", above=0)
    with given(a * _t**2 <= k, b * _t**2 <= k):
        return show(
            (m1 * a + m2 * b) / (m1 + m2) * _t**2 <= k,
            using=[m1 * (k - a * _t**2) >= 0, m2 * (k - b * _t**2) >= 0],
        )


# --- 2. Then the place over the time, and the speed, settle at one number. ---

_z, _h = unknown("z", above=0), unknown("h", "s", above=0)
_x, _v = unknown("x", "m"), unknown("v", "m/s")
_a, _da = unknown("a", "m s^-2"), unknown("a'", "m s^-3")
_k, _c = unknown("K", "m", above=0), unknown("c", "m", above=0)
_low = unknown("y", "m/s")
_last, _e = unknown("A", "m/s"), unknown("e", "m/s", above=0)
_mark = unknown("Z", above=0)
_time = _h * _z**2
_root = (_z, 1 / (2 * _h * _z))
_motion = [_root, (_x, _v), (_v, _a), (_a, _da)]
_lag = _time * _v - _x
_most = 2 * _k + _c
_ratio, _rest = _x / _time, _most / (_h * _z)
_pulled = [_a * _time**2 <= _k, -_a * _time**2 <= _k]
_not_far = [2 * _k * _z - _lag >= -_c, 2 * _k * _z + _lag >= -_c]
_small = [_lag <= _most * _z, -_lag <= _most * _z]


def _a_case():
    """A body at rest at 0, late."""
    return [
        *[_z == 100, _mark == 100, _h == quantity("1 s"), _e == quantity("1 m/s")],
        *[_k == quantity("1 m"), _c == quantity("1 m"), _x == quantity("0 m")],
        *[_v == quantity("0 m/s"), _last == quantity("0 m/s")],
    ]


@theorem
def the_root_of_the_time_grows():
    """t = h z^2, so z is at least 1 from the time h on."""
    return lasts([_root], always=[], never_falls=[_z >= 1], throughout=[_z > 0])


@theorem
def the_time_passes_every_mark():
    """z^2 = t / h gets past Z^2, as t runs at the rate 1."""
    gap = _h * (_mark**2 - _z**2)
    return happens(_z >= _mark, [_root], counts_down=gap, by=1, throughout=[_z >= 1])


@theorem
def the_time_stays_past_a_mark():
    """z never falls."""
    return lasts([_root], always=[], never_falls=[_z >= _mark], throughout=[_z >= 1])


@theorem
def the_lag_grows_slower_than_the_time():
    """t v - x changes at the rate t a, at most K / t. That is at most what 2 K z changes by."""
    return lasts(
        _motion,
        always=[],
        never_falls=_not_far,
        throughout=[_z >= 1, *_pulled],
        using=[_a * _time <= _k / _time, -_a * _time <= _k / _time, _k / _time <= _k / (_h * _z)],
    )


@theorem
def the_lag_is_at_most_a_number_times_z():
    """|t v - x| <= (2 K + c) z, with c from the start."""
    with given(_z >= 1, *_not_far):
        up = show(_small[0], using=[_c <= _c * _z])
        return up and show(_small[1], using=[_c <= _c * _z])


@theorem
def the_ratio_has_a_floor():
    """(x / t)' = (t v - x) / t^2 is at least - (2 K + c) / (h^2 z^3)."""
    return lasts(
        _motion,
        always=[],
        never_falls=[_ratio - 2 * _rest >= _low],
        throughout=[_z >= 1, _small[1]],
    )


@theorem
def the_ratio_settles():
    """x / t + 2 (2 K + c) / (h z) never rises, and it is above the floor. So it settles at A."""
    return settles(
        _ratio + 2 * _rest,
        _motion,
        at=_last,
        within=_e,
        never_below=_low,
        throughout=[_z >= 1, _small[0], _ratio - 2 * _rest >= _low],
    )


@theorem
def late_enough_the_rest_is_below_the_margin():
    """With z >= Z and 3 (2 K + c) <= e h Z, what is added is below e. And v = x / t + lag / t."""
    with given(
        _z >= _mark,
        3 * _most <= _e * _h * _mark,
        *_small,
        _last <= _ratio + 2 * _rest,
        _ratio + 2 * _rest < _last + _e,
        example=_a_case(),
    ):
        little = show(3 * _rest <= _e, using=[3 * _most <= _e * _h * _z])
        up, down = show(_lag / _time <= _rest), show(-_lag / _time <= _rest)
        place = show(_ratio < _last + _e, using=[_rest >= 0])
        place = place and show(_ratio >= _last - _e, using=[3 * _rest <= _e, _rest >= 0])
        parts = [_v == _ratio + _lag / _time, _rest >= 0]
        speed = show(_v < _last + _e, using=[_lag / _time <= _rest, *parts])
        speed = speed and show(
            _v >= _last - _e, using=[-_lag / _time <= _rest, 3 * _rest <= _e, *parts]
        )
    return little and up and down and place and speed


@theorem
def a_place_pulled_by_at_most_K_over_t_squared_is_a_speed_times_the_time():
    """There is one A such that for each e, from some moment on, x / t and v are within e of A.

    All that is assumed at each moment is |a| t^2 <= K. At the start, c and y are any numbers that
    fit, and there are such numbers. Z is any number with 3 (2 K + c) <= e h Z, and z gets past it,
    by `the_time_passes_every_mark`.
    """
    with given(3 * _most <= _e * _h * _mark):
        return joined(
            [
                the_root_of_the_time_grows,
                the_lag_grows_slower_than_the_time,
                the_lag_is_at_most_a_number_times_z,
                the_ratio_has_a_floor,
                the_ratio_settles,
                the_time_passes_every_mark,
                the_time_stays_past_a_mark,
                late_enough_the_rest_is_below_the_margin,
            ],
            _motion,
            start=[_z >= 1, *_not_far, _ratio - 2 * _rest >= _low],
            throughout=[_z > 0, *_pulled],
            always=[
                _ratio < _last + _e,
                _ratio >= _last - _e,
                _v < _last + _e,
                _v >= _last - _e,
            ],
            example=[*_a_case(), _low == -quantity("1 m/s"), _a == quantity("0 m s^-2")],
        )


@theorem
def a_body_of_a_near_pair_goes_with_the_centre():
    """|x1 / t - c / t| <= r / t, as x1 is less than r from the centre c of the two.

    x1 = c - m2 X / (m1 + m2) for the arrow X, with |X| <= r. And r / t = s q^2 tends to 0 in case
    (C), by `if_it_settles_at_0_the_pair_grows_slower_than_the_time`.
    """
    m1, m2 = unknown("m1", "kg", above=0), unknown("m2", "kg", above=0)
    with given(_part <= _r, -_part <= _r):
        off = m2 * _part / (m1 + m2)
        up = show(off / _t <= _r / _t, using=[m2 * (_r - _part) >= 0, m1 * _r >= 0])
        return up and show(-off / _t <= _r / _t, using=[m2 * (_r + _part) >= 0, m1 * _r >= 0])


@theorem
def each_place_tends_to_a_speed_times_the_time():
    """E > 0 and no hit: x_i / t tends to a limit A_i for each of the three, as t grows.

    Joined by reading, from what `joined` has checked. Take h so late that the widest distance is
    at least a t from then on, s = a / 2, and D for all three pairs. Then one of these is true:

    1. Some pair has q^3 < 1/2 at some z >= 4 D. Then it is near for ever, and the other two
       distances are at least s t, by
       `a_pair_of_a_motion_that_is_near_once_and_late_stays_near`. Its q^3
       settles at some L >= 0.
       a. L = 0: r / t tends to 0. The third and the centre of the pair feel only far pulls, so
          part 2 gives each a limit. The two of the pair have the limit of their centre.
       b. L > 0: all three are far, at least (s L / 2) t. So go on as in 2.
    2. No pair ever has. Then all three distances are at least s t / 2, by
       `never_near_by_half_is_far`, each body feels only far pulls, and part 2 gives the limits.
    """
    near = _pairs.a_pair_of_a_motion_that_is_near_once_and_late_stays_near()
    far = _pairs.never_near_by_half_is_far() and _pairs.near_by_half_at_a_late_time_is_enough()
    at_zero = _pairs.if_it_settles_at_0_the_pair_grows_slower_than_the_time()
    above_zero = _pairs.if_it_settles_above_0_the_pair_is_far_for_a_smaller_s()
    return (
        near
        and far
        and at_zero
        and above_zero
        and a_place_pulled_by_at_most_K_over_t_squared_is_a_speed_times_the_time()
        and a_body_of_a_near_pair_goes_with_the_centre()
    )
