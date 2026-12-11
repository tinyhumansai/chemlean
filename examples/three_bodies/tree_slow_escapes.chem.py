from chemlean import *
import time
_T0=time.time()
def _tick(name):
    print(name, round(time.time()-_T0,1), flush=True)

_gm = unknown("G M", "m^3 s^-2", above=0)
_far, _speed, _gain = unknown("R", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
_far0, _speed0 = unknown("R0", "m", above=0), unknown("v0", "m/s")
_kick = unknown("c", "m^4 s^-2", above=0)
_reach = unknown("A", "m", above=0)
_spin = unknown("H2", "m^4 s^-2", above=0)


def _energy(far, speed):
    return speed**2 / 2 - _gm / far


@theorem
def a_positive_factor_can_be_divided_out():
    y, u = unknown("y"), unknown("u", above=0)
    with given(y * u >= 0):
        not_below = show(y >= 0)
    with given(y * u <= 0):
        not_above = show(y <= 0)
    with given(y * u > 0):
        above = show(y > 0)
    return not_below and not_above and above


@theorem
def far_out_the_pull_is_gravity_with_a_small_error():
    far, reach, gm, gain = unknown("R"), unknown("A", above=0), unknown("GM", above=0), unknown("a")
    with given(far >= 2 * reach):
        poly = gm * reach * (6 * far**2 - 15 * reach * far + 8 * reach**2)
        shown = show(poly >= 0, using=[gm * reach * (far - 2 * reach) >= 0, gm * reach**2 > 0])
        fact = gain * (far - reach) ** 2 + gm
        claim = gain * far**3 + gm * far + 8 * gm * reach
        with given(fact >= 0):
            shown = shown and show(far**3 > 0, using=[far > 0, far**2 > 0])
            shown = shown and show(far**3 * fact >= 0)
            shown = shown and show(claim * (far - reach) ** 2 >= 0, using=[poly >= 0, far**3 * fact >= 0])
        return shown and a_positive_factor_can_be_divided_out()
_tick("T1")


@theorem
def far_out_the_tide_adds_a_small_error():
    far, reach, gm, gain = unknown("R"), unknown("A", above=0), unknown("GM", above=0), unknown("a")
    spin = unknown("H2", above=0)
    with given(far >= 2 * reach):
        near = far - reach
        cube = 8 * near**3 - far**3
        factor = 4 * near**2 + 2 * near * far + far**2
        shown = show(factor > 0, using=[near > 0, near * far > 0])
        shown = shown and show(cube >= 0, using=[(far - 2 * reach) * factor >= 0])
        fact = (gain * far**3 + gm * far - spin) * near**3 - gm * reach * far**3
        claim = gain * far**3 + gm * far - spin - 8 * gm * reach
        with given(fact <= 0):
            shown = shown and show(gm * reach * cube >= 0)
            shown = shown and show(claim * near**3 <= 0, using=[gm * reach * cube >= 0])
        return shown and a_positive_factor_can_be_divided_out()
_tick("T2")


@theorem
def going_out_e_cannot_fall_far():
    spare = _energy(_far0, _speed0) - _kick / (2 * _far0**2)
    with given(_far > 0, spare > 0):
        return lasts(
            [(_far, _speed), (_speed, _gain)],
            always=[_speed > 0, _far > 0],
            never_falls=[
                _far >= _far0,
                _energy(_far, _speed) - _kick / (2 * _far**2) >= spare,
            ],
            throughout=[_gain + _gm / _far**2 + _kick / _far**3 >= 0],
        )
_tick("T3")


@theorem
def going_out_e_cannot_rise_far():
    top = _energy(_far0, _speed0) + _kick / (2 * _far0**2)
    with given(_far > 0):
        return lasts(
            [(_far, _speed), (_speed, _gain)],
            always=[_far > 0],
            never_falls=[
                _far >= _far0,
                top - (_energy(_far, _speed) + _kick / (2 * _far**2)) >= 0,
            ],
            throughout=[_speed > 0, _kick / _far**3 - _gain - _gm / _far**2 >= 0],
        )
_tick("T4")


def _coming_in(sign):
    near, nearv = unknown("R1", "m", above=0), unknown("v1", "m/s")
    low = unknown("R low", "m", above=0)
    one = _energy(near, nearv) + sign * _kick / (2 * near**2)
    return near, low, one


@theorem
def coming_in_e_cannot_fall_far():
    near, low, one = _coming_in(1)
    with given(_far > 0):
        return lasts(
            [(_far, _speed), (_speed, _gain)],
            always=[],
            never_falls=[near >= _far, _energy(_far, _speed) + _kick / (2 * _far**2) - one >= 0],
            throughout=[_speed < 0, _far - low >= 0, _gain + _gm / _far**2 - _kick / _far**3 <= 0],
        )
_tick("T5a")


@theorem
def coming_in_e_cannot_rise_far():
    near, low, one = _coming_in(-1)
    with given(_far > 0):
        return lasts(
            [(_far, _speed), (_speed, _gain)],
            always=[],
            never_falls=[near >= _far, one - (_energy(_far, _speed) - _kick / (2 * _far**2)) >= 0],
            throughout=[_speed < 0, _far - low >= 0, _gain + _gm / _far**2 + _kick / _far**3 >= 0],
        )
_tick("T5b")

_inner = unknown("G m1 m2", "kg m^3 s^-2", above=0)
_outer = unknown("G m3 (m1 + m2)", "kg m^3 s^-2", above=0)
_total = unknown("E", "kg m^2 s^-2")
_within, _within_rate = unknown("r", "m"), unknown("r'", "m/s")
_gap, _gap_rate = unknown("e", "m"), unknown("e'", "m/s")
_room, _room0 = unknown("R - A", "m"), unknown("R0 - A", "m", above=0)


_pair_case = [
    _reach == quantity("2 m"),
    _inner == quantity("20 kg m^3 s^-2"),
    _outer == quantity("1 kg m^3 s^-2"),
    _total == quantity("-15 kg m^2 s^-2"),
    _room == quantity("18 m"),
    _room0 == quantity("18 m"),
    _speed == quantity("1 m/s"),
    _gain == quantity("0 m/s^2"),
    _within == quantity("1 m"),
    _within_rate == quantity("0 m/s"),
    _gap == quantity("19 m"),
    _gap_rate == quantity("0 m/s"),
]


@theorem
def below_the_band_the_pair_stays_within_reach():
    bound = -_total - _outer / _room0
    with given(_room > 0, _gap > 0, _within > 0, bound > _inner / _reach, example=_pair_case):
        return lasts(
            [(_room, _speed), (_speed, _gain), (_within, _within_rate), (_gap, _gap_rate)],
            always=[_within < _reach],
            never_falls=[_room >= _room0],
            throughout=[
                _speed > 0,
                _within > 0,
                _gap + _within - _reach - _room >= 0,
                _inner / _within + _outer / _gap + _total >= 0,
            ],
            using=[_gap >= _room, _outer / _room0 >= _outer / _gap, _inner / _within > _inner / _reach],
            example=_pair_case,
        )
_tick("T6")


@theorem
def the_spin_of_the_leaver_grows_slowly():
    clock, spin, rate = unknown("t"), unknown("h"), unknown("h'")
    first, pace = unknown("h at the start"), unknown("k", above=0)
    return lasts(
        [(clock, exact(1)), (spin, rate)],
        always=[clock > -1],
        never_falls=[clock >= 0, first + pace * clock - spin >= 0],
        throughout=[rate <= pace],
    )
_tick("T7")


@theorem
def above_the_band_the_old_test_passes():
    far, reach, gm, speed = unknown("R"), unknown("A", above=0), unknown("GM", above=0), unknown("v")
    with given(far >= 2 * reach):
        near = far - reach
        given_band = far**2 * speed**2 - 2 * gm * far - 8 * gm * reach
        with given(given_band > 0):
            shown = show(far > 0, using=[reach > 0])
            shown = shown and show(near > 0)
            shown = shown and show(near * given_band >= 0, using=[near > 0])
            shown = shown and show(gm * reach * (3 * far - 4 * reach) > 0, using=[gm * reach**2 > 0, gm * reach * (far - 2 * reach) >= 0])
            kept = speed**2 * near - 2 * gm
            shown = shown and show(far**2 * kept > 0, using=[near * given_band >= 0, gm * reach * (3 * far - 4 * reach) > 0])
        return shown and a_positive_factor_can_be_divided_out()
_tick("T8")


# The band, as plain numbers. x is 1 / R1^2 and y is 1 / R2^2, for R1 <= R2, so 0 < y <= x.
_x, _y = unknown("x", above=0), unknown("y", above=0)
_low, _high = unknown("c low", above=0), unknown("c high", above=0)
_e1, _e2, _e_end = unknown("e1"), unknown("e2"), unknown("e at the end")


@theorem
def the_band_is_an_interval_that_shrinks():
    with given(_y <= _x, _low <= _high):
        nested = show(_high * _y / 2 <= _high * _x / 2, using=[_high * (_x - _y) >= 0])
        nested = nested and show(_low * _y / 2 <= _low * _x / 2, using=[_low * (_x - _y) >= 0])
        with given(4 * _y <= _x):
            narrower = show(
                (_low + _high) * _y / 2 <= (_low + _high) * _x / 8,
                using=[(_low + _high) * (_x - 4 * _y) >= 0],
            )
        return nested and narrower
_tick("T9")


@theorem
def a_later_test_agrees_with_an_earlier_one():
    with given(_y <= _x):
        with given(_e1 > _low * _x / 2, _e2 - _low * _y / 2 >= _e1 - _low * _x / 2):
            above = show(_e2 > _low * _y / 2)
        with given(_e1 < -_high * _x / 2, _e2 + _high * _y / 2 <= _e1 + _high * _x / 2):
            below = show(_e2 < -_high * _y / 2)
        with given(
            _e2 <= _low * _y / 2,
            _e2 >= -_high * _y / 2,
            _e2 - _low * _y / 2 >= _e1 - _low * _x / 2,
            _e2 + _high * _y / 2 <= _e1 + _high * _x / 2,
        ):
            inside = show(_e1 <= _low * _x / 2) and show(_e1 >= -_high * _x / 2)
        return above and below and inside
_tick("T10")


@theorem
def a_run_decides_every_start_but_the_borderline():
    with given(
        _e_end - 0 >= _e1 - _low * _x / 2,
        _e_end <= _e1 + _high * _x / 2,
    ):
        with given(_e_end > (_low + _high) * _x / 2):
            above = show(_e1 > _low * _x / 2)
        with given(_e_end < -(_low + _high) * _x / 2):
            below = show(_e1 < -_high * _x / 2)
        with given(_e_end == 0):
            middle = show(_e1 <= _low * _x / 2) and show(_e1 >= -_high * _x / 2)
        return above and below and middle
_tick("T11")


# A swing out to R at the top, with z = 1 / R there. Its e at the top is -G M z.
_z = unknown("z", above=0)
_pull_plain = unknown("GM", above=0)
_acc = unknown("a")


@theorem
def a_start_in_the_band_goes_out_at_least_this_far_or_for_ever():
    with given(
        _e1 >= -_high * _x / 2,
        -_pull_plain * _z >= _e1 - _low * _x / 2,
    ):
        return show(_pull_plain * _z <= (_low + _high) * _x / 2)
_tick("T12")


@theorem
def a_top_far_out_is_below_the_band():
    with given(_z * _high < 2 * _pull_plain):
        return show(-_pull_plain * _z < -_high * _z**2 / 2, using=[_z * (2 * _pull_plain - _high * _z) > 0])
_tick("T13")


@theorem
def beyond_c_over_GM_every_standstill_is_a_top():
    with given(_z * _high < _pull_plain, _acc <= _high * _z**3 - _pull_plain * _z**2):
        return show(_acc < 0, using=[_z**2 * (_pull_plain - _high * _z) > 0])
_tick("T14")


@theorem
def half_way_up_a_swing_e_is_near_minus_GM_over_the_top():
    top = -_pull_plain * _z
    with given(
        top - _low * _z**2 / 2 >= _e1 - _low * 4 * _z**2 / 2,
        top + _high * _z**2 / 2 <= _e1 + _high * 4 * _z**2 / 2,
    ):
        upper = show(_e1 <= -_z * (_pull_plain - 3 * _low * _z / 2))
        lower = show(_e1 >= -_z * (_pull_plain + 3 * _high * _z / 2))
        with given(3 * _low * _z < 2 * _pull_plain):
            below = show(_e1 < 0, using=[_z * (2 * _pull_plain - 3 * _low * _z) > 0])
        return upper and lower and below
_tick("T15")
