"""Question 8: nobody leaves with speed to spare, and no size holds them. A branch of the tree.

A part of `for_ever_cases.chem.py`. The start has E < 0 and no collision, and questions 5 and 6 have
the answer no. Either one leaves for good with a speed that falls to 0, or one swings out
farther and farther and comes back each time. Here is what that is split into:

```text
Far from the pair: r < A, the leaver at R >= 2 A, moving out (R' > 0).
e = R'^2 / 2 - G M / R, and the bands m_lo(R) = 4 G M A / R^2, m_hi(R) = (H^2 + 8 G M A) / (2 R^2)

8a. Is e above +m_lo(R)?                  yes: leaves, speed to spare = question 6   settled, a test
    no
8b. Is e below -m_hi(R)?                  yes: does not pass D on this swing         settled, a test
    no: e is in the band, an interval that shrinks like 1 / R^2
8c. In the band at every R it reaches?    no: some later test decides, and agrees    settled
    (a later test never undoes an earlier one: `a_later_test_agrees_with_an_earlier_one`)
    yes: then e has a limit, and that limit is exactly 0                              settled
8d. If it is exactly 0 and R grows for ever: leaves with no speed to spare           OPEN: which
8e. If R does not grow for ever: swings, with tops R_1, R_2, ...                      OPEN
    8e1. Each top has e = -G M / R_top, and R_top > c / G M, a top is below the band  settled
    8e2. Half way up the swing, e is within 3 c / 2 R_top^2 of -G M / R_top           settled
    8e3. So e comes to 0 from below along the tops that go to infinity                settled
    8e4. Does a start have infinitely many tops that go farther and farther?          OPEN
```

**What a run can find out** (`a_run_decides_every_start_but_the_borderline`). Follow the leaver out,
and test at each R. If e has a limit that is not 0, some test decides, at R^2 above
(c low + c high) / (2 |limit|). If the limit is exactly 0, no test ever does: a run finds out all
starts but those, and a start with limit 0 stays "in between" at every R. That is all that is
open for a leaver that goes out for ever, and 8e4 is all that is open for one that swings.

**The two sides, in use at once.** `leaves_by_energy` and `stays_below` are tests for the solvers.
"Stays below D" is new for them: no test of `three_body_fates` says that a leaver is turned back.
`band` says in which part of the band an exact start is.

**What this found about the question.** "e below -m(R) means it turns back" is *false* if e is made
of the outward speed R' alone: with R' = 0 and a large sideways speed, e = -G M / R is below the
band, and the leaver goes away. `the_radial_energy_alone_is_not_enough` has one. The turning test
therefore bounds the spin h^2 = R^2 v^2 - (R v_R)^2, with H^2 in the band, and holds only for a
`horizon` of time, since h can drift (`the_spin_of_the_leaver_grows_slowly`).

**Assumed here, and where it comes from.** `--evidence` lists them.

- The pull: `going_out_e_cannot_fall_far` takes R'' + G M / R^2 + c / R^3 >= 0 at every moment, with
  c = 8 G M A. It comes from R'' >= -G M / (R - A)^2, shown in `for_ever_after`
  (`the_pull_on_the_leaver_is_bounded`), by `far_out_the_pull_is_gravity_with_a_small_error`.
- The upper pull: c / R^3 - R'' - G M / R^2 >= 0, with c = H^2 + 8 G M A, from
  `far_out_the_tide_adds_a_small_error` and the open `the_tide_on_the_leaver_is_small`.
- v > 0 (or v < 0) in `throughout` of a lemma means: the lemma is about a stretch of the motion on
  which that holds, and says nothing past its end. A lemma that says R stays below D on a swing is
  not a claim that the swing ends.
- `lasts` takes the motion for granted, and that it has no jump. After a collision of the pair,
  nothing is claimed.

**How the pieces join (by hand).** The names in each lemma are those of the next one: x and y are
1 / R1^2 and 1 / R2^2, `c low` is 8 G M A, `c high` is H^2 + 8 G M A, e1 and e2 are e at R1 and R2,
and z is 1 / R at the top of a swing. The exact limits (R2 to infinity) take a limit of an
inequality that holds for each R2.
"""

from chemlean import *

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
    """If y u is not below 0 and u > 0, then y is not below 0. Likewise for at most 0, and above 0.

    It is a step of other theorems: the formula is y, and the factor u is said in each. The names
    are matched by hand.
    """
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
    """R'' >= -G M / (R - A)^2 gives R'' + G M / R^2 + 8 G M A / R^3 >= 0, for R >= 2 A.

    `a` is R''. The first is shown in `for_ever_after.the_pull_on_the_leaver_is_bounded`, with e at
    least R - A. Multiplied out: (R - A)^2 times the claim is R^3 times the fact, plus
    G M A (6 R^2 - 15 A R + 8 A^2), and the last is not below 0 once R >= 2 A. Then the claim is
    divided by (R - A)^2 > 0, by `a_positive_factor_can_be_divided_out` with y the claim.
    """
    far, reach, gm, gain = unknown("R"), unknown("A", above=0), unknown("GM", above=0), unknown("a")
    with given(far >= 2 * reach):
        poly = gm * reach * (6 * far**2 - 15 * reach * far + 8 * reach**2)
        shown = show(poly >= 0, using=[gm * reach * (far - 2 * reach) >= 0, gm * reach**2 > 0])
        fact = gain * (far - reach) ** 2 + gm
        claim = gain * far**3 + gm * far + 8 * gm * reach
        with given(fact >= 0):
            shown = shown and show(far**3 > 0, using=[far > 0, far**2 > 0])
            shown = shown and show(far**3 * fact >= 0)
            shown = shown and show(
                claim * (far - reach) ** 2 >= 0, using=[poly >= 0, far**3 * fact >= 0]
            )
        return shown and a_positive_factor_can_be_divided_out()


@theorem
def far_out_the_tide_adds_a_small_error():
    """R'' + G M / R^2 <= H^2 / R^3 + G M A / (R - A)^3 gives <= (H^2 + 8 G M A) / R^3.

    That is for R >= 2 A, where R^3 <= 8 (R - A)^3. The first is `the_tide_on_the_leaver_is_small`,
    which is open. H^2 is the most that h^2 = R^2 v^2 - (R v_R)^2 gets. Divided by (R - A)^3 as
    above.
    """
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


@theorem
def going_out_e_cannot_fall_far():
    """On the way out, e - c / (2 R^2) does not fall, with e = R'^2 / 2 - G M / R.

    So e >= e0 - c / (2 R0^2) + c / (2 R^2) at every later time, and e is never below its start by
    more than c / (2 R0^2). `throughout` is the pull of the lemma before, with c = 8 G M A. At the
    start, q = e0 - c / (2 R0^2) has to be above 0: that is "e above the band". Then R' > 0 lasts,
    as R'^2 / 2 = e + G M / R is above q at every later time.
    """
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


@theorem
def going_out_e_cannot_rise_far():
    """On the way out, e + c / (2 R^2) does not rise, as long as R' > 0.

    So e <= e0 + c / (2 R0^2) - c / (2 R^2). Here c = H^2 + 8 G M A, and `throughout` has the upper
    pull of `far_out_the_tide_adds_a_small_error` and R' > 0, which makes this about one swing out,
    to where R' reaches 0. R'^2 / 2 > 0 and the bound give R < G M / (-q), q = e0 + c / (2 R0^2),
    if q < 0: that is `stays_below`.
    """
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


def _coming_in(sign):
    near, nearv = unknown("R1", "m", above=0), unknown("v1", "m/s")
    low = unknown("R low", "m", above=0)
    one = _energy(near, nearv) + sign * _kick / (2 * near**2)
    return near, low, one


@theorem
def coming_in_e_cannot_fall_far():
    """On the way in (R' < 0), e + c / (2 R^2) does not fall, down to a distance `R low`.

    R1 and v1 are R and R' at the start. So e >= e1 - (c / 2) (1 / R^2 - 1 / R1^2) at each R.
    Here c is the one of the upper pull. R >= R low is the end of the stretch that is meant.
    """
    near, low, one = _coming_in(1)
    with given(_far > 0):
        return lasts(
            [(_far, _speed), (_speed, _gain)],
            always=[],
            never_falls=[near >= _far, _energy(_far, _speed) + _kick / (2 * _far**2) - one >= 0],
            throughout=[_speed < 0, _far - low >= 0, _gain + _gm / _far**2 - _kick / _far**3 <= 0],
        )


@theorem
def coming_in_e_cannot_rise_far():
    """On the way in (R' < 0), e - c / (2 R^2) does not rise, down to a distance `R low`.

    So e <= e1 + (c / 2) (1 / R^2 - 1 / R1^2). With `coming_in_e_cannot_fall_far`, a swing comes
    back from the top, where e = -G M / R_top, with e within (c / 2) (1 / R^2 - 1 / R_top^2).
    """
    near, low, one = _coming_in(-1)
    with given(_far > 0):
        return lasts(
            [(_far, _speed), (_speed, _gain)],
            always=[],
            never_falls=[near >= _far, one - (_energy(_far, _speed) - _kick / (2 * _far**2)) >= 0],
            throughout=[_speed < 0, _far - low >= 0, _gain + _gm / _far**2 + _kick / _far**3 >= 0],
        )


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
    """On the way out, r < A lasts, if -E - G m3 (m1 + m2) / (R0 - A) is above G m1 m2 / A.

    As `thrown_out_lasts` in `for_ever_after`: the pair is bound by at least that. The binding of
    `the_pair_is_bound_by_at_least_this` is G m1 m2 / r >= n R'^2 / 2 - G m3 (m1 + m2) / e - E with
    n R'^2 / 2 not below 0, and that is used here. e >= R - A holds while r < A. `room` is R - A.
    The distance is not below R0 as R' > 0 (taken for the stretch). This is the slow step: 15 s.
    """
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
            using=[
                _gap >= _room,
                _outer / _room0 >= _outer / _gap,
                _inner / _within > _inner / _reach,
            ],
            example=_pair_case,
        )


@theorem
def the_spin_of_the_leaver_grows_slowly():
    """h = |D x D'| grows at most k t, if h' <= k, with k = 8 G M A / R0^2.

    h' <= R |T| <= 8 G M A / R^2 <= k for R >= R0 (`the_tide_on_the_leaver_is_small`, and
    R^3 <= 8 (R - A)^3). So after t, h^2 <= (h + k t)^2: the H^2 for a `horizon` t.
    """
    clock, spin, rate = unknown("t"), unknown("h"), unknown("h'")
    first, pace = unknown("h at the start"), unknown("k", above=0)
    return lasts(
        [(clock, exact(1)), (spin, rate)],
        always=[clock > -1],
        never_falls=[clock >= 0, first + pace * clock - spin >= 0],
        throughout=[rate <= pace],
    )


@theorem
def above_the_band_the_old_test_passes():
    """If R^2 R'^2 - 2 G M R - 8 G M A > 0, then R'^2 - 2 G M / (R - A) > 0, for R >= 2 A.

    The first is 2 R^2 times (e - 4 G M A / R^2) above 0, "e above the band". The second is the
    `kept` of `least_speed`. So whatever is above the band, `least_speed` would find, but for the
    choice of A. Multiplied out: R^2 kept (R - A) is (R - A) times the first plus
    2 G M A (3 R - 4 A).
    """
    far, reach, gm, speed = (
        unknown("R"),
        unknown("A", above=0),
        unknown("GM", above=0),
        unknown("v"),
    )
    with given(far >= 2 * reach):
        near = far - reach
        given_band = far**2 * speed**2 - 2 * gm * far - 8 * gm * reach
        with given(given_band > 0):
            shown = show(far > 0, using=[reach > 0])
            shown = shown and show(near > 0)
            shown = shown and show(near * given_band >= 0, using=[near > 0])
            shown = shown and show(
                gm * reach * (3 * far - 4 * reach) > 0,
                using=[gm * reach**2 > 0, gm * reach * (far - 2 * reach) >= 0],
            )
            kept = speed**2 * near - 2 * gm
            shown = shown and show(
                far**2 * kept > 0,
                using=[near * given_band >= 0, gm * reach * (3 * far - 4 * reach) > 0],
            )
        return shown and a_positive_factor_can_be_divided_out()


# The band, as plain numbers. x is 1 / R1^2 and y is 1 / R2^2, for R1 <= R2, so 0 < y <= x.
_x, _y = unknown("x", above=0), unknown("y", above=0)
_low, _high = unknown("c low", above=0), unknown("c high", above=0)
_e1, _e2, _e_end = unknown("e1"), unknown("e2"), unknown("e at the end")


@theorem
def the_band_is_an_interval_that_shrinks():
    """The band [-c high y / 2, c low y / 2] sits inside the one nearer in.

    It is 4 times narrower at twice the distance.

    x = 1 / R1^2, y = 1 / R2^2, R1 <= R2. Its width is (c low + c high) / (2 R^2): of order 1 / R^2.
    """
    with given(_y <= _x, _low <= _high):
        nested = show(_high * _y / 2 <= _high * _x / 2, using=[_high * (_x - _y) >= 0])
        nested = nested and show(_low * _y / 2 <= _low * _x / 2, using=[_low * (_x - _y) >= 0])
        with given(4 * _y <= _x):
            narrower = show(
                (_low + _high) * _y / 2 <= (_low + _high) * _x / 8,
                using=[(_low + _high) * (_x - 4 * _y) >= 0],
            )
        return nested and narrower


@theorem
def a_later_test_agrees_with_an_earlier_one():
    """Above the band at R1 stays above at R2, below stays below, and in at R2 means in at R1.

    The step from R1 to R2 is the drift of `going_out_e_cannot_fall_far` (e2 - c low y / 2 >= e1 -
    c low x / 2) and `going_out_e_cannot_rise_far`. So the tests are nested, and a leaver that is in
    the band at every R it reaches is in every nearer band too. The drift is exactly the width of
    the nesting, so there is no room lost.
    """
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


@theorem
def a_run_decides_every_start_but_the_borderline():
    """A test decides once R^2 > (c low + c high) / (2 |e|), e being the limit of e going out.

    The limit of e2 - c low y / 2 >= e1 - c low x / 2 and e2 + c high y / 2 <= e1 + c high x / 2, as
    R2 goes out, is `e at the end` >= e1 - c low x / 2 and <= e1 + c high x / 2; so e1 is within
    reach of it. A limit above (c low + c high) x / 2 puts e1 above the band, and below minus that
    puts it below. A limit of exactly 0 puts e1 in the band at every x: no test decides. The limit
    exists, as the intervals e1 +- c x / 2 are nested closed intervals of lengths that go to 0.
    """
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


# A swing out to R at the top, with z = 1 / R there. Its e at the top is -G M z.
_z = unknown("z", above=0)
_pull_plain = unknown("GM", above=0)
_acc = unknown("a")


@theorem
def a_start_in_the_band_goes_out_at_least_this_far_or_for_ever():
    """In the band at R1, a top (z = 1 / R_top) is at least 2 G M R1^2 / (c low + c high) out.

    From e1 >= -c high x / 2 and -G M z >= e1 - c low x / 2: G M z <= (c low + c high) x / 2.
    So a swing that starts in the band does not turn back near, and if it turns, it is out there.
    """
    with given(
        _e1 >= -_high * _x / 2,
        -_pull_plain * _z >= _e1 - _low * _x / 2,
    ):
        return show(_pull_plain * _z <= (_low + _high) * _x / 2)


@theorem
def a_top_far_out_is_below_the_band():
    """If R_top > c high / (2 G M), then -G M / R_top is below the band: -c high z^2 / 2.

    So the test "stays below" finds each such top before it is reached (v > 0 there, and small).
    A run therefore decides every swing whose top is further than that. In the band for good means
    no top out there.
    """
    with given(_z * _high < 2 * _pull_plain):
        return show(
            -_pull_plain * _z < -_high * _z**2 / 2, using=[_z * (2 * _pull_plain - _high * _z) > 0]
        )


@theorem
def beyond_c_over_GM_every_standstill_is_a_top():
    """If R > c high / G M and R' = 0, then R'' < 0: a standstill so far out is a top, not a bottom.

    `a` is R'', and R'' <= c / R^3 - G M / R^2 is the upper pull. So, past that distance, a swing
    goes out once and comes back once. To go out farther, it has to come in below c / G M first.
    """
    with given(_z * _high < _pull_plain, _acc <= _high * _z**3 - _pull_plain * _z**2):
        return show(_acc < 0, using=[_z**2 * (_pull_plain - _high * _z) > 0])


@theorem
def half_way_up_a_swing_e_is_near_minus_GM_over_the_top():
    """Half way up a swing (at R_top / 2), e is within 3 c z^2 / 2 of -G M z, and is below 0.

    The lemmas of the drift give, from the top (e = -G M z, 1 / R^2 = z^2) to R_top / 2 (4 z^2),
    both bounds. So along tops that go to infinity, e there goes to 0 from below, and e R_top to
    -G M. Coming back is the same, by `coming_in_e_cannot_fall_far` and its twin.
    """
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


# --- The two tests, for an exact start. ---


def _length(parts):
    return sqrt(sum(x**2 for x in parts))


def _between(one, other):
    return [b - a for a, b in zip(one, other, strict=True)]


def energy(bodies, strength):
    """The energy as seen from the common centre: the same as `three_body_fates.energy`."""
    every = sum(one.mass for one in bodies)
    total = []
    for i, one in enumerate(bodies):
        for other in bodies[i + 1 :]:
            both = one.mass * other.mass
            passing = sum(v**2 for v in _between(one.velocity, other.velocity))
            apart = _length(_between(one.place, other.place))
            total.append(both * passing / (2 * every) - strength * both / apart)
    return sum(total)


def body(mass_, place, velocity):
    """A body for the tests: an exact mass, place, and velocity."""
    return thing("body", mass=mass_, place=tuple(place), velocity=tuple(velocity))


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _leaver_numbers(bodies, strength, leaver):
    """What the tests need about the leaver: R, R', its spin h^2, r, G M, and its e.

    R' is D.D' / R, so R'^2 is (D.D')^2 / D^2, and only R needs a root. h^2 = D^2 D'^2 - (D.D')^2,
    which is exact.
    """
    one, other = (b for i, b in enumerate(bodies) if i != leaver)
    third, pair = bodies[leaver], one.mass + other.mass

    def from_centre(a, b, c):
        return [z - (one.mass * x + other.mass * y) / pair for x, y, z in zip(a, b, c, strict=True)]

    way = from_centre(one.place, other.place, third.place)
    pace = from_centre(one.velocity, other.velocity, third.velocity)
    square, along, quick = _dot(way, way), _dot(way, pace), _dot(pace, pace)
    far = sqrt(square)
    gap = [b - a for a, b in zip(one.place, other.place, strict=True)]
    gm = strength * (pair + third.mass)
    energy = along**2 / (2 * square) - gm / far
    return thing(
        "leaver",
        far=far,
        outward=along,
        spin_squared=square * quick - along**2,
        near=sqrt(_dot(gap, gap)),
        pull=gm,
        e=energy,
    )


def energy_margin_to_leave(pull, reach, far):
    """4 G M A / R^2, the c low / (2 R^2) of the lemmas, with c low = 8 G M A."""
    return 4 * pull * reach / far**2


def energy_margin_to_turn(pull, reach, far, spin_squared):
    """(H^2 + 8 G M A) / (2 R^2), the c high / (2 R^2) of the lemmas."""
    return (spin_squared + 8 * pull * reach) / (2 * far**2)


def _far_enough(now, reach):
    """r < A, R >= 2 A, and the leaver moves out: what the lemmas start from."""
    return (
        now.near.most < reach.least
        and now.far.least >= 2 * reach.most
        and now.outward > 0 * now.outward
    )


def leaves_by_energy(bodies, strength, leaver, reach):
    """A speed that the leaver keeps for ever, if its energy e is over the band, or `None`.

    The band is e <= 4 G M A / R^2. Above it, e - 4 G M A / R^2 =: q is above 0, and by
    `going_out_e_cannot_fall_far` it never falls below q, so R' stays above w = sqrt(2 q). The pair
    stays within A as in `least_speed`: K = n w^2 / 2 - G m3 (m1 + m2) / (R - A) - E is above 0, and
    G m1 m2 / K < A. `None` says that it is not shown, not that the leaver stays.
    """
    now = _leaver_numbers(bodies, strength, leaver)
    if not _far_enough(now, reach):
        return None
    spare = now.e - energy_margin_to_leave(now.pull, reach, now.far)
    if not spare.least > 0:
        return None
    kept = 2 * spare
    third = bodies[leaver].mass
    others = [b.mass for i, b in enumerate(bodies) if i != leaver]
    inner, every = others[0] + others[1], others[0] + others[1] + third
    room = now.far - reach
    bound = third * inner / every * kept / 2 - strength * third * inner / room
    bound = bound - energy(bodies, strength)
    if bound.least > 0 and (strength * others[0] * others[1] / bound).most < reach.least:
        return sqrt(kept)
    return None


def stays_below(bodies, strength, leaver, reach, horizon):
    """A distance D that the leaver does not pass on its way out, in the next `horizon`, or `None`.

    It needs e below -(H^2 + 8 G M A) / (2 R^2), where H = h + k `horizon` bounds the spin for that
    long (`the_spin_of_the_leaver_grows_slowly`, k = 8 G M A / R^2), and the pair stays within A
    (`below_the_band_the_pair_stays_within_reach`). Then R < G M / (-q), q = e + c / (2 R^2) < 0,
    for as long as R' > 0 and for that long (`going_out_e_cannot_rise_far`).
    """
    now = _leaver_numbers(bodies, strength, leaver)
    if not _far_enough(now, reach):
        return None
    slow = 8 * now.pull * reach / now.far**2
    most_spin = sqrt(now.spin_squared) + slow * horizon
    top = now.e + energy_margin_to_turn(now.pull, reach, now.far, most_spin**2)
    if not top.most < 0 * top.most:
        return None
    others = [b.mass for i, b in enumerate(bodies) if i != leaver]
    third = bodies[leaver].mass
    inner = others[0] + others[1]
    room = now.far - reach
    bound = -energy(bodies, strength) - strength * third * inner / room
    if bound.least > 0 and (strength * others[0] * others[1] / bound).most < reach.least:
        return now.pull / -top
    return None


def band(bodies, strength, leaver, reach, horizon):
    """Where e lies: "leaves", "stays below D", "in between", or "out of range"."""
    now = _leaver_numbers(bodies, strength, leaver)
    if not _far_enough(now, reach):
        return "out of range", None
    speed = leaves_by_energy(bodies, strength, leaver, reach)
    if speed is not None:
        return "leaves", speed
    reach_of = stays_below(bodies, strength, leaver, reach, horizon)
    if reach_of is not None:
        return "stays below D", reach_of
    return "in between", None


def _row(*rows):
    metre, pace, weight = quantity("1 m"), quantity("1 m/s"), quantity("1 kg")
    return [
        body(exact(m) * weight, [exact(x) * metre for x in p], [exact(v) * pace for v in q])
        for m, p, q in rows
    ]


_g = quantity("1 m^3 kg^-1 s^-2")
_five, _ten_s = quantity("5 m"), quantity("10 s")
# Two that circle at 2 m apart, and a third at 100 m with the given speed out and across.


def _visitor(out, across):
    return _row((1, (-1, 0), (0, "-1/2")), (1, (1, 0), (0, "1/2")), (1, (100, 0), (out, across)))


@theorem
def the_margins_shrink_as_the_square_of_the_distance():
    """Both margins are over R^2, so at twice the distance they are a quarter, exactly."""
    pull, reach, far = quantity("3 m^3 s^-2"), quantity("5 m"), quantity("100 m")
    spin = quantity("7 m^4 s^-2")
    leave, turn = energy_margin_to_leave, energy_margin_to_turn
    return (
        leave(pull, reach, 2 * far) == leave(pull, reach, far) / 4
        and turn(pull, reach, 2 * far, spin) == turn(pull, reach, far, spin) / 4
        and leave(pull, reach, far) == exact(3) / 500 * quantity("1 m^2 s^-2")
    )


@theorem
def the_tests_sort_these_exact_starts():
    """Two bodies circle 2 m apart, 1 kg each, with G = 1. A third of 1 kg is 100 m out, A = 5 m.

    G M = 3, so the leaver's e is v^2 / 2 - 3 / 100 for an outward speed v and no spin. The leave
    margin is 3 / 500, so v = 1/2 (e = 0.095) leaves, with a speed it keeps for ever. v = 1/10
    (e = -0.025) is below the band: the leaver does not pass D = 37500000 / 237491 m, about 158 m,
    in the next 10 s, on its way out. v = 1/4 (e = 0.00125) is in the band, which is 0.006 wide on
    each side: nothing is decided. One that moves in, stands still, or is within 2 A is out of
    range.
    """
    sort = lambda bodies: band(bodies, _g, 2, _five, _ten_s)  # noqa: E731
    leaves, leaving = sort(_visitor(exact("1/2"), 0))
    below, most = sort(_visitor(exact("1/10"), 0))
    middle, nothing = sort(_visitor(exact("1/4"), 0))
    inward, _ = sort(_visitor(exact("-1/2"), 0))
    standing, _ = sort(_visitor(0, 0))
    near = _row((1, (-1, 0), (0, "-1/2")), (1, (1, 0), (0, "1/2")), (1, (8, 0), ("1/2", 0)))
    close, _ = sort(near)
    return (
        leaves == "leaves"
        and leaving.least > 0 * leaving.least
        and below == "stays below D"
        and agrees(most, exact(37500000) / 237491 * quantity("1 m"))
        and middle == "in between"
        and nothing is None
        and inward == "out of range"
        and standing == "out of range"
        and close == "out of range"
    )


@theorem
def the_radial_energy_alone_is_not_enough():
    """With R' = 1/10 and a sideways speed of 1, e is -0.025: below the band without the spin term.

    But the leaver goes 1.005 m/s, over its escape speed 0.24 m/s, so it leaves. So "e below
    the band turns it back" is false when e is made of R' alone, and `stays_below` bounds the spin:
    here h^2 = 10^4 makes the band 0.5 wide, and the test refuses. (The leaves test is no help: e is
    below 0.)
    """
    start = _visitor(exact("1/10"), 1)
    now = _leaver_numbers(start, _g, 2)
    without_spin = energy_margin_to_turn(now.pull, _five, now.far, 0 * now.spin_squared)
    full = (exact("1/100") + 1) / 2 * quantity("1 m^2 s^-2") - now.pull / now.far
    return (
        now.e.most < -without_spin.most
        and full.least > 0 * full.least
        and stays_below(start, _g, 2, _five, _ten_s) is None
        and leaves_by_energy(start, _g, 2, _five) is None
    )


@theorem
def at_a_top_e_is_minus_GM_over_R():
    """At a standstill, R' = 0, so e = R'^2 / 2 - G M / R = -G M / R, which is below 0."""
    far, pull, speed = unknown("R", above=0), unknown("GM", above=0), unknown("v")
    with given(speed == 0):
        return show(speed**2 / 2 - pull / far == -pull / far) and show(-pull / far < 0)


# --- What is open. ---


@theorem
def the_tide_on_the_leaver_is_small():
    """For r < R: D'' = -G M D / R^3 + T, |T| <= G M r / (R - r)^3, and R'' = h^2 / R^3 + D.D'' / R.

    D is the arrow from the centre of the pair to the third, h = |D x D'|, r the distance within the
    pair, M the mass of all three. So R'' + G M / R^2 <= h^2 / R^3 + G M r / (R - r)^3, and
    h' <= R |T|. Not shown here.
    """
    return sorry(
        "for any masses and places with 0 < r < R: D'' = -G M D / R^3 + T with "
        "|T| <= G M r / (R - r)^3, and R'' = h^2 / R^3 + D.D'' / R. The second is the identity "
        "R R' = D.D' differentiated twice. The first: D'' = -G (M / (m1 + m2)) sum m_i f(u_i), "
        "u_i the arrow from body i to the third, f(x) = x / |x|^3; the internal pull of the pair "
        "drops out. f has a derivative of norm 2 / |x|^3, and u_i differs from D by the offset of "
        "body i from the centre, with sum of m_i |offset_i| = 2 m1 m2 r / (m1 + m2) "
        "<= (m1 + m2) r / 2. "
        "The mean value theorem on the segment from D to u_i, which is at least R - r from 0, "
        "gives |f(u_i) - f(D)| <= 2 |offset_i| / (R - r)^3, and then the bound on T"
    )


@theorem
def the_spin_stays_bounded_on_a_whole_swing():
    """`the_spin_of_the_leaver_grows_slowly` gives H for a horizon. Without one it is open.

    On a leg with R' >= w > 0 the time spent at distance R is at most dR / w, so the sum of
    8 G M A / R^2 dt is at most 8 G M A / (w R0): bounded. On a leg where R' goes to 0, which is the
    borderline, the time is not bounded by that.
    """
    return sorry(
        "h stays below a number H that depends on the start, along a whole outward leg "
        "with R' > 0, not only for a horizon. Known: for R' >= w > 0 it follows from "
        "h' <= 8 G M A / R^2. "
        "Open for a leg on which R' goes to 0, such as e at the end = 0"
    )


@theorem
def which_starts_have_e_at_the_end_exactly_zero():
    """These are the starts that a run never decides. Whether any exist, and how to tell, is open.

    A start with a limit of 0 and R growing without end leaves with no speed to spare. That is all
    that question 8 leaves of the leavers, as `a_run_decides_every_start_but_the_borderline` decides
    the rest at a finite R.
    """
    return sorry(
        "open: for an exact start of three bodies, decide whether the limit of e along the motion "
        "is exactly 0, as a calculation on the start. No method is known. For two bodies the "
        "parabola, with E = 0, is such a start, and it is decided by the energy alone"
    )


@theorem
def a_start_with_infinitely_many_tops_that_go_to_infinity():
    """Each such top is shown to be below the band, and e there goes to 0 from below. Do any exist?

    Both are lemmas above. That a swing goes out farther than the one before, for ever, is what is
    open. It is not ruled out by the energy: E < 0 only says that the three do not all leave.
    """
    return sorry(
        "open: whether some exact start has tops R_1 < R_2 < ... of R, the distance of the leaver "
        "from the centre of the other two, with R_k going to infinity, E < 0, and no collision. "
        "If it exists, the tops come back below c / G M between them, as shown above"
    )


# --- The branches, put together by hand. ---


@theorem
def above_the_band_it_leaves():
    """8a. e above 4 G M A / R^2, with r < A <= R / 2 and R' > 0: question 6 is yes.

    The pull of `far_out_the_pull_is_gravity_with_a_small_error` has c = 8 G M A. Its fact is
    R'' >= -G M / (R - A)^2 from `for_ever_after.the_pull_on_the_leaver_is_bounded`. Then
    `going_out_e_cannot_fall_far` keeps R' above w = sqrt(2 q), q = e0 - c / (2 R0^2), and
    `above_the_band_the_old_test_passes` says that `least_speed` would then also see it, with
    the same A. For r < A to last, `thrown_out_lasts` in `for_ever_after` is used, as
    `leaves_by_energy` tests. It is the answer yes of question 6, and it needs only a start.
    """
    return (
        far_out_the_pull_is_gravity_with_a_small_error()
        and going_out_e_cannot_fall_far()
        and above_the_band_the_old_test_passes()
    )


@theorem
def below_the_band_it_does_not_pass_D():
    """8b. e below -(H^2 + 8 G M A) / (2 R^2), r < A <= R / 2, R' > 0: it does not pass D.

    `going_out_e_cannot_rise_far` with c = H^2 + 8 G M A, which
    `far_out_the_tide_adds_a_small_error` gets from the tide. H^2 is for the `horizon` of
    `the_spin_of_the_leaver_grows_slowly`. The pair
    stays within A by `below_the_band_the_pair_stays_within_reach`. R < G M / (-q) is what
    the first says for q = e0 + c / (2 R0^2) < 0 while R' > 0: the swing stays below D and the
    horizon is as long as asked. `stays_below` tests this. It does not say that R' reaches 0.
    """
    return (
        the_tide_on_the_leaver_is_small()
        and far_out_the_tide_adds_a_small_error()
        and going_out_e_cannot_rise_far()
        and below_the_band_the_pair_stays_within_reach()
        and the_spin_of_the_leaver_grows_slowly()
        and the_spin_stays_bounded_on_a_whole_swing()
    )


@theorem
def the_band_gives_nested_tests():
    """8c. The band is an interval that shrinks, and the tests agree from one R to the next."""
    return (
        the_band_is_an_interval_that_shrinks()
        and a_later_test_agrees_with_an_earlier_one()
        and a_run_decides_every_start_but_the_borderline()
        and which_starts_have_e_at_the_end_exactly_zero()
    )


@theorem
def a_swing_that_goes_farther_and_farther_comes_to_zero_from_below():
    """8e. Tops far out are below the band, e half way is near -G M / R_top, and goes to 0.

    A standstill beyond c / G M is a top, so a swing out farther comes in below that first. With
    tops R_top going to infinity, e at each is -G M / R_top < 0, and at half of R_top it is within
    3 c / (2 R_top^2) of that. So e comes to 0 from below along the tops. That there are
    such tops is open.
    """
    return (
        at_a_top_e_is_minus_GM_over_R()
        and beyond_c_over_GM_every_standstill_is_a_top()
        and a_top_far_out_is_below_the_band()
        and a_start_in_the_band_goes_out_at_least_this_far_or_for_ever()
        and half_way_up_a_swing_e_is_near_minus_GM_over_the_top()
        and coming_in_e_cannot_fall_far()
        and coming_in_e_cannot_rise_far()
        and a_start_with_infinitely_many_tops_that_go_to_infinity()
    )


@theorem
def question_8_is_split_into_these():
    """Leaves, does not pass D, nested, and swings: with what is open in each, by `--sorries`."""
    return (
        above_the_band_it_leaves()
        and below_the_band_it_does_not_pass_D()
        and the_band_gives_nested_tests()
        and a_swing_that_goes_farther_and_farther_comes_to_zero_from_below()
        and the_margins_shrink_as_the_square_of_the_distance()
        and the_tests_sort_these_exact_starts()
        and the_radial_energy_alone_is_not_enough()
    )
