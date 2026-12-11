"""Every start, as a tree of questions with the answer yes or no.

A part of `for_ever.chem.py`. A start has an energy E, seen from the common centre, and a spin. As
each question has two answers, the tree leaves no start out. That needs no proof.

```text
1. Is E above 0?                              yes: they part, or collide         settled
   no
2. Is E exactly 0?                            yes: no size holds them, or        settled here
   no: E is below 0                                they collide
3. Do all places and speeds lie on one line?  yes: two collide                   settled here
   no
4. Do two equal ones mirror each other, with  yes: they stay together            settled
   spin, and too little energy to part?
   no
5. Do two of them ever collide?               yes: the motion ends there         OPEN to find out
   no
6. Does one ever leave with speed to spare?   yes: thrown out                    settled
   no
7. Is there a size that they never get past?  yes: they stay together            OPEN, but for a few
   no
8. Does one get farther than any size, and    yes: it leaves with no speed       OPEN
   stay away for good?                             to spare
   no: one swings out farther and farther, and comes back each time              OPEN
```

**Three kinds of questions.** What matters is which answers a calculation can give.

- *Both.* Questions 1 to 4 are about the start alone. For an exact one they are always answered.
- *Only yes.* If the answer to question 6 is yes, following the motion shows it some day. If it is
  no, nothing ever shows up, and the run goes on for ever. "Undecided" is the same as "no yes so
  far".
- *Neither, as it stands.* Question 7 asks for a size S. "Do they get past S?" is again an only-yes
  question, for each S. So neither a yes nor a no to question 7 shows up by following the motion.
  Question 8 is like that too. A collision is a single point, and bounds only show that two bodies
  come near it.

So to ask more yes-or-no questions helps where one of them *proves a no*: "never thrown out". That
takes something that holds for ever, such as question 4. More questions of that sort can be put
between 4 and 5, and each takes a part out of what is open. Boxes of starts alone do not do it: near
a start with a yes to question 8 there are starts with a yes to question 6, however small the box.
"""

from chemlean import *

_after = use("for_ever_after")
_raw = use("interacting_bodies")


# --- Question 2: an energy of exactly 0. ---


@theorem
def a_size_bounds_the_pull_from_below():
    """I = sum of m |x|^2, seen from the centre, is at least m1 m2 r^2 / (m1 + m2) for each pair.

    So if I stays at most B^2, the stored energy G m1 m2 / r is at least some `least` above 0:
    G m1 m2 sqrt(m1 m2 / (m1 + m2)) / B. Here both sides are squared, and u is r.
    """
    g, m1, m2 = (unknown(name, above=0) for name in ("G", "m1", "m2"))
    apart, bound, size = unknown("r", above=0), unknown("B", above=0), unknown("I")
    with given(size * (m1 + m2) >= m1 * m2 * apart**2, size <= bound**2):
        stored = (g * m1 * m2 / apart) ** 2
        least = (g * m1 * m2) ** 2 * m1 * m2 / ((m1 + m2) * bound**2)
        near = m1 * m2 * apart**2 <= (m1 + m2) * bound**2
        return show(stored >= least, using=[near])


@theorem
def a_size_that_bends_up_passes_its_bound():
    """Suppose that I stays at most B^2 for ever. With E = 0, I'' = 2 T = 2 U >= 2 `least`.

    Then I >= I0 + I0' t + `least` t^2 at every time t, as long as that bound on I holds.
    """
    clock, size, rate, bend = unknown("t"), unknown("I"), unknown("I'"), unknown("I''")
    first, pace, least = unknown("I0"), unknown("I0'"), unknown("least", above=0)
    return lasts(
        [(clock, 1), (size, rate), (rate, bend)],
        always=[clock > -1],
        never_falls=[
            clock >= 0,
            rate - 2 * least * clock >= pace,
            size - pace * clock - least * clock**2 >= first,
        ],
        throughout=[bend >= 2 * least],
    )


@theorem
def that_takes_it_past_any_bound():
    """At the time t below, I0 + I0' t + `least` t^2 is above B^2. So I does not stay below it."""
    clock, first, pace = unknown("t"), unknown("I0"), unknown("I0'")
    least, bound = unknown("least", above=0), unknown("B", above=0)
    speed = unknown("|I0'|")
    late = [clock > 1, least * clock > speed + bound**2]
    with given(first >= 0, pace >= -speed, speed >= 0, *late):
        return show(
            first + pace * clock + least * clock**2 > bound**2,
            using=[
                pace * clock >= -speed * clock,
                clock * (least * clock - speed - bound**2) > 0,
                bound**2 * clock > bound**2,
            ],
        )


@theorem
def with_no_energy_they_do_not_stay_together():
    """With E = 0 there is no size that the three stay within, unless they collide.

    The three theorems above join so: suppose that they stay within a size, so that I <= B^2 for
    ever. Then `least` is a number above 0, and I passes B^2 after all. So they do not.
    `the_size_bends_up` is I'' = 2 T + 2 E, and E = T - U = 0 makes that 2 U.

    For an exact start, whether E is 0 is a question about whole numbers and three square roots. It
    can always be decided. The programs do not ask it yet: they call such a start undecided.
    """
    return (
        _after.the_size_bends_up()
        and a_size_bounds_the_pull_from_below()
        and a_size_that_bends_up_passes_its_bound()
        and that_takes_it_past_any_bound()
    )


# --- Question 1. ---


@theorem
def with_energy_to_spare_they_part():
    """Question 1, with yes for an answer."""
    return _after.flies_apart_is_right()


# --- Question 3: all on one line, with E < 0. ---
# Their order stays until a collision.

_g = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))
_x1, _left, _right = unknown("x1", "m"), unknown("r", "m", above=0), unknown("s", "m", above=0)


@theorem
def the_outer_two_are_pulled_together():
    """The distance D = r + s of the outer two changes by D'' = -(what is below), so it bends in.

    r is the gap between the first and the second, and s between the second and the third.
    """
    still = [quantity("0 m/s")]
    places = [_x1, _x1 + _left, _x1 + _left + _right]
    masses = [_m1, _m2, _m3]
    one, two, three = (_raw.body(m, [x], still) for m, x in zip(masses, places, strict=True))
    pull, outer = _raw.gravity(_g), _left + _right
    first = (pull(one, two)[0] + pull(one, three)[0]) / _m1
    last = (pull(three, one)[0] + pull(three, two)[0]) / _m3
    gaps = [
        sqrt(_left**2) >= _left,
        sqrt(_left**2) <= _left,
        sqrt(_right**2) >= _right,
        sqrt(_right**2) <= _right,
        sqrt(outer**2) >= outer,
        sqrt(outer**2) <= outer,
    ]
    bend = _g * (_m1 + _m3) / outer**2 + _g * _m2 / _left**2 + _g * _m2 / _right**2
    return show(last - first == -bend, using=gaps)


@theorem
def with_energy_below_zero_some_gap_is_small():
    """1/r + 1/s is at least q = -E / (G (m1 m2 + m1 m3 + m2 m3)), so 1/r^2 + 1/s^2 >= q^2 / 2.

    The energy of motion is not below 0, so G m1 m2 / r + G m2 m3 / s + G m1 m3 / (r + s) >= -E.
    """
    spare, pairs = unknown("-E", "kg m^2 s^-2", above=0), _m1 * _m2 + _m1 * _m3 + _m2 * _m3
    stored = _m1 * _m2 / _left + _m2 * _m3 / _right + _m1 * _m3 / (_left + _right)
    near, close = 1 / _left, 1 / _right
    least = spare / (_g * pairs)
    with given(_g * stored >= spare):
        steps = [
            1 / (_left + _right) <= near,
            _g * stored <= _g * pairs * (near + close),
            _g * pairs * (near + close) >= spare,
        ]
        return show(near + close >= least, using=steps)


@theorem
def two_squares_are_at_least_half_the_square_of_their_sum():
    a, b, least = unknown("1/r"), unknown("1/s"), unknown("q", above=0)
    with given(a + b >= least):
        return show(a**2 + b**2 >= least**2 / 2, using=[a - b, (a + b) ** 2 >= least**2])


@theorem
def what_bends_in_for_ever_reaches_zero():
    """If D'' <= -k for ever, with k > 0, then D <= D0 + D0' t - k t^2 / 2, which goes below 0."""
    clock, outer, rate, bend = unknown("t"), unknown("D"), unknown("D'"), unknown("D''")
    first, pace, least = unknown("D0"), unknown("D0'"), unknown("k", above=0)
    return lasts(
        [(clock, 1), (outer, rate), (rate, bend)],
        always=[clock > -1],
        never_falls=[
            clock >= 0,
            pace - least * clock - rate >= 0,
            first + pace * clock - least * clock**2 / 2 - outer >= 0,
        ],
        throughout=[bend <= -least],
    )


@theorem
def that_bound_goes_below_zero():
    """At any time t above 1 with k t / 2 > D0 + |D0'|."""
    clock, first, pace = unknown("t"), unknown("D0", above=0), unknown("D0'")
    least, speed = unknown("k", above=0), unknown("|D0'|")
    with given(pace <= speed, speed >= 0, clock > 1, least * clock / 2 > first + speed):
        return show(
            first + pace * clock - least * clock**2 / 2 < 0,
            using=[
                pace * clock <= speed * clock,
                first * clock > first,
                clock * (least * clock / 2 - first - speed) > 0,
            ],
        )


@theorem
def on_a_line_with_energy_below_zero_they_collide():
    """Question 3, yes. If nothing ever collided, D would stay above 0 and bend in by at least a fixed k.

    k = G m2 q^2 / 2, from the first three theorems. The other two say that D then goes below 0. So
    two of the three meet after a finite time, whatever else they do. Places and speeds that all
    point along one line do so for ever, as the pulls do too; this, and how the theorems join, is by
    hand. So is that the motion goes on until a collision.
    """
    return (
        the_outer_two_are_pulled_together()
        and with_energy_below_zero_some_gap_is_small()
        and two_squares_are_at_least_half_the_square_of_their_sum()
        and what_bends_in_for_ever_reaches_zero()
        and that_bound_goes_below_zero()
    )
