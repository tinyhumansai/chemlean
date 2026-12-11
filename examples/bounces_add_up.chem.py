"""A ball that bounces for ever travels a finite way: a claim about every bounce, not some.

Dropped from `top`, the ball rises after each bounce to a share `r` of the height before, with `r`
between 0 and 1. For a ball whose floor gives back a share `e` of its speed, `r` is `e^2`. It
bounces without end, and yet the way it goes, down and up, is never more than
`top (1 + r) / (1 - r)`. This is the sum of a geometric series, shown here by induction for every
number of bounces, and checked by the second checker. Nothing is assumed at any step.

The proof is in two inductions. The first shows that the next rise is never below the floor. The
second keeps an equality, a budget of what is left to travel, and rests on the first.
"""

from chemlean import *

_top = unknown("top", "m", above=0)
_r = unknown("r")  # The share of its height that the ball rises to after a bounce.
_rise = unknown("h", "m")  # How high the ball rises after the next bounce.
_way = unknown("way", "m")  # How far it went so far, down and up.

_bounce = [(_rise, _r * _rise), (_way, _way + 2 * _rise)]
_dropped = [(_rise, _r * _top), (_way, _top)]


@theorem
def the_next_rise_is_never_below_the_floor():
    """After any number of bounces the next rise is at least 0, as a share of a height is."""
    with given(_r >= 0, _r < 1):
        return repeats(_bounce, start=_dropped, keeps=[_rise >= 0])


@theorem
def the_way_never_goes_past_the_sum_of_the_series():
    """After any number of bounces the way so far is at most `top (1 + r) / (1 - r)`.

    What is left to go, `2 h / (1 - r)`, and the way so far add up to that sum at every bounce:
    `(1 - r) way + 2 h` is `top (1 + r)` at the drop, and a bounce adds `2 h (1 - r)` to the first
    part and takes it from the second. As the next rise is never below the floor, by the theorem
    before, the way so far is at most the sum. The claim is written times `1 - r`, which is above 0.
    """
    with given(_r >= 0, _r < 1):
        return repeats(
            _bounce,
            start=_dropped,
            keeps=[
                (1 - _r) * _way + 2 * _rise == _top * (1 + _r),
                (1 - _r) * _way <= _top * (1 + _r),
            ],
            using=[the_next_rise_is_never_below_the_floor],
        )


# Prints:
#
#     Dropped from 16 m, rising to 1/4 of each height:
#     after 1 bounce it went 24 m
#     after 2 bounces it went 26 m
#     after 3 bounces it went 53/2 m
#     after 4 bounces it went 213/8 m
#     never more than 80/3 m
@main
def add_up_the_bounces():
    top, share = exact("16"), exact("1/4")
    print(f"Dropped from {top} m, rising to {share} of each height:")
    rise, way = share * top, top
    for bounce in range(1, 5):
        way, rise = way + 2 * rise, share * rise
        print(f"after {bounce} bounce{'s' if bounce > 1 else ''} it went {way} m")
    print(f"never more than {top * (1 + share) / (1 - share)} m")
