"""`loner` names the body that leaves, from a time that is named, and bounds tight enough do it.

A part of `general_theorem.chem.py`, for `each_kind_of_leaving_is_found`.

```text
TREE
loner names the leaver, from a named time                       (this file)
|- kind 2, two that stay within A:  `loner_names_the_leaver_of_a_bound_pair`   shown
|- kind 3, two that part slower than time: `loner_names_the_leaver_of_a_loose_pair`   shown
|- the bounds of the code may be wider than the truth by eps:   `a_test_that_holds_with_room_...`  shown
|- that each test then asks only strict inequalities with room: in `for_ever_parting`
|    (`three_that_part_are_found_some_day`, `a_leaver_of_a_loose_pair_is_found_some_day`) shown;
|    for kind 2 in `for_ever_escapes.every_clean_escape_is_found`  (a sorry of its own, not here)
`- that `loner` of the code is this formula: in words, joined by reading (below)
```

**What `loner` asks.** For the three arrows between the bodies it takes the squares of the lengths
`s0`, `s1`, `s2`, where `s_k` is the arrow of the two that the body k does not belong to. The leaver
is the body with the least square. It answers with it if four times that square is below each of
the other two, and with `None` if not. A square of a bound is asked about its worst ends. So the
claim "it names the right body" is: `4 (r + eps)^2 < (d - eps)^2` for the distance r of the pair and
each distance d from the leaver to one of them, if each length is known to within eps (here the
error of a length is taken to be at most eps, which is the error of the arrow that the code has).

**Joined by reading.** That the code takes squares of arrows, and not of lengths that are bounded
first, and that the error of a length is below the eps of these theorems. `three_body_ellipsoid.
_Run.loner` is where it is. Nothing else in this file is about code.

**What the facts are.** `R >= w t` (a leaver that keeps a speed w from the centre of the pair, at
t >= 0, from R at the start that is at least 0: `fact_someone_leaves`), `r <= A` (kind 2: the pair
stays within A, which is what kind 2 is) and the triangle inequality `d >= R - r`, as the centre
of the pair is on the line between the two, each at most r from it. For kind 3: `r <= v t / 6` from
some time on, which is "the pair grows slower than time" with the margin v / 6, and `R >= v t` as
its leaver tends to v; the facts on the right are given here and come from
`each_place_is_a_speed_times_time`, with the `sorry` of `fact_someone_leaves`.
"""

from chemlean import *


@theorem
def loner_names_the_leaver_of_a_bound_pair():
    """Kind 2: from t = 3 (A + eps) / w on, 4 (r + eps)^2 is below (d - eps)^2 for both distances.

    Given r <= A, R >= w t and d >= R - r for each of the two distances d, and w t > 3 (A + eps).
    Then d - eps > 2 (A + eps) >= 2 (r + eps) >= 0, and the squares follow. So the least square
    is that of the pair and four times it is below the other two: `loner` says the leaver.
    """
    pair, far, off = (unknown(x, "m", above=0) for x in ("r", "R", "d"))
    size, error = unknown("A", "m", above=0), unknown("eps", "m", above=0)
    speed, time = unknown("w", "m/s", above=0), unknown("t", "s", above=0)
    with given(
        pair <= size, far >= speed * time, off >= far - pair, speed * time > 3 * (size + error)
    ):
        clear = show(off - error > 2 * (pair + error))
        return (
            show(
                (off - error) ** 2 > 4 * (pair + error) ** 2,
                using=[(off - error - 2 * (pair + error)) * (off - error + 2 * (pair + error)) > 0],
            )
            and clear
        )


@theorem
def loner_names_the_leaver_of_a_loose_pair():
    """Kind 3: from t = 6 eps / v on, 4 (r + eps)^2 is below (d - eps)^2 for both distances.

    Given r <= v t / 6, R >= v t, and d >= R - r. Then d >= 5 v t / 6, and
    d - eps - 2 (r + eps) >= v t / 2 - 3 eps, which is above 0 for v t > 6 eps.
    """
    pair, far, off = (unknown(x, "m", above=0) for x in ("r", "R", "d"))
    error, speed = unknown("eps", "m", above=0), unknown("v", "m/s", above=0)
    time = unknown("t", "s", above=0)
    with given(pair <= speed * time / 6, far >= speed * time, off >= far - pair):
        with given(speed * time > 6 * error):
            clear = show(off - error > 2 * (pair + error))
            return (
                show(
                    (off - error) ** 2 > 4 * (pair + error) ** 2,
                    using=[
                        (off - error - 2 * (pair + error)) * (off - error + 2 * (pair + error)) > 0
                    ],
                )
                and clear
            )


@theorem
def a_test_that_holds_with_room_is_said_by_bounds_that_are_tight_enough():
    """If a quantity is at least `room` above 0, a bound of it that is off by less than `room` says so.

    `value` is the true number, `bound` the least end that the code has, and `eps` how far off it
    may be below. Then `bound > 0`. This is how "tight enough" is said for every test of the
    kinds: its true margin is at least `room` from the named time on, and the bounds of the run
    have to be within `room` of the truth. `enough_bits_keep_every_error_below_any_margin` of
    `settled_by_proof` gives bounds that are as tight as asked for.
    """
    value, bound = unknown("value", "m/s"), unknown("bound", "m/s")
    room, error = unknown("room", "m/s", above=0), unknown("eps", "m/s", above=0)
    with given(value >= room, bound >= value - error, error < room):
        return show(bound > 0)
