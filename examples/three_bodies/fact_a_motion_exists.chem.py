"""Three bodies that start apart have a motion for a short time. No path and no integral is needed.

A part of `general_theorem.chem.py`. It stands for `a_uniform_limit_of_paths_is_a_path`, which was
the one `sorry` of `fact_one_step_exists.chem.py`. It has no `sorry`, and it uses no other file, so
that `fact_one_step_exists` can use it.

**The statement.** Three bodies start with each distance at least d, and each relative speed at most
V. While each distance is at least d / 2, a relative velocity changes by at most A each moment, and
that change itself differs by at most L for each unit of place. Let h be as in
`fact_one_step_exists.the_span_h_is_short_enough`: h (1 + L) <= 1/2 and h W <= d / 2, with
W = V + h A. Then there is a motion for the time h that obeys the law of gravity, with each distance
at least d / 2.

**The idea.** A motion obeys u' = F(u) at t if, for each margin e, there is a time step below which
|u(t + b) - u(t) - b F(u(t))| <= e |b|. That follows from the plain inequality

    |u(t + b) - u(t) - b F(u(t))| <= C b^2,    for all t and t + b of the span,

with one C for all of them. It speaks of two times, and so of finitely many numbers. Polygons obey
it but for an error that goes to 0, and it passes to the limit at each two times by themselves. So
nothing has to be known of the limit as a path. That it has a rate, and so no jump, comes out.

**The words.** A *polygon* with the step k starts at the start. From there it goes straight for a
time k, at the rate F of the place where it is, then straight for a time k at the rate F of the new
place, and so on (Euler, 1768). The places where it turns are its *nodes*. It takes sums and
products and nothing else, so it is there. The polygon n has the step k = h / 2^n. A *state* is the
relative place X and velocity Y of each pair, and F gives (Y, the change of Y by gravity).

**The tree.** S: shown here. W: in words.

- `three_bodies_have_a_motion_for_a_span`
  - 1. A polygon stays where each distance is at least d / 2: S, `a_polygon_stays_near_its_start`.
  - 2. Two polygons with steps of at most k are at most 4 (A + L W) h k apart at each time: S,
    `two_polygons_stay_close`.
  - 3. A polygon obeys the inequality but for an error of J k |b|: S, `a_polygon_nearly_obeys`.
  - 4. So at one time t, each number of the state, such as an x, is a row x(0), x(1), ... with
    |x(n + 1) - x(n)| <= p(n), and p(n) halves: S, `the_gaps_of_the_row_halve`.
  - 5. Such a row has a limit w, and |x(n) - w| <= 2 p(n) for each n: S, by `settles`:
    `a_row_goes_on_a_path`, `the_low_side_never_falls`, `the_row_settles`,
    `there_is_a_number_for_the_row`, `the_limit_is_above_each_low_side`.
  - 6. What holds up to c / 2^n for each n holds: S, `what_is_below_each_margin_is_not_above_zero`.
  - 7. The limits of all times obey the inequality, with no error left, keep apart, and start
    right: S, `the_limit_obeys_the_inequality`, `the_limit_stays_apart`, `the_limit_starts_right`.
  - 8. So the limit has the rate F: S for the margin,
    `the_inequality_gives_the_rate`, and W that this is what a rate is.

**How `settles` takes a row.** It is for something that moves and not for a row of numbers. So the
row is put on a path: from x(n) to x(n + 1) in the moment from n to n + 1, with a rate that is 0 at
both ends, so that the pieces fit with no jump in the rate either. `a_row_goes_on_a_path` shows what
`settles` is then told about the rates. This path goes on for ever, as the row does. Its time is the
count n and has nothing to do with the time of the bodies. So no new rule was needed.

**Why this does not go in a circle.** Nothing here speaks of a motion of three bodies that is there
already. `lasts` and `settles` are used for the path through a row, which is written down, and
`repeats` for polygons, which are sums.

**Joined by reading.** The prover takes what is in `each` as assumed, and it has no "for each n" and
no functions. So these are left to the reader:

1. *The function.* For each time t of the span and each number of the state, `settles` gives one
   number w. Call it u(t). So u is a function given point by point. By 7 and 8 it has, at each time
   of the span, the rate F(u(t)), from one side only at the two ends. So it changes without a jump,
   and the change of its places is its velocities. **That is what `lasts`, `happens`, and the others
   mean by a motion with these rates,** with no more to ask of it: they take unknowns that have, at
   each moment, the rate that is named. No program here checks this sentence.
2. The `each` lines of 1, 2, and 3 above. Each docstring says which theorem shows them. The bounds A
   and L come from `fact_one_step_exists`, for distances of at least d / 2.
3. All numbers are in one fixed set of units, without the units, as in `fact_one_step_exists`. That
   a span can be cut in pieces so that no polygon turns within one: finitely many cuts do it.
4. *One n that is large enough.* `what_is_below_each_margin_is_not_above_zero` takes one n with
   2^n |G| >= 2 c. There is one unless G = 0, as 2^n >= n + 1 passes every number. G has only limits
   in it and c only fixed numbers, so neither depends on n.
5. *A moment at which both hold.* In `the_limit_is_above_each_low_side`, one side holds from n on
   and the other from some moment on. So at some moment both hold, as the path goes on for ever.
6. Each theorem about "a number x of the state" holds for each number of it, with its own limit.
7. Two spans that meet at a time T, with the same state there: up to T the rate from the left is
   F(u(T)), and from T on the rate from the right is too. So both are one motion. The inequality is
   not needed across T.

    uv run chemlean --evidence examples/three_bodies/fact_a_motion_exists.chem.py
"""

from chemlean import *

_SIZE = unknown("d", above=0)  # At the start, each distance is at least this.
_FAST = unknown("V", above=0)  # At the start, each relative speed is at most this.
_ACC = unknown("A", above=0)  # The most that gravity changes a relative velocity, each moment.
_LIP = unknown("L", above=0)  # The most that this change differs, for each unit of place.
_SPAN = unknown("h", above=0)  # The span of time.
_STEP = unknown("k", above=0)  # The step of a polygon.
_REACH = _FAST + _SPAN * _ACC  # W: the most that a relative speed is, in the span.
_HALF = exact("1/2")


def _arrow(name):
    return [unknown(name + way) for way in "xyz"]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


def _size(arrow):
    return sqrt(sum(a**2 for a in arrow))


def _plus(one, other):
    return [a + b for a, b in zip(one, other, strict=True)]


def _within(value, bound):
    """That the size of a number is at most a bound, as two claims."""
    return [value <= bound, -value <= bound]


_P, _Q, _R = _arrow("a"), _arrow("b"), _arrow("c")


@theorem
def the_triangle_inequality():
    """|a + b| <= |a| + |b|, for arrows of three parts, from (a.b)^2 <= |a|^2 |b|^2."""
    both = _plus(_P, _Q)
    return show(
        _size(both) <= _size(_P) + _size(_Q),
        using=[
            _dot(_P, _P) * _dot(_Q, _Q) >= _dot(_P, _Q) ** 2,
            _dot(_P, _Q) <= _size(_P) * _size(_Q),
            _dot(both, both) <= (_size(_P) + _size(_Q)) ** 2,
        ],
    )


def _triangle(one, other):
    return the_triangle_inequality.where([*zip(_P, one, strict=True), *zip(_Q, other, strict=True)])


# --- 1. A polygon stays near its start. ---

_passed, _piece = unknown("t passed"), unknown("q")
_moved, _turned = unknown("rho"), unknown("sigma")
_moved2, _turned2 = unknown("rho'"), unknown("sigma'")
_most, _more = unknown("m"), unknown("M")


@theorem
def a_piece_moves_an_arrow_at_most_q_times_the_rate():
    """If |a| <= m and |b| <= M, then |a + q b| <= m + q M, for a piece of time q >= 0.

    With a for how far something is off, and b for the rate at which that changes in a straight
    piece, this is each line of `each` below, for one pair of bodies.
    """
    added = [_piece * b for b in _Q]
    with given(_piece >= 0, _size(_P) <= _most, _size(_Q) <= _more):
        return show(
            _size(_plus(_P, added)) <= _most + _piece * _more,
            using=[
                _triangle(_P, added),
                _dot(added, added) == (_piece * _size(_Q)) ** 2,
                _size(added) <= _piece * _size(_Q),
                _piece * _size(_Q) <= _piece * _more,
            ],
        )


@theorem
def what_is_off_by_a_little_is_still_apart_and_slow():
    """If |a + b| >= d and |b| <= rho <= d / 2, then |a| >= d / 2. And |a + b| <= |a| + |b|.

    First, a is the X of a pair now, and a + b is that at the start. Second, a is the Y of a pair at
    the start and b how much it has changed. So a relative speed is at most V + sigma.
    """
    both = _plus(_P, _Q)
    with given(_size(both) >= _SIZE, _size(_Q) <= _moved, _moved <= _SIZE / 2):
        apart = show(_size(_P) >= _SIZE / 2, using=[_triangle(_P, _Q)])
    with given(_size(_P) <= _FAST, _size(_Q) <= _turned):
        return apart and show(_size(both) <= _FAST + _turned, using=[_triangle(_P, _Q)])


@theorem
def a_polygon_stays_near_its_start():
    """After a time t <= h, a place is off by at most W t <= d / 2, and a velocity by at most A t.

    rho is the most that the X of a pair is off from the start, and sigma the most for a Y. One
    step of `repeats` is one straight piece of the polygon, of a time q, from a node. The last piece
    may end before the next node. So this is about each time of the span.

    `each`: the rate of X in the piece is the Y of the node, of size at most V + sigma. The rate of
    Y is what gravity gives at the node, of size at most A, as each distance is at least
    d - rho >= d / 2 there, by `keeps`. Both are `what_is_off_by_a_little_is_still_apart_and_slow`.
    `a_piece_moves_an_arrow_at_most_q_times_the_rate` does the rest. The time that has passed is at
    most h after the piece too.

    So each distance is at least d / 2 all along, and each relative speed at most V + h A = W.
    """
    with given(_SPAN * _REACH <= _SIZE / 2):
        return repeats(
            [(_moved, _moved2), (_turned, _turned2), (_passed, _passed + _piece)],
            start=[(_moved, 0), (_turned, 0), (_passed, 0)],
            keeps=[
                *[_passed >= 0, _passed <= _SPAN, _turned <= _ACC * _passed],
                *[_turned <= _SPAN * _ACC, _moved <= _REACH * _passed, _moved <= _SIZE / 2],
            ],
            new=[_moved2, _turned2, _piece],
            each=[
                *[_piece >= 0, _passed + _piece <= _SPAN],
                *[_moved2 <= _moved + _piece * (_FAST + _turned)],
                _turned2 <= _turned + _piece * _ACC,
            ],
            using=[
                _piece * _turned <= _piece * (_SPAN * _ACC),
                _ACC * (_passed + _piece) <= _ACC * _SPAN,
                _REACH * (_passed + _piece) <= _REACH * _SPAN,
            ],
        )


@theorem
def a_polygon_goes_at_most_its_greatest_rate():
    """Between two times of the span, a place moves at most W, and a velocity at most A, a unit.

    M is W for an X and A for a Y: those are the most that the rates are, by the theorem above. How
    far it has gone is counted from any time, such as the last node, and not only from the start.
    `each` is `a_piece_moves_an_arrow_at_most_q_times_the_rate`.
    """
    return repeats(
        [(_most, _moved2), (_passed, _passed + _piece)],
        start=[(_most, 0), (_passed, 0)],
        keeps=[_most <= _more * _passed],
        new=[_moved2, _piece],
        each=[_piece >= 0, _moved2 <= _most + _piece * _more],
    )


# --- 2. Two polygons stay close. ---

_x = unknown("x")
_gap, _turn, _apart, _apart2 = (unknown(n) for n in ("r", "s", "g", "g'"))


@theorem
def a_square_is_not_below_zero():
    """x^2 >= 0, to be used for an x that is a sum of three."""
    return show(_x**2 >= 0)


@theorem
def three_arrows_in_a_row():
    """If |a|, |b|, |c| are at most m, M, and m, then |a + b + c| <= M + 2 m.

    From a node of one polygon to where it is now, then to where the other is now, and then back to
    the node of that one. So the two nodes are at most M + 2 m apart.
    """
    whole = _plus(_plus(_P, _Q), _R)
    with given(_size(_P) <= _most, _size(_Q) <= _more, _size(_R) <= _most):
        return show(
            _size(whole) <= _more + 2 * _most,
            using=[
                *[a_square_is_not_below_zero.where([(_x, part)]) for part in whole],
                _dot(whole, whole) >= 0,
                _triangle(_P, _Q),
                _triangle(_plus(_P, _Q), _R),
            ],
        )


@theorem
def two_polygons_stay_close():
    """Two polygons from one start, with steps of at most k, are at most 4 (A + L W) h k apart.

    r is the most that their X differ, for a pair, and s the most that their Y do. g = r + s. Cut
    the time at each node of both, and at the time that is asked about. Within a piece, each goes
    straight, at the rate of its last node. That node is at most k W away in place and k A in
    velocity, by `a_polygon_goes_at_most_its_greatest_rate`, as a polygon leaves it for at most k.

    `each`: by `three_arrows_in_a_row`, the two nodes differ by at most s + 2 k A in velocity, and
    by at most r + 2 k W in place, so that gravity there differs by at most L (r + 2 k W). Both have
    all distances at least d / 2, by 1, so that this L holds. So a piece of a time q adds at most
    q (s + 2 k A) to r, and at most q L (r + 2 k W) to s. `a_piece_adds_at_most_this_to_the_gap`
    adds them up to the line of `each` below.
    """
    speed = _ACC + _LIP * _REACH
    with given(_SPAN * (1 + _LIP) <= _HALF):
        return repeats(
            [(_apart, _apart2), (_passed, _passed + _piece)],
            start=[(_apart, 0), (_passed, 0)],
            keeps=[
                *[_passed >= 0, _passed <= _SPAN, _apart <= 4 * speed * _STEP * _passed],
                _apart <= 4 * speed * _STEP * _SPAN,
            ],
            new=[_apart2, _piece],
            each=[
                *[_piece >= 0, _passed + _piece <= _SPAN],
                _apart2 <= _apart + _piece * ((1 + _LIP) * _apart + 2 * _STEP * speed),
            ],
            using=[
                (1 + _LIP) * _apart <= (1 + _LIP) * (4 * speed * _STEP * _SPAN),
                4 * speed * _STEP * (_SPAN * (1 + _LIP)) <= 4 * speed * _STEP * _HALF,
                (1 + _LIP) * _apart <= 2 * speed * _STEP,
                _piece * ((1 + _LIP) * _apart) <= _piece * (2 * speed * _STEP),
                speed * _STEP * (_passed + _piece) <= speed * _STEP * _SPAN,
            ],
        )


@theorem
def a_piece_adds_at_most_this_to_the_gap():
    """q (s + 2 k A) + q L (r + 2 k W) <= q ((1 + L) (r + s) + 2 k (A + L W)), for r, s >= 0."""
    with given(_gap >= 0, _turn >= 0, _piece >= 0):
        return show(
            _piece * (_turn + 2 * _STEP * _ACC) + _piece * _LIP * (_gap + 2 * _STEP * _REACH)
            <= _piece * ((1 + _LIP) * (_gap + _turn) + 2 * _STEP * (_ACC + _LIP * _REACH)),
            using=[_piece * _gap >= 0, _piece * _LIP * _turn >= 0],
        )


# --- 3. A polygon nearly obeys the law. ---

_x0, _rate, _rate0 = unknown("x at t"), unknown("f"), unknown("f at t")
_JUMP, _LONG = unknown("J", above=0), unknown("b", above=0)


@theorem
def a_polygon_nearly_obeys():
    """|x(t + b) - x(t) - b f| <= J (b + k) b, with f the rate F at either end, t or t + b.

    x is one number of the state, and f the part of F for it. So for an x of a place, f is the same
    part of the velocity, and for one of a velocity, f is what gravity gives. The rate in each piece
    is that of a node. J bounds how much F can differ for each unit of time: it is A for a place,
    and L W for a velocity.

    `each`: the node is within the time b + k of either end, as it is at most k before t, and not
    after t + b. So it is off from that end by at most W (b + k) in place and A (b + k) in velocity,
    by `a_polygon_goes_at_most_its_greatest_rate`.
    So f at the node and f at the end differ by at most J (b + k).
    """
    off = _x - _x0 - _passed * _rate0
    return repeats(
        [(_x, _x + _piece * _rate), (_passed, _passed + _piece)],
        start=[(_x, _x0), (_passed, 0)],
        keeps=_within(off, _JUMP * (_LONG + _STEP) * _passed),
        new=[_rate, _piece],
        each=[_piece >= 0, *_within(_rate - _rate0, _JUMP * (_LONG + _STEP))],
        using=[
            _piece * (_rate - _rate0) <= _piece * (_JUMP * (_LONG + _STEP)),
            _piece * (_rate0 - _rate) <= _piece * (_JUMP * (_LONG + _STEP)),
        ],
    )


@theorem
def a_part_is_at_most_the_size():
    """Each of the three parts of an arrow is at most its size, and so is minus that part."""
    return show(sqrt(_P[0] ** 2) <= _size(_P), using=[_P[0] ** 2 <= _dot(_P, _P)]) and all(
        [
            show(_P[0] <= _size(_P), using=[sqrt(_P[0] ** 2) <= _size(_P)]),
            show(-_P[0] <= _size(_P), using=[sqrt(_P[0] ** 2) <= _size(_P)]),
        ]
    )


# --- 4. The row of polygons at one time. ---

_count, _power, _room = unknown("n"), unknown("2^n"), unknown("p")
_first = unknown("p at 0", above=0)


@theorem
def the_gaps_of_the_row_halve():
    """The polygon n has the step k = h / 2^n, and p = 4 (A + L W) h k bounds the gap to the next.

    The next polygon has half that step, so both have steps of at most k, and
    `two_polygons_stay_close` gives the gap at each time, as r + s. So each number of the state
    differs by at most p, by `a_part_is_at_most_the_size`. And 2^n is at least n + 1.
    """
    speed = _ACC + _LIP * _REACH
    return repeats(
        [(_count, _count + 1), (_power, 2 * _power), (_STEP, _STEP / 2), (_room, _room / 2)],
        start=[(_count, 0), (_power, 1), (_STEP, _SPAN), (_room, 4 * speed * _SPAN * _SPAN)],
        keeps=[
            *[_count >= 0, _power >= _count + 1, _STEP * _power == _SPAN],
            *[_room == 4 * speed * _SPAN * _STEP, _room * _power == 4 * speed * _SPAN**2],
        ],
        example=[
            *[_FAST == 1, _ACC == 1, _LIP == 1, _SPAN == 1, _count == 0, _power == 1],
            *[_STEP == 1, _room == 12],
        ],
    )


# --- 5. The row settles. ---

_way, _next = unknown("s"), unknown("x next")


def _share(way):
    """The share of the way from one number of the row to the next."""
    return 3 * way**2 - 2 * way**3


def _going(way):
    """How fast that share grows."""
    return 6 * way * (1 - way)


@theorem
def a_row_goes_on_a_path():
    """From x to the next x on a smooth way, and from p to p / 2, as s goes from 0 to 1.

    The share of the way is 3 s^2 - 2 s^3. Its rate is 6 s (1 - s), which is 0 at both ends. With
    q = 6 s (1 - s) p, the place changes by at most q either way, and p by exactly - q / 2. These
    are the rates of the theorems below. At s = 0 and s = 1 the path is at the numbers of the row.
    """
    share, going = _share(_way), _going(_way)
    place, room = _x + share * (_next - _x), _room - share * _room / 2
    clock = [(_way, 1)]
    exactly = (
        show(change(place, clock) == going * (_next - _x))
        and show(change(room, clock) == -(going * _room) / 2)
        and [_share(0), _share(1), _going(0), _going(1)] == [0, 1, 0, 0]
    )
    with given(_way >= 0, _way <= 1, _room >= 0, *_within(_next - _x, _room)):
        return (
            exactly
            and show(going >= 0)
            and show(share >= 0, using=[_way**2 * (3 - 2 * _way) >= 0])
            and show(share <= 1, using=[(1 - _way) ** 2 * (1 + 2 * _way) >= 0])
            and show(going * (_next - _x) <= going * _room)
            and show(-(going * (_next - _x)) <= going * _room)
            and show(room >= 0, using=[share * _room <= _room])
        )


_speed, _push = unknown("x'"), unknown("q")
_limit, _margin, _low = unknown("w"), unknown("e", above=0), unknown("a")
_path = [(_x, _speed), (_room, -_push / 2)]
_how = [_speed <= _push, -_speed <= _push, _room >= 0]


@theorem
def the_low_side_never_falls():
    """x - 2 p never falls on the path: it changes by x' + q. So it stays above what it was."""
    return lasts(_path, always=[], never_falls=[_x - 2 * _room >= _low], throughout=_how)


@theorem
def the_row_settles():
    """x + 2 p never rises, as it changes by x' - q, and it has a floor. So it settles at a w."""
    return settles(
        _x + 2 * _room,
        _path,
        at=_limit,
        within=_margin,
        never_below=_low,
        throughout=[*_how, _x - 2 * _room >= _low],
    )


@theorem
def there_is_a_number_for_the_row():
    """There is one w with x + 2 p >= w all along, and x + 2 p < w + e from some moment on.

    It takes nothing but how the path goes, and the number a = x - 2 p of the start.
    """
    return joined(
        [the_low_side_never_falls, the_row_settles],
        _path,
        start=[_x - 2 * _room >= _low],
        throughout=_how,
        always=[_x + 2 * _room >= _limit, _x + 2 * _room < _limit + _margin, _limit >= _low],
    )


_HUGE, _over, _cap = unknown("2^n", above=0), unknown("G"), unknown("c")


@theorem
def what_is_at_most_half_its_size_is_not_above_zero():
    """If G <= |G| / 2, then G <= 0. So a margin of |G| / 2 is enough to leave no margin."""
    with given(_over <= abs(_over) / 2):
        return show(_over <= 0)


@theorem
def what_is_below_each_margin_is_not_above_zero():
    """If G 2^n <= c for each n, and G and c do not depend on n, then G <= 0.

    Take an n that is so large that 2^n |G| is at least 2 c. If G were above 0, then 2 c would be at
    most c, and so G 2^n would be at most 0. If G is 0, there is nothing to show.
    """
    with given(_over * _HUGE <= _cap, _HUGE * abs(_over) >= 2 * _cap):
        return show(_over <= 0)


@theorem
def the_limit_is_above_each_low_side():
    """w >= x(n) - 2 p(n) for each n, so that with x + 2 p >= w, |x(n) - w| <= 2 p(n).

    Let a be x(n) - 2 p(n), for one n. From there on x - 2 p >= a, by `the_low_side_never_falls`.
    From some moment on x + 2 p < w + e. So at a moment when both hold, a <= w + e. Here x and p are
    those of that moment. That is so for each margin e above 0, and a and w do not depend on e. With
    e = |a - w| / 2, if that is not 0, it gives a <= w.
    """
    gap = _low - _limit
    with given(_x - 2 * _room >= _low, _x + 2 * _room < _limit + _margin, _room >= 0):
        near = show(_low <= _limit + _margin)
    half = what_is_at_most_half_its_size_is_not_above_zero.where([(_over, gap)])
    with given(_low <= _limit + abs(gap) / 2):
        return near and show(_low <= _limit, using=[half])


# --- 6. What the limit obeys. ---


@theorem
def three_numbers_near_make_an_arrow_near():
    """If each part of an arrow is at most 2 p in size, then the arrow is at most 4 p long.

    So X and Y of the pairs 12 and 13 are at most 4 p off from their limits. The pair 23 is the
    difference of those two, and so at most 8 p off, by the triangle inequality.
    """
    near = [claim for part in _P for claim in _within(part, 2 * _room)]
    with given(_room >= 0, *near):
        return show(
            _size(_P) <= 4 * _room,
            using=[
                *[part**2 <= 4 * _room**2 for part in _P],
                _dot(_P, _P) <= (4 * _room) ** 2,
            ],
        )


def _no_margin(over, cap):
    return what_is_below_each_margin_is_not_above_zero.where([(_over, over), (_cap, cap)])


def _far_enough(over, cap):
    """That n is so large that the theorem above can be used for this G and this c."""
    return _HUGE * abs(over) >= 2 * cap


@theorem
def the_limit_stays_apart():
    """Each distance is at least d / 2 in the limit, as it is in each polygon.

    r is a distance in the limit and r(n) that in the polygon n, which is at most 8 p(n) more, by
    the triangle inequality. And p(n) is p(0) / 2^n.
    """
    far, far_n = unknown("r"), unknown("r(n)")
    over, cap = _SIZE / 2 - far, 8 * _first
    with given(
        *[far_n >= _SIZE / 2, far_n <= far + 8 * _room, _room * _HUGE == _first],
        _far_enough(over, cap),
    ):
        return show(
            far >= _SIZE / 2,
            using=[(far + 8 * _room - _SIZE / 2) * _HUGE >= 0, _no_margin(over, cap)],
        )


@theorem
def the_limit_starts_right():
    """At the time 0 each polygon is at the start x0, so the limit w is x0 too.

    By 5, x0 - w <= 2 p(n) and w - x0 <= 2 p(n), for each n. This shows for two numbers that the one
    is at most the other, if it is at most 2 p(n) more for each n. It is used with x0 and w, and
    with w and x0. Both at once cannot be given here, as they leave only a gap of 0, for which no n
    is large enough and there is nothing to show.
    """
    one, other = unknown("one"), unknown("other")
    over, cap = one - other, 2 * _first
    with given(over <= 2 * _room, _room * _HUGE == _first, _far_enough(over, cap)):
        return show(one <= other, using=[(2 * _room - over) * _HUGE >= 0, _no_margin(over, cap)])


_u0, _u1, _f = unknown("u(t)"), unknown("u(t + b)"), unknown("F(u(t))")
_v0, _v1, _g = unknown("x(n)(t)"), unknown("x(n)(t + b)"), unknown("F(x(n)(t))")
_SHARE = unknown("B", above=0)


@theorem
def the_limit_obeys_the_inequality():
    """|u(t + b) - u(t) - b F(u(t))| <= J b^2, for each number u of the state, and no error is left.

    The same for F(u(t + b)) in place of F(u(t)), as `a_polygon_nearly_obeys` holds for both. So it
    holds for steps back in time too: from t + b back to t is a step of - b.

    The limits are at most 2 p(n) off from the polygon n at both times. F is at most B p(n) off: for
    a place, B = 4, as the velocity is at most 4 p(n) off. For a velocity, B = 8 L, as the places of
    each pair are at most 8 p(n) off. That L holds, as all distances are at least d / 2, in the
    polygon by 1, and in the limit by `the_limit_stays_apart`. So what is above J b^2 is at most
    (J b h + (4 + b B) p(0)) / 2^n, for each n, with k(n) = h / 2^n and p(n) = p(0) / 2^n. G is what
    is above it, and G' the same for minus the left side.
    """
    off, off_n = _u1 - _u0 - _LONG * _f, _v1 - _v0 - _LONG * _g
    cap = _JUMP * _LONG * _SPAN + (4 + _LONG * _SHARE) * _first
    error = _JUMP * _LONG * _STEP + (4 + _LONG * _SHARE) * _room
    over, under = unknown("G"), unknown("G'")
    with given(
        *[over == off - _JUMP * _LONG**2, under == -off - _JUMP * _LONG**2],
        *_within(off_n, _JUMP * (_LONG + _STEP) * _LONG),
        *_within(_u0 - _v0, 2 * _room),
        *_within(_u1 - _v1, 2 * _room),
        *_within(_f - _g, _SHARE * _room),
        *[_STEP * _HUGE == _SPAN, _room * _HUGE == _first],
        *[_far_enough(one, cap) for one in (over, under)],
        example=[
            *[_u0 == 0, _u1 == 0, _f == 0, _v0 == 0, _v1 == 0, _g == 0, _JUMP == 1, _LONG == 1],
            *[_SHARE == 1, _first == 1, _SPAN == 1, _HUGE == 12],
            *[12 * _STEP == 1, 12 * _room == 1, over == -1, under == -1],
        ],
    ):
        return all(
            show(
                value <= _JUMP * _LONG**2,
                using=[
                    _LONG * (_f - _g) <= _LONG * (_SHARE * _room),
                    _LONG * (_g - _f) <= _LONG * (_SHARE * _room),
                    one <= error,
                    error * _HUGE == cap,
                    one * _HUGE <= error * _HUGE,
                    _no_margin(one, cap),
                ],
            )
            for value, one in ((off, over), (-off, under))
        )


@theorem
def the_inequality_gives_the_rate():
    """For each margin e there is a step, e / J, below which the limit is within e |b| of straight.

    That is what it means that u has the rate F(u(t)) at t: (u(t + b) - u(t)) / b is within e of it
    for each b that is not 0 and at most e / J in size. Here `off` is u(t + b) - u(t) - b F(u(t)),
    and b is its size, for a step ahead or back.
    """
    off = unknown("off")
    with given(*_within(off, _JUMP * _LONG**2), _margin / _JUMP >= _LONG):
        small = show(_margin >= _JUMP * _LONG)
        return small and all(
            show(one <= _margin * _LONG, using=[_LONG * _margin >= _LONG * (_JUMP * _LONG)])
            for one in (off, -off)
        )


# --- 7. From pairs to bodies. ---


@theorem
def the_bodies_obey_if_the_pairs_do():
    """If the pairs 12 and 13 obey, then so does each body, with the centre of mass at rest.

    The place of body 1 is - (m2 X12 + m3 X13) / M then. So its acceleration is the same of those
    of the pairs, and this shows that it is G m2 e12 + G m3 e13, with e the pulls without masses,
    from the first body of the pair to the second. Bodies 2 and 3 are that plus the pair's. One of
    the three directions is shown, and the others are the same. A centre that moves on a straight
    line changes no acceleration.
    """
    pull = unknown("G", above=0)
    one, two, three = (unknown(f"m{i}", above=0) for i in (1, 2, 3))
    e12, e13, e23 = unknown("e12"), unknown("e13"), unknown("e23")
    first = pull * (two * e12 + three * e13)
    second = pull * (three * e23 - one * e12)
    third = -pull * (one * e13 + two * e23)
    pairs = two * (second - first) + three * (third - first)
    return show(-pairs / (one + two + three) == first)


# --- The theorem. ---


@theorem
def three_bodies_have_a_motion_for_a_span():
    """From each start that keeps the bodies apart, a motion that obeys gravity goes on for h.

    Each distance is at least d / 2 in it. The parts join as the top of this file says. There is no
    `sorry`. What is left to the reader is listed there, above all that a function given point by
    point, with the rate F(u(t)) at each time, is a motion as the other theorems mean it.
    """
    return (
        a_piece_moves_an_arrow_at_most_q_times_the_rate()
        and what_is_off_by_a_little_is_still_apart_and_slow()
        and a_polygon_stays_near_its_start()
        and a_polygon_goes_at_most_its_greatest_rate()
        and three_arrows_in_a_row()
        and a_piece_adds_at_most_this_to_the_gap()
        and two_polygons_stay_close()
        and a_polygon_nearly_obeys()
        and a_part_is_at_most_the_size()
        and the_gaps_of_the_row_halve()
        and a_row_goes_on_a_path()
        and there_is_a_number_for_the_row()
        and the_limit_is_above_each_low_side()
        and what_is_below_each_margin_is_not_above_zero()
        and three_numbers_near_make_an_arrow_near()
        and the_limit_stays_apart()
        and the_limit_starts_right()
        and the_limit_obeys_the_inequality()
        and the_inequality_gives_the_rate()
        and the_bodies_obey_if_the_pairs_do()
    )
