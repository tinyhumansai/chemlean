"""What three bodies must do if they stay together for ever: tests that can say no in finite time.

Step `what_is_left_is_open` of `general_theorem.chem.py` asks whether a finite calculation can tell
that three bodies stay together. This file makes no such claim. It says what "stays" is, and shows
what **every** start that stays has to do. `what_staying_rests_on.chem.py` has the other side: the
reasons to stay that are known, and which of them the starts that are left can have.

**What staying is.** A start stays within d and S if all three distances are between d and S at
every later time. Call K(d, S) the set of all states with the energy E and the spin c of the start,
the centre at rest, and distances from d to S. Then these two say the same:

1. the start stays within d and S for some d > 0 and S,
2. it is in a closed, bounded set of states, with no hit in it, that the motion never leaves.

From 1 to 2: take all states that the motion passes, and those that it comes as near as one likes
to. They are in K(d, S), which is bounded, as the speeds are (`speeds_have_a_bound_in_the_set`),
and the motion does not leave them, as it depends on its start without a jump. From 2 to 1: a
distance has a least and a greatest value on a closed and bounded set, and the least is not 0.

```text
A start stays (within d and S)
|- needs   E < 0                             `fact_what_is_left`, rests on a textbook fact
|- needs   S >= G P / (2 W)                  shown, with the time by which a smaller S is passed
|- needs   S^2 >= M c^2 / (2 P W)            shown, with such a time too
|- needs   d <= G P / (2 W)                  shown, with such a time too
|- needs   mean of T near W, of U near 2 W   shown: off by at most 2 B / t, at every time t
|- needs   mean of 1 / nearest >= 2 W / G P  shown: less 2 B / (G P t)
|- needs   the same for each pair alone      shown: a balance of its own, off by 4 S V / t
|- needs   no swing that is too fast for S   shown, at every moment of the motion
|- needs   to be back within S1 in time      shown: each trip beyond S1 takes at most 4 V S^2 / k
`- these are all that is needed              NOT claimed, and not true: they are averages and bounds
```

Here P = m1 m2 + m1 m3 + m2 m3, M is all the mass, W = -E, T the energy of motion about the centre,
U the stored energy, V a bound on a speed, and B^2 = 2 (P S^2 / M) (G P / d) a bound on J^2, with
J = the sum of m_i m_j / M (r_ij . v_ij), half of how fast the size I = sum of m_i m_j / M r_ij^2
grows.

**One idea is behind all the averages:** a number of the state that stays bounded cannot rise for
ever (`a_bounded_number_cannot_keep_rising`). Each choice of that number gives a test. J gives the
bounds on S and d. The test needs no limit: it names the time.

**What a test refutes.** Not "they stay", but "they stay within this d and S". No finite list of
such answers refutes staying within *some* size. That is the part of the question that stays open.

**What a reader has to check.** In the theorems about time, `clock` runs at 1, and `sum of f` is a
number that grows at the rate f from 0, so it is the mean of f times the time. What is said to hold
`throughout` is either the claim that is put to the test (the three stay within d and S), or
follows from it by the theorem that the docstring names.
"""

from chemlean import *

_raw = use("interacting_bodies")

_joule = "kg m^2 s^-2"
_action = "kg m^2 s^-1"


# --- 1. The set, and that it is bounded. ---

_weights = [unknown(f"n{p}", "kg^2", above=0) for p in ("12", "13", "23")]
_P = sum(_weights)
_M = unknown("M", "kg", above=0)
_G = unknown("G", "m^3 kg^-1 s^-2", above=0)
_d, _S = unknown("d", "m", above=0), unknown("S", "m", above=0)
_W = unknown("W", _joule, above=0)
_T, _U = unknown("T", _joule), unknown("U", _joule)
_r = [unknown(f"r{p}", "m", above=0) for p in ("12", "13", "23")]
_stored = sum(_G * n / r for n, r in zip(_weights, _r, strict=True))
_size = sum(n * r**2 for n, r in zip(_weights, _r, strict=True)) / _M


@theorem
def speeds_have_a_bound_in_the_set():
    """In K(d, S): G P / S <= U <= G P / d, I <= P S^2 / M, and T = U - W <= G P / d - W."""
    apart = [r >= _d for r in _r] + [r <= _S for r in _r]
    with given(*apart):
        low = show(
            _stored >= _G * _P / _S,
            using=[_G * n / r >= _G * n / _S for n, r in zip(_weights, _r, strict=True)],
        )
        high = show(
            _stored <= _G * _P / _d,
            using=[_G * n / r <= _G * n / _d for n, r in zip(_weights, _r, strict=True)],
        )
        wide = show(
            _size <= _P * _S**2 / _M,
            using=[n * r**2 / _M <= n * _S**2 / _M for n, r in zip(_weights, _r, strict=True)],
        )
    with given(_T == _U - _W, _U <= _G * _P / _d):
        motion = show(_T <= _G * _P / _d - _W)
    return low and high and wide and motion


@theorem
def staying_is_to_be_in_a_bounded_set_that_is_never_left():
    """The two sentences at the top of this file say the same. The prover shows that K is bounded.

    The rest is about sets and limits, for which it has no words.
    """
    return speeds_have_a_bound_in_the_set() and sorry(
        "textbook: a motion depends on its start without a jump (Picard and Lindelof), so the"
        " states that it passes, with those that it comes as near as one likes to, are a closed set"
        " that it never leaves; and a distance has a least and a greatest value on a closed and"
        " bounded set"
    )


# --- 2. The push on the size. ---


def _arrow(name, unit):
    return [unknown(name + way, unit) for way in "xyz"]


def _less(one, other):
    return [a - b for a, b in zip(one, other, strict=True)]


def _dot(one, other):
    return sum(a * b for a, b in zip(one, other, strict=True))


_masses = [unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3)]
_places = [_arrow(f"x{i}", "m") for i in (1, 2, 3)]
_speeds = [_arrow(f"v{i}", "m/s") for i in (1, 2, 3)]
_PAIRS = ((0, 1), (0, 2), (1, 2))


def _motion():
    """Newton's law for the three, with the pulls of the library, as rates."""
    three = [_raw.body(m, x, v) for m, x, v in zip(_masses, _places, _speeds, strict=True)]
    pull = _raw.gravity(_G)
    rates = []
    for one in three:
        pulls = [pull(one, other) for other in three if other is not one]
        gain = [sum(forces) / one.mass for forces in zip(*pulls, strict=True)]
        rates += [*zip(one.place, one.velocity, strict=True), *zip(one.velocity, gain, strict=True)]
    return rates


@theorem
def the_size_is_pushed_by_the_motion_and_held_by_the_pull():
    """I' = 2 J, and J' = 2 T - U, from the gravity of the library (Lagrange and Jacobi)."""
    total = sum(_masses)
    size = lean = twice = 0
    apart = []
    for i, j in _PAIRS:
        way, pace = _less(_places[j], _places[i]), _less(_speeds[j], _speeds[i])
        both = _masses[i] * _masses[j]
        far = sqrt(_dot(way, way))
        apart.append(far)
        size = size + both * _dot(way, way) / total
        lean = lean + both * _dot(way, pace) / total
        twice = twice + both * _dot(pace, pace) / total
    with given(*(far > 0 for far in apart)):
        rates = _motion()
        stored = sum(
            _G * _masses[i] * _masses[j] / far for (i, j), far in zip(_PAIRS, apart, strict=True)
        )
        return show(change(size, rates) == 2 * lean) and show(change(lean, rates) == twice - stored)


_J, _I = unknown("J", _action), unknown("I", "kg m^2", above=0)
_c2 = unknown("c^2", "kg^2 m^4 s^-2", above=0)
_lean = [unknown(f"r.v {p}", "m^2/s") for p in ("12", "13", "23")]
_v2 = [unknown(f"v^2 {p}", "m^2 s^-2") for p in ("12", "13", "23")]


@theorem
def the_push_is_also_this():
    """With T = U - W: 2 T - U is T - W, and it is U - 2 W."""
    with given(_T == _U - _W):
        return show(2 * _T - _U == _T - _W) and show(2 * _T - _U == _U - 2 * _W)


@theorem
def the_lean_is_at_most_this():
    """For any time a > 0: J and -J are at most I / (2 a) + a T, with 2 T = sum of n v^2 / M.

    As (r - a v)^2 and (r + a v)^2 are not below 0, in each pair. With a^2 = I / (2 T) this is
    J^2 <= 2 I T. Below, B is any number that is at least P S^2 / (2 a M) + a G P / d for some a: by
    `speeds_have_a_bound_in_the_set`, J is between -B and B for as long as the three are in K(d, S).
    """
    a = unknown("a", "s", above=0)
    size = sum(n * r**2 for n, r in zip(_weights, _r, strict=True)) / _M
    motion = sum(n * v for n, v in zip(_weights, _v2, strict=True)) / _M / 2
    shown = []
    for sign in (1, -1):
        lean = sign * sum(n * x for n, x in zip(_weights, _lean, strict=True)) / _M
        each = [2 * a * sign * x <= r**2 + a**2 * v for x, r, v in zip(_lean, _r, _v2, strict=True)]
        with given(*each):
            parts = [
                n * (r**2 + a**2 * v - 2 * a * sign * x) / _M >= 0 * _size
                for n, x, r, v in zip(_weights, _lean, _r, _v2, strict=True)
            ]
            twice = show(2 * a * lean <= size + 2 * a**2 * motion, using=parts)
            shown.append(
                twice
                and show(
                    lean <= size / (2 * a) + a * motion,
                    using=[2 * a * lean <= size + 2 * a**2 * motion],
                )
            )
    return all(shown)


# --- 3. One idea: a bounded number cannot keep rising. ---

_clock = unknown("clock", "s")
_F, _f = unknown("F", _action), unknown("f", _joule)
_sum = unknown("sum of f", _action)
_B = unknown("B", _action, above=0)
_F0 = unknown("F at the start", _action)
_still = 0 * _F
_course = [(_clock, quantity("1")), (_F, _f), (_sum, _f)]


@theorem
def _what_is_added_up_is_what_it_rose():
    """F less the sum of its rate stays what it was."""
    return lasts(_course, always=[], never_falls=[_F - _sum >= _F0, _sum - _F >= -_F0])


@theorem
def _so_the_sum_is_small():
    """If F starts and stays between -B and B, it rose by at most 2 B."""
    with given(_F - _sum >= _F0, _sum - _F >= -_F0, _F <= _B, _F >= -_B, _F0 <= _B, _F0 >= -_B):
        return show(_sum <= 2 * _B) and show(_sum >= -2 * _B)


@theorem
def the_rate_of_a_bounded_number_averages_to_nothing():
    """If F is between -B and B at every time, the sum of its rate f is between -2 B and 2 B.

    So the mean of f over any time t is within 2 B / t of 0. F may be any number of the state.
    """
    with given(_F0 <= _B, _F0 >= -_B):
        return joined(
            [_what_is_added_up_is_what_it_rose, _so_the_sum_is_small],
            _course,
            always=[_sum <= 2 * _B, _sum >= -2 * _B],
            start=[_F == _F0, _sum == _still],
            throughout=[_F <= _B, _F >= -_B],
        )


_least = unknown("g", _joule, above=0)


@theorem
def a_bounded_number_cannot_keep_rising():
    """If f >= g > 0 for as long as F <= B, then F > B after a time of at most (B - F) / g.

    From F >= -B that is 2 B / g at most. The same for a number that falls, with -F for F. This is
    how each test below says no: it names a number that has to rise, and the time when it is too big.
    """
    return happens(_F > _B, _course, counts_down=_B - _F, by=_least, throughout=[_f >= _least])
