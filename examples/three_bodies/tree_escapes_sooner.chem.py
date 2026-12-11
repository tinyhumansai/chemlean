"""Question 6, sooner: one body leaves with speed to spare. A test that says yes earlier.

A part of `for_ever_cases.chem.py`, the tree of yes-or-no questions. Question 6 is only-yes: following
the motion finds a yes some day, if there is one. So what counts is how soon. `least_speed` in
`three_body_fates` is the test now. `leaves_sooner` below says yes at the same moments or earlier,
and every yes is shown for every case, from the gravity of the library.

```text
6.  Does one ever leave with speed to spare?                            yes: thrown out
    |
    6a. Is the leaver going out, with the pair smaller than some A,      (a state: places, speeds)
        and A smaller than R, its distance from the pair's centre?
        no: nothing is said, try another A, or a later step.
    6b. Is w^2 = R'^2 - 2 G M / (R - A) above 0?                          (a state)
        no: the pull of the pair, as bad as it can be, may stop the leaver.
    6c. Is n w^2 / 2 - E above G m1 m2 / A?                               (a state, and the energy)
        no: the pair may still take back enough energy to grow to A.
    yes to 6a, 6b and 6c: R' > w and r < A for ever, until two of the pair collide.
```

**What `least_speed` does differently.** It asks 6c about `n w^2 / 2 - G m3 (m1 + m2) / (R - A) - E`.
The middle term is the energy that the pair can take back from the leaver, as the leaver is now. But
the leaver is faster later, and the speed that it gains pays for exactly that, so the term cancels.
The proof is in `the_second_term_pays_for_itself`. With it gone, 6c holds sooner. Each step is
weaker, and so the test says yes at the same states and at earlier ones.

**Measured.** On 207 starts that `fate` called "thrown out" (the table of
`notes/6-how-many-starts-are-settled.md`), with the proposal's rounded motion, the first step at which
the test says yes fell by about a third to a half. The numbers are in the report that came with this
file, and are not part of what is shown here. Nothing about them is shown by this program.

**Not shown here.** Two more ideas, each a `sorry` with its statement: the pull of each of the pair
on its own, and the spin of the pair.
"""

from chemlean import *

_after = use("for_ever_after")
_fates = use("three_body_fates")

# --- The test, as code. ---


def leaves_sooner(bodies, strength, leaver, total=None):
    """A speed that the body numbered `leaver` keeps for ever as it leaves, or `None`.

    The same as `least_speed`, with its energy step weakened as in the docstring above. `None` says
    that this test does not show that it leaves. `total` is the energy, if it is known better.

    For a length A with r < A < R, let w^2 = R'^2 - 2 G M / (R - A), and n = m3 (m1 + m2) / M. If
    w^2 > 0 and K = n w^2 / 2 - E is above G m1 m2 / A, the answer is w. Any A is safe, so several
    are tried: shares of R, and some multiples of r. All arithmetic is on bounds, and each
    comparison is made for the worst ends of them.
    """
    near, far, leaving = _fates._pair_and_leaver(bodies, leaver)
    if not near.most < far.least or not leaving.least > 0:
        return None
    total = _fates.energy(bodies, strength) if total is None else total
    third = bodies[leaver].mass
    pair = [b.mass for i, b in enumerate(bodies) if i != leaver]
    inner, every = pair[0] + pair[1], pair[0] + pair[1] + third
    share = third * inner / every
    reaches = [far * j / 32 for j in range(1, 32)]
    reaches += [near * k / 8 for k in (9, 10, 12, 16, 24, 32)]
    for reach in reaches:
        if not (near.most < reach.least and reach.most < far.least):
            continue
        kept = leaving**2 - 2 * strength * every / (far - reach)
        if not kept.least > 0:
            continue
        spare = share * kept / 2 - total
        if spare.least > 0 and (strength * pair[0] * pair[1] / spare).most < reach.least:
            return sqrt(kept)
    return None


# --- The step that was left out: what the pair takes back is paid for by the leaver's speed. ---

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_m1, _m2, _m3 = (unknown(f"m{i}", "kg", above=0) for i in (1, 2, 3))

_pull = unknown("G M", "m^3 s^-2", above=0)
_inner = unknown("G m1 m2", "kg m^3 s^-2", above=0)
_share = unknown("n", "kg", above=0)
_energy = unknown("E", "kg m^2 s^-2")
_speed, _gain = unknown("v", "m/s"), unknown("a", "m/s^2")
_gain_rate = unknown("a'", "m/s^3")
_within, _within_rate = unknown("r", "m"), unknown("r'", "m/s")
_gap, _gap_rate = unknown("e", "m"), unknown("e'", "m/s")
_reach = unknown("A", "m", above=0)
_room, _room_first = unknown("R - A", "m"), unknown("R - A at the start", "m", above=0)
_out = _reach + _room
_least = unknown("w", "m/s", above=0)
# What the pair can give back, at most, is G m3 (m1 + m2) / e. As n G M = G m3 (m1 + m2), it is
# n times G M / e. That is the form that the facts below use.
_outer = _share * _pull


def _triangle(far, near, nearer):
    """e >= R - r. Shown in `for_ever_after.the_nearer_one_is_at_least_so_far`."""
    return nearer + near - far


def _slowing(gain, nearer, pull):
    """R'' >= -G M / e^2. Shown in `for_ever_after.the_pull_on_the_leaver_is_bounded`."""
    return gain + pull / nearer**2


def _binding(near, speed, nearer, total, inner, outer, share):
    """G m1 m2 / r >= n R'^2 / 2 - G m3 (m1 + m2) / e - E.

    Shown in `for_ever_after.the_pair_is_bound_by_at_least_this`.
    """
    return inner / near + outer / nearer + total - share * speed**2 / 2


@theorem
def what_the_pair_takes_back_is_what_the_leaver_gains():
    """n G M = G m3 (m1 + m2), for n = m3 (m1 + m2) / M and M = m1 + m2 + m3.

    So `_outer`, which is n times G M, is the G m3 (m1 + m2) of the facts that `for_ever_after` shows.
    """
    pair = _m1 + _m2
    share = _m3 * pair / (pair + _m3)
    return show(share * _strength * (pair + _m3) == _strength * _m3 * pair)


_case = [
    _pull == quantity("1 m^3 s^-2"),
    _inner == quantity("20 kg m^3 s^-2"),
    _share == quantity("1 kg"),
    _energy == quantity("-15 kg m^2 s^-2"),
    _room == quantity("18 m"),
    _speed == quantity("3 m/s"),
    _gain == quantity("0 m/s^2"),
    _gain_rate == quantity("0 m/s^3"),
    _within == quantity("1 m"),
    _within_rate == quantity("0 m/s"),
    _gap == quantity("19 m"),
    _gap_rate == quantity("0 m/s"),
    _reach == quantity("2 m"),
    _room_first == quantity("18 m"),
    _least == quantity("1 m/s"),
]


@theorem
def the_sooner_tests_last():
    """If 6a, 6b and 6c hold at some moment, then r < A < R and R' > 0 at every later one.

    And R'^2 - 2 G M / (R - A) never falls below w^2. Compare `for_ever_after.thrown_out_lasts`,
    which has the same steps. It differs in the last: the pair has G m1 m2 / r at least
    n R'^2 / 2 - n G M / e - E, as above. R'^2 is at least w^2 + 2 G M / (R - A), and e is at least
    R - A. So G m1 m2 / r is at least n w^2 / 2 - E, which is above G m1 m2 / A, and so r < A.

    At the start, as `--evidence` lists: R > A > r, R' > 0, R'^2 - 2 G M / (R - A) >= w^2, and 6c.
    What holds at every moment is the three facts of `for_ever_after`, and r > 0.
    """
    with given(_room > 0, _gap > 0, _within > 0, example=_case):
        with given(_share * _least**2 / 2 - _energy > _inner / _reach, example=_case):
            return lasts(
                [
                    *[(_room, _speed), (_speed, _gain), (_gain, _gain_rate)],
                    *[(_within, _within_rate), (_gap, _gap_rate)],
                ],
                always=[_room > 0, _speed > 0, _within < _reach],
                never_falls=[
                    _room >= _room_first,
                    _speed**2 - 2 * _pull / _room >= _least**2,
                ],
                throughout=[
                    _within > 0,
                    _triangle(_out, _within, _gap) >= 0,
                    _slowing(_gain, _gap, _pull) >= 0,
                    _binding(_within, _speed, _gap, _energy, _inner, _outer, _share) >= 0,
                ],
                using=[
                    _gap >= _room,
                    _pull / _room**2 >= _pull / _gap**2,
                    _gain + _pull / _room**2 >= 0,
                    _speed**2 >= _least**2,
                    _share * _speed**2 >= _share * _least**2,
                    _outer / _room >= _outer / _gap,
                    _inner / _within > _inner / _reach,
                ],
                example=_case,
            )
