"""Leaves A and C of `the_end_state`, taken apart until only B is left, and one more leaf.

`the_end_state` reduces "do three bodies with E < 0 and no hit stay together for ever?" to three
leaves over the turns of the far body beyond S1: A, the start is in a set J; B, the motion carries
J from turn to turn; C, on J at a turn the pair that the far body left keeps back a margin e, and no
two bodies are near. B is open. A and C were said to be easy once J is named, and they were joined by
reading. Here each is a tree of small claims, for each kind of J that the folder uses, and every
claim that the prover or an exact run can carry is carried. This file proves no start to stay.

**What came out.**

- **A is one sign.** For J = {j >= e} take e = j(x0). Then A is "j(x0) > 0", a finite exact test
  (`a_number_is_in_its_own_set_by_choosing_e`). It needs j on every state, and not only at turns:
  a start is rarely at a turn. For the 195 starts A is run below, for two choices of j.
- **C has a part that is a definition and a part that is a proof.** The margin is a definition if
  j = E_pair - E, and is proved from the size or the spin if J is made of those. The size is
  proved to give a margin by `at_a_turn_the_pair_keeps_back`, and the far body's own motion at a
  turn is bounded here (`a_far_body_has_little_motion_at_a_turn`), which that theorem took as given.
- **Whichever body is far.** C holds for each of the three pairs with the margin of the lightest
  B, so the change of the far body costs C nothing. The far body cannot change while the size is
  above 20 rho0 (`far_body_cannot_change`), so it changes only between trips. What has to cross that
  change is B.
- **A gap in the tree of `the_end_state`.** Its C says that no two are within d *at a turn*. NOHIT
  is for all t. A hit between two turns is not excluded by anything at the turns. So there is one
  more leaf, B2 below: J has to be carried along the whole trip, or no hit has to be shown there.
  It is open, and it is B-like. In the three families B2 is closed, as their bounds hold at all
  times.
- **No hit does not follow from the margin.** The margin says how wide the pair is, at most. A
  pair can have a small distance and little energy. So for J = {E_pair - E >= e} the no-hit part
  of C is not implied: it is the question NOHIT itself, at the turns. For J of three spins it is
  proved (`a_pair_over_its_bound_keeps_this_far_apart`), as the spin gives the distance.

**The tree.** P: proved by the prover or an exact run. E: a theorem of another program that is
named and checked to exist, and not run here, for it takes 7 minutes. O: open, with a `sorry`. Each P rests on
`given`s that are named facts: the triangle inequality, the energy of three bodies, and the
theorems that the docstrings name.

```text
A and C
|- J1  {j >= e}, any number j of the state
|  |- A    e = j(x0), so A is the sign of j(x0)                         P  a_number_is_in_its_own_...
|  |- C1   E_pair - E >= j at a turn, so E_pair >= E + e               P  leaf_c_gives_the_margin_for_a_number
|  |- C1b  the far body has T <= B / (4 R) at a turn                   P  a_far_body_has_little_motion_...
|  |- C1c  so the pair keeps back B / (4 S) if R <= S                  P  the_margin_of_a_size_bound
|  |- C2a  the far body is 15 R / 16 from each of the two              P  the_far_body_is_far_from_each_...
|  |- C2b  beyond S1 the pair has E_pair < 0                           P  beyond_s1_the_pair_has_energy_below_0
|  |- C2c  a pair of spin s and E_pair <= 0 has r >= s^2 / (2 n k)     P  a_pair_with_spin_does_not_hit
|  `- C3   no hit between two turns                                    O  leaf_b2_no_hit_between_the_turns
|- J2  {E_pair - E >= e}, nearest pair: `one energy`, `... of any pair`
|  |- A    sign of E_pair - E at x0, run on the 195 starts              P  run in `show_the_leaves`
|  |- C1   the margin is the definition: C1 of J1 with j = E_pair - E   P  leaf_c_gives_the_margin_for_a_number
|  |- C1d  whichever of the three is far: the margin of the lightest B  P  whichever_body_is_far_...
|  |- C2   no two near at a turn: the far body P (C2a), the pair        O  leaf_c2_for_an_energy_margin
|  `- C3   no hit between two turns                                    O  leaf_b2_no_hit_between_the_turns
|- J3  three spins: each pair keeps s^2 W >= (1 + share) n (G m m')^2 / 2
|  |- A    spin_holds for each pair at x0, run on the 23 starts         P  run in `show_the_leaves`
|  |- C1   the far body is within a size, so the margin is explicit     P  a_pair_over_its_bound_holds_the_third
|  |- C2   the pair is at least (1 + share) G m m' / (4 W) apart        P  a_pair_over_its_bound_keeps_this_far_apart
|  `- C3   no hit between two turns                                    O  leaf_b2_no_hit_between_the_turns
|- F1  mirror with spin, E below the floor
|  |- A    `held_by_a_mirror` on a named start, exact                   P  run in `show_the_leaves`
|  |- C1   the margin is a quarter of the room under the floor          P  a_mirror_below_its_floor_has_the_margin_...
|  `- C2   the pair and the third are apart at all times, so C3 too     P  a_mirror_with_spin_never_hits
|- F2  mirror in the window, inside the closed curve
|  |- A    `the_start_is_inside`, for the one named start               E  named, not run
|  `- C    `one_start_never_parts`, and the mirror's lower bound  E  named, not run; C3 closed
`- F3  Lagrange triangle or Euler line
   |- A    `what_happens` on a named start of each shape                P  run in `show_the_leaves`
   |- C1   the margin of a size bound, with the size of the shape       P  a_shape_has_the_margin_of_its_size_bound
   `- C2   the size is at least (k - w) / (2 lost) above 0, at all t    P  a_shape_never_hits
```

**What is left, and why.** B for J1, J2, and J3, which others work on. B2, which is one claim for
all three: no hit between the turns. And C2 for J2, which is NOHIT at the turns, for starts that are
only given an energy margin. None of these three is a calculation that the prover lacks. Each says
something about the whole motion. Neither A nor C is open for any J that has a margin or a spin
bound in it. They are closed as claims about J. That J exists for a start is B.

**What a reader has to check.** That `LEAVES` names the theorem of each row, which a theorem here
tests. That the sign test of J2 is the energy of the nearest pair less E: `energy_margin_sign` is
explained where it is written, and uses `the_tree._sign`, which decides signs of sums of square
roots of fractions exactly. That the 195 starts are those that `any_start_map.draw` gives with the
seed "litmas", as `what_staying_map.py` makes them.
"""

import ast
import csv
import importlib
import sys
import textwrap
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

from chemlean import *
from chemlean.library import check_once

_HERE = Path(__file__).resolve().parent
_rests = use("what_staying_rests_on")
_left = use("fact_what_is_left")
_mirrors = use("tree_mirrors")
_shapes = use("tree_shapes_that_stay")
_all_shapes = SimpleNamespace(
    **check_once(_HERE / "tree_shapes_that_stay.chem.py").names
)  # With its private names.
use("the_tree")  # Checked once by `what_staying_rests_on` too, and kept.
_tree = SimpleNamespace(**check_once(_HERE / "the_tree.chem.py").names)

_joule = "kg m^2 s^-2"
_pull_unit = "kg m^3 s^-2"


# --- J1. A number j of the state, and the set {j >= e}. ---

_e = unknown("e", _joule, above=0)
_j0 = unknown("j(x0)", _joule)
_j = unknown("j at a turn", _joule)
_lost = unknown("W = -E", _joule, above=0)
_pair = unknown("E of the pair at a turn", _joule)


@theorem
def a_number_is_in_its_own_set_by_choosing_e():
    """A for {j >= e}: if j(x0) is above 0, then x0 is in the set for e = j(x0), which is above 0.

    So A is not a search for an e. It is the sign of one exact number. If j(x0) is 0 or below, there
    is no e above 0 and x0 is in no such set. Nothing here is about turns: j is a number of every
    state, which is what makes A a test of the start.
    """
    with given(_j0 > 0 * _j0):
        return show(_j0 >= _j0)


@theorem
def leaf_c_gives_the_margin_for_a_number():
    """C1: if j >= e at a turn, and the pair keeps back j (E_pair - E >= j), then E_pair >= E + e.

    For J2 the number is j = E_pair - E, and the hypothesis is the definition: C1 is then only
    that j >= e is what J says.
    """
    with given(
        _j >= _e,
        _pair + _lost >= _j,
        example=[
            _j == quantity("2 kg m^2 s^-2"),
            _e == quantity("1 kg m^2 s^-2"),
            _lost == quantity("1 kg m^2 s^-2"),
            _pair == quantity("1 kg m^2 s^-2"),
        ],
    ):
        return show(_pair >= _e - _lost)


@theorem
def a_far_body_has_little_motion_at_a_turn():
    """C1b: at a turn, the far body's motion about the pair is at most B / (4 R).

    The far body has reduced mass mu, and j is its spin for each unit of mu about the pair. At a
    turn R' = 0, so its energy of motion is T = mu j^2 / (2 R^2). Beyond S1 its spin is bounded and
    R is at least 2 j^2 / (G M) (`the_spin_of_the_far_body_is_bounded` of `fact_what_is_left`), so
    j^2 <= G M R / 2. B = mu G M = G m_far (m1 + m2). `at_a_turn_the_pair_keeps_back` took this
    bound as a hypothesis; here it follows.
    """
    mu = unknown("mu", "kg", above=0)
    spin = unknown("j", "m^2 s^-1")
    pull = unknown("G M", "m^3 s^-2", above=0)
    far = unknown("R", "m", above=0)
    motion = unknown("T", _joule)
    with given(
        far * pull >= 2 * spin**2,
        motion == mu * spin**2 / (2 * far**2),
        example=[
            mu == quantity("1 kg"),
            spin == quantity("1 m^2 s^-1"),
            pull == quantity("1 m^3 s^-2"),
            far == quantity("2 m"),
            motion == quantity("0.125 kg m^2 s^-2"),
        ],
    ):
        return show(
            motion <= mu * pull / (4 * far),
            using=[mu * spin**2 / (2 * far**2) <= mu * (far * pull / 2) / (2 * far**2)],
        )


@theorem
def the_margin_of_a_size_bound():
    """C1c: if R <= S at a turn, the pair keeps back B / (4 S), which is above 0.

    The first part is `at_a_turn_the_pair_keeps_back`, called. The size S is what J has to give.
    For J3 and the three families it is worked out below. Given S, e = B / (4 S) is the margin.
    """
    most, far = unknown("S", "m", above=0), unknown("R", "m", above=0)
    big = unknown("B", _pull_unit, above=0)
    with given(
        far <= most,
        example=[far == quantity("1 m"), most == quantity("2 m"), big == quantity("1 kg m^3 s^-2")],
    ):
        return (
            _rests.at_a_turn_the_pair_keeps_back()
            and show(big / (4 * far) >= big / (4 * most))
            and show(big / (4 * most) > 0 * big / most)
        )


@theorem
def the_far_body_is_far_from_each_at_a_turn():
    """C2a: if R is at least 8 widths of the pair, the far body is 15 R / 16 from each of the two.

    R is its distance from the middle of the pair, and by the triangle inequality each end of the
    pair is at least R - w / 2 from it. Beyond S1 the width is at most R / 8
    (`with_a_great_size_the_other_two_are_far`, `at_a_turn_the_pair_keeps_back`).
    """
    far, width = unknown("R", "m", above=0), unknown("w", "m", above=0)
    d1, d2 = unknown("r13", "m"), unknown("r23", "m")
    with given(
        far >= 8 * width,
        d1 >= far - width / 2,
        d2 >= far - width / 2,
        example=[
            far == quantity("8 m"),
            width == quantity("1 m"),
            d1 == quantity("7.5 m"),
            d2 == quantity("7.5 m"),
        ],
    ):
        return show(d1 >= 15 * far / 16) and show(d2 >= 15 * far / 16)


@theorem
def beyond_s1_the_pair_has_energy_below_0():
    """C2b: if the third is D or more from both, with W D above B, the pair has E_pair < 0.

    `a_far_third_leaves_the_pair_with_nearly_all` gives -E_pair >= W - B / D, called. That is above 0.
    """
    held, big = unknown("-E of the pair", _joule), unknown("B", _pull_unit, above=0)
    gone = unknown("D", "m", above=0)
    with given(
        held >= _lost - big / gone,
        _lost * gone > big,
        example=[
            held == quantity("3 kg m^2 s^-2"),
            _lost == quantity("4 kg m^2 s^-2"),
            big == quantity("1 kg m^3 s^-2"),
            gone == quantity("1 m"),
        ],
    ):
        return _rests.a_far_third_leaves_the_pair_with_nearly_all() and show(
            held > 0 * held, using=[_lost - big / gone > 0 * held]
        )


@theorem
def a_pair_with_spin_does_not_hit():
    """C2c: a pair of reduced mass n, of strength k = G m1 m2, with E_pair <= 0 and spin s, has
    s^2 <= 2 n k r. So r >= s^2 / (2 n k) at that moment.

    The energy of the pair is T - k / r, with T = n (vr^2 + vt^2) / 2 and s = n r vt. T is at least
    n vt^2 / 2, so s^2 <= 2 n r^2 T. With E_pair <= 0, T r <= k. This is at one moment of the
    pair's own energy and spin. It does not say that the spin stays.
    """
    n = unknown("n", "kg", above=0)
    k = unknown("G m1 m2", _pull_unit, above=0)
    r = unknown("r", "m", above=0)
    vr, vt = unknown("vr", "m/s"), unknown("vt", "m/s")
    energy, motion = unknown("E of the pair", _joule), unknown("T", _joule)
    spin = n * r * vt
    with given(
        motion == n * (vr**2 + vt**2) / 2,
        energy == motion - k / r,
        energy <= 0 * energy,
        example=[
            n == quantity("1 kg"),
            k == quantity("1 kg m^3 s^-2"),
            r == quantity("1 m"),
            vr == quantity("0 m/s"),
            vt == quantity("1 m/s"),
            motion == quantity("0.5 kg m^2 s^-2"),
            energy == quantity("-0.5 kg m^2 s^-2"),
        ],
    ):
        under = show(motion * r <= k)
        tangent = show(motion >= n * vt**2 / 2, using=[n * vr**2 >= 0 * motion])
        floor = show(
            spin**2 <= 2 * n * r**2 * motion,
            using=[tangent, n * r**2 * motion >= n * r**2 * (n * vt**2 / 2)],
        )
        return (
            under
            and floor
            and show(spin**2 <= 2 * n * k * r, using=[2 * n * r * (motion * r) <= 2 * n * r * k])
        )


@theorem
def leaf_b2_no_hit_between_the_turns():
    """B2: on each trip from a state of J to the next turn, no two bodies come within d.

    C2 holds at turns. A hit between two turns is not excluded by it, and `the_end_state` joins C to
    NOHIT, which is for all t. A pair's spin is not kept, only the sum of all three, so no number at
    the turns bounds the spin on the trip. What is missing is a set J that is carried along the
    whole trip, or a bound on how far a trip lowers a pair's spin. Closed for the three families,
    whose bounds hold at all times, and open for every start without a symmetry.
    """
    return sorry(
        "open: for J of a start with E < 0 and no symmetry, on each trip beyond S1 from a state of J"
        " to the next turn, no two bodies come within d. C2 holds at the turns only"
    )


@theorem
def leaf_c2_for_an_energy_margin():
    """C2 for J2 = {E_pair - E >= e}: no two within d at a turn, from the margin alone.

    The far body is far from each, by C2a. The pair is not bounded away from a hit by its energy: a
    pair with a small distance and little spin has the same energy as a wide one. So for starts
    that are only given an energy margin this is NOHIT at the turns, the claim of the question
    itself, and not a step towards it. J has to hold a spin bound or a distance as well.
    """
    return the_far_body_is_far_from_each_at_a_turn() and sorry(
        "open: for J = {E_pair - E >= e} at turns, the pair is at least d apart. The margin does not"
        " give a distance; this is NOHIT at the turns"
    )


# --- J2. Whichever body is far. ---


@theorem
def whichever_body_is_far_the_pair_it_left_keeps_back_the_least_margin():
    """C1d: at a turn, whichever of the three is the far body k, the pair it left has
    E_pair >= E + B_least / (4 S), for B_least = the least of G m_k (M - m_k).

    One far body per trip (`far_body_cannot_change`), and a distance that is not near is far
    (`a_distance_is_near_or_far_and_never_between`), so at a turn there is exactly one far body.
    The proof is the same for each of the three, and is written for each. So the far body may change
    from trip to trip, and C still holds with one e. What has to cross the change is B.
    """
    least = unknown("B least", _pull_unit, above=0)
    most = unknown("S", "m", above=0)
    shown = [
        _left.far_body_cannot_change(),
        _left.a_distance_is_near_or_far_and_never_between(),
        _rests.at_a_turn_the_pair_keeps_back(),
    ]
    for body in range(3):
        held = unknown(f"-E of the pair without body {body}", _joule)
        big = unknown(f"B of body {body}", _pull_unit, above=0)
        with given(
            held <= _lost - big / (4 * most),
            big >= least,
            example=[
                held == quantity("0 kg m^2 s^-2"),
                _lost == quantity("1 kg m^2 s^-2"),
                big == quantity("4 kg m^3 s^-2"),
                least == quantity("2 kg m^3 s^-2"),
                most == quantity("1 m"),
            ],
        ):
            shown.append(
                show(
                    held <= _lost - least / (4 * most),
                    using=[big / (4 * most) >= least / (4 * most)],
                )
            )
    return all(shown)


# --- J3. Three spins. ---


@theorem
def a_pair_over_its_bound_holds_the_third():
    """C1 for J3: a pair with s^2 W >= (1 + share) F, F = n (G m1 m2)^2 / 2, holds the far body
    within R <= S = 16 (1 + share) B / (15 share W), and then the margin is B / (4 S) =
    15 share W / (64 (1 + share)).

    `a_pair_that_lets_the_third_go_far_has_little_spin` gives s^2 (W - B / D) <= F if W D > B. With
    the bound on s^2, (1 + share) (W - B / D) <= W, so share W D <= (1 + share) B. By C2a, D =
    15 R / 16 at a turn, so R <= S. The margin is the same for every far body, with no B left in it.
    """
    share = unknown("share", above=0)
    big = unknown("B", _pull_unit, above=0)
    floor = unknown("F", "kg^3 m^6 s^-4", above=0)
    spin2 = unknown("s^2", "kg^2 m^4 s^-2", above=0)
    far = unknown("R", "m", above=0)
    gone = 15 * far / 16
    least = _lost - big / gone
    most = 16 * (1 + share) * big / (15 * share * _lost)
    with given(
        least > 0 * _lost,
        spin2 * least <= floor,
        spin2 * _lost >= (1 + share) * floor,
        example=[
            share == quantity("0.25"),
            _lost == quantity("4 kg m^2 s^-2"),
            big == quantity("15 kg m^3 s^-2"),
            floor == quantity("3 kg^3 m^6 s^-4"),
            spin2 == quantity("1 kg^2 m^4 s^-2"),
            far == quantity("16 m"),
        ],
    ):
        step = show(
            (1 + share) * least <= _lost, using=[(1 + share) * floor * least <= _lost * floor]
        )
        near = show(share * _lost * gone <= (1 + share) * big, using=[step])
        size = show(far <= most, using=[far * (15 * share * _lost) <= 16 * (1 + share) * big])
        return (
            _rests.a_pair_that_lets_the_third_go_far_has_little_spin()
            and step
            and near
            and size
            and show(big / (4 * most) == 15 * share * _lost / (64 * (1 + share)))
        )


@theorem
def a_pair_over_its_bound_keeps_this_far_apart():
    """C2 for J3: with E_pair <= 0 and s^2 W >= (1 + share) F, the pair is at least
    (1 + share) G m1 m2 / (4 W) apart.

    From `a_pair_with_spin_does_not_hit`, s^2 <= 2 n k r, and F = n k^2 / 2: 2 n k r W >=
    s^2 W >= (1 + share) n k^2 / 2. So d = (1 + share) k / (4 W) is the same at every turn beyond S1,
    as E_pair < 0 there (`beyond_s1_the_pair_has_energy_below_0`). It is above 0, and so a hit is
    refused at the turns. For d = 1/1000 m it asks (1 + share) k / (4 W) >= d.
    """
    share = unknown("share", above=0)
    n = unknown("n", "kg", above=0)
    k = unknown("G m1 m2", _pull_unit, above=0)
    r = unknown("r", "m", above=0)
    spin2 = unknown("s^2", "kg^2 m^4 s^-2", above=0)
    with given(
        spin2 <= 2 * n * k * r,
        spin2 * _lost >= (1 + share) * (n * k**2 / 2),
        example=[
            share == quantity("1"),
            n == quantity("1 kg"),
            k == quantity("1 kg m^3 s^-2"),
            r == quantity("1 m"),
            spin2 == quantity("2 kg^2 m^4 s^-2"),
            _lost == quantity("1 kg m^2 s^-2"),
        ],
    ):
        return (
            a_pair_with_spin_does_not_hit()
            and beyond_s1_the_pair_has_energy_below_0()
            and show(
                2 * n * k * r * _lost >= (1 + share) * (n * k**2 / 2),
                using=[2 * n * k * r * _lost >= spin2 * _lost],
            )
            and show(
                r >= (1 + share) * k / (4 * _lost),
                using=[n * (4 * _lost * r - (1 + share) * k) * k >= 0 * n * k * _lost * r],
            )
            and show((1 + share) * k / (4 * _lost) > 0 * r)
        )


# --- F1. A mirror with spin, E below the floor. ---


@theorem
def a_mirror_below_its_floor_has_the_margin_of_a_quarter_of_its_room():
    """C1 for F1: the pull 2 G m M, the room -(E + floor) above 0, and R = h <= d <= pull / room give
    S = pull / room, and the margin B / (4 S) = room / 4. Here B = 2 G m M is the pull.

    The size is `below_the_floor_the_third_stays_within_this` with `the_third_is_no_farther_than_the_
    distance_to_each`. The margin is `at_a_turn_the_pair_keeps_back`.
    """
    pull = unknown("2 G m M", _pull_unit, above=0)
    room = unknown("room", _joule, above=0)
    d, h = unknown("d", "m", above=0), unknown("h", "m", above=0)
    with given(
        d <= pull / room,
        h <= d,
        example=[
            pull == quantity("2 kg m^3 s^-2"),
            room == quantity("1 kg m^2 s^-2"),
            d == quantity("1 m"),
            h == quantity("1 m"),
        ],
    ):
        size = show(h <= pull / room)
        return (
            _mirrors.below_the_floor_the_third_stays_within_this()
            and _mirrors.the_third_is_no_farther_than_the_distance_to_each()
            and _rests.at_a_turn_the_pair_keeps_back()
            and size
            and show(pull / (4 * (pull / room)) == room / 4)
        )


@theorem
def a_mirror_with_spin_never_hits():
    """C2 for F1 and F2, at all times: the pair is at least 4 m L^2 / (G m (m + 4 M)) apart, and the
    third at least half of that from each. This is above 0 if the spin L is.

    `the_pair_stays_between_these` needs only E < 0, so it holds in the window too. The third's
    distance d has d^2 = r^2 / 4 + h^2, so d >= r / 2. So B2 is closed for a mirror with spin.
    """
    r, d = unknown("r", "m", above=0), unknown("d", "m", above=0)
    twist = unknown("4 m L^2", "kg m^4 s^-2", above=0)
    tug = unknown("G m (m + 4 M)", _pull_unit, above=0)
    with given(
        r > twist / tug,
        d**2 >= r**2 / 4,
        example=[
            r == quantity("2 m"),
            d == quantity("1 m"),
            twist == quantity("1 kg m^4 s^-2"),
            tug == quantity("1 kg m^3 s^-2"),
        ],
    ):
        return _mirrors.the_pair_stays_between_these() and show(
            d > twist / (2 * tug), using=[d >= r / 2, r / 2 > twist / (2 * tug)]
        )


# --- F3. A shape that stays. ---


@theorem
def a_shape_has_the_margin_of_its_size_bound():
    """C1 for F3: the size s is at most (k + w) / (2 lost), and R is at most the greatest side L at
    size 1 times s. So R <= S = L (k + w) / (2 lost), and the margin is B / (4 S).

    `the_size_stays_between_the_roots_of_its_energy` gives the bound on s.
    """
    side, most = unknown("L", "m", above=0), unknown("S", "m", above=0)
    size = unknown("s")
    k, w = unknown("k", "s^-2", above=0), unknown("w", "s^-2", above=0)
    lost = unknown("lost", "s^-2", above=0)
    far = unknown("R", "m", above=0)
    with given(
        size <= (k + w) / (2 * lost),
        far <= side * size,
        most == side * (k + w) / (2 * lost),
        example=[
            size == quantity("1"),
            k == quantity("1 s^-2"),
            w == quantity("1 s^-2"),
            lost == quantity("1 s^-2"),
            side == quantity("1 m"),
            far == quantity("1 m"),
            most == quantity("1 m"),
        ],
    ):
        return (
            _shapes.the_size_stays_between_the_roots_of_its_energy()
            and _rests.at_a_turn_the_pair_keeps_back()
            and show(far <= most, using=[side * size <= side * ((k + w) / (2 * lost))])
        )


@theorem
def a_shape_never_hits():
    """C2 for F3, at all times: with spin h above 0 the size is at least (k - w) / (2 lost), above 0.

    w^2 = k^2 - 2 lost h^2 < k^2, so w < k. Every distance is the size times a fixed side, so none
    is below that times the shortest side. B2 is closed here.
    """
    k, w = unknown("k", "s^-2", above=0), unknown("w", "s^-2", above=0)
    lost, spin = unknown("lost", "s^-2", above=0), unknown("h", "s^-1", above=0)
    with given(
        w**2 == k**2 - 2 * lost * spin**2,
        example=[
            k == quantity("5 s^-2"),
            w == quantity("3 s^-2"),
            lost == quantity("2 s^-2"),
            spin == quantity("2 s^-1"),
        ],
    ):
        below = show(w < k, using=[k**2 - w**2 > 0 * k**2])
        return below and show((k - w) / (2 * lost) > 0 * k / lost)


# --- The tree, and the leaves that name theorems. ---


@dataclass(frozen=True)
class Leaf:
    """One leaf of the tree: where it is, what it says, how it is carried, and its theorem."""

    name: str
    says: str
    status: str
    theorem: str


LEAVES = (
    Leaf("J1 A", "e = j(x0): the sign of j(x0)", "P", "a_number_is_in_its_own_set_by_choosing_e"),
    Leaf("J1 C1", "E_pair >= E + e from j", "P", "leaf_c_gives_the_margin_for_a_number"),
    Leaf("J1 C1b", "T of the far body <= B / (4 R)", "P", "a_far_body_has_little_motion_at_a_turn"),
    Leaf("J1 C1c", "R <= S gives the margin B / (4 S)", "P", "the_margin_of_a_size_bound"),
    Leaf("J1 C2a", "far body 15 R / 16 from each", "P", "the_far_body_is_far_from_each_at_a_turn"),
    Leaf("J1 C2b", "E_pair < 0 beyond S1", "P", "beyond_s1_the_pair_has_energy_below_0"),
    Leaf("J1 C2c", "r >= s^2 / (2 n k)", "P", "a_pair_with_spin_does_not_hit"),
    Leaf("J1 C3", "no hit between two turns", "O", "leaf_b2_no_hit_between_the_turns"),
    Leaf(
        "J2 A", "sign of E_pair - E at x0, run", "P", "the_energy_margin_is_decided_for_each_start"
    ),
    Leaf("J2 C1", "the margin is the definition of j", "P", "leaf_c_gives_the_margin_for_a_number"),
    Leaf(
        "J2 C1d",
        "any of the three far: least B margin",
        "P",
        "whichever_body_is_far_the_pair_it_left_keeps_back_the_least_margin",
    ),
    Leaf("J2 C2", "no two near at a turn: NOHIT", "O", "leaf_c2_for_an_energy_margin"),
    Leaf("J2 C3", "no hit between two turns", "O", "leaf_b2_no_hit_between_the_turns"),
    Leaf(
        "J3 A", "spin_holds for each pair, run", "P", "the_spins_are_over_their_bounds_at_the_start"
    ),
    Leaf(
        "J3 C1", "far body within S; explicit margin", "P", "a_pair_over_its_bound_holds_the_third"
    ),
    Leaf(
        "J3 C2",
        "pair >= (1 + share) k / (4 W) apart",
        "P",
        "a_pair_over_its_bound_keeps_this_far_apart",
    ),
    Leaf("J3 C3", "no hit between two turns", "O", "leaf_b2_no_hit_between_the_turns"),
    Leaf("F1 A", "held_by_a_mirror, run", "P", "a_named_mirror_start_is_in_its_family"),
    Leaf(
        "F1 C1",
        "margin = room / 4",
        "P",
        "a_mirror_below_its_floor_has_the_margin_of_a_quarter_of_its_room",
    ),
    Leaf("F1 C2", "no hit at all times, B2 too", "P", "a_mirror_with_spin_never_hits"),
    Leaf(
        "F2 A",
        "the start is inside the curve",
        "E",
        "the_window_theorems_exist_and_the_lower_bound_is_the_mirrors",
    ),
    Leaf(
        "F2 C",
        "bounds at all times (named), no hit (P)",
        "E",
        "the_window_theorems_exist_and_the_lower_bound_is_the_mirrors",
    ),
    Leaf("F3 A", "what_happens, run", "P", "named_shapes_get_their_answer"),
    Leaf("F3 C1", "margin of the size bound", "P", "a_shape_has_the_margin_of_its_size_bound"),
    Leaf("F3 C2", "size above 0 at all times", "P", "a_shape_never_hits"),
)


@theorem
def every_leaf_names_a_theorem_in_this_file():
    """Each row of `LEAVES` names a theorem defined in this file, and a row marked O has a theorem
    that calls `sorry`."""
    body = ast.parse(Path(__file__).read_text(encoding="utf-8")).body
    defined = {n.name: ast.unparse(n) for n in body if isinstance(n, ast.FunctionDef)}
    return all(leaf.theorem in defined for leaf in LEAVES) and all(
        "sorry(" in defined[leaf.theorem] for leaf in LEAVES if leaf.status == "O"
    )


# --- A, run on the starts that the folder has. ---


def _draw(number):
    """The start of this number, the same exact start that `what_staying_map.py` made."""
    here = str(_HERE)
    sys.path.insert(0, here)
    try:
        drawn = importlib.import_module("any_start_map").draw("litmas", number)
    finally:
        sys.path.remove(here)
    return _tree.start(drawn)


def _numbers():
    """The 195 starts, with what each needs, from `data/what_staying_needs.csv`."""
    with (_HERE / "data" / "what_staying_needs.csv").open(newline="") as file:
        return [(int(row["number"]), row["what is left"]) for row in csv.DictReader(file)]


def energy_margin_sign(start):
    """The sign of E_pair - E for the pair that is nearest now, exactly.

    E_pair is the relative motion of that pair less its pull, E the energy of all three, so E_pair - E
    is the pair's relative motion less all the motion, plus the pulls of the other two pairs.
    Each pull is a square root of a fraction, and `the_tree._sign` decides the sign of such a sum
    with no rounding. Beyond S1 the nearest pair is the one that the far body left.
    """
    moving, roots = _tree._energy_parts(start.masses, start.places, start.velocities, start.g)
    pairs = ((0, 1), (0, 2), (1, 2))

    def apart(pair):
        i, j = pair
        return sum((a - b) ** 2 for a, b in zip(start.places[i], start.places[j], strict=True))

    near = min(range(3), key=lambda p: apart(pairs[p]))
    i, j = pairs[near]
    share = start.masses[i] * start.masses[j] / (start.masses[i] + start.masses[j])
    passing = sum(
        (a - b) ** 2 for a, b in zip(start.velocities[i], start.velocities[j], strict=True)
    )
    first = share * passing / 2 - moving
    others = {frozenset({q}): 1 for q in range(3) if q != near}
    return _tree._sign({_tree._ONE: first} | others, roots)


@theorem
def the_energy_margin_is_decided_for_each_start():
    """A for J2, run: the sign of E_pair - E at each of the 195 starts is an exact answer.

    The sign is -1, 0, or 1, and nothing is rounded. A start with 1 is in J2 for e = E_pair - E, and
    one with -1 or 0 is in no J2 for any e above 0. That is a fact about J2 and not about the start:
    its J may be another, for a later state.
    """
    signs = [energy_margin_sign(_draw(number)) for number, _ in _numbers()]
    return len(signs) == 195 and all(s in (-1, 0, 1) for s in signs)


@theorem
def the_spins_are_over_their_bounds_at_the_start():
    """A for J3, run: each of the 23 starts that need three spins has all three spins over their
    bound, now, and no symmetry, from the exact start. `spin_holds` asks s^2 > n (G m1 m2)^2 / (2 W)
    exactly. Each strict test gives a share above 0 for that pair, and J3 takes the least of three.
    """
    rows = [number for number, need in _numbers() if need == "three spins"]
    starts = [_draw(number) for number in rows]
    return (
        len(rows) == 23
        and all(_rests.spin_holds(s) == [0, 1, 2] for s in starts)
        and all(_rests.kept_by(s) == [] for s in starts)
        and all(s.energy_sign < 0 for s in starts)
    )


_MIRROR = [
    (1, (1, 0, 0), (0, Fraction(1, 3), 0)),
    (1, (-1, 0, 0), (0, -Fraction(1, 3), 0)),
    (Fraction(1, 10), (0, 0, 0), (0, 0, Fraction(1, 10))),
]


@theorem
def a_named_mirror_start_is_in_its_family():
    """A for F1, run: masses 1, 1, 1/10, the two at (+-1, 0, 0) with speeds (0, +-1/3, 0), the third
    at the middle with speed (0, 0, 1/10). A half turn keeps it, it has spin 4/9, and E is under the
    floor, exactly (`held_by_a_mirror`)."""
    found = _tree.held_by_a_mirror(_tree.start(_MIRROR))
    return found == (0, 1, 2, Fraction(4, 9))


_WINDOW = (
    ("for_ever_fence_named.chem.py", "the_start_is_inside"),
    ("for_ever_fence_named.chem.py", "one_start_never_parts"),
)


@theorem
def the_window_theorems_exist_and_the_lower_bound_is_the_mirrors():
    """F2, named and not run: A is `the_start_is_inside` and the bounds at all times are
    `one_start_never_parts`, both of `for_ever_fence_named`. They are defined there. They are not
    called here, as that program takes about 7 minutes and this one would take 16.

    That is STAY for the one named start. The lower bound, so no hit, is the mirror's own
    (`a_mirror_with_spin_never_hits`), at all times, as the start has spin. So B2 is closed for it.
    If a turn beyond S1 exists, the margin is that of `the_margin_of_a_size_bound` with S = 1,
    which `one_start_never_parts` gives as the greatest height of the third.
    """
    body = ast.parse((_HERE / _WINDOW[0][0]).read_text(encoding="utf-8")).body
    defined = {n.name for n in body if isinstance(n, ast.FunctionDef)}
    return all(name in defined for _, name in _WINDOW) and a_mirror_with_spin_never_hits()


@theorem
def named_shapes_get_their_answer():
    """A for F3, run: a triangle of masses 1, 2, 3 on a cube turning about (1, 1, 1) stays, and
    three of mass 1 on a line turning once a second stay."""
    triangle = _shapes.what_happens(_all_shapes._triangle(0, (1, 1, 1)), _all_shapes._G)
    line = _shapes.what_happens(_all_shapes._line(0, (0, 0, 1)), _all_shapes._G)
    return (
        triangle.verdict == "stay together for ever"
        and line.verdict == "stay together for ever"
        and triangle.least > 0 * _all_shapes._m
        and line.least > 0 * _all_shapes._m
    )


# --- The leaves, put together. ---


@theorem
def leaves_a_and_c_are_closed_but_for_b2_and_one_nohit():
    """A and C, for each J of the tree, rest on what is above, and on two open claims: B2, for all
    three kinds of J without a symmetry, and NOHIT at the turns for J2."""
    return (
        every_leaf_names_a_theorem_in_this_file()
        and a_number_is_in_its_own_set_by_choosing_e()
        and leaf_c_gives_the_margin_for_a_number()
        and a_far_body_has_little_motion_at_a_turn()
        and the_margin_of_a_size_bound()
        and the_far_body_is_far_from_each_at_a_turn()
        and beyond_s1_the_pair_has_energy_below_0()
        and a_pair_with_spin_does_not_hit()
        and whichever_body_is_far_the_pair_it_left_keeps_back_the_least_margin()
        and a_pair_over_its_bound_holds_the_third()
        and a_pair_over_its_bound_keeps_this_far_apart()
        and a_mirror_below_its_floor_has_the_margin_of_a_quarter_of_its_room()
        and a_mirror_with_spin_never_hits()
        and a_shape_has_the_margin_of_its_size_bound()
        and a_shape_never_hits()
        and the_energy_margin_is_decided_for_each_start()
        and the_spins_are_over_their_bounds_at_the_start()
        and a_named_mirror_start_is_in_its_family()
        and the_window_theorems_exist_and_the_lower_bound_is_the_mirrors()
        and named_shapes_get_their_answer()
        and leaf_b2_no_hit_between_the_turns()
        and leaf_c2_for_an_energy_margin()
    )


def table():
    """The leaves with their status, the counts, and A as run on the starts."""
    lines = []
    for leaf in LEAVES:
        lines += textwrap.wrap(
            f"{leaf.name:7} {leaf.status}  {leaf.says}", 92, subsequent_indent=" " * 12
        )
    kinds = {k: sum(1 for leaf in LEAVES if leaf.status == k) for k in ("P", "E", "O")}
    claims = {leaf.theorem for leaf in LEAVES if leaf.status == "O"}
    lines.append(
        f"{len(LEAVES)} rows: {kinds['P']} proved, {kinds['E']} named in another program,"
        f" {kinds['O']} open, in {len(claims)} claims"
    )
    signs = [energy_margin_sign(_draw(number)) for number, _ in _numbers()]
    lines.append(
        f"A for J2 at x0, of {len(signs)} starts: {signs.count(1)} above 0,"
        f" {signs.count(0)} at 0, {signs.count(-1)} below 0"
    )
    return "\n".join(lines)


# Prints:
#
#     J1 A    P  e = j(x0): the sign of j(x0)
#     J1 C1   P  E_pair >= E + e from j
#     J1 C1b  P  T of the far body <= B / (4 R)
#     J1 C1c  P  R <= S gives the margin B / (4 S)
#     J1 C2a  P  far body 15 R / 16 from each
#     J1 C2b  P  E_pair < 0 beyond S1
#     J1 C2c  P  r >= s^2 / (2 n k)
#     J1 C3   O  no hit between two turns
#     J2 A    P  sign of E_pair - E at x0, run
#     J2 C1   P  the margin is the definition of j
#     J2 C1d  P  any of the three far: least B margin
#     J2 C2   O  no two near at a turn: NOHIT
#     J2 C3   O  no hit between two turns
#     J3 A    P  spin_holds for each pair, run
#     J3 C1   P  far body within S; explicit margin
#     J3 C2   P  pair >= (1 + share) k / (4 W) apart
#     J3 C3   O  no hit between two turns
#     F1 A    P  held_by_a_mirror, run
#     F1 C1   P  margin = room / 4
#     F1 C2   P  no hit at all times, B2 too
#     F2 A    E  the start is inside the curve
#     F2 C    E  bounds at all times (named), no hit (P)
#     F3 A    P  what_happens, run
#     F3 C1   P  margin of the size bound
#     F3 C2   P  size above 0 at all times
#     25 rows: 19 proved, 2 named in another program, 4 open, in 2 claims
#     A for J2 at x0, of 195 starts: 195 above 0, 0 at 0, 0 below 0
@main
def show_the_leaves():
    """Each leaf of A and C, and A run on the 195 starts."""
    print(table())
