"""One of the three tests says yes some day, when E > 0 and no two bodies are ever within d.

A part of `general_theorem.chem.py`: the open step of `above_zero_energy_someone_leaves`. In
the setting here two things are fixed. The masses, G, and d are above 0. And no distance r_ij
is below d, at any time from 0 on, as a hit ends the motion. That makes every pull at most
G m / d^2, and every speed at most V, with V^2 = 2 (E + U_max) / m_least, by `speeds_are_bounded`.

**What is shown, and what is not.** The size, the speeds, the pulls of far bodies, and the
test that a bound pair has to pass are shown below, for every case. What is not shown is one
fact of the textbook, `each_place_is_a_speed_times_time`. Everything after it is a short
argument that is joined by reading, which `a_test_says_yes_some_day` lists step by step.

**Why not more.** The brief was to show that the pair that is close cannot change over and
over. This is what was found. It cannot be shown here, and d does not help.

1. Take s small and the phases "all distances above s t / 4" (far) and "one distance below
   s t" (close). The widest distance is at least a t, so for s below a / 3 at most one
   distance is below s t, and the other two are above (a - s) t, by `the_two_far_ones_are_far`.
   A far body pulls at most K / t^2, so its speed moves by at most K / t0 after t0, by
   `a_pull_of_at_most_K_over_t_squared_moves_the_speed_by_at_most_K_over_t`.
2. A change of the close pair means a body goes from the near of one to the near of
   another. At a time between, all three are far (continuity, at most one is near). So every
   change goes through a far phase.
3. In a far phase all speeds are almost fixed, and so r / t cannot fall by more than K / t1
   after it did not fall at t1, by `a_ratio_that_does_not_fall_does_not_fall_much`. So a pair that
   leaves the close phase upward does not come back by sinking slowly. All three pairs can be
   followed this way, and the close phase of a pair ends for good, or it never ends.
4. What is left is a body that leaves the pair, flies free, and comes near the third, with
   a flyby, again and again. Each flyby needs the straight line of the two to pass within
   about d of each other, at a time t_k that grows. The speed of the flyby sets the angle of
   the line after it, so a chain of such flybys is a chain of aims that gets finer as t_k
   grows. **Nothing here, and nothing about d, shuts it out.** A flyby at distance d or more
   is allowed. What shuts it out is Marchal and Saari (1976), through the sum of the
   energy of the pair and the time. So the direct argument was not found, and the theorem
   of the textbook stays as the one `sorry`, in its smallest form that gives the rest.

**Joined by hand,** by reading, and all in `a_test_says_yes_some_day`:

- that the unknowns of `lasts` here are the quantities of the three bodies. The time t has
  the rate 1, and K / t is the same as the 1 / t of a pull that falls like t^-2;
- the vector facts: the speeds and places are taken one coordinate at a time, with
  |a_k| at most the size of the pull, and the sums of the three coordinates for the lengths;
- the limits, which the prover does not have: a speed with a change of at most K / t0 after
  t0 is a Cauchy sequence, so it has a limit, and `x / t` tends to that limit;
- that the code of the three tests computes the formulas that are named for them.
"""

from fractions import Fraction  # noqa: F401  (used by the join below)

from chemlean import *

_parting = use("for_ever_parting")

# --- 1. The size of the three grows like t^2, and so does the widest distance. ---

_t = unknown("t", "s")
_i, _j = unknown("I", "kg m^2"), unknown("I'", "kg m^2/s")
_u, _du = unknown("U", "kg m^2 s^-2"), unknown("U'", "kg m^2 s^-3")
_e = unknown("E", "kg m^2 s^-2", above=0)
_j0, _i0 = unknown("I' at the start", "kg m^2/s"), unknown("I at the start", "kg m^2")
_t0 = unknown("t at the start", "s")


@theorem
def the_size_grows_like_time_squared():
    """With I the sum of m_i |x_i|^2 / 2 and E = T - U, I'' = 2 T - U = 2 E + U, so I'' >= 2 E.

    That is a fact of the energy, and not of this motion, as T = E + U. So from the start
    I' - 2 E t does not fall, and I - E t^2 - (I' - 2 E t) t at the start does not fall. U is the
    sum of G m_i m_j / r_ij, at least 0. E does not change, as the energy is kept.
    """
    with given(_u >= 0 * _u):
        return lasts(
            [(_t, quantity("1")), (_i, _j), (_j, 2 * _e + _u), (_u, _du)],
            always=[],
            never_falls=[
                _j - 2 * _e * _t >= _j0 - 2 * _e * _t0,
                _i - _e * _t**2 - (_j0 - 2 * _e * _t0) * _t
                >= _i0 - _e * _t0**2 - (_j0 - 2 * _e * _t0) * _t0,
            ],
            throughout=[_u >= 0 * _u],
        )


@theorem
def the_size_is_above_half_E_t_squared_in_the_end():
    """From I >= E t^2 + c t + e on, with p and q above -c and -e, I >= E t^2 / 2 once t is great.

    Great is: E t >= 4 p and E t^2 >= 4 q. Here c = I' - 2 E t and e come from the start, as in
    `the_size_grows_like_time_squared`, so p and q can be taken from the start alone.
    """
    big, slope, rest = unknown("I", "kg m^2"), unknown("c", "kg m^2/s"), unknown("e", "kg m^2")
    p, q = unknown("p", "kg m^2/s", above=0), unknown("q", "kg m^2", above=0)
    with given(
        _t > 0,
        big >= _e * _t**2 + slope * _t + rest,
        p >= -slope,
        q >= -rest,
        _e * _t >= 4 * p,
        _e * _t**2 >= 4 * q,
    ):
        return show(big >= _e * _t**2 / 2, using=[(_e * _t - 4 * p) * _t >= 0])


_w = [unknown(f"n{k}", "kg", above=0) for k in (1, 2, 3)]
_r = [unknown(f"r{k}", "m", above=0) for k in (1, 2, 3)]
_far = unknown("R", "m", above=0)


@theorem
def the_widest_distance_grows_at_least_like_time():
    """I = the sum of n_k r_k^2 with n_k = m_i m_j / (2 M), the centre of mass at rest at 0.

    So I is at most W R^2, for W the sum of the n_k and R the widest r_k. With I >= E t^2 / 2
    that is W R^2 >= E t^2 / 2, so R is at least a t, with a^2 = E / (2 W).
    """
    size = sum(n * r**2 for n, r in zip(_w, _r, strict=True))
    total = sum(_w)
    with given(*[_far >= r for r in _r], _e * _t**2 / 2 <= size):
        return show(
            2 * total * _far**2 >= _e * _t**2,
            using=[(_far**2 - r**2) * n >= 0 for n, r in zip(_w, _r, strict=True)],
        )


# --- 2. The speeds are at most V, and a far body pulls at most K / t^2. ---

_m = [unknown(f"m{k}", "kg", above=0) for k in (1, 2, 3)]
_speed = [unknown(f"v{k}", "m/s") for k in (1, 2, 3)]
_pull = [unknown(f"G m m' of {k}", "kg m^3 s^-2", above=0) for k in (1, 2, 3)]
_least = unknown("d", "m", above=0)


@theorem
def speeds_are_bounded():
    """T = E + U and U <= (the sum of G m m') / d, as no distance is below d. So m_i v_i^2 <= 2 T.

    With V_i^2 = 2 (E + that sum / d) / m_i, no body is faster than V_i at any time. That is
    also a bound on the relative speed of two, 2 V, which is used for the forces that change slowly.
    """
    moving, pull = unknown("T", "kg m^2 s^-2"), unknown("U", "kg m^2 s^-2")
    with given(
        *[r >= _least for r in _r],
        moving == sum(m * v**2 / 2 for m, v in zip(_m, _speed, strict=True)),
        pull == sum(g / r for g, r in zip(_pull, _r, strict=True)),
        moving == _e + pull,
    ):
        wide = [show(g / r <= g / _least, using=[g * (r - _least) >= 0]) for g, r in zip(_pull, _r, strict=True)]
        ends = [
            show(
                m * v**2 <= 2 * (_e + sum(_pull) / _least),
                using=[w * w >= 0 for w in _speed],
            )
            for m, v in zip(_m, _speed, strict=True)
        ]
        return all(wide) and all(ends)
