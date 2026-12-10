"""Spin one half: a measurement along any axis finds only up or down.

A state holds an amplitude for up and one for down, along a fixed axis called zero. Other
axes are named by their angle from it, in radians, within one plane.
"""

from itertools import product as _product

from chemlean import *

_superposition = use("superposition")
_half = exact("1/2")

up = {"up": amplitude(1), "down": amplitude(0)}
down = {"up": amplitude(0), "down": amplitude(1)}


def pointing(angle):
    """The state that is surely found up along the axis at this angle."""
    return {"up": amplitude(cos(_half * angle)), "down": amplitude(sin(_half * angle))}


def opposite(angle):
    """The state that is surely found down along that axis."""
    return {"up": amplitude(-sin(_half * angle)), "down": amplitude(cos(_half * angle))}


def _must_be_complete(state):
    if not _superposition.state_is_complete(state):
        total = sum(_superposition.chances(state).values())
        raise ChemError(
            f"the chances add up to {total}, not 1; use normalized(state) from `superposition`"
        )


def measure(state, angle):
    """The chances of finding up and down along an axis. Afterwards the spin points that way."""
    _must_be_complete(state)
    return {
        "up": _superposition.overlap(pointing(angle), state).probability,
        "down": _superposition.overlap(opposite(angle), state).probability,
    }


@law
def half_angle(chance_up, angle):
    """A spin is found up, at an angle from its own axis, with chance cos^2(angle / 2)."""
    return agrees(chance_up, cos(_half * angle) ** 2)


# Two spins that are always opposite, though neither has a direction of its own.
singlet = {
    ("up", "down"): amplitude(1 / sqrt(2)),
    ("down", "up"): amplitude(-1 / sqrt(2)),
}


def measure_pair(state, first_angle, second_angle):
    """The chances of each pair of results when the two spins are measured along two axes."""
    _must_be_complete(state)
    results = {}
    for first, a in (("up", pointing), ("down", opposite)):
        for second, b in (("up", pointing), ("down", opposite)):
            one, two = a(first_angle), b(second_angle)
            found = sum(
                one[i].conjugate * two[j].conjugate * size for (i, j), size in state.items()
            )
            results[first, second] = found.probability
    return results


def correlation(state, first_angle, second_angle):
    """The average product of the results: 1 if always alike, -1 if always opposite."""
    return sum(
        chance if first == second else -chance
        for (first, second), chance in measure_pair(state, first_angle, second_angle).items()
    )


def chsh(correlate, first_angles, second_angles):
    """The Clauser-Horne-Shimony-Holt sum, over two axes for each spin."""
    (a, a2), (b, b2) = first_angles, second_angles
    return correlate(a, b) - correlate(a, b2) + correlate(a2, b) + correlate(a2, b2)


@law
def local_limit(total):
    """If each result were fixed in advance and locally, the CHSH sum would be at most 2 (Bell).

    Experiments break this limit, as quantum mechanics says they should.
    """
    return agrees(abs(total), 2) or abs(total) < 2


@law
def quantum_limit(total):
    """No quantum state takes the CHSH sum beyond 2 sqrt(2) (Tsirelson)."""
    most = 2 * sqrt(2)
    return agrees(abs(total), most) or abs(total) < most


_best = ((0, pi / 2), (pi / 4, 3 * pi / 4))


@theorem
def a_spin_at_right_angles_is_a_coin_toss():
    return agrees(measure(up, pi / 2)["up"], _half)


@theorem
def the_half_angle_rule_holds():
    return all(half_angle(measure(up, angle)["up"], angle) for angle in (0, 1, 2, 3))


@theorem
def a_full_turn_flips_the_sign_of_the_state():
    """The sign has no effect on one spin alone, so the chances stay the same."""
    turned = pointing(2 * pi)
    return agrees(turned["up"].re, -1) and agrees(measure(turned, 1)["up"], measure(up, 1)["up"])


@theorem
def the_pair_is_always_opposite_along_any_shared_axis():
    return all(agrees(correlation(singlet, angle, angle), -1) for angle in (0, 1, 2))


@theorem
def no_fixed_answers_go_beyond_two():
    """Try every way to fix the four answers in advance."""
    totals = [a * b - a * b2 + a2 * b + a2 * b2 for a, a2, b, b2 in _product((1, -1), repeat=4)]
    return max(abs(total) for total in totals) == 2


@theorem
def entangled_spins_break_the_local_limit():
    total = chsh(lambda a, b: correlation(singlet, a, b), *_best)
    return not local_limit(total) and quantum_limit(total) and agrees(abs(total), 2 * sqrt(2))


@theorem
def both_limits_are_sharp():
    return (
        local_limit(exact(-2))
        and not local_limit(exact("2.001"))
        and not quantum_limit(exact("2.829"))
    )
