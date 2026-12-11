"""Facts about motion that hold for every mass, distance, and speed.

The numbers below are unknown, so each theorem is a proof and not a test of some cases. The gravity
is that of the library, which knows nothing about energy or about escape.
"""

from chemlean import *

_raw = use("interacting_bodies")

_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_far, _speed = unknown("R", "m"), unknown("v", "m/s")


def _body(name):
    """Something with any mass, at any place in space, with any speed."""
    return _raw.body(
        unknown(f"m{name}", "kg", above=0),
        [unknown(f"{way}{name}", "m") for way in "xyz"],
        [unknown(f"{way}{name}'", "m/s") for way in "xyz"],
    )


def _apart(one, other):
    return sqrt(sum((a - b) ** 2 for a, b in zip(one.place, other.place, strict=True)))


@theorem
def three_bodies_keep_their_energy():
    """While no two meet, their energy of motion and the energy stored by gravity add up the same."""
    a, b, c = bodies = [_body(name) for name in "abc"]
    pairs = [(a, b), (a, c), (b, c)]
    pull = _raw.gravity(_strength)
    with given(*(_apart(one, other) > 0 for one, other in pairs)):
        rates = []
        for one in bodies:
            pulls = [pull(one, other) for other in bodies if other is not one]
            for place, speed, *forces in zip(one.place, one.velocity, *pulls, strict=True):
                rates += [(place, speed), (speed, sum(forces) / one.mass)]
        stored = sum(_strength * x.mass * y.mass / _apart(x, y) for x, y in pairs)
        return show(change(_raw.energy_of_motion(bodies) - stored, rates) == 0)


@theorem
def faster_than_escape_speed_is_for_ever():
    """Straight up from a planet of any mass. It starts at any distance, with v^2 above 2 G M / R.

    What v^2 has to spare is at least c, so the speed never falls to any w with w^2 below c.
    """
    planet = unknown("M", "kg", above=0)
    start, slowest = unknown("start", "m", above=0), unknown("w", "m/s", above=0)
    spare = unknown("c", "m^2 s^-2")
    with given(spare > slowest**2, _far > 0):
        return lasts(
            [(_far, _speed), (_speed, -_strength * planet / _far**2)],
            always=[_speed > slowest, _far > start / 2],
            never_falls=[_far >= start, _speed**2 - 2 * _strength * planet / _far >= spare],
        )


# Prints:
#
#     If x = 0, then x^2 > 0 fails:
#     'x^2 > 0' does not hold in every case: it fails for x = 0
@main
def say_where_a_claim_fails():
    x = unknown("x")
    print("If x = 0, then x^2 > 0 fails:")
    try:
        show(x**2 > 0)
    except ChemError as error:
        print(error)
