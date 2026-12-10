"""How light and bodies move close to a black hole, followed step by step.

Far from a black hole things move as Newton said. Close to it light can go round in circles, no
orbit holds, and at last every way leads in. Here a thing is sent on its way and followed, and the
size of the shadow, the last orbit, and the time to fall come out.

G = c = 1 here, and the mass of the hole is 1. So a distance of 1 is G M / c^2, which is 1.48 km
for the Sun, and a time of 1 is G M / c^3. `turn` is the turn of the hole, from 0 to 1. Everything
stays over the equator. A path against the turn has a negative `turning` or a `way` of -1.
"""

from chemlean import *

_calculus = use("calculus")
_constants = use("constants")
_c = _constants.speed_of_light
_curved = use("curved_spacetime")
_einstein = use("einstein_equations")
_expansion = use("expansion")
_holes = use("rotating_black_holes")
_orbits = use("orbits")
_simulation = use("simulation")
_mas = _curved.arcsecond / 1000
_STEPS = 64
"""How many steps it takes to go once round by one radian, far out."""

_EHT = "Event Horizon Telescope, ApJL 930, L12 (2022)"
_GRAVITY = "GRAVITY Collaboration, A&A 647, A59 (2021)"


def _rules(energy, turning, weight, turn):
    """What steers a thing: how fast its nearness speeds up, and how fast its angle changes.

    `weight` is 1 for a body, whose energy and turning are then per mass, and 0 for light.
    """
    sideways = turning - turn * energy
    by_near = -2 * energy * turn * sideways - turn**2 * weight - sideways**2

    def speeding(near):
        return weight + by_near * near + 3 * sideways**2 * near**2

    def rounding(near):
        left = 1 - 2 * near + turn**2 * near**2
        return sideways + turn * (energy - turn * sideways * near**2) / left

    return speeding, rounding


def follow(near, pace, energy, turning, weight, turn=0):
    """Every later state of a thing near a black hole, for as long as they are asked for.

    A state is `(near, pace, angle, clock)`. `near` is 1 / distance, so 0 is endlessly far away,
    and `pace` is how fast it grows. `clock` is the time on a watch that the thing carries. Steps
    get shorter close to the hole, and nothing special happens at the edge.

    The angle is the one seen from far away. For a hole that turns, it winds up without end at the
    edge, so stop before that.
    """
    speeding, rounding = _rules(energy, turning, weight, turn)
    size = sqrt((turning - turn * energy) ** 2 + weight)
    step = _simulation.middle(1 / (size * _STEPS))

    def rule(state):
        now, speed, _, _ = state
        clock = 1 / now**2 if weight else exact(0)
        return speed, speeding(now), rounding(now), clock

    state = tuple(_simulation.middle(x) for x in (near, pace, exact(0), exact(0)))
    while True:
        yield state
        state = _simulation.follow(rule, state, step, 1)[-1]


def edge(turn):
    """How far out the edge of the hole is, from which nothing returns."""
    return _holes.horizon(1, turn)


def light_path(aim, turn=0):
    """Send light in from far away and follow it, until it has left again or is nearly at the edge.

    `aim` is how far it would pass from the middle if it went straight.
    """
    if aim == 0:
        raise ChemError("light that is sent at the middle has no angle to follow")
    stop = _simulation.middle(exact("0.95") / edge(turn))
    path = []
    for state in follow(exact(0), exact(1), exact(1), aim, 0, turn):
        path.append(state)
        if state[0] < 0 or state[0] > stop:
            return path


def is_caught(aim, turn=0):
    """Whether light with this aim falls in."""
    return light_path(aim, turn)[-1][0] > 0


def bend(aim, turn=0):
    """The angle by which light is turned when it passes, in radians."""
    *_, (near, _, before, _), (beyond, _, after, _) = light_path(aim, turn)
    if beyond > 0:
        raise ChemError("this light falls in, so it has no way out")
    # It left during the last step. In a straight line it would have gone round by pi.
    return abs(before + (after - before) * near / (near - beyond)) - pi


def _between(inside, outside, falls, rounds=18):
    """Close in on the border between what falls in and what does not."""
    for _ in range(rounds):
        middle = (inside + outside) / 2
        inside, outside = (middle, outside) if falls(middle) else (inside, middle)
    return (inside + outside) / 2


def _fire_light_at_it(turn, way):
    """Fire light past the hole, closer and closer, until one ray falls in."""
    return _between(exact(1), exact(8), lambda aim: is_caught(way * aim, turn))


def _one_way_or_the_other(turn, way):
    """The turn is from 0 up to, but not including, 1, and the way is 1 or -1."""
    return 0 <= turn < 1 and way in (1, -1)


@reduction(
    of=_fire_light_at_it,
    when=_one_way_or_the_other,
    tried=[(exact(0), 1), (exact("3/5"), 1), (exact("3/5"), -1), (exact("9/10"), 1)],
    within=exact("0.0001"),
)
def shadow_edge(turn, way):
    """Light that passes closer than this is caught. For a still hole it is the root of 27.

    `way` is 1 for light that goes round with the hole, which may come closer, and -1 against it.
    """
    third = _calculus.arccosine(-way * turn) / 3
    return 6 * cos(third) - way * turn


def circle(distance, turn=0):
    """The energy and turning, per mass, of a body on a circle. With a negative turn it goes against."""
    root = sqrt(distance)
    below = sqrt(1 - 3 / distance + 2 * turn / root**3)
    turning = root * (1 - 2 * turn / root**3 + turn**2 / distance**2) / below
    return _holes.orbit_energy(distance, turn), turning


def holds(distance, turn=0, nudge=exact("1/1000")):
    """Put a body on a circle, nudge it inwards, and see whether it comes back or falls in."""
    near = 1 / distance
    for now, pace, *_ in follow(near, near * nudge, *circle(distance, turn), 1, turn):
        if pace < 0:
            return True
        if now > near * exact("1.3"):
            return False


def _nudge_circles(turn, way):
    """Put bodies on circles, nudge each inwards, and find the smallest circle that holds."""
    return _between(
        shadow_edge(0, 1) / 4 if turn else exact(4),
        exact(10),
        lambda distance: not holds(distance, way * turn),
        rounds=10,
    )


def _cube_root(x):
    return exp(log(x) / 3)
