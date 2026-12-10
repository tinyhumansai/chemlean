"""The first pictures of black holes: a ring of light around a shadow (2019 and 2022).

A black hole gives off no light, but the gas around it does. Light that comes too close is caught,
and light that just gets away is bent around the hole. So a dark disc should appear inside a bright
ring, about five times wider than the hole's own radius in units of G M / c^2, whatever it weighs.

Eight radio telescopes, as far apart as the Earth is wide, looked at two holes in April 2017. One
is in the galaxy M87, and the other, 1500 times lighter and 2000 times closer, is in the middle of
our own (Event Horizon Telescope, ApJL 875, L1, 2019, and ApJL 930, L12, 2022).

Here light is followed backwards, from each point of a picture to where it came from, as Luminet did
in 1979. The picture shows a thin disc of gas seen nearly from its edge. The gas of the real ones is
thick and stormy, so only the size of the ring is compared and not how it looks.
"""

from chemlean import *

accretion = use("accretion")
expansion = use("expansion")
orbits = use("orbits")
paths = use("black_hole_paths")
simulation = use("simulation")
c = use("constants").speed_of_light

# Distances are in units of G M / c^2 from here on. The disc goes from its last orbit to 20.
inner, outer = 6, 20
seen_from = exact(80) * pi / 180  # How far we are from looking straight down on it.
tilt, flat = (simulation.middle(f(seen_from)).value for f in (sin, cos))


def rough_angle(right, up):
    """The angle from the direction `right` to a point, from 0 to pi, for `up` above zero."""
    return simulation.middle(use("calculus").arccosine(right / sqrt(right**2 + up**2))).value


# All light with the same aim moves alike, so each path is followed once and used all round.
rays = {aim: paths.light_path(aim) for aim in (exact(n) / 2 for n in range(1, 47))}


def where_it_meets(aim, angle):
    """How far out a ray is when it has gone round by this angle, or None if it never is."""
    ray = rays[min(rays, key=lambda known: abs(known - aim))]
    for (near, _, before, _), (nearer, _, after, _) in zip(ray[:-1], ray[1:], strict=True):
        if before <= angle < after:
            found = near + (nearer - near) * (angle - before) / (after - before)
            return 1 / found if found > 0 else None
    return None


def light_from(distance, right):
    """How bright the disc looks there. Gas that comes towards us looks brighter (Doppler).

    Light loses energy on its way out too. What arrives falls as the fourth power of both.
    """
    if distance is None or not inner < distance < outer:
        return exact(0)
    glow = (1 - sqrt(inner / distance)) / distance**3
    slowing = sqrt(1 - 3 / distance) / (1 + right * tilt / sqrt(distance**3))
    return simulation.middle(glow * slowing**4).value


def look(right, up):
    """The light that arrives at a point of the picture, from over the hole or from below it."""
    aim = simulation.middle(sqrt(right**2 + up**2)).value
    # The ray meets the disc after this angle, and again half a turn later.
    first = rough_angle(-up * tilt / aim, flat)
    for angle in (first, first + simulation.middle(pi).value):
        light = light_from(where_it_meets(aim, angle), right)
        if light:
            return light
    return exact(0)


columns = [exact(2 * n + 1) / 4 * exact("1.3") for n in range(-32, 32)]
rows = [exact(2 * n + 1) / 2 * exact("1.3") for n in range(7, -7, -1)]
picture = [[look(right, up) for right in columns] for up in rows]
