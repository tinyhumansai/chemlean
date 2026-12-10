"""The first pictures of black holes: a ring of light around a shadow (2019 and 2022).

A black hole gives off no light, but the gas around it does. Light that comes too close is caught,
and light that just gets away is bent around the hole. So a dark disc should appear inside a bright
ring, about five times wider than the hole's own radius in units of G M / c^2, whatever it weighs.

Eight radio telescopes, as far apart as the Earth is wide, looked at two holes in April 2017. One
is in the galaxy M87, and the other, 1400 times lighter and 2000 times closer, is in the middle of
our own (Event Horizon Telescope, ApJL 875, L1, 2019, and ApJL 930, L12, 2022).

Here light is followed backwards, from each point of a picture to where it came from, as Luminet did
in 1979. The picture shows a thin disc of gas seen nearly from its edge. The gas of the real ones is
thick and stormy, so only the size of the ring is compared and not how it looks.
"""

from itertools import pairwise

from chemlean import *

constants = use("constants")
expansion = use("expansion")
holes = use("rotating_black_holes")
orbits = use("orbits")
paths = use("black_hole_paths")
simulation = use("simulation")
c = constants.speed_of_light
arcsecond = use("curved_spacetime").arcsecond


def plain(x):
    """The middle of a number, as an estimate without a bound."""
    found = simulation.middle(x)
    return found.value if isinstance(found, Quantity) else found


# Distances are in units of G M / c^2 from here on. The disc goes from its last orbit to 20.
inner, outer = plain(paths.last_orbit(0, 1)), exact(20)
seen_from = 80 * pi / 180  # How far we are from looking straight down on the disc.
tilt = plain(sin(seen_from))

# All light with the same aim moves alike, so each path is followed once and used all round. It is
# kept as how near the light is, and the cosine of how far round it has gone.
rays = [
    [(near, plain(cos(angle)), angle < pi) for near, _, angle, _ in paths.light_path(exact(n) / 2)]
    for n in range(1, 47)
]


def where_it_meets(ray, cosine, at_first):
    """How far out a ray is when it has gone round this far, in its first half turn or the next."""
    for (near, before, _), (nearer, after, half) in pairwise(ray):
        if half == at_first and min(before, after) <= cosine <= max(before, after):
            found = near + (nearer - near) * (cosine - before) / (after - before)
            return 1 / found if found > 0 else None
    return None


def light_from(distance, right):
    """How bright the disc looks there. Gas that comes towards us looks brighter (Doppler).

    Light also loses energy on its way out. What arrives goes as the fourth power of both. How much
    the disc shines at each distance is as in `accretion`.
    """
    glow = (1 - sqrt(inner / distance)) / distance**3
    changed = sqrt(1 - 3 / distance) / (1 + right * tilt / sqrt(distance) ** 3)
    return plain(glow * changed**4)


def look(right, up):
    """The light that arrives at a point of the picture."""
    aim = plain(sqrt(right**2 + up**2))
    ray = rays[min(int(2 * aim + exact("1/2")), len(rays)) - 1]
    # The disc is first met when the ray has gone round this far, and again half a turn later.
    cosine = -up * tilt / aim / plain(sqrt(cos(seen_from) ** 2 + (up * tilt / aim) ** 2))
    for at_first, wanted in ((True, cosine), (False, -cosine)):
        distance = where_it_meets(ray, wanted, at_first)
        if distance and inner < distance < outer:
            return light_from(distance, right)
    return exact(0)


columns = [exact(2 * n + 1) * exact("0.35") for n in range(-32, 32)]
rows = [exact(2 * n + 1) * exact("0.7") for n in range(5, -6, -1)]
picture = [[look(right, up) for right in columns] for up in rows]
brightest = max(max(row) for row in picture)


def across(mass_, distance):
    """How wide the shadow is, in millionths of an arcsecond, for suns and parsecs."""
    pull = mass_ * orbits.sun.pull
    return paths.shadow_across(pull, distance * expansion.parsec) / arcsecond * 1_000_000


# M87: the mass was in dispute before the picture. Motions of stars gave 6.2 (+1.1, -0.6) billion
# suns and those of gas 3.5 (+0.9, -0.3), both for 16.8 million parsecs (ApJL 875, L1, section 2).
by_stars = across(exact("6.2e9"), exact("16.8e6"))
by_gas = across(exact("3.5e9"), exact("16.8e6"))
ring = exact(42), exact(3)  # As seen, with its standard error.

# Our galaxy: from stars that circle the hole (GRAVITY, A&A 647, A59, 2021).
ours = across(exact("4.297e6"), exact("8274.9"))
our_ring = exact("51.8"), exact("2.3")  # ApJL 930, L12, table 1.


@theorem
def a_shadow_is_wider_than_the_hole():
    """Light is caught from 2.6 times as far out as the edge of the hole, where it could return."""
    ratio = paths.shadow_edge(0, 1) / holes.horizon(1, 0)
    return exact("2.59") < ratio < exact("2.60")


@theorem
def turning_hardly_changes_the_shadow():
    """One side moves in and the other out. At nine tenths of full turn the width changes by 7%.

    So the size of the ring tells the mass, although nobody knows how fast these holes turn.
    """
    turned = sum(paths.shadow_edge(exact("9/10"), way) for way in (1, -1))
    return exact("0.93") < turned / (2 * paths.shadow_edge(0, 1)) < 1


@theorem
def the_ring_of_our_own_hole_has_the_size_that_its_stars_foretold():
    """Nothing in the forecast comes from the picture."""
    seen, error = our_ring
    return abs(ours - seen) < error


@theorem
def the_picture_of_m87_sided_with_the_stars():
    """Stars foretold 38(6), and gas 21(5). The ring of 42(3) fits the first, not the second."""
    seen, error = ring
    return abs(by_stars - seen) < 2 * error and seen > exact("1.9") * by_gas


@theorem
def two_holes_1400_times_apart_in_mass_cast_the_same_shadow():
    """Measured in units of G M / c^2, both rings are 10 to 12 wide, and theory says 10.4.

    Gravity has no scale of its own. The ring need not match the shadow exactly, as it is made by
    gas around it.
    """
    wide = 2 * paths.shadow_edge(0, 1)
    ratios = [wide * seen / told for (seen, _), told in ((ring, by_stars), (our_ring, ours))]
    return all(10 < ratio < 12 for ratio in ratios)


@theorem
def the_middle_of_the_picture_is_dark():
    """No light comes from well inside the shadow, above the part of the disc that is in front."""
    return all(look(exact(right), exact(2)) == 0 for right in (-2, -1, 1, 2))


@theorem
def the_side_that_comes_towards_us_is_brighter():
    left, right = look(exact(-8), exact("0.7")), look(exact(8), exact("0.7"))
    return left > 10 * right > 0


# Prints:
#
#                      +++************++++++++++=====
#                    ++****######*+      ==++++++======
#                 ++****#####%*              -=++=========
#              *****####%%%%%*                -==============
#         ******#####%%%@@@%                    -================-
#       *****####%%%%@@@@@@#  +              =  :-================--
#        ******######%%%%%%%%##              -===================--
#              +********************+*++++++++++=============
#                          +*##+++  =  =  ====++=
#                           +###            =++=
#                            +***#*+++===+++++=
#
#     width in millionths of an arcsecond   foretold   seen
#     our own galaxy, from its stars            53.3   51.8 +- 2.3
#     M87, if the stars are right               37.9   42 +- 3
#     M87, if the gas is right                  21.4   42 +- 3
#
@main
def look_at_the_hole():
    shades = " .:-=+*#%@"
    for row in picture:
        # The eye sees equal ratios as equal steps, so faint parts are lifted.
        lifted = [sqrt(sqrt(light / brightest)) if light else exact(0) for light in row]
        print("".join(shades[int(10 * plain(x) * exact("0.999"))] for x in lifted).rstrip())
    print()
    print("width in millionths of an arcsecond   foretold   seen")
    print(f"our own galaxy, from its stars        {float(ours.value):>8.1f}   51.8 +- 2.3")
    print(f"M87, if the stars are right           {float(by_stars.value):>8.1f}   42 +- 3")
    print(f"M87, if the gas is right              {float(by_gas.value):>8.1f}   42 +- 3")
