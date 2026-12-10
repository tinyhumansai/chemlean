"""Two photons meet at a half-silvered mirror, and leave together (Hong, Ou, and Mandel, 1987).

A crystal turned single photons of ultraviolet light into pairs. One photon of each pair came to a
mirror from each side. If photons were like coins, they would leave on different sides half of the
time. But if they arrive at the same moment, nobody can say whether both passed or both were
reflected. These two ways cancel, and the photons leave on the same side.

By moving the mirror, the two were made to arrive one after the other, and the pairs of clicks came
back. The width of that dip measured a time of 50 fs, though no detector is faster than 100 ps.
All measured numbers are from Phys. Rev. Lett. 59, 2044 (1987).
"""

from chemlean import *

constants = use("constants")
light = use("quantum_light")

c = constants.speed_of_light

# The filters in front of the detectors let a band of about 5e12 Hz pass.
band = 2 * pi * quantity("5e12 Hz")
# They measured how much the mirror reflects for each part that it lets pass.
reflected_for_passed = exact("0.95")
passed = 1 / (1 + reflected_for_passed)


def alike(moved):
    """How like each other two photons are, if the mirror is moved this far. 1 is fully.

    Their colors are spread like a bell around half of the ultraviolet one, and are opposite for the
    two, as they share one energy. It is the share of the wave of one that meets that of the other.
    """
    return exp(-((band * moved / c) ** 2) / 2)


def chance_apart(moved):
    """The chance that the two leave on different sides, from adding photons to beams."""
    return light.alike(alike(moved), passed)


def color_by_color(moved, steps=60):
    """The same, for one pair of colors at a time, where only the two ways are added.

    If one photon is bluer by some frequency, the other is redder by as much. Moving the mirror
    turns the way in which both pass against that in which both are reflected, by twice that
    frequency times the delay.
    """
    total, weights = exact(0), exact(0)
    for k in range(-steps, steps + 1):
        bluer = band * 4 * k / steps  # Out to four widths of the band.
        weight = exp(-((bluer / band) ** 2))
        both_pass = passed * phase(2 * bluer * moved / c)
        both_back = -(1 - passed)
        total += weight * (both_pass + both_back).probability
        weights += weight
    return total / weights


micrometre = quantity("1 um")
far = chance_apart(100 * micrometre)


@theorem
def photons_are_not_coins():
    """Far apart they part ways half of the time, and together in only 1 case of 1500.

    The paper saw the clicks fall to "a few percent" and not quite that far, as the two beams did
    not overlap fully. Waves without photons could not get below half (their reference 6).
    """
    together = chance_apart(0 * micrometre)
    return abs(far - 1 / 2) < exact("0.001") and 0 < together < 1 / 1500


@theorem
def two_ways_that_cancel_are_enough():
    """For every pair of colors only two amplitudes are added. `quantum_light` counts photons."""
    return all(
        abs(color_by_color(x * micrometre) - chance_apart(x * micrometre)) < exact("1e-6")
        for x in (0, 4, 8, 15)
    )


@theorem
def the_dip_is_as_wide_as_they_measured():
    """About 16 micrometres at half height, from nothing but the band of the filters.

    The band is given to one digit, so the two may differ by a tenth, and they do by a hundredth.
    """
    half = c * sqrt(log(exact(2))) / band  # Here the bell has fallen to one half.
    depth = far - chance_apart(0 * micrometre)
    return abs((far - chance_apart(half)) / depth - 1 / 2) < exact("1e-6") and abs(
        2 * half / (16 * micrometre) - 1
    ) < exact("0.02")


@theorem
def a_mirror_measures_fifty_femtoseconds():
    """Light takes 53 fs for 16 micrometres. They said "about 50 fs"."""
    time = 16 * micrometre / c
    return quantity("50 fs") < time < quantity("55 fs") and time < quantity("100 ps") / 1000


# Prints:
#
#     mirror moved by   pairs of clicks, 1 is far from the dip
#       -20 um  0.988  #################################################
#       -16 um  0.940  ###############################################
#       -12 um  0.795  ########################################
#        -8 um  0.505  #########################
#        -4 um  0.162  ########
#        +0 um  0.001
#        +4 um  0.162  ########
#        +8 um  0.505  #########################
#       +12 um  0.795  ########################################
#       +16 um  0.940  ###############################################
#       +20 um  0.988  #################################################
#
@main
def move_the_mirror():
    print("mirror moved by   pairs of clicks, 1 is far from the dip")
    for x in range(-20, 21, 4):
        share = float((chance_apart(x * micrometre) / far).value)
        print(f"  {x:+3d} um  {share:5.3f}  {'#' * round(share * 50)}")
