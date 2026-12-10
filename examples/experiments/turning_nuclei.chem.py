"""Nuclei turned over by a radio wave: the first magnetic resonance (Rabi and others, 1939).

A nucleus with spin is a tiny magnet. In a steady field it circles like a tilted top, and a radio
wave that keeps up with it can turn it over. Rabi's group sent a beam of molecules past two magnets
that bend it apart and together again. Between them was a steady field with a radio wave in it. At
just the right field the nuclei flipped, and their molecules missed the detector. This is how
hospital scanners and many qubits work today.

All measured numbers are from Phys. Rev. 55, 526 (1939), tables I and II. The paper trusts its
fields to 0.5%, and to 0.1% next to each other.
"""

from chemlean import *

magnetic_moments = use("magnetic_moments")
physical_qubits = use("physical_qubits")

# Megacycles per second, and the field in gauss at which the beam was weakest.
readings = {
    "Li-6": "2.127 3405, 2.127 3400, 2.155 3455, 2.155 3446, 1.714 2742, 1.714 2744, 2.193 3506, "
    "2.193 3501",
    "Li-7": "5.611 3399, 5.610 3400, 6.587 3992, 2.113 1278, 5.552 3383, 5.621 3401, 6.580 3981, "
    "3.517 2133, 3.056 1862, 3.084 1879, 3.129 1907",
    "F-19": "5.634 1407, 5.634 1409, 7.799 1949, 7.799 1953, 7.799 1952, 4.204 1053, 4.204 1055",
}
spins = {"Li-6": exact(1), "Li-7": exact("3/2"), "F-19": exact("1/2")}

# What is known today, in nuclear magnetons. These come from nuclei in liquids and gases, with far
# better fields, and not from the beams (Stone, INDC(NDS)-0794, 2019).
today = {
    "Li-6": measured("0.822043(3)", "Stone, INDC(NDS)-0794"),
    "Li-7": measured("3.256407(12)", "Stone, INDC(NDS)-0794"),
    "F-19": measured("2.628321(4)", "Stone, INDC(NDS)-0794"),
}

gauss, megahertz = quantity("1e-4 T"), quantity("1 MHz")


def ratios(name):
    """Frequency over field for each reading of a nucleus."""
    pairs = (reading.split() for reading in readings[name].split(", "))
    return [exact(f) * megahertz / (exact(field) * gauss) for f, field in pairs]


def mean(numbers):
    return sum(numbers) / len(numbers)


def moment(name):
    """The size of the magnet, from a flip that takes the energy g * magneton * field."""
    unit = magnetic_moments.resonance(1, magnetic_moments.nuclear_magneton, quantity("1 T"))
    return mean(ratios(name)) * quantity("1 T") / unit * spins[name]


moments = {name: moment(name) for name in readings}


@theorem
def the_frequency_grows_with_the_field():
    """Lithium-7 keeps its ratio within 0.6% over three times the field. A molecule would not.

    For the other two it is 0.3%. The worst readings are three for lithium-7 in Li2: 3.056 over 1862
    is 1641, where the table prints 1651. One of the printed numbers must be wrong, and nothing says
    which. They are kept as printed, so the moment here is 3.242, and not 3.250 as in the paper.
    """
    spread = {name: max(abs(r / mean(ratios(name)) - 1) for r in ratios(name)) for name in readings}
    return spread["Li-6"] < exact("0.003") > spread["F-19"] and spread["Li-7"] < exact("0.006")


@theorem
def three_magnets_were_weighed_within_half_a_percent():
    """Each is too small by 0.2% to 0.4%. That they are all off alike points to the field."""
    short = [1 - moments[name] / today[name] for name in readings]
    return all(0 < x < exact("0.005") for x in short)


@theorem
def isotopes_are_told_apart_by_their_magnets():
    """Lithium-7 is 3.96 times as strong a magnet as lithium-6. In a ratio the field cancels."""
    then, now = (found["Li-7"] / found["Li-6"] for found in (moments, today))
    return abs(then / now - 1) < exact("0.003")


# How long must the wave be? The paper works out an example: a nucleus of 1 nuclear magneton and
# spin 1/2, in 1000 gauss, with a wave of 10 gauss, flying at 1 km/s. It finds 6.6 cm.

field, wave, speed = 1000 * gauss, 10 * gauss, quantity("1000 m/s")
unit = magnetic_moments.nuclear_magneton
rate = physical_qubits.turning_rate(2, unit, wave)
needed = physical_qubits.pulse_time(1 / 2, rate)


@theorem
def a_few_centimetres_of_wave_flip_a_nucleus():
    """A pulse of half a turn takes 66 microseconds, or 6.6 cm of flight. It is a NOT gate."""
    strength = rate / (2 * pi * magnetic_moments.resonance(2, unit, field))
    return (
        quantity("65 mm") < needed * speed < quantity("66 mm")
        and abs(strength - 1 / 200) < exact("1e-9")
        and agrees(physical_qubits.chance_flipped(1 / 200, 1 / 2), 1)
        and physical_qubits.chance_flipped.gap(1 / 200, 1 / 2) < exact("0.001")
    )


def dip(offset):
    """The share of such nuclei that stay as they are, if the field is off by this share."""
    off = offset * 2 * pi * magnetic_moments.resonance(2, unit, field)
    return 1 - magnetic_moments.flip_chance(rate, off, needed)


@theorem
def the_dip_is_as_narrow_as_one_percent():
    """Off by 0.4% of the field, half of them still flip, and off by 2% almost none do.

    The paper found dips of about 1% half width. It says that its simple theory, which is this one,
    does not give their shape, since neighbouring nuclei in a molecule disturb each other.
    """
    return (
        agrees(dip(exact(0)), 0)
        and abs(dip(exact("0.004")) - 1 / 2) < exact("0.02")
        and dip(exact("0.02")) > exact("0.93")
    )


# Prints:
#
#     Li-6: 0.820 magnetons, today 0.822
#     Li-7: 3.242 magnetons, today 3.256
#     F-19: 2.621 magnetons, today 2.628
#     after 6.6 cm of wave, the share that did not flip, if the field is off by
#       -1.50%  #############################################
#       -1.25%  #############################################
#       -1.00%  #################################################
#       -0.75%  #################################################
#       -0.50%  ##################################
#       -0.25%  ###########
#       +0.00%
#       +0.25%  ###########
#       +0.50%  ##################################
#       +0.75%  #################################################
#       +1.00%  #################################################
#       +1.25%  #############################################
#       +1.50%  #############################################
#
@main
def turn_nuclei_over():
    for name, found in moments.items():
        print(f"{name}: {float(found.value):.3f} magnetons, today {float(today[name].value):.3f}")
    length = float((needed * speed).value) * 100
    print(f"after {length:.1f} cm of wave, the share that did not flip, if the field is off by")
    for step in range(-6, 7):
        offset = exact(step) / 400
        print(f"  {float(offset):+.2%}  {'#' * round(float(dip(offset).value) * 50)}")
