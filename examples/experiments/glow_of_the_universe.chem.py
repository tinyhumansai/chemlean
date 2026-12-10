"""The glow of the universe, measured by the COBE satellite in 1990.

Microwaves come from everywhere in the sky, by day and by night. If the universe was once hot and
thick all over, they are its light, stretched by the growth of space. Then they must have the
colours of a black body, which Planck's law gives. No star or dust cloud does that so well.

The FIRAS instrument looked at the sky and at a black body that it had on board, and compared the
two at 43 frequencies. John Mather showed the first spectrum in January 1990, from nine minutes of
looking, and the astronomers in the hall stood up and clapped (Physics Today 59 (12), 18, 2006).

The numbers are those that NASA gives out, from the whole mission. They were put together again from
what the team published: a black body at 2.725 K, plus what was left over at each frequency. So to
find 2.725 K in them would show nothing, and this program does not claim it. It asks if the light
has the right shape and the right strength, which the left over parts could spoil. The temperature
is checked against others, who used rockets, balloons, the South Pole, and gas between the stars.
"""

from chemlean import *
from chemlean.units import middle

constants = use("constants")
errors = use("errors")
expansion = use("expansion")
oldest = use("oldest_light")
c, h, k = constants.speed_of_light, constants.planck, constants.boltzmann

# The frequency as waves per centimetre, the brightness in megajanskys per steradian, and its
# standard error in thousandths of that.
firas = "Fixsen et al., ApJ 473, 576 (1996), table 4; NASA LAMBDA, firas_monopole_spec_v1.txt"
table = (
    "2.27 200.723 14; 2.72 249.508 19; 3.18 293.024 25; 3.63 327.770 23; 4.08 354.081 22; "
    "4.54 372.079 21; 4.99 381.493 18; 5.45 383.478 18; 5.90 378.901 16; 6.35 368.833 14; "
    "6.81 354.063 13; 7.26 336.278 12; 7.71 316.076 11; 8.17 293.924 10; 8.62 271.432 11; "
    "9.08 248.239 12; 9.53 225.940 14; 9.98 204.327 16; 10.44 183.262 18; 10.89 163.830 22; "
    "11.34 145.750 22; 11.80 128.835 23; 12.25 113.568 23; 12.71 99.451 23; 13.16 87.036 22; "
    "13.61 75.876 21; 14.07 65.766 20; 14.52 57.008 19; 14.97 49.223 19; 15.43 42.267 19; "
    "15.88 36.352 21; 16.34 31.062 23; 16.79 26.580 26; 17.24 22.644 28; 17.70 19.255 30; "
    "18.15 16.391 32; 18.61 13.811 33; 19.06 11.716 35; 19.51 9.921 41; 19.97 8.364 55; "
    "20.42 7.087 88; 20.87 5.801 155; 21.33 4.523 282"
)
unit = quantity("1e-20 J m^-2")
sky = []
for row in table.split("; "):
    waves, bright, error = row.split()
    seen = middle(measured(f"{bright}({error})", firas))
    sky.append((exact(waves) / quantity("1 cm"), seen, exact(error) / 1000))
warm = quantity("2.725 K")


def with_quanta(waves, temperature=warm):
    """Planck, 1900: light comes in portions, and large ones are rare."""
    return middle(oldest.intensity(waves, temperature) / unit)


def without_quanta(waves, temperature=warm):
    """Rayleigh and Jeans: every wave gets the same energy, so there is ever more at high ones."""
    return middle(2 * (waves * c) ** 2 * k * temperature / c**2 / unit)


def as_wien_had_it(waves, temperature=warm):
    """Wien, 1896: right at high frequencies, and too faint at low ones."""
    often = waves * c
    return middle(2 * h * often**3 / c**2 * exp(-h * often / (k * temperature)) / unit)


def fit(law, temperature=warm):
    """Stretch a curve up or down until it fits best.

    Gives the factor, its standard error, and what is left over: a sum of squares, in errors.
    """
    curve = [law(waves, temperature) for waves, _, _ in sky]
    sure = sum((x / error) ** 2 for x, (_, _, error) in zip(curve, sky, strict=True))
    factor = sum(x * y / error**2 for x, (_, y, error) in zip(curve, sky, strict=True)) / sure
    left = sum(((y - factor * x) / error) ** 2 for x, (_, y, error) in zip(curve, sky, strict=True))
    return middle(factor), middle(sqrt(1 / sure)), middle(left)


height, unsure, left = fit(with_quanta)
left_without = fit(without_quanta)[2]
# Wien's law may choose its temperature as well, from 2 K to 4 K.
left_wien = min(fit(as_wien_had_it, quantity("0.05 K") * n)[2] for n in range(40, 81))

# Others who measured the temperature of the glow, with errors of 50 mK or less, and not with FIRAS.
elsewhere = "Fixsen, ApJ 707, 916 (2009), table 2"
others = [
    (middle(measured(f"{kelvin}({error})", elsewhere)), exact(error) / 1000)
    for kelvin, error in (
        ("2.700", 40),
        ("2.740", 50),
        ("2.783", 25),
        ("2.750", 40),
        ("2.736", 17),
        ("2.640", 39),
        ("2.712", 20),
        ("2.796", 39),
        ("2.729", 31),
        ("2.730", 14),
        ("2.694", 32),
        ("2.721", 10),
        ("2.731", 5),
    )
]


@theorem
def the_sky_has_the_colours_of_a_black_body():
    """With 43 frequencies and one number to choose, 42 give or take 9 is a good fit. It is 45.

    The errors of neighbours are linked a little (Fixsen, 1996), which is left out here.
    """
    return left < 42 + 2 * sqrt(exact(2 * 42))


@theorem
def nothing_thinned_the_light_out():
    """Its strength is that of a black body to a part in ten thousand, and not only its colours.

    Light that spreads out from a warm body gets thinner and keeps its colours. Light that fills a
    growing universe gets thinner and redder at once, so that it stays a black body, only cooler.
    """
    return abs(height - 1) + 2 * unsure < exact("0.0001")


@theorem
def without_quanta_it_cannot_be_explained():
    """Both older laws may choose their own strength, and Wien's its temperature too.

    They still miss by over a hundred thousand times as much.
    """
    return left_without > 100_000 * left and left_wien > 100_000 * left


@theorem
def others_found_the_same_temperature():
    """Thirteen measurements without FIRAS agree with each other, and with its 2.7249(10) K.

    That one comes from the thermometers on its own black body.
    """
    mean, spread = errors.best_mean(others)
    thermometer = middle(measured("2.7249(10)", elsewhere))
    apart = errors.together(spread, exact("0.001"))
    return abs(middle(mean) - thermometer) < 2 * apart and errors.readings_are_consistent(others)


@theorem
def it_was_hotter_when_the_universe_was_smaller():
    """Gas in a galaxy far away was warmed to 9.15(72) K, when all distances were 3.4 times smaller.

    That is how strongly its carbon monoxide turned, from the light it took out of a quasar behind
    it (Srianand and others, A&A 482, L39, 2008). The glow should have been at 9.3 K then, so it is
    not something near us. They worked out that bumps between the molecules add hardly anything.
    """
    gas = measured("9.15(72) K", "Srianand and others, A&A 482, L39 (2008)")
    then = middle(expansion.temperature_at(1 / (1 + exact("2.41837"))))
    one = quantity("0.72 K")
    return abs(middle(gas) - then) < 2 * one and middle(gas) - warm > 5 * one


def drawing(rows=14):
    """Brightness against frequency. Each * was measured, and each ~ is light without quanta."""
    lines = []
    for level in range(rows, -1, -1):
        cells = ""
        for waves, seen, _ in sky:
            mark = "~" if round((without_quanta(waves) / 30).value) == level else " "
            cells += "*" if round((seen / 30).value) == level else mark
        lines.append(f"{level * 30:4} |{cells}".rstrip())
    return lines


# Prints:
#     left over, for 43 frequencies: 45 with Planck's law, 14 million with Wien's,
#     and 7041 million if light had no quanta
#     strength, next to a black body: 1.00002
#     temperature that others found: 2.729 K
#
#     brightness (megajanskys per steradian), from 2.3 to 21.3 waves per centimetre
#      420 |
#      390 |~     ***
#      360 |    **   **
#      330 |   *       **
#      300 |  *          *
#      270 |              *
#      240 | *             **
#      210 |*                *
#      180 |                  *
#      150 |                   **
#      120 |                     **
#       90 |                       ***
#       60 |                          ***
#       30 |                             *******
#        0 |                                    *******
@main
def look_at_the_sky():
    kelvin = middle(errors.best_mean(others)[0]).value
    print(f"left over, for 43 frequencies: {float(left.value):.0f} with Planck's law,", end=" ")
    print(f"{float(left_wien.value) / 1_000_000:.0f} million with Wien's,")
    print(f"and {float(left_without.value) / 1_000_000:.0f} million if light had no quanta")
    print(f"strength, next to a black body: {float(height.value):.5f}")
    print(f"temperature that others found: {float(kelvin):.3f} K")
    print()
    print("brightness (megajanskys per steradian), from 2.3 to 21.3 waves per centimetre")
    print("\n".join(drawing()))
