"""Counting molecules by watching specks of dust (Einstein, 1905, and Perrin, 1909).

Specks in water never stop trembling. Einstein said that molecules kick them, and that how far
they get tells how many molecules there are. Perrin's student Chaudesaigues followed specks of resin under
a microscope and noted where each was every 30 seconds. After this, few still doubted atoms
(Perrin, Brownian Movement and Molecular Reality, 1910, tables on pages 60 and 61).

The number of molecules comes out about a sixth too high. The eight rows also differ from one
another by about that much.
"""

from chemlean import *

constants = use("constants")
diffusion = use("diffusion")

radius = quantity("0.212 um")

# Seconds, the mean distance on the page in micrometres, and the mean square along one line, in
# square micrometres. One square is printed as "1 8", with a digit missing. It must be 128, as the
# number of molecules printed beside it, 78e22, was worked out from it.
first_series = "30 8.9 50.2; 60 13.4 113.5; 90 14.2 128; 120 15.2 144"
second_series = "30 8.4 45; 60 11.6 86.5; 90 14.8 140; 120 17.5 195"
# The water was at 17 degrees in the first series. For the second, only its viscosity is given, and
# water is that thick at 13 degrees.
conditions = [
    (first_series, quantity("290.15 K"), quantity("1.1 mPa s")),
    (second_series, quantity("286.15 K"), quantity("1.2 mPa s")),
]

rows = [
    (
        exact(time) * quantity("1 s"),
        exact(distance) * quantity("1 um"),
        exact(square) * quantity("1 um^2"),
        temperature,
        diffusion.friction(viscosity, radius),
    )
    for series, temperature, viscosity in conditions
    for time, distance, square in (row.split() for row in series.split(";"))
]


def molecules_per_mole(time, square, temperature, friction):
    """Avogadro's number, from how far the specks spread.

    It needs only the gas constant, which is known from pumps and thermometers. This is the
    formula of Einstein with R / N in place of the Boltzmann constant.
    """
    return 2 * constants.gas_constant * temperature * time / (friction * square)


found = [molecules_per_mole(time, square, *rest) for time, _, square, *rest in rows]
mean_found = sum(found) / len(found)


@theorem
def every_row_finds_avogadros_number_roughly():
    """From specks one can see, to atoms a thousand times smaller, and never off by 1.6 or more."""
    true = constants.avogadro
    return all(exact("0.9") < number / true < exact("1.6") for number in found)


@theorem
def the_mean_is_the_7e23_that_perrin_gave():
    """He was 16% too high. Today the number is 6.022e23, exactly."""
    ratio = mean_found / constants.avogadro
    return abs(mean_found - quantity("7.0e23 mol^-1")) < quantity("0.15e23 mol^-1") and (
        exact("1.1") < ratio < exact("1.2")
    )


@theorem
def waiting_four_times_as_long_takes_a_speck_twice_as_far():
    """A steady walk would go four times as far. Here it is 1.7 and 2.1 times."""
    ratios = [rows[i + 3][1] / rows[i][1] for i in (0, 4)]
    return all(exact("1.6") < ratio < exact("2.2") for ratio in ratios)


@theorem
def distances_in_the_plane_are_spread_as_chance_would_have_it():
    """Two columns were measured apart, and blind chance ties them together. They fit to 1.1%."""
    return all(
        abs(distance / diffusion.mean_distance_in_a_plane(square) - 1) < exact("0.011")
        for _, distance, square, *_ in rows
    )


@theorem
def the_formula_holds_for_specks_this_small():
    """Einstein's law with today's constant, for the same water and the same specks."""

    def holds(time, temperature, friction):
        weight = quantity("1.2 g/cm^3") * 4 * pi / 3 * radius**3
        square = diffusion.mean_square(diffusion.spread_rate(temperature, friction), time)
        return diffusion.brownian_motion(square, temperature, friction, weight, time)

    return all(holds(time, *rest) for time, _, _, *rest in rows)


for (time, distance, *_), number in zip(rows, found, strict=True):
    seconds, micrometres = float(time.value), float(distance.value * 10**6)
    print(
        f"{seconds:4.0f} s: {micrometres:4.1f} um, so {float(number.value):.1e} molecules per mole"
    )
print(f"mean: {float(mean_found.value):.1e}")
