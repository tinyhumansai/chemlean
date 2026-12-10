"""The energy of the first atomic bomb, from photographs of its ball of fire.

The yield of the test in New Mexico on 16 July 1945 was secret. But photographs with a scale and
a clock were printed, and G. I. Taylor read the energy off them with one formula (Proc. R. Soc. A
201, 175, 1950). `blast_waves` derives that formula from the motion of gases.

The second half goes the other way, from the atoms. It asks how much plutonium has to split for
that energy, how much mass goes, and how a single neutron can start it all.
"""

from chemlean import *

binding = use("binding")
blast_waves = use("blast_waves")
constants = use("constants")
isotope = use("isotopes").isotope
neutron = use("particles").neutron
reactions = use("nuclear_reactions")

# Taylor's table 1: milliseconds after the explosion, and the radius of the ball in metres.
table = """
0.10 11.1; 0.24 19.9; 0.38 25.4; 0.52 28.8; 0.66 31.9; 0.80 34.2; 0.94 36.3; 1.08 38.9; 1.22 41.0;
1.36 42.8; 1.50 44.4; 1.65 46.0; 1.79 46.9; 1.93 48.7; 3.26 59.0; 3.53 61.1; 3.80 62.9; 4.07 64.3;
4.34 65.6; 4.61 67.3; 15.0 106.5; 25.0 130.0; 34.0 145.0; 53.0 175.0; 62.0 185.0
"""
photographs = [
    (quantity(f"{time} ms"), quantity(f"{radius} m"))
    for time, radius in (row.split() for row in table.split(";"))
]
air_density, air_pressure = quantity("1.25 kg m^-3"), quantity("1 atm")  # The density Taylor used.
kiloton = quantity("4.184 TJ")  # By convention, 1000 tonnes of TNT.

# The first photograph comes too early, as Taylor says: the formula needs a ball that has swept up
# far more than the bomb and its tower weighed, and he trusts it from a radius of 20 m.
early, *late = photographs
energies = [blast_waves.blast_energy(air_density, radius, time) for time, radius in late]
# Taylor drew a line with the slope of the formula through the logarithms. The best such line gives
# the mean of the logarithms of the energies.
blast = exp(sum(log(energy / kiloton) for energy in energies) / len(energies)) * kiloton

whole = exact("24.8") * kiloton  # Light and heat rays too, as found in 2021.


def steepness(points):
    """The power of time that the radius grows with: the best straight line through logarithms."""
    xs = [log(time / quantity("1 ms")) for time, _ in points]
    ys = [log(radius / quantity("1 m")) for _, radius in points]
    x0, y0 = sum(xs) / len(xs), sum(ys) / len(ys)
    above = sum((x - x0) * (y - y0) for x, y in zip(xs, ys, strict=True))
    return above / sum((x - x0) ** 2 for x in xs)


@theorem
def the_ball_grows_as_time_to_the_power_two_fifths():
    """The photographs alone say 0.39. A steady speed would give 1."""
    return abs(steepness(late) - exact("2/5")) < exact("0.01")


@theorem
def the_front_is_strong_enough_for_the_formula_in_every_photograph():
    return all(
        blast_waves.blast_wave(energy, air_density, radius, time, air_pressure)
        for (time, radius), energy in zip(late, energies, strict=True)
    )


@theorem
def every_photograph_gives_nearly_the_same_energy():
    """Though the radius grows ninefold, and its fifth power 70,000-fold. The first does not fit."""
    first = blast_waves.blast_energy(air_density, early[1], early[0])
    return all(13 * kiloton < energy < 20 * kiloton for energy in energies) and first < 5 * kiloton


@theorem
def taylor_found_17_kilotons():
    """He drew his line by eye, at R^5 / t^2 = 6.67e23 cm^5 s^-2, and got 7.14e20 erg.

    His line gives the same energy here to 1%: he did the sum over the gas inside by hand and found
    0.856, where it is 0.851. The best line through the points is 1.5% higher than his.
    """
    his_line, his_energy = quantity("6.67e13 m^5 s^-2"), quantity("71.4 TJ")
    same_line = blast_waves.air.energy_number() * air_density * his_line
    return abs(same_line / his_energy - 1) < exact("0.01") and (
        abs(blast / his_energy - 1) < exact("0.02")
    )


@theorem
def the_whole_energy_was_larger_because_the_ball_also_shone():
    """In 2021, what is left of the fuel in the glass on the ground gave 24.8 +- 2 kilotons.

    (Selby et al., Nuclear Technology 207, 321.) The formula leaves out the light and heat rays, so
    it must fall short. It finds about 70%, and less than all even at the edge of the error.
    """
    return blast < measured("24.8(20)", "Selby et al. 2021") * kiloton and (
        exact("0.65") < blast / whole < exact("0.75")
    )


# One common way for plutonium to split. The two parts throw out electrons until they are stable,
# and these are the atoms at the end.
before = [isotope(Pu, 239), neutron]
after = [isotope(Xe, 134), isotope(Ru, 102), *[neutron] * 4]
per_split = binding.energy_released(before, after)
splits = whole / per_split


@theorem
def one_split_frees_about_200_megaelectronvolts():
    """Burning one atom of carbon frees about 4 eV, so this is fifty million times as much.

    Neutrinos carry off a few percent of it, and some comes out only later, so the real need for
    plutonium is a little larger than what follows.
    """
    nucleons = sum(x.mass_number for x in before[:1]) + 1
    kept = sum(x.mass_number for x in after[:2]) + 4
    return kept == nucleons and quantity("190 MeV") < per_split < quantity("215 MeV")


@theorem
def about_a_kilogram_of_plutonium_split():
    used = splits * isotope(Pu, 239).mass
    return quantity("1.1 kg") < used < quantity("1.4 kg")


@theorem
def about_one_gram_of_mass_became_energy():
    """E = mc^2 again. A paper clip weighs as much."""
    gone = whole / constants.speed_of_light**2
    return quantity("1.1 g") < gone < quantity("1.2 g")


@theorem
def eighty_one_doublings_lead_from_one_split_to_all_of_them():
    """Each split frees more than two neutrons, so the number can double, and so it explodes."""
    return reactions.neutrons_after(81, 2) < splits < reactions.neutrons_after(82, 2)


for (time, radius), energy in list(zip(late, energies, strict=True))[::6]:
    when, size = float(time.value * 1000), float(radius.value)
    print(f"{when:5.2f} ms: {size:5.1f} m, {float((energy / kiloton).value):.1f} kilotons")
print(f"blast: {float((blast / kiloton).value):.1f} kilotons")
