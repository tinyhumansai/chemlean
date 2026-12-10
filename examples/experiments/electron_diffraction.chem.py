"""Electrons bounce off a crystal like waves (Davisson and Germer, 1927).

De Broglie said in 1924 that everything that moves is a wave, with the Planck constant over the
momentum as its length. Davisson and Germer shot slow electrons at a crystal of nickel. They came
off in sharp beams, where the waves from neighbouring rows of atoms are in step (Phys. Rev. 30, 705;
Proc. Natl. Acad. Sci. 14, 317, 1928).
"""

from chemlean import *

calculus = use("calculus")
constants = use("constants")
matter_waves = use("matter_waves")
optics = use("optics")
solids = use("solids")
superposition = use("superposition")
electron = use("particles").electron

# Nickel: a cube with 4 atoms that repeats every 0.3524 nm, as X-rays show. The surface cuts off a
# corner of the cube, and the rows of atoms on it are sqrt(6) / 4 of the edge apart.
edge = quantity("352.4 pm")
rows = edge * sqrt(6) / 4


def length(volts):
    """The wavelength of electrons that fell through this voltage, from their momentum."""
    return matter_waves.wavelength_at_energy(electron.mass, volts * quantity("1 eV"))


def in_step(angle, order=1, angle_in=0):
    """The wavelength that would be in step at this angle, from the crystal alone."""
    turn = pi / 180
    return rows * abs(sin(exact(angle) * turn) - sin(exact(angle_in) * turn)) / order


# Volts and degrees of the beams that are due to the top layer of atoms alone (1927, table II).
surface_beams = [(32, 85), (33, 80), (35, 75), (36, 70), (exact("38.5"), 65), (exact("42.5"), 60)]


@theorem
def the_rows_of_atoms_are_where_the_weight_of_nickel_puts_them():
    """The density of 8.908 g/cm^3 gives the same cube, so the spacing does not rest on waves."""
    found = solids.crystal_density(molecule(Ni), solids.face_centred, edge)
    return abs(found / quantity("8.908 g/cm^3") - 1) < exact("0.003") and (
        abs(rows - quantity("215 pm")) < quantity("1 pm")
    )


@theorem
def the_famous_beam_at_54_volts_and_50_degrees_fits():
    """167 pm from the speed of the electrons, and 165 pm from the crystal."""
    moving, seen = length(54), in_step(50)
    return abs(moving - quantity("167 pm")) < quantity("1 pm") and abs(
        seen - quantity("165 pm")
    ) < quantity("1 pm")


@theorem
def the_beam_moves_with_the_voltage_as_waves_must():
    """Six beams, from 32 to 42.5 volts, all within 1.1%."""
    return all(
        abs(in_step(angle) / length(volts) - 1) < exact("0.011") for volts, angle in surface_beams
    )


@theorem
def two_careful_beams_of_1928_fit_to_one_percent():
    """One is of second order, and for the other the electrons came in at 44.5 degrees."""
    second = in_step(exact("62.8"), order=2), length(165)
    tilted = in_step(exact("11.9"), angle_in=exact("44.5")), length(130)
    return all(abs(seen / moving - 1) < exact("0.01") for seen, moving in (second, tilted))


@theorem
def the_planck_constant_can_be_read_off_the_crystal():
    """Turned around, each beam gives it as wavelength times momentum. The mean is 0.7% low."""
    found = [in_step(angle) * constants.planck / length(volts) for volts, angle in surface_beams]
    return abs(sum(found) / len(found) / constants.planck - 1) < exact("0.01")


@theorem
def fifty_rows_make_a_sharp_beam():
    """Add one amplitude for each row. Five degrees off the beam, next to nothing is left."""
    wave = length(54)

    def strength(sine):
        paths = [matter_waves.path_amplitude(k * rows * sine, wave) for k in range(50)]
        return superposition.chance(paths) / 50**2

    peak = wave / rows
    beam = calculus.arctangent(peak / sqrt(1 - peak**2))
    return (
        agrees(strength(peak), 1)
        and optics.grating(1, wave, rows, beam)
        and strength(sin(beam - pi / 36)) < exact("0.01")
    )


for volts, angle in [(54, 50), *surface_beams]:
    moving, seen = (float(x.value * 10**12) for x in (length(volts), in_step(angle)))
    print(f"{float(volts):4} V at {angle} degrees: {moving:.0f} pm moving, {seen:.0f} pm in step")
