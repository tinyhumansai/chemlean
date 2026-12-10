"""A salt as a crystal of point charges: its energy by adding up the ions.

Madelung's sum gives the Coulomb energy of rock salt. Born and Lande add a short-range push, and
the Born-Haber cycle gives the same energy from heats that were measured. The two routes agree to
about 4% for salts that are mostly ionic, and miss by 14% for silver chloride, whose bonds are
partly shared. The radius-ratio rule, which guesses a structure from ion sizes, is wrong for
about half of the salts tried here.
"""

from chemlean import *

_constants = use("constants")
_electrostatics = use("electrostatics")
_matter = use("matter")
_solids = use("solids")
_thermodynamics = use("thermodynamics")
_N, _e, _k = _constants.avogadro, _constants.elementary_charge, _constants.coulomb
_NIST = "NIST Chemistry WebBook, SRD 69"
_ZERO = quantity("0 J/mol")

# The Madelung constant of rock salt, for distances measured between nearest ions, from
# https://en.wikipedia.org/wiki/Madelung_constant (table of structures, sodium chloride).
rock_salt_madelung = exact("1.747565")


def _energy_of_a_cube(z, distance, cubes=5):
    """Build a crystal of rock salt as a cube of ions, and add up the push on its centre ion.

    Ions on a face of the cube count half, on an edge a quarter, and at a corner an eighth
    (Evjen), so that the cube is neutral overall. Each ion is a point charge `z` times the
    electron's, and `distance` apart from its nearest neighbours. This gives the energy of one
    ion pair, which is the energy of the centre ion in the field of all the others.
    """
    nothing, charges = 0 * distance, []
    for i in range(-cubes, cubes + 1):
        for j in range(-cubes, cubes + 1):
            for k in range(-cubes, cubes + 1):
                if i == j == k == 0:
                    continue
                share = exact(1)
                for step in (i, j, k):
                    if abs(step) == cubes:
                        share = share / 2
                sign = 1 if (i + j + k) % 2 else -1
                charges.append((sign * share * z * _e, (i * distance, j * distance, k * distance)))
    centre = _electrostatics.potential(charges, (nothing, nothing, nothing))
    return z * _e * centre * _N


@reduction(
    of=_energy_of_a_cube,
    tried=[(1, quantity("282.01 pm")), (2, quantity("210.6 pm"))],
    within=exact("0.0003"),
)
def coulomb_energy(z, distance):
    """The Coulomb energy per mole of ion pairs in rock salt, as released on forming it.

    It is the Madelung constant times the energy of one pair, and it is the sum over all ions
    that the cube adds up, done once.
    """
    return rock_salt_madelung * z**2 * _N * _k * _e**2 / distance


def naive_sum(radius_squared):
    """Add the signs over distances of every ion inside a sphere (not the way to do it).

    This is the Madelung sum with full weights, cut off by a sphere. It never settles, because
    each new shell of ions carries a net charge that grows with its size.
    """
    total, reach = exact(0), 1
    while reach * reach <= radius_squared:
        reach += 1
    for i in range(-reach, reach + 1):
        for j in range(-reach, reach + 1):
            for k in range(-reach, reach + 1):
                d = i * i + j * j + k * k
                if 0 < d <= radius_squared:
                    total += (1 if (i + j + k) % 2 else -1) / sqrt(exact(d))
    return total


def born_lande_energy(madelung, z_plus, z_minus, distance, exponent):
    """The energy per mole released on forming a crystal from gaseous ions (Born and Lande).

    The ions are point charges, with a push at short range that grows as the distance to the
    power of minus `exponent`. The exponent is set by how stiff the crystal is, and the term
    `1 - 1/n` is what that push gives back.
    """
    pair = _k * z_plus * z_minus * _e**2 / distance
    return _N * madelung * pair * (1 - 1 / exponent)


def born_mayer_energy(madelung, z_plus, z_minus, distance, softness):
    """The same, if the push falls off as an exponential with a length `softness` (Born, Mayer)."""
    pair = _k * z_plus * z_minus * _e**2 / distance
    return _N * madelung * pair * (1 - softness / distance)


# Pauling electronegativities, from
# https://en.wikipedia.org/wiki/Electronegativities_of_the_elements_(data_page).
_PAULING = {
    Li: "0.98", Na: "0.93", K: "0.82", Rb: "0.82", Cs: "0.79", Mg: "1.31", Ag: "1.93",
    F: "3.98", Cl: "3.16", Br: "2.96", I: "2.66", O: "3.44",
}  # fmt: skip


def _mostly_ionic(lattice, cation, anion, z_plus, z_minus, madelung, distance, exponent):
    """The two elements differ in electronegativity by more than 1.7, so the bond is mostly ionic.

    Pauling put 50% ionic character at a difference of 1.7
    (https://en.wikipedia.org/wiki/Ionic_bonding).
    """
    return exact(_PAULING[anion]) - exact(_PAULING[cation]) > exact("1.7")


@law(when=_mostly_ionic)
def born_lande(lattice, cation, anion, z_plus, z_minus, madelung, distance, exponent):
    """The energy of a salt is that of point ions, less what the push at short range gives back.

    Approximate: within 6% for the salts tried here. It is about 4% too low for the alkali
    halides and 4% too high for magnesium oxide. It is for bonds that are mostly ionic.
    Where the atoms are nearly alike in electronegativity, as in silver chloride, it is much
    too low.
    """
    energy = born_lande_energy(madelung, z_plus, z_minus, distance, exponent)
    return abs(lattice - energy) < energy * exact("0.06")


@law
def hess_cycle(formation, atoms_of_metal, ionization, atoms_of_halogen, affinity, lattice):
    """A salt forms from its elements by the same total heat as by way of gaseous ions (Hess).

    The steps are: turn the metal and halogen into gaseous atoms, take an electron from each
    metal atom and give it to a halogen atom, and let the ions fall together into a crystal.
    All values are per mole of salt, in the heat taken up by each step, and `lattice` is the
    energy released in the last one.
    """
    steps = atoms_of_metal + ionization + atoms_of_halogen - affinity - lattice
    return agrees(steps, formation)


def lattice_energy(
    cation, anion, formation, atoms_of_metal, ionization, atoms_of_halogen, affinity
):
    """The energy that gaseous ions release on forming a crystal, from heats that were measured.

    It uses Hess's law from `thermodynamics`: the reaction of the two ions into the salt has
    the heat of formation of the salt, less that of each ion. A gaseous ion forms from an atom
    by its ionization energy, or the opposite of its electron affinity. This is for a salt with
    one cation and one anion, and it is not exact: the energies of the ions are taken at zero
    and not at room temperature, which differs by a few kJ/mol.
    """
    positive, negative = ion(cation, 1), ion(anion, -1)
    salt = molecule(cation + anion)
    made = reaction(positive + negative >> salt)
    heats = {
        positive: atoms_of_metal + ionization,
        negative: atoms_of_halogen - affinity,
        salt: formation,
    }
    return -_thermodynamics.reaction_enthalpy(made, heats)


def _per_mole(energy):
    """An energy of one particle, as a heat per mole."""
    return energy * _N


# Heats per mole at 298 K, and energies per atom, from the NIST Chemistry WebBook (the pages
# for each salt, element, and atom; the electron affinity of Cl is from Trainham et al. 1987
# and of F from Blondel et al. 2001). Where NIST gives no uncertainty, one in the last digit
# is assumed, or 0.2 kJ/mol for a heat of formation, and this is an assumption.
_atom_Cl, _affinity_Cl = measured("121.301(8) kJ/mol", _NIST), measured("3.612709(87) eV", _NIST)
_atom_F, _affinity_F = measured("79.38(30) kJ/mol", _NIST), measured("3.401191(26) eV", _NIST)
_atom_Na, _ionization_Na = measured("107.5(7) kJ/mol", _NIST), measured("5.13908(1) eV", _NIST)
_atom_K, _ionization_K = measured("89.0(8) kJ/mol", _NIST), measured("4.34066(1) eV", _NIST)
_atom_Ag, _ionization_Ag = measured("284.9(8) kJ/mol", _NIST), measured("7.57624(1) eV", _NIST)

# cation, anion, heat of formation of the solid, heat of making each gaseous atom and its
# ionization energy or electron affinity, and the distance between nearest ions: half the edge
# of the cube, from the pages of each salt on https://en.wikipedia.org (X-ray results).
salts = {
    "NaCl": (Na, Cl, measured("-411.12(20) kJ/mol", _NIST), _atom_Na, _ionization_Na,
             _atom_Cl, _affinity_Cl, measured("282.01(1) pm", "Wikipedia: edge 564.02 pm"), 8),
    "KCl": (K, Cl, measured("-436.68(20) kJ/mol", _NIST), _atom_K, _ionization_K,
            _atom_Cl, _affinity_Cl, measured("314.60(5) pm", "Wikipedia: edge 629.2 pm"), 9),
    "NaF": (Na, F, measured("-575.38(20) kJ/mol", _NIST), _atom_Na, _ionization_Na,
            _atom_F, _affinity_F, measured("231.0(5) pm", "Wikipedia: edge 462 pm"), 7),
    "AgCl": (Ag, Cl, measured("-127.01(5) kJ/mol", _NIST), _atom_Ag, _ionization_Ag,
             _atom_Cl, _affinity_Cl, measured("277.5(5) pm", "Wikipedia: edge 555 pm"),
             exact("9.5")),
}  # fmt: skip
# The Born exponent is 7 for ions like neon, 9 like argon, and 10 like krypton, and the average
# of the two for a salt of two kinds (https://wiredchemist.com/chemistry/data/born-exponent,
# after Huheey): NaCl is 8, NaF 7, KCl 9, and AgCl 9.5.


def measured_lattice_energy(name):
    """The energy that ions release on forming a salt, from its measured heats (Born-Haber)."""
    cation, anion, formation, atoms_m, ionization, atoms_x, affinity, _, _ = salts[name]
    return lattice_energy(
        cation, anion, formation, atoms_m, _per_mole(ionization),
        atoms_x, _per_mole(affinity),
    )  # fmt: skip


def model_lattice_energy(name):
    """The Born-Lande energy of a rock-salt crystal of one of the salts, with charge one."""
    *_, distance, exponent = salts[name]
    return born_lande_energy(rock_salt_madelung, 1, 1, distance, exponent)


# Radii of ions with six neighbours (Shannon's effective radii), in picometres, from
# https://en.wikipedia.org/wiki/Ionic_radius, and the structure each salt really has, with the
# number of neighbours of each ion: from the pages of each salt on https://en.wikipedia.org.
_RADII = {
    Li: 76, Na: 102, K: 138, Rb: 152, Cs: 167, Mg: 72, Ag: 115,
    F: 133, Cl: 181, Br: 196, I: 220, O: 140,
}  # fmt: skip
structures = {
    "NaCl": (Na, Cl, 6), "KCl": (K, Cl, 6), "NaF": (Na, F, 6), "NaBr": (Na, Br, 6),
    "LiF": (Li, F, 6), "CsCl": (Cs, Cl, 8), "CsBr": (Cs, Br, 8), "CsI": (Cs, I, 8),
    "RbCl": (Rb, Cl, 6), "KF": (K, F, 6), "CsF": (Cs, F, 6), "LiI": (Li, I, 6),
    "MgO": (Mg, O, 6), "AgCl": (Ag, Cl, 6),
}  # fmt: skip


def critical_ratio(neighbours):
    """The smallest cation-to-anion radius ratio at which hard spheres can touch all neighbours.

    It follows from geometry: sqrt(12 / (12 - n)) - 1 for n of 3, 4, 6, or 8.
    """
    return sqrt(exact(12) / (12 - neighbours)) - 1


def radius_ratio_neighbours(cation, anion):
    """How many neighbours the radius-ratio rule gives each ion: the most that the ratio allows."""
    ratio = exact(_RADII[cation]) / _RADII[anion]
    allowed = [n for n in (3, 4, 6, 8) if critical_ratio(n) < ratio]
    return max(allowed) if allowed else 2


@law
def radius_ratio_rule(name):
    """A salt packs as many neighbours around each ion as the sizes of the ions allow.

    Approximate, and often wrong: of the 14 salts tried here, it is right for 8. It treats ions as
    hard spheres, and does not know that a large cation can still sit among six anions.
    """
    cation, anion, real = structures[name]
    return radius_ratio_neighbours(cation, anion) == real


_NaCl_edge = measured("564.02(1) pm", "https://en.wikipedia.org/wiki/Sodium_chloride")
_formations = {"NaCl": "411.12", "KCl": "436.68"}


@theorem
def adding_every_ion_in_a_neutral_cube_gives_the_madelung_constant():
    """The cube sum gives 1.7476, the published constant, to 2 parts in 10,000."""
    distance = quantity("282.01 pm")
    pair = _k * _e**2 / distance * _N
    found = coulomb_energy.raw(1, distance) / pair
    return abs(found - rock_salt_madelung) < exact("0.0004")


@theorem
def a_crystal_binds_1_75_times_more_than_one_pair():
    """The pair of ions alone has the energy that `electrostatics` gives, 492 kJ/mol."""
    distance = quantity("282.01 pm")
    pair = _electrostatics.potential_energy(-_e, _e, distance) * -_N
    return (
        abs(pair - quantity("492 kJ/mol")) < quantity("1 kJ/mol")
        and coulomb_energy(1, distance) > pair * exact("1.74")
        and coulomb_energy(1, distance) < pair * exact("1.75")
    )


@theorem
def a_sum_over_spheres_never_settles():
    """Cut off by spheres of radius 3 to 9, the sum wanders by more than 5 and changes sign."""
    sums = [naive_sum(r * r) for r in range(3, 10)]
    return max(sums) - min(sums) > 5 and min(sums) < 0 < max(sums)


@theorem
def the_cycle_gives_787_for_salt_against_786_published():
    """Born-Haber for NaCl is 787 kJ/mol. Shriver and Atkins list 786, from the same kind of data.

    The two use the same method, so this checks arithmetic and units more than nature. A table
    by Huheey gives 769 for NaCl, so published values differ by 2%.
    """
    energy = measured_lattice_energy("NaCl")
    return abs(energy - quantity("786 kJ/mol")) < quantity("7.9 kJ/mol")


@theorem
def the_cycle_gives_916_for_silver_chloride_as_huheey_lists():
    """Born-Haber for AgCl is 916 kJ/mol; Huheey's table has 916 (https://wiredchemist.com/chemistry/data/lattice-energies)."""
    energy = measured_lattice_energy("AgCl")
    return abs(energy - quantity("916 kJ/mol")) < quantity("9.2 kJ/mol")


@theorem
def the_cycle_closes_for_each_salt():
    results = []
    for name, (_, _, formation, atoms_m, ion_m, atoms_x, affinity, _, _) in salts.items():
        lattice = measured_lattice_energy(name)
        results.append(
            hess_cycle(formation, atoms_m, _per_mole(ion_m), atoms_x, _per_mole(affinity), lattice)
        )
    wrong = hess_cycle(
        salts["NaCl"][2], salts["NaCl"][3], _per_mole(salts["NaCl"][4]),
        salts["NaCl"][5], -_per_mole(salts["NaCl"][6]), measured_lattice_energy("NaCl"),
    )  # fmt: skip
    return all(results) and not wrong


@theorem
def ions_as_points_match_the_cycle_for_three_ionic_salts():
    """Born-Lande lands within 6% of Born-Haber for NaCl, KCl, and NaF."""
    return all(
        born_lande(
            measured_lattice_energy(name), salts[name][0], salts[name][1], 1, 1,
            rock_salt_madelung, salts[name][7], salts[name][8],
        )
        for name in ("NaCl", "KCl", "NaF")
    )  # fmt: skip


@theorem
def magnesium_oxide_lands_within_6_percent_of_the_published_energy():
    """For Mg2+ and O2-, Born-Lande gives 3953 kJ/mol against 3795 published (Shriver and Atkins).

    Its cycle needs the second electron affinity of oxygen, which is not measurable for a free
    ion. So the published value rests on a calculation, and this is weaker than the others.
    """
    return born_lande(
        quantity("3795 kJ/mol"), Mg, O, 2, 2, rock_salt_madelung, quantity("210.6 pm"), 7
    )


@theorem
def the_model_misses_the_alkali_halides_by_about_4_percent_low():
    """Born-Lande is 4% below the cycle for NaCl, and Born-Mayer (softness 34.5 pm) is as near."""
    cycle = measured_lattice_energy("NaCl")
    distance = salts["NaCl"][7]
    landé = model_lattice_energy("NaCl")
    mayer = born_mayer_energy(rock_salt_madelung, 1, 1, distance, quantity("34.5 pm"))
    return (
        landé < cycle * exact("0.97")
        and landé > cycle * exact("0.94")
        and abs(mayer - landé) < landé * exact("0.01")
    )


@theorem
def a_missing_push_or_a_wrong_constant_is_caught():
    """Without the `1 - 1/n` term, or with half the Madelung constant, NaCl is refused."""
    cycle, distance = measured_lattice_energy("NaCl"), salts["NaCl"][7]
    no_push = born_lande(cycle, Na, Cl, 1, 1, rock_salt_madelung, distance, 10**6)
    half = born_lande(cycle, Na, Cl, 1, 1, rock_salt_madelung / 2, distance, 8)
    return not no_push and not half


@theorem
def pure_ions_fail_for_silver_chloride():
    """Silver chloride is outside the range, and the formula is 14% below the cycle.

    Silver and chlorine differ in electronegativity by 1.23. Their bond is partly shared, and
    the shared part adds energy that point charges do not have.
    """
    cycle = measured_lattice_energy("AgCl")
    case = (Ag, Cl, 1, 1, rock_salt_madelung, salts["AgCl"][7], salts["AgCl"][8])
    model = model_lattice_energy("AgCl")
    return (
        not born_lande.applies(cycle, *case)
        and born_lande.applies(measured_lattice_energy("NaCl"), Na, Cl, 1, 1,
                               rock_salt_madelung, salts["NaCl"][7], 8)
        and model < cycle * exact("0.87")
        and model > cycle * exact("0.83")
    )  # fmt: skip


@theorem
def the_radius_ratio_rule_is_right_for_eight_salts_and_wrong_for_six():
    right = [n for n in structures if radius_ratio_rule(n)]
    wrong = [n for n in structures if not radius_ratio_rule(n)]
    return right == ["NaCl", "NaBr", "LiF", "CsCl", "CsBr", "CsI", "MgO", "AgCl"] and wrong == [
        "KCl", "NaF", "RbCl", "KF", "CsF", "LiI",
    ]  # fmt: skip


@theorem
def the_critical_ratios_come_from_geometry():
    """Octahedral holes close at 0.4142 and cubic ones at 0.7321."""
    return (
        abs(critical_ratio(6) - (sqrt(exact(2)) - 1)) < exact("1e-9")
        and abs(critical_ratio(8) - (sqrt(exact(3)) - 1)) < exact("1e-9")
        and critical_ratio(4) < critical_ratio(6) < critical_ratio(8)
    )


@theorem
def the_cell_of_salt_holds_four_pairs_and_weighs_2_17_grams_per_cm3():
    """Four pairs in an edge of 564.02 pm give a density that CRC lists as 2.17 g/cm3.

    That is the density in `solids`, and it checks the distance used for the energies.
    """
    density = _solids.crystal_density(molecule(Na + Cl), _solids.rock_salt, _NaCl_edge)
    return agrees(density, measured("2.17(1) g/cm^3", "CRC, via Wikipedia: Sodium chloride"))
