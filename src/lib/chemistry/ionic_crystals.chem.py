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


def _opposite_neighbours(z, radius):
    """The charge of an ion at a place, as seen from the ion at the centre (+z at its own)."""
    return None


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
    return z * _e * centre * -1 * _N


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
    """The energy of a salt is that of its ions as points, less what the push at short range gives back.

    Approximate: within 5% for the salts tried here, which the formula underestimates by
    about 4% for the alkali halides. It is for bonds that are mostly ionic. Where the atoms are
    nearly alike in electronegativity, as in silver chloride, it is much too low.
    """
    energy = born_lande_energy(madelung, z_plus, z_minus, distance, exponent)
    return abs(lattice - energy) < energy * exact("0.05")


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


def lattice_energy(cation, anion, formation, atoms_of_metal, ionization, atoms_of_halogen, affinity):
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
_kJ = quantity("1 kJ/mol")
_eV = quantity("1 eV")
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
             _atom_Cl, _affinity_Cl, measured("277.5(5) pm", "Wikipedia: edge 555 pm"), exact("9.5")),
}  # fmt: skip
# The Born exponent is 7 for ions like neon, 9 like argon, and 10 like krypton, and the average
# of the two for a salt of two kinds (https://wiredchemist.com/chemistry/data/born-exponent,
# after Huheey): NaCl is 8, NaF 7, KCl 9, and AgCl 9.5.


def measured_lattice_energy(name):
    """The energy that ions release on forming a salt, from its measured heats (Born-Haber)."""
    cation, anion, formation, atoms_m, ionization, atoms_x, affinity, _, _ = salts[name]
    return lattice_energy(
        cation, anion, formation, atoms_m, _per_mole(ionization * _eV / _eV),
        atoms_x, _per_mole(affinity),
    )  # fmt: skip


def model_lattice_energy(name):
    """The Born-Lande energy of a rock-salt crystal of one of the salts, with charge one."""
    *_, distance, exponent = salts[name]
    return born_lande_energy(rock_salt_madelung, 1, 1, distance, exponent)
