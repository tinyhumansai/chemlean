"""Atoms joined by bonds: how many, in what shape, and how strongly.

A molecule here is one central atom and the atoms bonded to it. A bond shares one, two, or
three pairs of electrons, which is its order.
"""

from chemlean import *

_shells = use("shells")


def compound(centre, *neighbours, charge=0):
    """Join atoms to a central one, such as `compound(C, (O, 2), (O, 2))`.

    Write a neighbour as an atom for a single bond, or as a pair of an atom and an order.
    """
    bonds = [n if isinstance(n, tuple) else (n, 1) for n in neighbours]
    atoms = centre * 1
    for atom, _ in bonds:
        atoms = atoms + atom
    lone = _shells.valence_electrons(centre) - charge - sum(order for _, order in bonds)
    if lone < 0 or lone % 2:
        raise ChemError(f"{centre} cannot form these bonds: {lone} electrons would be left over")
    species = ion(atoms, charge) if charge else molecule(atoms)
    return thing(str(species), species=species, centre=centre, bonds=bonds, lone_pairs=lone // 2)


def electrons_around(compound_):
    """The electrons around the central atom, counting both electrons of each shared pair."""
    return 2 * (sum(order for _, order in compound_.bonds) + compound_.lone_pairs)


@law
def octet_rule(compound_):
    """Atoms share electrons until eight surround them, like a noble gas.

    A strong tendency for carbon, nitrogen, oxygen, and fluorine. Boron often has six, and
    atoms from the third row on can have more than eight.
    """
    return electrons_around(compound_) == 8


def bonds_formed(atom):
    """How many bonds a main-group atom usually forms (its valence)."""
    outer = _shells.valence_electrons(atom)
    return 2 - outer if _shells.period(atom) == 1 else min(outer, 8 - outer)


# Shapes by the number of electron groups around the centre, and how many are lone pairs.
_SHAPES = {
    (2, 0): "linear",
    (3, 0): "trigonal planar",
    (3, 1): "bent",
    (4, 0): "tetrahedral",
    (4, 1): "trigonal pyramidal",
    (4, 2): "bent",
    (5, 0): "trigonal bipyramidal",
    (5, 1): "seesaw",
    (5, 2): "T-shaped",
    (5, 3): "linear",
    (6, 0): "octahedral",
    (6, 1): "square pyramidal",
    (6, 2): "square planar",
}


def shape(compound_):
    """The shape that keeps groups of electrons as far apart as they can be (VSEPR)."""
    groups = len(compound_.bonds) + compound_.lone_pairs
    if (groups, compound_.lone_pairs) not in _SHAPES:
        raise ChemError(f"no shape is known for {groups} groups of electrons")
    return _SHAPES[groups, compound_.lone_pairs]


# Average bond energies in kJ/mol, from OpenStax, Chemistry 2e, table 7.2.
_ENERGIES = {
    ("H", "H", 1): 436,
    ("C", "H", 1): 415,
    ("H", "N", 1): 390,
    ("H", "O", 1): 464,
    ("F", "H", 1): 569,
    ("Cl", "H", 1): 432,
    ("C", "C", 1): 345,
    ("C", "C", 2): 611,
    ("C", "C", 3): 837,
    ("C", "O", 1): 350,
    ("C", "O", 2): 741,
    ("N", "N", 1): 160,
    ("N", "N", 3): 946,
    ("O", "O", 1): 140,
    ("O", "O", 2): 498,
    ("F", "F", 1): 160,
    ("Cl", "Cl", 1): 243,
}


def bond_energy(first, second, order=1):
    """The energy needed to break one mole of a bond, averaged over many molecules."""
    pair = (*sorted((str(first), str(second))), order)
    if pair not in _ENERGIES:
        raise ChemError(f"no energy is listed for a bond of order {order} in {first}-{second}")
    return _ENERGIES[pair] * quantity("1 kJ/mol")


def energy_from_bonds(broken, formed):
    """The heat of a reaction between gases: bonds broken less bonds formed.

    Each side lists (how many, atom, atom, order).
    """

    def total(bonds):
        return sum(number * bond_energy(a, b, order) for number, a, b, order in bonds)

    return total(broken) - total(formed)


@law
def bonds_give_the_heat(enthalpy, broken, formed):
    """Bond energies predict the heat of a reaction between gases.

    Approximate, because they are averages: within 10 kJ/mol for small molecules with
    ordinary bonds. Carbon dioxide holds its oxygen more tightly than most C=O bonds.
    """
    return abs(enthalpy - energy_from_bonds(broken, formed)) < quantity("10 kJ/mol")


_water, _ammonia = compound(O, H, H), compound(N, H, H, H)
_methane, _carbon_dioxide = compound(C, H, H, H, H), compound(C, (O, 2), (O, 2))


@theorem
def common_molecules_obey_the_octet_rule():
    return all(octet_rule(c) for c in (_water, _ammonia, _methane, _carbon_dioxide))


@theorem
def boron_stops_at_six_and_sulfur_goes_to_twelve():
    boron, sulfur = compound(B, F, F, F), compound(S, F, F, F, F, F, F)
    return electrons_around(boron) == 6 and electrons_around(sulfur) == 12


@theorem
def outer_electrons_set_the_number_of_bonds():
    """This follows from `shells`: each atom fills its outer shell by sharing."""
    return [bonds_formed(a) for a in (H, He, C, N, O, F, Ne)] == [1, 0, 4, 3, 2, 1, 0]


@theorem
def water_is_bent_and_carbon_dioxide_is_straight():
    return shape(_water) == "bent" and shape(_carbon_dioxide) == "linear"


@theorem
def methane_and_ammonium_have_the_same_shape():
    ammonium = compound(N, H, H, H, H, charge=1)
    return shape(_methane) == shape(ammonium) == "tetrahedral"


@theorem
def burning_hydrogen_follows_from_its_bonds():
    """2 H2 + O2 makes two molecules of steam, each worth -241.826 kJ/mol (CODATA)."""
    broken, formed = [(2, H, H, 1), (1, O, O, 2)], [(4, O, H, 1)]
    return bonds_give_the_heat(2 * quantity("-241.826 kJ/mol"), broken, formed)


@theorem
def carbon_dioxide_is_bound_more_tightly_than_average():
    """Burning methane to steam gives -802.6 kJ/mol, far more than average bonds predict."""
    broken = [(4, C, H, 1), (2, O, O, 2)]
    formed = [(2, C, O, 2), (4, O, H, 1)]
    return not bonds_give_the_heat(quantity("-802.6 kJ/mol"), broken, formed)


@theorem
def shapes_match_those_measured():
    """Textbook examples, one for each number of bonds and lone pairs."""
    examples = {
        "trigonal planar": compound(B, F, F, F),
        "bent": compound(S, (O, 2), (O, 2)),
        "trigonal pyramidal": _ammonia,
        "trigonal bipyramidal": compound(P, *[Cl] * 5),
        "seesaw": compound(S, *[F] * 4),
        "T-shaped": compound(Cl, *[F] * 3),
        "linear": compound(Xe, F, F),
        "octahedral": compound(S, *[F] * 6),
        "square pyramidal": compound(Br, *[F] * 5),
        "square planar": compound(Xe, *[F] * 4),
    }
    return all(shape(found) == name for name, found in examples.items())


@theorem
def making_ammonia_and_hydrogen_chloride_follows_from_bonds():
    """Two molecules of each. Formation takes -45.94 and -92.31 kJ/mol (CODATA)."""
    ammonia = [(1, N, N, 3), (3, H, H, 1)], [(6, N, H, 1)]
    chloride = [(1, H, H, 1), (1, Cl, Cl, 1)], [(2, H, Cl, 1)]
    return bonds_give_the_heat(2 * quantity("-45.94 kJ/mol"), *ammonia) and bonds_give_the_heat(
        2 * quantity("-92.31 kJ/mol"), *chloride
    )
