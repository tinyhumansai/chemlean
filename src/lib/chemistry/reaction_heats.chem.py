"""The heat of a reaction, worked out from nuclei and electrons.

`molecules` adds up average bond energies, which fails where a bond is not average. Here each
molecule is solved on its own: its electrons dodge each other, as in `coupled_clusters`, around
nuclei that stand still. What a reaction gives off is what its products have less. No energy of any
molecule goes in. Two other measured things do: where the nuclei are, and how fast they swing, as
even the coldest molecule swings a little.

Heats are at absolute zero, for gases. At room temperature they differ by a few kJ/mol.

Approximate, and for one main reason: the electrons have too few orbitals to choose from (Pople's
6-31G**). Five reactions among the molecules listed here were compared, in kJ/mol:

    CO + H2O -> CO2 + H2          15 off
    2 CO + 2 H2 -> CH4 + CO2      22 off
    CO + 3 H2 -> CH4 + H2O        36 off
    N2 + 3 H2 -> 2 NH3            50 off
    CO2 + 4 H2 -> CH4 + 2 H2O     51 off

All five directions are right, but trust that only of a heat that is larger than these errors. With
far more orbitals the same method comes within 10 kJ/mol for the first, third, and fourth, as
another program (PySCF, aug-cc-pVTZ) showed. They need f functions, which are missing here.

The bound printed after a heat, as in -27.9 ± 0.5, does not include any of this. It covers rounding
and the measured swings only. So `<` and `agrees` settle what this model says, and not what nature
does. Electrons that do not dodge are closer in three of the five reactions, which is luck: see
`still`.
"""

from functools import cache as _cache

from chemlean import *

_clusters = use("coupled_clusters")
_constants = use("constants")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_PER_MOLE = _orbitals.hartree * _constants.avogadro


def _along(*places):
    """Nuclei on a line, as pairs of an atom and how many angstroms along it."""
    return [(atom, (0, 0, _steps(exact(z)))) for atom, z in places]


def _steps(angstroms):
    return _orbitals.steps(angstroms * _orbitals.angstrom)


def _bent(length, degrees):
    """Water: two hydrogens at an angle."""
    half = exact(degrees) * pi / 360
    side, up = (_steps(exact(length) * f(half)) for f in (sin, cos))
    return [(O, (0, 0, 0)), (H, (side, 0, up)), (H, (-side, 0, up))]


def _pyramid(length, degrees):
    """Ammonia: three hydrogens, with the same angle between any two of them."""
    out = exact(length) * 2 * sin(exact(degrees) * pi / 360) / sqrt(3)
    up = _steps(sqrt(exact(length) ** 2 - out**2))
    far, near, side = _steps(out), _steps(out / 2), _steps(out * sqrt(3) / 2)
    hydrogens = [(far, 0, up), (-near, side, up), (-near, -side, up)]
    return [(N, (0, 0, 0)), *((H, place) for place in hydrogens)]


def _tetrahedron(length):
    """Methane: four hydrogens at every other corner of a cube."""
    side = _steps(exact(length) / sqrt(3))
    corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    return [(C, (0, 0, 0)), *((H, tuple(side * x for x in corner)) for corner in corners)]


# Measured shapes, in angstroms and degrees: NIST CCCBDB, release 22, https://cccbdb.nist.gov.
_SHAPES = {
    hydrogen: _along((H, "0"), (H, "0.741")),
    nitrogen: _along((N, "0"), (N, "1.098")),
    carbon_monoxide: _along((C, "0"), (O, "1.128")),
    carbon_dioxide: _along((O, "-1.162"), (C, "0"), (O, "1.162")),
    water: _bent("0.958", "104.4776"),
    ammonia: _pyramid("1.012", "106.67"),
    methane: _tetrahedron("1.087"),
}

# How molecules swing, in waves per centimetre: NIST Chemistry WebBook, https://webbook.nist.gov.
# For two atoms, the speed of a small swing and how much wide ones lag (Huber and Herzberg, 1979).
# No error is stated for these, so 1 is assumed for the first.
_TWO_ATOMS = {
    hydrogen: ("4401.213(1000)", "121.336"),
    nitrogen: ("2358.57(100)", "14.324"),
    carbon_monoxide: ("2169.81358(100000)", "13.28831"),
}
# For more atoms, each way to swing with how many there are of it (Shimanouchi, 1972). His ratings
# A and C stand for errors of up to 1 and 6.
#
# For carbon dioxide, 1333 is not a line that anyone saw. That swing is about as fast as two bends at
# once, so the two mix (Fermi resonance) and show up at 1285 and 1388. This is the value between.
_MORE_ATOMS = {
    water: [("3657(1)", 1), ("1595(1)", 1), ("3756(1)", 1)],
    carbon_dioxide: [("1333(6)", 1), ("667(1)", 2), ("2349(1)", 1)],
    ammonia: [("3337(1)", 1), ("950(6)", 1), ("3444(1)", 2), ("1627(1)", 2)],
    methane: [("2917(1)", 1), ("1534(1)", 2), ("3019(1)", 3), ("1306(6)", 3)],
}
_WEBBOOK = "NIST Chemistry WebBook"

# Heats of formation at absolute zero, from CCCBDB too. Nothing above uses them. No error is
# stated for methane, so 5 is assumed, as in `molecules`.
_FORMATION = {
    hydrogen: quantity("0 kJ/mol"),
    nitrogen: quantity("0 kJ/mol"),
    carbon_monoxide: measured("-113.811(170) kJ/mol", "NIST CCCBDB"),
    carbon_dioxide: measured("-393.145(130) kJ/mol", "NIST CCCBDB"),
    water: measured("-238.902(29) kJ/mol", "NIST CCCBDB"),
    ammonia: measured("-38.946(350) kJ/mol", "NIST CCCBDB"),
    methane: measured("-66.6(50) kJ/mol", "NIST CCCBDB"),
}


def _known(species):
    """The same species, if its shape is listed. This comes before any work on electrons."""
    if species not in _SHAPES:
        known = ", ".join(map(str, _SHAPES))
        raise ChemError(f"the shape of {species} is not listed here, only those of {known}")
    return species


@_cache
def _solved(species):
    return _orbitals.Molecule(_SHAPES[_known(species)], rich=True, leaning=True)


@_cache
def still(species, dodging=True):
    """The energy of a molecule whose nuclei stand still, in hartrees.

    Without `dodging`, electrons feel each other only on average. That is much faster. With so few
    orbitals it even lands closer in three of the five reactions above, but only because its errors
    happen to cancel. With the many orbitals of the other program it is still up to 28 off.
    """
    if not dodging:
        return _solved(species).energy
    return _clusters.estimate(_clusters.Clusters(_solved(species), close=exact("1e-4")))


def swinging(species):
    """What the swings of the coldest molecule add, per mole: half a quantum for each.

    For more than two atoms the measured speeds are of whole jumps, which are a little slower. For
    H2 that would leave out 4%. If it were as much for the others, ammonia would lack 3 to 4 kJ/mol,
    and the heat of making two of it 7. The bound does not include this.
    """
    if _known(species) in _TWO_ATOMS:
        small, lag = _TWO_ATOMS[species]
        waves = measured(small, _WEBBOOK) / 2 - exact(lag) / 4
    else:
        waves = sum(n * measured(speed, _WEBBOOK) for speed, n in _MORE_ATOMS[species]) / 2
    quantum = _constants.planck * _constants.speed_of_light * quantity("100 m^-1")
    return waves * quantum * _constants.avogadro


def _change(r, worth):
    """The worth of all products less that of all reactants."""
    sides = reaction(r)
    for species in [*sides.reactants.amounts, *sides.products.amounts]:
        _known(species)
    return sum(n * worth(s) for s, n in sides.products.amounts.items()) - sum(
        n * worth(s) for s, n in sides.reactants.amounts.items()
    )


def heat_for_still_nuclei(r, dodging=True):
    """The heat of a reaction if nuclei did not swing: electrons alone, with no measured energy.

    Its bound covers rounding only. The true heat was 15 to 51 kJ/mol away in five reactions.
    """
    return _change(r, lambda species: still(species, dodging)) * _PER_MOLE


def heat(r, dodging=True):
    """The heat of a reaction between gases at absolute zero. It is negative if given off.

    Its bound covers rounding and the measured swings only. The true heat was 15 to 51 kJ/mol away
    in five reactions, so do not trust the direction of a smaller heat.

    A large molecule takes long: carbon dioxide about a minute, and the others a few seconds.
    """
    return heat_for_still_nuclei(r, dodging) + _change(r, swinging)


def measured_heat(r):
    """The same from measured heats of formation, to compare with."""
    return _change(r, lambda species: _FORMATION[_known(species)])


_make_ammonia = nitrogen + 3 * hydrogen >> 2 * ammonia


@theorem
def ammonia_gives_heat_but_far_too_little():
    """Measured, it is 78 kJ/mol. Between 45 and 55 of them are missing here.

    Average bond energies do better: they are within 10 at room temperature (see `molecules`).
    Ammonia has a lone pair that reaches far out, where these orbitals do not. The swings may be up
    to about 7 too low (see `swinging`). With that, less would be left, and more missing.
    """
    missing = heat(_make_ammonia) - measured_heat(_make_ammonia)
    return heat(_make_ammonia) < quantity("0 kJ/mol") and quantity(
        "45 kJ/mol"
    ) < missing < quantity("55 kJ/mol")


@theorem
def being_closer_can_be_luck():
    """For ammonia, electrons that do not dodge give a heat nearer to the measured one.

    They leave out more physics, so this is no reason to trust them.
    """
    seen = measured_heat(_make_ammonia)
    rough, better = (abs(heat(_make_ammonia, dodging=x) - seen) for x in (False, True))
    return rough < better / 2


@theorem
def swings_hold_ammonia_back():
    """Ammonia has more bonds that swing. That takes back 81 of the 109 kJ/mol that the
    electrons give, and 28 are left.
    """
    lost = heat(_make_ammonia) - heat_for_still_nuclei(_make_ammonia)
    return quantity("79 kJ/mol") < lost < quantity("82 kJ/mol")


@theorem
def hydrogen_must_lean():
    """Without p functions on hydrogen, H2 is 35 kJ/mol higher, and reactions with it are off."""
    plain = _orbitals.Molecule(_SHAPES[hydrogen], rich=True)
    raised = (_clusters.Clusters(plain, inner=0).energy - still(hydrogen)) * _PER_MOLE
    return abs(raised - quantity("35 kJ/mol")) < quantity("1 kJ/mol")


@theorem
def only_balanced_reactions_of_known_shapes():
    """Benzene is not listed, and hydrogen alone does not make ammonia."""
    for wrong in (3 * acetylene >> 1 * benzene, nitrogen + hydrogen >> 1 * ammonia):
        try:
            heat(wrong)
        except ChemError:
            continue
        return False
    return True
