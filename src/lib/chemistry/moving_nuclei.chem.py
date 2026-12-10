"""Molecules that find their own length and swing, with nothing to hold them but electrons.

No spring and no bond goes in. At every moment the electrons are solved for where the nuclei are,
the energy says how hard the nuclei are pushed, and they move as Newton says. A bond is what comes
out: a length at which nothing pushes, and a swing around it.

Electrons are far lighter than nuclei and settle at once (Born and Oppenheimer). They come from
`molecular_orbitals`, so lengths are good to a few percent, and bonds are too stiff: they swing 10
to 35% too fast. `covalent_bonds` does better for hydrogen. `electron_correlation` lets electrons
dodge each other, and is not used here. The nuclei move without quantum mechanics, which would keep
even the coldest molecule swinging a little.

Lengths are in Bohr radii, energies in hartrees, and masses in electron masses, unless an answer
has a unit.
"""

from functools import cache as _cache

from chemlean import *

_bodies = use("interacting_bodies")
_constants = use("constants")
_isotopes = use("isotopes")
_orbitals = use("molecular_orbitals")
_oscillations = use("oscillations")
_statistical = use("statistical_mechanics")
_electron = use("particles").electron.mass

# How long one unit of time is when hbar, the electron mass, and the hartree are all 1.
_moment = _constants.reduced_planck / _orbitals.hartree
_picometre = quantity("1 pm")

# How many hydrogens fill up an atom, and the corners of a tetrahedron that they sit at. The angle
# in ammonia and water is a few degrees smaller, which hardly changes their lengths.
_CORNERS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
_HYDROGENS = {C: 4, N: 3, O: 2}


def _near(length):
    """A length as a short fraction, since the electrons are solved for an exact place."""
    plain = length.value if isinstance(length, Quantity) else length
    return exact(round(plain * 10**9)) / 10**9


# Many questions below share the same lengths, and solving for the electrons takes a while.
@_cache
def _two_atoms(first, second, length, charge=0, unpaired=0):
    return _orbitals.in_pairs(first, second, length, charge=charge, unpaired=unpaired).energy


@_cache
def _filled_with_hydrogen(centre, length):
    side = _near(length / sqrt(3))
    corners = _CORNERS[: _HYDROGENS[centre]]
    hydrogens = [(H, tuple(side * x for x in corner)) for corner in corners]
    return _orbitals.Molecule([(centre, (0, 0, 0)), *hydrogens]).energy


def energy_at(first, second, order, length):
    """The energy of a molecule whose bonds all have this length.

    For a single bond between C, N, or O and H, every place for a hydrogen is filled, as in
    methane, ammonia, and water. H2, N2, O2, and CO are molecules of two atoms. There are no
    others, as two bare atoms of carbon, say, are not the single bond that joins them in ethane.
    """
    if second == H and first in _HYDROGENS and order == 1:
        return _filled_with_hydrogen(first, _near(length))
    if (first, second, order) == (O, O, 2):
        # Two of its electrons stay alone. In the others, none do.
        return _two_atoms(first, second, _near(length), unpaired=2)
    if (first, second, order) not in [(H, H, 1), (N, N, 3), (C, O, 3), (O, C, 3)]:
        raise ChemError(f"no molecule here has a {first}-{second} bond of order {order}")
    return _two_atoms(first, second, _near(length))


def _valley(energy, *widths):
    """Where a curve of energies is lowest, and how fast it rises to both sides.

    It walks downhill until both neighbours are higher, and draws a parabola through the three.
    Then it does so again around the lowest place, with the points closer together. How fast the
    curve rises changes along it, so that needs one more round than the place.
    """
    known, middle, step = {}, exact(2), widths[0]

    def at(x):
        if x not in known:
            known[x] = energy(x)
        return known[x]

    while not at(middle) < at(middle - step):
        middle -= step
    while not at(middle) < at(middle + step):
        middle += step
        if middle > 8:
            raise ChemError("these atoms never settle: they push each other apart at any length")
    for width in widths:
        points = [(x, at(x)) for x in (middle - width, middle, middle + width)]
        lowest = _orbitals.lowest_point(points)
        middle = exact(round(lowest.value * 10**6)) / 10**6
    below, level, above = (value for _, value in points)
    return lowest, (below - 2 * level + above) / width**2


def _let_the_nuclei_settle(first, second, order):
    """Solve the electrons for one length after another, until the nuclei are not pushed."""
    widths = exact("0.2"), exact("0.05")
    lowest, _ = _valley(lambda x: energy_at(first, second, order, x), *widths)
    return lowest * _orbitals.bohr


# The size of an atom in picometres, in single, double, and triple bonds: Pyykko and Atsumi,
# Chem. Eur. J. 15, 186 and 12770 (2009), and Pyykko, Riedel, and Patzschke, ibid. 11, 3511 (2005).
_RADII = {C: (75, 67, 60), N: (71, 60, 54), O: (63, 57, 53), H: (32,)}


def _ordinary_bond(first, second, order):
    """The bond joins C, N, or O to another of them or to H, and is single, double, or triple."""
    return (
        first in _HYDROGENS
        and second in _RADII
        and isinstance(order, int)
        and 1 <= order <= len(_RADII[second])
    )


@reduction(
    of=_let_the_nuclei_settle,
    when=_ordinary_bond,
    tried=[(C, H, 1), (O, H, 1), (N, N, 3), (C, O, 3)],
    within=exact("0.06"),
)
def bond_length(first, second, order):
    """An atom has nearly the same size in every molecule, so a length is the sum of two sizes.

    Approximate: to a few percent. The sizes were fitted to measured molecules, and not to these
    electrons.
    """
    return (_RADII[first][order - 1] + _RADII[second][order - 1]) * _picometre


@_cache
def spring(first, second, charge=0):
    """The length of the bond between two atoms, and how stiff it is, from a few energies."""
    options = {"charge": charge} if charge else {}
    widths = (exact(width) for width in ("0.2", "0.05", "0.02"))
    return _valley(lambda x: _two_atoms(first, second, _near(x), **options), *widths)


def _nuclei(one, other):
    """The masses of two nuclei: of the atoms, without their electrons."""
    atoms = (_isotopes.isotope(*atom) for atom in (one, other))
    return [atom.mass / _electron - atom.protons for atom in atoms]


def _let_the_nuclei_swing(one, other, charge):
    """Pull two nuclei apart, let go, and move them as their electrons push, until they turn back.

    At each moment the electrons are solved twice, with the nuclei a little nearer and a little
    further apart, and the difference in energy is the push. The way in is half a swing.
    """
    (first, _), (second, _) = one, other
    aside = exact("0.01")

    def energy(length):
        # Not remembered, so that the formula does not seem faster than it is.
        return _orbitals.in_pairs(first, second, length, charge=charge).energy

    def push(left, right):
        length = _near(right.place[0] - left.place[0])
        return [(energy(length + aside) - energy(length - aside)) / (2 * aside)]

    # Any start will do, but a wide swing is slower than a small one, as a bond is no ideal spring.
    lowest, _ = _valley(energy, exact("0.2"), exact("0.05"))
    start = _near(lowest) + exact("0.03")
    light, heavy = _nuclei(one, other)
    nuclei = [
        _bodies.body(light, (exact(0),), (exact(0),)),
        _bodies.body(heavy, (start,), (exact(0),)),
    ]
    step, before = sqrt(light * heavy / (light + heavy)) / 10, None
    for passed, (left, right) in enumerate(_bodies.follow(nuclei, push, step), start=1):
        parting = right.velocity[0] - left.velocity[0]
        if parting > 0:
            # It turned around during the last step.
            over = parting / (parting - before)
            return 2 * (passed - over) * step * _moment
        before = parting


def _all_in_pairs(one, other, charge):
    """The atoms are H, He, Li, C, N, or O, and the molecule is not O2, so its electrons pair up."""
    atoms = [one[0], other[0]]
    electrons = sum(_isotopes.atomic_number(atom) for atom in atoms) - charge
    known = all(atom in (H, He, Li, C, N, O) for atom in atoms)
    return known and electrons % 2 == 0 and atoms != [O, O]


@reduction(
    of=_let_the_nuclei_swing,
    when=_all_in_pairs,
    tried=[((H, 1), (H, 1), 0), ((He, 4), (H, 1), 1)],
    within=exact("0.01"),
)
def swing_time(one, other, charge):
    """A bond swings like a spring, so three energies near its lowest point set the time.

    Each atom is a pair of an element and its mass number, such as `(H, 1)`. Approximate: a wide
    swing takes longer.
    """
    (first, _), (second, _) = one, other
    _, stiffness = spring(first, second, charge)
    return _oscillations.vibration_period(*_nuclei(one, other), stiffness) * _moment


def waves(one, other, charge=0):
    """How fast a bond swings, as the number of waves of light per length that swing as fast."""
    return 1 / (swing_time(one, other, charge) * _constants.speed_of_light)


# Measured lengths, and swings in waves per centimetre: Huber and Herzberg (1979), in the NIST
# Chemistry WebBook, https://webbook.nist.gov.
_MEASURED = {
    ((H, 1), (H, 1)): ("74.144", "4401.21"),
    ((Li, 7), (H, 1)): ("159.57", "1405.65"),
    ((N, 14), (N, 14)): ("109.768", "2358.57"),
    ((C, 12), (O, 16)): ("112.8323", "2169.81358"),
}
_per_centimetre = quantity("100 m^-1")


@theorem
def lengths_come_out_within_6_percent():
    """Nothing about these molecules went in, except which nuclei they have."""
    return all(
        abs(spring(a, b)[0] * _orbitals.bohr / (exact(length) * _picometre) - 1) < exact("0.06")
        for ((a, _), (b, _)), (length, _) in _MEASURED.items()
    )


@theorem
def bonds_swing_10_to_35_percent_too_fast():
    """Electrons that do not dodge each other hold the nuclei too stiffly."""
    return all(
        exact("1.1") < waves(*atoms) / (exact(speed) * _per_centimetre) < exact("1.35")
        for atoms, (_, speed) in _MEASURED.items()
    )


@theorem
def heavy_hydrogen_swings_slower_by_the_measured_factor():
    """The error in the stiffness drops out. Measured: 3115.50 for D2 and 4401.21 for H2."""
    ratio = waves((H, 2), (H, 2)) / waves((H, 1), (H, 1))
    return abs(ratio - exact("3115.50") / exact("4401.21")) < exact("0.001")


@theorem
def shared_pairs_pull_atoms_together():
    """Methane, ammonia, and water: the more protons in the middle, the shorter the bond."""
    lengths = [bond_length.raw(atom, H, 1) for atom in (C, N, O)]
    return lengths[0] > lengths[1] > lengths[2]


@theorem
def two_hydrogens_are_not_the_sum_of_their_sizes():
    """Hydrogen has no inner electrons to keep its shape, and its own molecule is an exception."""
    return not bond_length.applies(H, H, 1) and bond_length.gap(H, H, 1) > exact("0.08")


@theorem
def no_bond_is_fourfold_here():
    return not bond_length.applies(C, C, 4) and bond_length(C, C, 1) == quantity("150 pm")


@theorem
def oxygen_is_left_out_of_the_swings():
    """Two of its electrons stay alone, and `spring` would force them into a pair."""
    return not swing_time.applies((O, 16), (O, 16), 0)


@theorem
def air_is_too_cold_to_swing():
    """One quantum of swinging in nitrogen is far more than a collision in warm air can give."""
    quantum = _constants.planck / swing_time((N, 14), (N, 14), 0)
    return _statistical.boltzmann_ratio(quantum, quantity("300 K")) < exact("1e-4")
