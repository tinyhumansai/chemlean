"""The weak attraction between molecules, from the density of their electrons.

The functionals of `density_functionals` look at the density point by point. Two clouds that do not
touch cannot dodge each other there, so for them two molecules of methane hardly hold together,
and methane would never be a liquid. `weak_attractions` says what is missing: electrons sway
together, and the energy falls by C / R^6. This program finds C for the atoms of a molecule, and
adds the energy to that of the functional (Tkatchenko and Scheffler, Phys. Rev. Lett. 102, 073005
(2009)).

A larger atom leans more easily, and pulls harder. So each atom starts from what is known of it
when free, and is corrected for its size in the molecule:

- The density at each point is shared between the atoms in proportion to what each would have
  there if it were free (Hirshfeld, Theor. Chim. Acta 44, 129 (1977)).
- The volume of an atom is the sum of r^3 over its share. Divided by that of the free atom, it
  says how easily it leans, and the square of that says how hard it pulls.

Near a bond the functional already counts how electrons dodge each other. So the pull is switched
off there, at 0.94 or 0.96 times the sum of the radii of two atoms, depending on the functional.
That number is the only one that was fitted, to 22 pairs of molecules.

The result is an estimate, and not a bound. Each atom sways by itself here, with no others in
between, and that fails for large molecules whose electrons move freely. Lengths are in Bohr
radii and energies in hartrees.
"""

from itertools import permutations as _permutations
from itertools import product as _product
from math import isqrt as _isqrt

from chemlean import *

_columns = use("columns")
_constants = use("constants")
_functionals = use("density_functionals")
_gaussians = use("gaussian_orbitals")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_variation = use("variation")
_BITS, _GRID = _columns.BITS, _gaussians.GRID

hartree = _orbitals.hartree
kilojoules = hartree * _constants.avogadro

# --- Free atoms -------------------------------------------------------------------------------

# How easily each leans (its polarizability), how hard two of them pull (C), and a radius, all in
# atomic units: Tkatchenko and Scheffler (2009), where the first two come from calculations of Chu
# and Dalgarno, J. Chem. Phys. 121, 4083 (2004). Read in the table `vdw-params.csv` of libMBD.
_FREE = {
    H: (exact("4.5"), exact("6.5"), exact("3.10")),
    C: (exact(12), exact("46.6"), exact("3.59")),
    N: (exact("7.4"), exact("24.2"), exact("3.34")),
    O: (exact("5.4"), exact("15.6"), exact("3.19")),
}
_UNPAIRED = {H: 1, C: 2, N: 3, O: 2}

# Where the pull is switched off, as a part of the sum of two radii, and how steeply.
_SWITCH = {_functionals.sloped: exact("0.94"), _functionals.mixed: exact("0.96")}
_STEEPNESS = 20

_known = {}


def _rounded(cloud, kinds):
    """The cloud of an atom, averaged over the 48 ways to turn a cube onto itself.

    A free atom is round, but its state here may have a full orbital along one axis. For s and p
    functions, this average is the same as that over all directions. `kinds` lists the powers of x,
    y, and z in each function.
    """
    # Functions that differ only in their direction come in the same order, so number each kind.
    names = [(kind, kinds[:i].count(kind)) for i, kind in enumerate(kinds)]
    turns = [
        [names.index((tuple(kind[k] for k in order), shell)) for kind, shell in names]
        for order in _permutations(range(3))
    ]

    def entry(i, j):
        # If one is odd along an axis and the other is not, the two sides cancel.
        if any((a - b) % 2 for a, b in zip(kinds[i], kinds[j], strict=True)):
            return 0
        return sum(cloud[turn[i]][turn[j]] for turn in turns) // len(turns)

    return [[entry(i, j) for j in range(len(kinds))] for i in range(len(kinds))]


def _at_points(grid, cloud, start):
    """The density at each point of functions from number `start` on, in steps of 2^-160."""
    n, width = len(cloud), grid.values.sizes[1]
    shift = _variation.BITS - _tensors.BITS
    values = grid.values.part(slice(start, start + n), slice(None))
    table = _tensors.Table((n, n), [x >> shift for row in cloud for x in row])
    near = _tensors.sums("ij, jp -> ip", table, values).entries
    both = list(map(int.__mul__, near, values.entries))
    rows = (both[k : k + width] for k in range(0, n * width, width))
    return [max(x, 0) << _BITS - 2 * _tensors.BITS for x in map(sum, zip(*rows, strict=True))]


def _cubes(grid, place):
    """The cube of the distance of each point from a place."""
    middle = [_columns.steps(x) for x in place]
    squares = [sum((x - y) ** 2 for x, y in zip(p, middle, strict=True)) for p in grid.points]
    return [_isqrt(x) * (x >> _BITS) >> _BITS for x in squares]


def _free(atom, functional, count):
    """The round cloud of a free atom with so many functions, and the sum of r^3 over it."""
    case = atom, functional, count
    if case not in _known:
        place = (0, 0, 0)
        alone = _orbitals.Molecule([(atom, place)], unpaired=_UNPAIRED[atom], rich=True)
        if alone.integrals.count != count:
            alone = _orbitals.Molecule([(atom, place)], 0, _UNPAIRED[atom], True, leaning=True)
        density = _functionals.Density(alone, functional)
        kinds = [kind for shell in alone.integrals.shells for kind in shell.kinds]
        cloud = _rounded(density.cloud(), kinds)
        grid, _ = density.density()
        _known[case] = cloud, _volume(grid, _at_points(grid, cloud, 0), place)
    return _known[case]


def _volume(grid, density, place):
    """The sum of r^3 over a density, with r from a place."""
    amounts = [x * y >> _BITS for x, y in zip(density, _cubes(grid, place), strict=True)]
    return grid.total(amounts)


# --- Atoms in molecules -----------------------------------------------------------------------


def _images(grid, places):
    """For each way to turn a molecule that its grid leaves out: where each atom goes."""
    ends = [min(xs) + max(xs) for xs in zip(*places, strict=True)]
    found = []
    for flips in _product((0, 1), repeat=len(grid.flipped)):
        turned = {k for k, flip in zip(grid.flipped, flips, strict=True) if flip}
        found.append(
            [
                places.index(
                    tuple(e - x if k in turned else x for k, (x, e) in enumerate(zip(place, ends)))
                )
                for place in places
            ]
        )
    return found


class Swaying:
    """How hard the atoms of a molecule pull on others, from the density of its electrons.

    `shares` has the volume of each atom as a part of that of the free atom. `energy` is that of
    all its atoms pulling on each other, in hartrees.
    """

    def __init__(self, density):
        """Start from a `Density` with `rich` orbitals, and the rule `sloped` or `mixed`.

        Places with orbitals and no nucleus, which `Molecule.part` leaves, have no pull.
        """
        if not isinstance(density, _functionals.Density):
            raise ChemError(f"start from a Density of `density_functionals`, not {density!r}")
        if density.functional not in _SWITCH:
            raise ChemError("the pull is fitted to the functionals `sloped` and `mixed` only")
        if not density.rich or not {atom for atom, _ in density.atoms} <= set(_FREE):
            raise ChemError("the pull needs a molecule of H, C, N, and O with `rich` orbitals")
        self.switch = _SWITCH[density.functional]
        grid, cloud = density.density()
        places = [place for _, place in density.integrals.nuclei]
        real = [i for i, z in enumerate(density.protons) if z]
        free, volumes = {}, {}
        for i in real:
            count = density.owner.count(i)
            rounded, volumes[i] = _free(density.atoms[i][0], density.functional, count)
            free[i] = _at_points(grid, rounded, density.owner.index(i))
        total = [sum(some) or 1 for some in zip(*free.values(), strict=True)]
        sizes = {}
        for i in real:
            mine = [x * y // z for x, y, z in zip(cloud, free[i], total, strict=True)]
            at = [exact(x) / _GRID for x in places[i]]
            sizes[i] = _volume(grid, mine, at) / volumes[i]
        # A point that stands for both sides of a mirror counts for the atoms of both.
        images = _images(grid, places)
        self.shares = [sum(sizes[image[i]] for image in images) / len(images) for i in real]
        self.atoms = []
        for i, share in zip(real, self.shares, strict=True):
            leaning, constant, radius = _FREE[density.atoms[i][0]]
            size = radius * exp(log(share) / 3)
            at = [exact(x) / _GRID for x in places[i]]
            self.atoms.append((at, leaning * share, constant * share**2, size))

    @property
    def energy(self):
        """All pulls between its atoms, each counted once."""
        return sum(self._pull(a, b) for i, a in enumerate(self.atoms) for b in self.atoms[:i])

    def _pull(self, one, other):
        """The energy of two atoms, switched off where they touch."""
        apart = sqrt(sum((x - y) ** 2 for x, y in zip(one[0], other[0], strict=True)))
        ratio = apart / (self.switch * (one[3] + other[3]))
        return -_constant(one, other) / apart**6 / (1 + exp(_STEEPNESS * (1 - ratio)))


def _constant(one, other):
    """C for two unlike atoms, from how each leans and how hard two alike pull: London's formula."""
    (_, a, c, _), (_, b, d, _) = one, other
    return 2 * c * d / (b / a * c + a / b * d)


def constant(one, other):
    """C for two molecules far apart, on average over all directions, in atomic units."""
    return sum(_constant(a, b) for a in one.atoms for b in other.atoms)


def _alike(molecule_, kept):
    """Whether a turn of the whole molecule takes the atoms that are kept to all the others."""
    places = [place for _, place in molecule_.integrals.nuclei]
    ends = [min(xs) + max(xs) for xs in zip(*places, strict=True)]
    rest = {(places[i], z) for i, z in enumerate(molecule_.protons) if i not in kept}
    return any(
        {
            (tuple(e - x if f else x for x, e, f in zip(places[i], ends, flips)), z)
            for i, z in enumerate(molecule_.protons)
            if i in kept
        }
        == rest
        for flips, _, _ in molecule_.integrals.mirrors()
    )


def hold(molecule_, count, functional, **points):
    """How two molecules change their energy by being together: from the functional, and the pull.

    `molecule_` has both, and the first `count` atoms are those of the one. Both must have all
    their spins in pairs, and no charge. Below zero means that they hold together. Each is also
    solved alone with the orbitals of both, so that neither gains from borrowing (`Molecule.part`).
    """
    kept = range(count)
    sides = [kept] if _alike(molecule_, kept) else [kept, range(count, len(molecule_.atoms))]
    whole = _functionals.Density(molecule_, functional, **points)
    parts = [_functionals.Density(molecule_.part(side), functional, **points) for side in sides]
    parts *= 3 - len(parts)
    alone = [Swaying(part) for part in parts[: len(sides)]] * (3 - len(sides))
    return (
        whole.energy - sum(part.energy for part in parts),
        Swaying(whole).energy - sum(part.energy for part in alone),
    )
