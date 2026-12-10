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

from chemlean import *

_columns = use("columns")
_constants = use("constants")
_functionals = use("density_functionals")
_grids = use("molecular_grids")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_variation = use("variation")
_weak = use("weak_attractions")
_ONE, _BITS = _columns.ONE, _columns.BITS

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
    n = len(kinds)
    place = {}
    # Functions with the same powers in another order come in the same order in each shell.
    for i, kind in enumerate(kinds):
        shell = sum(1 for other in kinds[:i] if other == kind)
        place[kind, shell] = i
    shells = [sum(1 for other in kinds[:i] if other == kind) for i, kind in enumerate(kinds)]
    turns = []
    for order in _permutations(range(3)):
        turns.append(
            [
                place[tuple(kind[k] for k in order), shell]
                for kind, shell in zip(kinds, shells, strict=True)
            ]
        )
    found = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            # If one is odd along an axis and the other is not, the two sides cancel.
            if all((a - b) % 2 == 0 for a, b in zip(kinds[i], kinds[j], strict=True)):
                found[i][j] = sum(cloud[turn[i]][turn[j]] for turn in turns) // len(turns)
    return found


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
    found = []
    middle = [_columns.steps_of(x) for x in place]
    for point in grid.points:
        square = sum((x - y) ** 2 for x, y in zip(point, middle, strict=True))
        found.append(_columns.root_of(square) * (square >> _BITS) >> _BITS)
    return found


def _free(atom, functional):
    """The round cloud of a free atom, and the sum of r^3 over it."""
    if (atom, functional) not in _known:
        place = (0, 0, 0)
        alone = _orbitals.Molecule([(atom, place)], unpaired=_UNPAIRED[atom], rich=True)
        density = _functionals.Density(alone, functional)
        kinds = [kind for shell in alone.integrals.shells for kind in shell.kinds]
        cloud = _rounded(density.cloud(), kinds)
        grid, _ = density.density()
        at_points = _at_points(grid, cloud, 0)
        amounts = [x * y >> _BITS for x, y in zip(at_points, _cubes(grid, place), strict=True)]
        _known[atom, functional] = cloud, grid.total(amounts)
    return _known[atom, functional]
