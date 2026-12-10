"""Molecules from the density of their electrons alone, with how electrons dodge each other.

A state of many electrons is a function of all their places at once. Hohenberg and Kohn (Phys.
Rev. 136, B864 (1964)) proved that the density is enough: how many electrons are at each point
decides which nuclei there are, and with them everything else. So the lowest energy is a rule
that takes a density and gives a number, a functional. Nobody knows the rule, and the proof does
not say it.

Kohn and Sham (Phys. Rev. 140, A1133 (1965)) made it useful. Keep one orbital for each electron,
as in `molecular_orbitals`, which gives most of the motion and all of the push of the clouds on
each other. What is left is small, and is found from the density at each point in space:

- `local`: as in an `electron_gas` of that density.
- `sloped`: also from how fast the density changes there (Perdew, Burke, and Ernzerhof, Phys.
  Rev. Lett. 77, 3865 (1996), known as PBE). All its numbers follow from exact limits.
- `mixed`: the same, with a quarter of its exchange replaced by that of the orbitals (Perdew,
  Ernzerhof, and Burke, J. Chem. Phys. 105, 9982 (1996), known as PBE0).

This costs as little as orbitals alone, and finds most of what they miss. But the rules are
guesses. The energy is not a bound and can be too low, and no next step is sure to be better.
Two errors are known well. An electron pushes itself a little, so clouds spread too far, most of
all when a bond is pulled apart. And electrons in clouds that do not touch cannot dodge each
other, so the weak attraction between all molecules (London) is missing.

What depends on the density at each point is added up over the points of `molecular_grids`. That
is off by about 0.0001 hartrees, or 0.3 kJ/mol, for which no bound is known. The bound that an
energy carries covers everything else. Lengths are in Bohr radii and energies in hartrees.
"""

from chemlean import *

_calculus = use("calculus")
_columns = use("columns")
_constants = use("constants")
_correlation = use("electron_correlation")
_gas = use("electron_gas")
_grids = use("molecular_grids")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_variation = use("variation")
_Column, _ONE = _columns.Column, _columns.ONE
_log, _exp, _cube_root = _columns.logarithm, _columns.exponential, _columns.cube_root

hartree = _orbitals.hartree

# --- Rules for the energy of a density --------------------------------------------------------

_HIGHEST = exp(log(9 * pi / 4) / 3)
_SPACING = exp(log(3 / (4 * pi)) / 3)

# Perdew, Burke, and Ernzerhof (1996). The gas gives back `_SLOW` when its density varies slowly,
# and `_DENSE` when it is dense. Exchange then follows, so that the two cancel for slow changes
# as they do in the gas. `_MOST` keeps the energy above a bound of Lieb and Oxford.
_DENSE = (1 - log(2)) / pi**2
_SLOW = exact("0.06672455060314922")
_FOR_EXCHANGE = _SLOW * pi**2 / 3
_MOST = exact("0.804")


def enhancement(steep, spacing):
    """How many times more exchange there is than in the gas, where the density changes.

    `steep` is the square of the slope of the density, divided by the square of the density.
    """
    square = steep * spacing**2 * (1 / (4 * _HIGHEST**2))
    return 1 + _MOST - _MOST / (1 + square * (_FOR_EXCHANGE / _MOST))


def less_dodging(steep, spacing, gas, spins=1):
    """What slopes take off the correlation per electron, which is `gas` without them.

    `spins` is the average of the parts of both spins to the power 2/3: 1 if they are in pairs.
    """
    square = steep * spacing * (pi / (16 * _HIGHEST)) / spins**2
    scale = _DENSE * spins**3
    share = (_SLOW / _DENSE) / (_exp(-gas / scale) - 1) * square
    return scale * _log(1 + (_SLOW / _DENSE) * square * (1 + share) / (1 + share + share**2))


class Functional:
    """A rule that gives an energy for each small piece of a cloud of electrons."""

    def __init__(self, sloped, exchange=0):
        """`sloped` says whether slopes count, and `exchange` how much is left to the orbitals."""
        self.sloped, self.exchange = sloped, exact(exchange)

    def _apart(self, density, steep):
        """Exchange per volume, with all spins in pairs."""
        spacing = _SPACING / _cube_root(density)
        found = density * _gas.exchange(spacing) * (1 - self.exchange)
        return found * enhancement(steep, spacing) if self.sloped else found

    def paired(self, density, steep=None):
        """The energy per volume, with all spins in pairs."""
        spacing = _SPACING / _cube_root(density)
        dodging = _gas.correlation(spacing)
        if self.sloped:
            dodging = dodging + less_dodging(steep, spacing, dodging)
        return self._apart(density, steep) + density * dodging

    def unpaired(self, up, down, steep_up=None, steep_down=None, steep=None):
        """The energy per volume for a density of each spin, and how steep each and both are.

        Only equal spins keep apart, so each has half of the exchange of twice its density.
        """
        density = up + down
        spacing = _SPACING / _cube_root(density)
        parts = 2 * up / density, 2 * down / density
        dodging = _gas.correlation(spacing, *parts)
        if self.sloped:
            spins = (_cube_root(parts[0]) ** 2 + _cube_root(parts[1]) ** 2) / 2
            dodging = dodging + less_dodging(steep, spacing, dodging, spins)
        apart = self._apart(2 * up, steep_up) + self._apart(2 * down, steep_down)
        return apart / 2 + density * dodging


local = Functional(sloped=False)
sloped = Functional(sloped=True)
mixed = Functional(sloped=True, exchange=exact("1/4"))

# --- Molecules --------------------------------------------------------------------------------

_SHIFT = 2 * _tensors.BITS - _columns.BITS
# One spin may be missing somewhere. The rules need a little of it, which changes no energy.
_LEAST, _PART = _ONE // 10**13, 10**9


def _times(x, y):
    return [a * b >> _columns.BITS for a, b in zip(x, y, strict=True)]


def _added(*lists):
    return list(map(sum, zip(*lists, strict=True)))


class _Cloud:
    """The density of one spin at each point, and its slopes."""

    def __init__(self, grid, cloud):
        n, width = grid.values.sizes
        shift = _variation.BITS - _tensors.BITS
        table = _tensors.Table((n, n), [x >> shift for row in cloud for x in row])
        near = _tensors.sums("ij, jp -> ip", table, grid.values).entries

        def along(entries, times):
            both = list(map(int.__mul__, near, entries))
            rows = (both[k : k + width] for k in range(0, n * width, width))
            return [times * x >> _SHIFT for x in map(sum, zip(*rows, strict=True))]

        self.density = along(grid.values.entries, 1)
        self.slopes = [along(entries, 2) for entries in grid.slopes]


def _square(slopes):
    return _added(*(_times(x, x) for x in slopes))


def _steep(slopes, density):
    """The square of the slope over that of the density."""
    return [
        (square << _columns.BITS) // (x * x >> _columns.BITS or 1)
        for square, x in zip(_square(slopes), density, strict=True)
    ]


class Density(_orbitals.Molecule):
    """The electrons of a molecule, as orbitals in the field that a functional gives them.

    It has all that a `Molecule` has, such as `energy`, `charges`, and `dipole`. `counted` is the
    number of electrons found by adding up over the points, which shows how good they are.
    """

    def __init__(self, molecule_, functional, radii=30, angles=110, rounds=60):
        """Start from a molecule in `molecular_orbitals`, whose integrals are used again.

        `radii` and `angles` say how many points there are around each atom: see `Grid`.
        """
        self.atoms, self.protons = molecule_.atoms, molecule_.protons
        self.filled, self.owner = molecule_.filled, molecule_.owner
        self.integrals = molecule_.integrals
        self.functional, self.exchange = functional, functional.exchange
        self._before = molecule_
        self._size = radii, angles
        self._grid = _grids.Grid(self.integrals, radii, angles)
        self._search(rounds)
        self._settle()

    def _start(self):
        return [self._before._cloud(shapes) for shapes in self._before.shapes]

    def _fields(self, clouds):
        fields = super()._fields(clouds)
        _, more = self._added_up(clouds)
        n = self.integrals.count
        shift = _variation.BITS - _tensors.BITS
        found = [
            [
                [x + (y << shift) for x, y in zip(row, new.entries[i * n :], strict=False)]
                for i, row in enumerate(field)
            ]
            for field, new in zip(fields, more, strict=False)
        ]
        return found if len(found) == 2 else found * 2

    def _settle(self):
        """The energy of the state found: the part with bounds, and the sum over the points."""
        super()._settle()
        found, _ = self._added_up([self._cloud(shapes) for shapes in self.shapes])
        self.energy = self.energy + found

    def _added_up(self, clouds):
        """The energy that the functional gives, and the field in which it puts each spin."""
        if not self._grid.suits(clouds):
            self._grid = _grids.Grid(self.integrals, *self._size, mirrors=False)
        grid = self._grid
        if self.filled[0] == self.filled[1]:
            energies, density, pulls = self._in_pairs(_Cloud(grid, clouds[0]))
        else:
            energies, density, pulls = self._apart(*(_Cloud(grid, cloud) for cloud in clouds))
        self.counted = grid.total(density)
        return grid.total(energies), [self._field(*pull) for pull in pulls]

    def _in_pairs(self, half):
        """For each point: the energy, the density, and what pulls at an electron there."""
        density = [max(2 * x, _LEAST) for x in half.density]
        if not self.functional.sloped:
            n = _Column(entries=density)
            energy = self.functional.paired(n)
            return energy.entries, density, [(_columns.slopes(energy, n)[0].entries, None)]
        slopes = [[2 * x for x in line] for line in half.slopes]
        n, steep = _Column(entries=density), _Column(entries=_steep(slopes, density))
        energy = self.functional.paired(n, steep)
        by_density, by_steep = (x.entries for x in _columns.slopes(energy, n, steep))
        lost, along = _by_slopes(density, steep.entries, by_steep)
        pull = _added(by_density, lost), [_times(along, line) for line in slopes]
        return energy.entries, density, [pull]

    def _apart(self, *clouds):
        """The same for spins that are not all in pairs."""
        both = _added(*(cloud.density for cloud in clouds))
        spins = [
            [max(x, _LEAST, all_ // _PART) for x, all_ in zip(cloud.density, both, strict=True)]
            for cloud in clouds
        ]
        inputs = [_Column(entries=x) for x in spins]
        if not self.functional.sloped:
            energy = self.functional.unpaired(*inputs)
            return (
                energy.entries,
                both,
                [(x.entries, None) for x in _columns.slopes(energy, *inputs)],
            )
        density = _added(*spins)
        slopes = [_added(*lines) for lines in zip(*(c.slopes for c in clouds), strict=True)]
        inputs += [
            _Column(entries=_steep(cloud.slopes, x)) for cloud, x in zip(clouds, spins, strict=True)
        ]
        inputs.append(_Column(entries=_steep(slopes, density)))
        energy = self.functional.unpaired(*inputs)
        found = [x.entries for x in _columns.slopes(energy, *inputs)]
        lost, along = _by_slopes(density, inputs[4].entries, found[4])
        pulls = []
        for s, cloud in enumerate(clouds):
            own, own_along = _by_slopes(spins[s], inputs[2 + s].entries, found[2 + s])
            pulls.append(
                (
                    _added(found[s], lost, own),
                    [
                        _added(_times(along, all_), _times(own_along, mine))
                        for all_, mine in zip(slopes, cloud.slopes, strict=True)
                    ],
                )
            )
        return energy.entries, both, pulls

    def _field(self, value, slopes):
        """The energy of one electron in such a pull, between its functions."""
        grid = self._grid
        n, width = grid.values.sizes
        # Half of the part with two values, as both orders of the functions are added up.
        half = [x * w >> _columns.BITS + 1 for x, w in zip(value, grid.weights, strict=True)]
        lines = [_times(line, grid.weights) for line in slopes or []]
        entries = []
        for k in range(0, n * width, width):
            row = list(map(int.__mul__, half, grid.values.entries[k : k + width]))
            for line, some in zip(lines, grid.slopes, strict=False):
                row = list(map(int.__add__, row, map(int.__mul__, line, some[k : k + width])))
            entries += [x >> _columns.BITS for x in row]
        return grid.between(_tensors.Table((n, width), entries))

    def gap(self):
        """How far the lowest empty orbital is above the highest full one. Not a bound."""
        return min(
            self.level(n + 1, spin) - self.level(n, spin)
            for spin, n in enumerate(self.filled)
            if 0 < n < len(self.levels[spin])
        )


def _by_slopes(density, steep, by_steep):
    """Turn how the energy changes with `steep`, the square of slope over density.

    Into how it changes with the density at the same slope, and, times 2, with the square of the
    slope. Times the slope, the second is the pull along it.
    """
    per = [(y << _columns.BITS) // n for y, n in zip(by_steep, density, strict=True)]
    lost = [-2 * x * y >> _columns.BITS for x, y in zip(steep, per, strict=True)]
    return lost, [(2 * y << _columns.BITS) // n for y, n in zip(per, density, strict=True)]
