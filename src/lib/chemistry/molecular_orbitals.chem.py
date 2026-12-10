"""Molecules from the equation of Schrodinger: orbitals shared by several nuclei.

Nuclei are thousands of times heavier than electrons, so the electrons settle as if the nuclei
stood still (Born and Oppenheimer). For each shape of a molecule that gives one energy, and the
shape with the lowest energy is the one that the molecule takes.

As in `many_electrons`, each electron gets an orbital of its own in the average field of the
others, and by the rule of Ritz the true energy is below the result. Here every orbital is a
mixture of the orbitals that the atoms bring, and of nothing else (Pople's STO-3G set). That is
rough: energies are 1% too high, and bonds are too weak. But shapes, charges, and magnetism
come out, and nothing about a molecule goes in except its nuclei and its number of electrons.

Lengths are in Bohr radii and energies in hartrees.
"""

from operator import itemgetter as _itemgetter

from chemlean import *

_atoms = use("many_electrons")
_constants = use("constants")
_gaussians = use("gaussian_orbitals")
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_matter = use("matter")
_variation = use("variation")
_BITS, _ONE = _variation.BITS, _variation.ONE

hartree = _atoms.hartree
bohr = _hydrogen.bohr_radius

# Three Gaussians stand in for each orbital of an atom: Hehre, Stewart, and Pople, J. Chem. Phys.
# 51, 2657 (1969), from basissetexchange.org. First the exponents for 1s, then for 2s and 2p.
_EXPONENTS = {
    H: ("3.425250914 0.6239137298 0.168855404", ""),
    He: ("6.362421394 1.158922999 0.3136497915", ""),
    Li: ("16.11957475 2.936200663 0.794650487", "0.6362897469 0.1478600533 0.0480886784"),
    C: ("71.61683735 13.04509632 3.53051216", "2.941249355 0.6834830964 0.2222899159"),
    N: ("99.10616896 18.05231239 4.885660238", "3.780455879 0.8784966449 0.2857143744"),
    O: ("130.7093214 23.80886605 6.443608313", "5.033151319 1.169596125 0.38038896"),
}
_INNER = [exact(x) for x in ["0.1543289673", "0.5353281423", "0.4446345422"]]
_OUTER = [exact(x) for x in ["-0.09996722919", "0.3995128261", "0.7001154689"]]
_TILTED = [exact(x) for x in ["0.155916275", "0.6076837186", "0.3919573931"]]


def brought(atom, place):
    """The orbitals that an atom brings: those of its filled and its outer shells."""
    if atom not in _EXPONENTS:
        raise ChemError(f"there are no orbitals here for {atom}")
    inner, outer = ([exact(x) for x in text.split()] for text in _EXPONENTS[atom])
    shells = [_gaussians.Shell(place, inner, _INNER)]
    if outer:
        shells.append(_gaussians.Shell(place, outer, _OUTER, _TILTED))
    return shells


class Molecule:
    """The best state found for electrons around nuclei that stand still."""

    def __init__(self, atoms, charge=0, unpaired=0, rounds=60):
        """`atoms` lists pairs of an element and its place (x, y, z).

        `unpaired` is how many more electrons have spin up than down.
        """
        self.atoms = list(atoms)
        self.protons = [_isotopes.atomic_number(atom) for atom, _ in atoms]
        electrons = sum(self.protons) - charge
        if (electrons - unpaired) % 2 or not 0 <= unpaired <= electrons:
            raise ChemError(f"{electrons} electrons cannot leave {unpaired} unpaired")
        self.filled = ((electrons + unpaired) // 2, (electrons - unpaired) // 2)
        shells = [brought(atom, place) for atom, place in self.atoms]
        self.owner = [i for i, some in enumerate(shells) for shell in some for _ in shell.kinds]
        nuclei = [(z, place) for z, (_, place) in zip(self.protons, self.atoms, strict=True)]
        self.integrals = _gaussians.Integrals([x for some in shells for x in some], nuclei)
        if max(self.filled) > self.integrals.count:
            raise ChemError("there are more electrons than places for them")
        self._search(rounds)
        self._settle()

    def _search(self, rounds):
        """Let the orbitals settle in the field of all electrons. This is only a guess."""
        table = self.integrals
        fields, before = self._fields([self._start()] * 2), None
        for _ in range(rounds):
            found = [_variation.states(fields[0], table.overlaps)]
            same = self.filled[0] == self.filled[1]
            found.append(found[0] if same else _variation.states(fields[1], table.overlaps))
            self.levels = [[level for level, _ in kept] for kept in found]
            self.shapes = [
                [shape for _, shape in kept[:n]] for kept, n in zip(found, self.filled, strict=True)
            ]
            new = self._fields([self._cloud(shapes) for shapes in self.shapes])
            fields = [_atoms.mixed(x, y) for x, y in zip(new, fields, strict=True)]
            total = sum(sum(some[:n]) for some, n in zip(self.levels, self.filled, strict=True))
            if before is not None and abs(total - before) < _ONE >> 17:
                break
            before = total

    def _start(self):
        """The clouds of the separate atoms, for half of the electrons.

        From bare nuclei the search can end in a state that is not the lowest.
        """
        cloud = [[0] * self.integrals.count for _ in range(self.integrals.count)]
        left = dict(enumerate(self.protons))
        kinds = [kind for shell in self.integrals.shells for kind in shell.kinds]
        for i, (atom, kind) in enumerate(zip(self.owner, kinds, strict=True)):
            if sum(kind) == 0:
                cloud[i][i] = min(left[atom], 2) * _ONE // 2
                left[atom] -= min(left[atom], 2)
            else:
                cloud[i][i] = left[atom] * _ONE // 6
        return cloud

    def _cloud(self, shapes):
        columns = [[shape[i] for shape in shapes] for i in range(self.integrals.count)]
        return [[sum(map(int.__mul__, x, y)) >> _BITS for y in columns] for x in columns]

    def _fields(self, clouds):
        """The energy of one electron among all others, between its functions, for each spin."""
        table, size = self.integrals, range(self.integrals.count)
        both = [x + y for p, q in zip(*clouds, strict=True) for x, y in zip(p, q, strict=True)]
        flat = [0] * len(table.pushes)
        for i in size:
            for j in size:
                flat[table.pair[i][j]] += both[i * len(size) + j]
        push = [sum(map(int.__mul__, row, flat)) >> _BITS for row in table.pushes]
        # One more place than needed, so that the getter always returns a list. It is not used.
        spots = [_itemgetter(*row, 0) for row in table.pair]
        fields = []
        for cloud in clouds[: 1 if self.filled[0] == self.filled[1] else 2]:
            field = [[0] * len(size) for _ in size]
            for i in size:
                rows = [table.pushes[table.pair[i][k]] for k in size]
                for j in range(i + 1):
                    # Electrons with equal spins keep apart, which lowers their energy.
                    apart = sum(
                        sum(map(int.__mul__, cloud[k], spots[j](rows[k]))) >> _BITS for k in size
                    )
                    value = table.energies[i][j] + push[table.pair[i][j]] - apart
                    field[i][j] = field[j][i] = value
            fields.append(field)
        return fields if len(fields) == 2 else fields * 2

    def _settle(self):
        """The energy, the charges, and the dipole of the state found, with bounds."""
        table, size = self.integrals, range(self.integrals.count)
        off = table.off
        kept = [_variation.independent(some, table.overlaps, off) for some in self.shapes]
        cloud = [[(0, 0)] * len(size) for _ in size]
        for shape in kept[0] + kept[1]:
            for i, row in enumerate(cloud):
                more = _variation.products([shape[i]], shape)
                cloud[i] = [(x + y, e + f) for (x, e), (y, f) in zip(row, more, strict=True)]
        flat = [x for row in cloud for x in row]

        def mean(entries):
            return _variation.between([[x for row in entries for x in row]], _WHOLE, flat, off)

        full = self._paired(cloud)
        energy = mean(table.energies)
        energy = energy + _variation.between(table.pushes, full, full, off) / 2
        for shapes in kept:
            for a, one in enumerate(shapes):
                for b, two in enumerate(shapes[: a + 1]):
                    rows = [_variation.products([x], two) for x in one]
                    both = self._paired(rows)
                    push = _variation.between(table.pushes, both, both, off)
                    energy = energy - (push / 2 if a == b else push)
        self.energy = energy + table.repulsion()
        self.charges = []
        for atom, z in enumerate(self.protons):
            mine = [
                [x if self.owner[i] == atom else 0 for x in row]
                for i, row in enumerate(table.overlaps)
            ]
            self.charges.append(z - mean(mine))
        self.dipole = tuple(
            sum(z * place[k] for z, (_, place) in zip(self.protons, self.atoms, strict=True))
            - mean(table.places[k])
            for k in range(3)
        )

    def _paired(self, rows):
        """A table between functions as a list over pairs of them."""
        flat = [(0, 0)] * len(self.integrals.pushes)
        for i, row in enumerate(rows):
            for j, (x, e) in enumerate(row):
                y, f = flat[self.integrals.pair[i][j]]
                flat[self.integrals.pair[i][j]] = x + y, e + f
        return flat

    def level(self, number, spin=0):
        """The energy of an orbital, counted from 1. This is a guess, and not a bound."""
        return _variation.as_fraction(self.levels[spin][number - 1])


_WHOLE = [(_ONE, 0)]
