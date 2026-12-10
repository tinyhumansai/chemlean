"""draft"""

from functools import cache as _cache

from chemlean import *

_angles = use("bond_angles")
_clusters = use("coupled_clusters")
_constants = use("constants")
_isotopes = use("isotopes")
_nuclei = use("moving_nuclei")
_orbitals = use("molecular_orbitals")
_variation = use("variation")
_electron = use("particles").electron.mass
_BITS = _variation.BITS

_NUDGE = exact("0.02")


def _near(x):
    plain = x.value if isinstance(x, Quantity) else x
    return exact(round(plain * 10**9)) / 10**9


def _solved(atoms, places, charge, orbitals):
    pairs = [(a, tuple(p)) for a, p in zip(atoms, places, strict=True)]
    molecule_ = _orbitals.Molecule(pairs, charge=charge, rich=orbitals != "few")
    if orbitals == "dodging":
        return _clusters.estimate(_clusters.Clusters(molecule_)).value
    return molecule_.energy.value


def _felt(atoms, places, charge, orbitals):
    """slopes and stiffness of the energy for all places, centre first."""
    free = [(a, k) for a in range(1, len(atoms)) for k in range(3)]

    def at(*moves):
        moved = [list(p) for p in places]
        for (a, k), way in moves:
            moved[a][k] += way * _NUDGE
        return _solved(atoms, moved, charge, orbitals)

    level = at()
    up = [at((one, 1)) for one in free]
    down = [at((one, -1)) for one in free]
    slopes = [(x - y) / (2 * _NUDGE) for x, y in zip(up, down, strict=True)]
    size = range(len(free))
    table = [[exact(0)] * len(free) for _ in size]
    for i in size:
        table[i][i] = (up[i] + down[i] - 2 * level) / _NUDGE**2
        for j in range(i):
            both = at((free[i], 1), (free[j], 1)) + at((free[i], -1), (free[j], -1))
            rest = up[i] + down[i] + up[j] + down[j] - 2 * level
            table[i][j] = table[j][i] = (both - rest) / (2 * _NUDGE**2)
    return slopes, table


def _whole(table):
    """with the centre, which feels minus all the others"""
    n = len(table)
    top = [[sum(table[i][j] for i in range(a, n, 3) for j in range(b, n, 3)) for b in range(3)] for a in range(3)]
    side = [[-sum(table[i][j] for j in range(b, n, 3)) for b in range(3)] for i in range(n)]
    return [top[a] + [side[j][a] for j in range(n)] for a in range(3)] + [side[i] + table[i] for i in range(n)]


def swings(table, masses):
    roots = [sqrt(m).value for m in masses for _ in range(3)]
    n = range(len(roots))
    scaled = [[_variation.whole(table[i][j] / roots[i] / roots[j] * 1000) for j in n] for i in n]
    one = [[_variation.ONE if i == j else 0 for j in n] for i in n]
    return _variation.states(scaled, one)
