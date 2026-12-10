"""What electrons gain by dodging each other, worked out for one pair at a time.

`coupled_clusters` finds this gain well, but its cost grows so fast that a few more orbitals put it
out of reach. This is the first step of the same calculation (Moller and Plesset, Phys. Rev. 46,
618 (1934)). Two electrons in orbitals i and j push each other into empty orbitals a and b, and

    gain = sum of (ia|jb) (2 (ia|jb) - (ib|ja)) / (e_i + e_j - e_a - e_b),

where (ia|jb) is the push between the clouds i a and j b, and e are the energies of the orbitals.

On its own it is a rough answer, as each pair is blind to the others. But what more orbitals change
is mostly found already here. So `with_more_orbitals` takes the careful energy in a few orbitals,
and adds what this rough one gains from many (Curtiss, Raghavachari, and Pople, J. Chem. Phys. 98,
1293 (1993)). None of this is a bound. Energies are in hartrees.
"""

from chemlean import *

_clusters = use("coupled_clusters")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_variation = use("variation")
_sums, _Table, _ONE = _tensors.sums, _tensors.Table, _tensors.ONE
_COARSE = _variation.BITS - _tensors.BITS


def _pushes(table, full, empty):
    """(ia|jb) for full orbitals i and j, and empty a and b, as a table over "jbia"."""
    n, many, o = table.count, len(table.pushes), len(full)
    size = range(n)
    some = _Table((o, n), [x >> _COARSE for shape in full for x in shape])
    others = _Table((len(empty), n), [x >> _COARSE for shape in empty for x in shape])
    # The full orbitals go first: there are few, so every table after that is small.
    half = [[] for _ in range(o)]
    for k in size:
        rows = [x >> _COARSE for m in size for x in table.pushes[table.pair[m][k]]]
        part = _sums("im, mx -> ix", some, _Table((n, many), rows)).entries
        for i in range(o):
            half[i].append(part[i * many : (i + 1) * many])
    turned = list(zip(*(row for rows in half for row in rows), strict=True))
    whole = [[] for _ in range(o)]
    for k in size:
        rows = [x for m in size for x in turned[table.pair[m][k]]]
        part = _sums("jm, mx -> jx", some, _Table((n, o * n), rows)).entries
        for j in range(o):
            whole[j] += part[j * o * n : (j + 1) * o * n]
    found = _Table((o, n, o, n), [x for rows in whole for x in rows])
    return _sums("bm, jmia -> jbia", others, _sums("am, jkim -> jkia", others, found))


def gain(molecule_, inner=None):
    """What the electrons of a molecule gain, pair by pair. It is below zero, and not a bound.

    The lowest `inner` orbitals stay as they are: by default, one for each atom beyond helium.
    """
    if molecule_.filled[0] != molecule_.filled[1]:
        raise ChemError("this needs electrons that are all in pairs")
    if inner is None:
        inner = sum(1 for z in molecule_.protons if z > 2)
    table, filled = molecule_.integrals, molecule_.filled[0]
    if not 0 <= inner < filled < table.count:
        raise ChemError("there must be active electrons, and empty orbitals for them")
    states = _variation.states(molecule_.fields[0], table.overlaps)
    full, empty = states[inner:filled], states[filled:]
    push = _pushes(table, [x for _, x in full], [x for _, x in empty])
    swapped = _sums("jbia -> jaib", push)
    o, v = len(full), len(empty)
    total = exact(0)
    entries = zip(push.entries, swapped.entries, strict=True)
    for j in range(o):
        for b in range(v):
            for i in range(o):
                level = full[i][0] + full[j][0] - empty[b][0]
                for a in range(v):
                    x, y = next(entries)
                    total += (x * (2 * x - y) << _COARSE) // (level - empty[a][0])
    return exact(total) / _ONE


def quick(molecule_, inner=None):
    """The energy of a molecule with this gain."""
    return molecule_.energy + gain(molecule_, inner)


def with_more_orbitals(clusters, few, many):
    """The energy by `clusters` in the orbitals of `few`, and what `many` would add to it.

    `few` and `many` are the same molecule with different orbitals.
    """
    if few.atoms != many.atoms or few.filled != many.filled:
        raise ChemError("both must be the same molecule, with its atoms in the same places")
    return _clusters.estimate(clusters) + quick(many) - quick(few)
