"""How electrons in molecules dodge each other, and why that holds molecules together.

In `molecular_orbitals` each electron has an orbital of its own, and feels the others only on
average. In truth they avoid each other from moment to moment, which is called correlation. A
state that can do so is a mixture of many arrangements, each with the electrons in different
orbitals. With every arrangement, the mixture is as good as the orbitals allow. But their number
explodes: nitrogen has 19 million of them in 18 orbitals.

Few of them matter. So the search starts from one arrangement, adds those that are pulled in by
more than a cutoff, mixes them, and repeats (heat-bath configuration interaction: Holmes,
Tubman, and Umrigar, J. Chem. Theory Comput. 12, 3674 (2016)). By the rule of Ritz any mixture
has an energy above the true one, so the choice may be rough. What was found is then worked out
with bounds.

The innermost electrons of each atom heavier than helium stay in pairs, as bonds hardly touch
them. Nuclei stand still, and electrons are slow. Lengths are in Bohr radii and energies in
hartrees.
"""

from bisect import bisect_left as _bisect_left
from itertools import combinations as _combinations
from itertools import compress as _compress
from math import isqrt as _isqrt
from operator import itemgetter as _itemgetter

from chemlean import *

_bonds = use("covalent_bonds")
_constants = use("constants")
_identical = use("identical_particles")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_variation = use("variation")
_BITS, _ONE = _variation.BITS, _variation.ONE

hartree = _orbitals.hartree

# From the integrals on, everything is in whole steps of 2^-64, which is much faster.
_SMALL = 64
_UNIT = 1 << _SMALL


class Orbitals:
    """Orbitals for both spins alike, and how electrons in them push each other.

    `single` is the energy of one electron between two active orbitals, among the nuclei and the
    inner electrons. `push` is a table over pairs of active orbitals, and `pair` gives the place
    of each. `core` is the energy of the nuclei and the inner electrons. Every entry of `single`
    and `push` is within `off` steps of 2^-64 of the truth.
    """

    def __init__(self, molecule_, inner):
        """Use the levels in the mean field of `molecule_`. The lowest `inner` stay full."""
        table = molecule_.integrals
        size = range(table.count)
        average = [
            [(x + y) // 2 for x, y in zip(p, q, strict=True)]
            for p, q in zip(*molecule_.fields, strict=True)
        ]
        # Any orbitals would do, but they must not overlap. Made so, they have small bounds.
        guess = [state for _, state in _variation.states(average, table.overlaps)]
        exactly = _variation.independent(guess, table.overlaps, table.off)
        shapes = [[x for x, _ in shape] for shape in exactly]
        wrong = max(e for shape in exactly for _, e in shape)

        def turned(square):
            """The same table between orbitals, for each two with the first not after the last."""
            half = [[sum(map(int.__mul__, row, c)) >> _BITS for row in square] for c in shapes]
            return [
                sum(map(int.__mul__, half[p], shapes[q])) >> _BITS
                for p in size
                for q in range(p + 1)
            ]

        single = turned(table.energies)
        spread = _itemgetter(*[table.pair[i][j] for i in size for j in size], 0)
        squares = (spread(row) for row in table.pushes)
        halfway = [turned(_square(flat, len(size))) for flat in squares]
        push = [turned(_square(spread(column), len(size))) for column in zip(*halfway, strict=True)]
        # Each of the four sums multiplies an error by at most `reach`, the most that the sizes
        # in an orbital add up to. An error in a shape counts once for each function in the sum.
        reach = max(sum(map(abs, shape)) + len(size) * wrong for shape in shapes) // _ONE + 1
        largest = max(max(map(abs, row)) for row in table.pushes) // _ONE + 1
        strongest = max(max(map(abs, row)) for row in table.energies) // _ONE + 1
        loose = len(size) * wrong
        off = table.off * reach**4 + 4 * loose * reach**3 * largest + 4 * reach**3
        alone = table.off * reach**2 + 2 * loose * reach * strongest + 2 * reach
        self._without(inner, single, push, off, alone, table.pair, molecule_.integrals.repulsion())

    def _without(self, inner, single, push, off, alone, pair, nuclei):
        """Put two electrons in each inner orbital, and make their field part of `single`."""
        core, full = 0, range(inner)
        for i in full:
            core += 2 * single[pair[i][i]]
            for j in full:
                core += 2 * push[pair[i][i]][pair[j][j]] - push[pair[i][j]][pair[i][j]]
        self.core = nuclei + _variation.number((core, 2 * inner * alone + 3 * inner**2 * off))
        rest = range(inner, len(pair))
        self.count = len(rest)
        self.single = [
            [
                single[pair[p][q]]
                + sum(2 * push[pair[p][q]][pair[k][k]] - push[pair[p][k]][pair[q][k]] for k in full)
                >> _BITS - _SMALL
                for q in rest
            ]
            for p in rest
        ]
        kept = [pair[p][q] for p in rest for q in rest if q <= p]
        self.push = [[push[x][y] >> _BITS - _SMALL for y in kept] for x in kept]
        self.pair = [row[: self.count] for row in pair[: self.count]]
        self.off = (alone + 3 * inner * off >> _BITS - _SMALL) + 2


def _square(flat, size):
    return [flat[i * size : (i + 1) * size] for i in range(size)]


class Mixture:
    """The best mixture found of arrangements of electrons.

    An arrangement is a whole number whose bits say which places are taken: first those with
    spin up, and then those with spin down.
    """

    def __init__(self, orbitals, filled, cutoff, start=None, limit=20000):
        """`filled` says how many active electrons have spin up and how many down.

        Arrangements that pull on the state by less than `cutoff` hartrees are left out. The
        search starts with the lowest orbitals full, or with the places in `start`. It never
        leaves the symmetry of its start, so another one can find a higher state.
        """
        n = orbitals.count
        if not all(0 <= number <= n for number in filled):
            raise ChemError(f"{filled} electrons do not fit in {n} orbitals")
        self.orbitals, self._lists = orbitals, {}
        # Which places an electron passes on its way between two others.
        self._passed = [
            [sum(1 << p for p in range(min(i, a) + 1, max(i, a))) for a in range(2 * n)]
            for i in range(2 * n)
        ]
        push, pair = orbitals.push, orbitals.pair
        self._across = [[push[pair[a][a]][pair[b][b]] for b in range(n)] for a in range(n)]
        self._halves = {}
        up, down = start or (range(filled[0]), range(filled[1]))
        if (len(set(up)), len(set(down))) != tuple(filled):
            raise ChemError(f"the start must have {filled} electrons in different places")
        self.arrangements = [sum(1 << p for p in up) | sum(1 << p + n for p in down)]
        self.weights = [_UNIT]
        self._rows = [[0]]
        self._cells = [[self._own(self.arrangements[0])]]
        self._level = self._cells[0][0]
        cut = round(cutoff * _UNIT)
        while True:
            more = self._pulled_in(cut)
            if len(self.arrangements) + len(more) > limit:
                raise ChemError(f"that needs over {limit} arrangements: use a larger cutoff")
            self._add(sorted(more))
            before = self._level
            self._mix()
            if len(more) * 100 <= len(self.arrangements) or before - self._level < _UNIT >> 20:
                break
        self.energy = self._energy(sum(filled))

    # --- The energy between arrangements (the rules of Slater and Condon) ---

    def _places(self, arrangement):
        return [p for p in range(2 * self.orbitals.count) if arrangement >> p & 1]

    def _half(self, bits):
        """The energy of electrons with equal spins in these orbitals, and their push on others."""
        n, push, pair = self.orbitals.count, self.orbitals.push, self.orbitals.pair
        places = [p for p in range(n) if bits >> p & 1]
        energy = sum(self.orbitals.single[a][a] for a in places)
        for a, b in _combinations(places, 2):
            energy += self._across[a][b] - push[pair[a][b]][pair[a][b]]
        return energy, [sum(self._across[a][b] for a in places) for b in range(n)], places

    def _own(self, arrangement):
        """The energy of one arrangement."""
        n, halves = self.orbitals.count, []
        for bits in (arrangement & (1 << n) - 1, arrangement >> n):
            half = self._halves.get(bits)
            if not half:
                half = self._halves[bits] = self._half(bits)
            halves.append(half)
        (energy, field, _), (other, _, places) = halves
        return energy + other + sum([field[b] for b in places])

    def _sign(self, arrangement, i, a):
        """-1 if an electron that goes from i to a passes an odd number of others.

        Swapping two electrons changes the sign of the state, and each one passed is a swap.
        """
        return 1 - 2 * ((arrangement & self._passed[i][a]).bit_count() & 1)

    def _one_moves(self, arrangement, i, a):
        """The energy between an arrangement and the one with the electron in i moved to a."""
        n, pair = self.orbitals.count, self.orbitals.pair
        x, y = i % n, a % n
        row = self.orbitals.push[pair[x][y]]
        total = self.orbitals.single[x][y]
        for q in self._places(arrangement & ~(1 << i)):
            b = q % n
            total += row[pair[b][b]]
            if (q < n) == (i < n):
                total -= self.orbitals.push[pair[x][b]][pair[y][b]]
        return total * self._sign(arrangement, i, a)

    def _two_move(self, i, j, a, b):
        """The same for two that move, from i to a and from j to b, up to the sign."""
        n, push, pair = self.orbitals.count, self.orbitals.push, self.orbitals.pair
        x, y, u, v = i % n, j % n, a % n, b % n
        value = push[pair[x][u]][pair[y][v]]
        return value - push[pair[x][v]][pair[y][u]] if (i < n) == (j < n) else value

    def _between(self, one, two):
        """The energy between two arrangements that differ in one or two places."""
        gone, new = one & ~two, two & ~one
        i, a = _lowest(gone), _lowest(new)
        if gone == 1 << i:
            return self._one_moves(one, i, a)
        j, b = gone.bit_length() - 1, new.bit_length() - 1
        value = self._two_move(i, j, a, b)
        after = one ^ (1 << i) ^ (1 << a)
        return value * self._sign(one, i, a) * self._sign(after, j, b)

    # --- The search, which may be rough ---

    def _moves(self, i, j):
        """Where two electrons can go from i and j, and how hard that pulls, the hardest first."""
        if (i, j) not in self._lists:
            n, push, pair = self.orbitals.count, self.orbitals.push, self.orbitals.pair
            x, y, alike = i % n, j % n, (i < n) == (j < n)
            found = []
            for u in range(n):
                row, swapped = push[pair[x][u]], push[pair[y][u]]
                for v in range(u + 1 if alike else 0, n):
                    value = row[pair[y][v]] - (swapped[pair[x][v]] if alike else 0)
                    found.append((-abs(value), u + i - x, v + j - y, value))
            kept = [
                (size, 1 << a | 1 << b, a, b, value)
                for size, a, b, value in found
                if size and not {a, b} & {i, j}
            ]
            kept.sort()
            self._lists[i, j] = [size for size, *_ in kept], kept
        return self._lists[i, j]

    def _strong(self, i, j, least):
        """The moves from i and j whose pull is at least this."""
        sizes, moves = self._lists.get((i, j)) or self._moves(i, j)
        return moves[: _bisect_left(sizes, 1 - least)]

    def _pulled_in(self, cut):
        """Which arrangements would join the state, if `cut` is the least pull that counts."""
        known, found, n = set(self.arrangements), set(), self.orbitals.count
        for arrangement, weight in zip(self.arrangements, self.weights, strict=True):
            least = cut * _UNIT // max(abs(weight), 1)
            places = self._places(arrangement)
            for i, j in _combinations(places, 2):
                left = arrangement ^ (1 << i) ^ (1 << j)
                found.update(
                    [left | bits for _, bits, *_ in self._strong(i, j, least) if not left & bits]
                )
            if abs(weight) > _UNIT >> 6:
                for i in places:
                    for a in range(n * (i // n), n * (i // n) + n):
                        if arrangement >> a & 1 == 0 and (
                            abs(self._one_moves(arrangement, i, a)) > least
                        ):
                            found.add(arrangement ^ (1 << i) ^ (1 << a))
        return found - known

    def _add(self, more):
        """Put new arrangements in the table of energies, which holds only what is not zero."""
        for new in more:
            at = len(self.arrangements)
            # At most two electrons can move at once, so up to four places may differ.
            apart = map(int.bit_count, map(new.__xor__, self.arrangements))
            near = list(_compress(range(at), map(_WITHIN_FOUR.__getitem__, apart)))
            cells = [self._between(new, self.arrangements[k]) for k in near]
            for k, cell in zip(near, cells, strict=True):
                self._rows[k].append(at)
                self._cells[k].append(cell)
            self._rows.append([*near, at])
            self._cells.append([*cells, self._own(new)])
            self.arrangements.append(new)
            self.weights.append(0)

    def _mix(self, rounds=40):
        """Find the mixture with the lowest energy.

        Each round looks at the state, the change that its error calls for, and the last change,
        and takes the best mixture of these three (Knyazev, SIAM J. Sci. Comput. 23, 517 (2001)).
        """
        # One more place than needed, so that the getter always returns a list. It is not used.
        getters = [_itemgetter(*row, 0) for row in self._rows]
        own = [
            cells[row.index(k)]
            for k, (row, cells) in enumerate(zip(self._rows, self._cells, strict=True))
        ]

        def applied(x):
            pairs = zip(self._cells, getters, strict=True)
            return [sum(map(int.__mul__, cells, get(x))) >> _SMALL for cells, get in pairs]

        state = _scaled(self.weights)
        pulled, last = applied(state), None
        for _ in range(rounds):
            level = _dot(state, pulled)
            error = [y - (level * x >> _SMALL) for x, y in zip(state, pulled, strict=True)]
            if _dot(error, error) < _UNIT >> 34:
                break
            step = []
            for x, d in zip(error, own, strict=True):
                gap = d - level
                step.append(x * _UNIT // (gap if abs(gap) > _UNIT >> 5 else _UNIT >> 5))
            span = [state, _scaled(step)] + ([last] if last else [])
            raised = [pulled, applied(span[1])] + ([applied(last)] if last else [])
            h = [[_dot(x, y) << _BITS - _SMALL for y in raised] for x in span]
            h = [[(h[i][j] + h[j][i]) // 2 for j in range(len(span))] for i in range(len(span))]
            s = [[_dot(x, y) << _BITS - _SMALL for y in span] for x in span]
            shares = [x >> _BITS - _SMALL for x in _variation.states(h, s)[0][1]]
            last = _scaled(_joined(shares[1:], span[1:]))
            state = _scaled(_joined(shares, span))
            pulled = applied(state)
        self.weights, self._level = state, _dot(state, pulled)

    # --- What the state is worth ---

    def _energy(self, electrons):
        """The energy of the mixture with a bound. The weights are whole numbers, so exact."""
        x = self.weights
        above = sum(
            weight * sum(cell * x[k] for k, cell in zip(row, cells, strict=True))
            for weight, row, cells in zip(x, self._rows, self._cells, strict=True)
        )
        below = sum(weight * weight for weight in x)
        # No cell adds more than one `single` for each electron, and two `push` for each two.
        off = (electrons + electrons**2) * self.orbitals.off
        missing = off * sum(map(abs, x)) ** 2
        value = _variation.number(
            ((above << _BITS - _SMALL) // below, (missing << _BITS - _SMALL) // below + 2)
        )
        return self.orbitals.core + value

    def left_out(self, cutoff):
        """How much the arrangements that were left out would still lower the energy.

        An estimate by second-order perturbation, as in `perturbation`. It is not a bound.
        """
        cut, pulls = round(cutoff * _UNIT), {}
        for arrangement, weight in zip(self.arrangements, self.weights, strict=True):
            least = cut * _UNIT // max(abs(weight), 1)
            for i, j in _combinations(self._places(arrangement), 2):
                left = arrangement ^ (1 << i) ^ (1 << j)
                first, second = self._passed[i], self._passed[j]
                for _, bits, a, b, value in self._strong(i, j, least):
                    if left & bits:
                        continue
                    after = left ^ (1 << j) ^ (1 << a)
                    passed = (arrangement & first[a]).bit_count() + (after & second[b]).bit_count()
                    pull = value * weight >> _SMALL
                    new = left | bits
                    pulls[new] = pulls.get(new, 0) + (-pull if passed & 1 else pull)
        for arrangement in self.arrangements:
            pulls.pop(arrangement, None)
        total = sum((pull * pull) // (self._level - self._own(new)) for new, pull in pulls.items())
        return exact(total) / _UNIT


_WITHIN_FOUR = [True] * 5 + [False] * 200


def _lowest(bits):
    return (bits & -bits).bit_length() - 1


def _dot(x, y):
    return sum(map(int.__mul__, x, y)) >> _SMALL


def _scaled(x):
    size = _isqrt(sum(map(int.__mul__, x, x)))
    return [v * _UNIT // size for v in x] if size else list(x)


def _joined(shares, states):
    return [sum(map(int.__mul__, shares, xs)) >> _SMALL for xs in zip(*states, strict=True)]
