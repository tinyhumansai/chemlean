"""Electrons that dodge each other in larger molecules, where arrangements are too many to list.

In `electron_correlation` a state is a mixture of arrangements, and those that matter grow without
end as a molecule grows. But most of them are several separate events at once: two electrons
dodge each other here while two others do so there. How often both happen is the product of how
often each does. So it is enough to know the single events. With T for all ways in which one or
two electrons leave their orbitals, the state is

    e^T = 1 + T + T^2 / 2 + ...

applied to the arrangement with one orbital for each pair (Coester; Cizek, J. Chem. Phys. 45,
4256 (1966)). Then two molecules far apart have exactly the energy of each added up, which no
short list of arrangements gives.

The amounts in T follow from asking that H e^T, seen from each arrangement with one or two
electrons moved, is e^T times the energy. The equations are those of Helgaker, Jorgensen, and
Olsen, Molecular Electronic-Structure Theory (2000), section 13.7, for molecules whose electrons
are all in pairs. Three electrons that dodge at once are then added approximately (Raghavachari,
Trucks, Pople, and Head-Gordon, Chem. Phys. Lett. 157, 479 (1989)).

The price is that the rule of Ritz does not hold: the energy may be below the true one, and it is
not a bound. It fails where one arrangement is no longer a fair start, such as in molecules that
are pulled apart. Lengths are in Bohr radii and energies in hartrees.
"""

from chemlean import *

_correlation = use("electron_correlation")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_sums, _Table, _ONE = _tensors.sums, _tensors.Table, _tensors.ONE

hartree = _orbitals.hartree

# In the rules below, i to n are orbitals that start full, and a to d those that start empty.


def _swapped(both, two, less):
    """Twice one table, minus the same table with two indices swapped."""
    return both.times(2) - _sums(f"{two} -> {less}", both)


class Clusters:
    """How electrons in pairs leave their orbitals, one or two at a time.

    `energy` is that of the whole molecule. `singles` and `doubles` hold the amounts in T, with
    indices "ai" and "aibj". `missed` is how far the equations are from being fulfilled, at most.
    """

    def __init__(self, molecule_, inner=None, rounds=60, close=None):
        """Solve for the amounts, until no equation is off by more than `close` hartrees.

        The lowest `inner` orbitals stay full: by default, one for each atom beyond helium.
        """
        if molecule_.filled[0] != molecule_.filled[1]:
            raise ChemError("coupled clusters need electrons that are all in pairs here")
        if inner is None:
            inner = sum(1 for z in molecule_.protons if z > 2)
        orbitals = _correlation.Orbitals(molecule_, inner)
        self.full = molecule_.filled[0] - inner
        self.empty = orbitals.count - self.full
        if self.full < 1 or self.empty < 1:
            raise ChemError("there must be active electrons, and empty orbitals for them")
        self.core, n = orbitals.core, orbitals.count
        shift = 64 - _tensors.BITS
        self._single = _Table((n, n), [x >> shift for row in orbitals.single for x in row])
        pairs = [k for row in orbitals.pair for k in row]
        short = [[x >> shift for x in row] for row in orbitals.push]
        self._push = _Table((n,) * 4, [short[k][m] for k in pairs for m in pairs])
        self._levels = self._field(self._single, self._push)
        o, v = self.full, self.empty
        self.singles = _Table((v, o), [0] * (v * o))
        self.doubles = _Table((v, o, v, o), [0] * (v * o) ** 2)
        self._solve(rounds, round((close or exact("1e-8")) * _ONE))
        self.energy = self.core + self._worth()

    def _ranges(self, kinds):
        """Ranges of orbitals, for letters such as "ovov": full, empty, full, empty."""
        return [slice(None, self.full) if k == "o" else slice(self.full, None) for k in kinds]

    def _field(self, single, push):
        """The energy of one electron in the field of all pairs."""
        n, full = single.sizes[0], range(self.full)
        entries, flat = list(single.entries), push.entries
        for k in full:
            near = flat[k * n + k :: n * n]
            for p in range(n):
                for q in range(n):
                    entries[p * n + q] += 2 * near[p * n + q] - flat[((p * n + k) * n + k) * n + q]
        return _Table((n, n), entries)

    def _dressed(self):
        """Both tables of energies, as seen by electrons after the single moves: e^-T H e^T.

        An electron may be put in a only as far as it did not come from i, and can be taken from
        i also where it went.
        """
        n, full = self._single.sizes[0], self.full
        out = _sums("ai -> ia", self.singles)

        def turned(table, rest):
            """Change the first index of a table as "a", and put it last."""
            width = len(table.entries) // n
            rows = _Table((n, width), table.entries)
            if rest == "new":
                some = _sums("ai, ix -> ax", self.singles, rows.part(slice(full), slice(None)))
                entries = rows.entries[: full * width] + list(
                    map(int.__sub__, rows.entries[full * width :], some.entries)
                )
            else:
                some = _sums("ia, ax -> ix", out, rows.part(slice(full, None), slice(None)))
                entries = (
                    list(map(int.__add__, rows.entries[: full * width], some.entries))
                    + rows.entries[full * width :]
                )
            rows = _sums("px -> xp", _Table((n, width), entries))
            return _Table(table.sizes, rows.entries)

        single, push = self._single, self._push
        for step in ("new", "old"):
            single = turned(single, step)
        for step in ("new", "old", "new", "old"):
            push = turned(push, step)
        return single, push

    def _wrong(self):
        """By how much each equation is off, for one electron that moves and for two."""
        single, push = self._dressed()
        field = self._field(single, push)

        def g(kinds):
            return push.part(*self._ranges(kinds))

        def f(kinds):
            return field.part(*self._ranges(kinds))

        t = self.doubles
        u = _swapped(t, "aibj", "ajbi")
        ovov = g("ovov")
        crossed = _swapped(ovov, "ldkc", "lckd")

        one = f("vo") + _sums("ckdi, adkc -> ai", u, g("vvov"))
        one -= _sums("akcl, kilc -> ai", u, g("ooov"))
        one += _sums("aick, kc -> ai", u, f("ov"))

        # Two electrons push each other out, and push each other on in their new places.
        two = g("vovo") + _sums("cidj, acbd -> aibj", t, g("vvvv"))
        stay = g("oooo") + _sums("cidj, kcld -> kilj", t, ovov)
        two += _sums("akbl, kilj -> aibj", t, stay)

        # One of them, and one of another pair. What follows holds for both ways around.
        past = g("oovv") - _sums("aldi, kdlc -> kiac", t, ovov).half()
        past = _sums("bkcj, kiac -> aibj", t, past)
        half = -past.half() - _sums("ajbi -> aibj", past)
        near = g("voov").times(2) - _sums("acki -> aikc", g("vvoo"))
        near += _sums("aidl, ldkc -> aikc", u, crossed).half()
        half += _sums("bjck, aikc -> aibj", u, near).half()

        # Each of them alone, in the field of all others.
        new = f("vv") - _sums("bkdl, ldkc -> bc", u, ovov)
        old = f("oo") + _sums("cldj, kdlc -> kj", u, ovov)
        half += _sums("aicj, bc -> aibj", t, new) - _sums("aibk, kj -> aibj", t, old)
        return one, two + half + _sums("bjai -> aibj", half)

    def _solve(self, rounds, close):
        """Change each amount by its error over the energy of the move, again and again.

        The best mixture of the last few rounds is used each time (Pulay, Chem. Phys. Lett. 73,
        393 (1980)). None of this has to be trusted, as `missed` says how good the result is.
        """
        n = self._levels.sizes[0]
        level = self._levels.entries[:: n + 1]
        gaps = [a - i for a in level[self.full :] for i in level[: self.full]]
        if min(gaps) <= 0:
            raise ChemError("an empty orbital is below a full one, so this is no fair start")
        tried, changes = [], []
        for _ in range(rounds):
            one, two = self._wrong()
            self.missed = exact(max(map(abs, one.entries + two.entries))) / _ONE
            if self.missed * _ONE <= close:
                return
            step = [-x * _ONE // gap for x, gap in zip(one.entries, gaps, strict=True)]
            both = [gap + other for gap in gaps for other in gaps]
            step += [-x * _ONE // gap for x, gap in zip(two.entries, both, strict=True)]
            now = self.singles.entries + self.doubles.entries
            tried = [*tried, list(map(int.__add__, now, step))][-6:]
            changes = [*changes, step][-6:]
            found = _best(tried, changes)
            some = len(gaps)
            self.singles = _Table(self.singles.sizes, found[:some])
            self.doubles = _Table(self.doubles.sizes, found[some:])
        raise ChemError(f"the equations are still off by {show(self.missed)} after {rounds} rounds")
