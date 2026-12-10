"""Bands: how a crystal turns the levels of its atoms into bands, and what that does in silicon.

Every cell of a crystal pulls on an electron alike, so its states are waves that change by one
phase from cell to cell (Bloch). If an electron can only hop to the next atom (tight binding), the
levels of the atoms spread into a band, `on_site - 2 t cos(k a)`. The bottom of a band gives an
effective mass, and counting electrons against the states of the bands tells metals from
insulators. Filling the bands of silicon with heat gives the carriers of a diode.

Approximate: only the nearest atom is reached, bands are parabolic near their edges, and the
carriers of silicon follow from effective masses, which are fitted. The number of carriers in
silicon is within 15% of what was measured, because a gap of 10 meV more changes it by a fifth.
"""

from chemlean import *

_constants = use("constants")
_k, _h, _hbar = _constants.boltzmann, _constants.planck, _constants.reduced_planck
_e = _constants.elementary_charge
_matrices = use("matrices")
_conjugation = use("conjugation")
_identical = use("identical_particles")
_schrodinger = use("schrodinger")
_calculus = use("calculus")
_solids = use("solids")
_electron = use("particles").electron

_eV = quantity("1 eV")


# Bloch's theorem, and the band of a chain of atoms.


def bloch_wave(order, cells):
    """The state of a ring of cells that turns by `order` whole turns in going once around."""
    return [phase(2 * pi * order * j / cells) for j in range(cells)]


def _alike(x, y):
    gap = x - y
    return abs(gap.re) + abs(gap.im) < exact("1e-12")


@law
def bloch(state, wave_number, spacing):
    """In a crystal that repeats a cell, a state can be chosen so that each cell is the one before
    it times one phase, e^(i k a). The state is the amplitude in each cell, around a ring.

    Only whole turns around the ring fit, so a wave number that does not fit is refused.
    """
    step = phase(wave_number * spacing)
    return all(_alike(state[(j + 1) % len(state)], step * state[j]) for j in range(len(state)))


def has_energy(state, energy, on_site, hop):
    """Whether a state of a ring of atoms has this energy, if each atom hops to its neighbours.

    Each atom has the energy `on_site`, and each hop to the next atom lowers it by `hop`.
    """
    n = len(state)
    return all(
        _alike(on_site * state[j] - hop * (state[j - 1] + state[(j + 1) % n]), energy * state[j])
        for j in range(n)
    )


def band_energy(wave_number, spacing, on_site, hop):
    """The energy of the Bloch wave with this wave number: a cosine, 4 hops wide."""
    return on_site - 2 * hop * cos(wave_number * spacing)


def _in_first_zone(energy, wave_number, spacing, on_site, hop):
    """The wave number is within pi / a of zero, where each state is listed once."""
    return abs(wave_number * spacing) < pi


@law(when=_in_first_zone)
def tight_binding(energy, wave_number, spacing, on_site, hop):
    """Atoms that hop to their nearest neighbours make a cosine band of width 4 hops.

    Approximate: hops to atoms further off are left out.
    """
    return agrees(energy, band_energy(wave_number, spacing, on_site, hop))


def _chain_table(atoms, hops):
    """The table of hops for a ring: `hops[i % len(hops)]` joins atom i to the next, in energies
    of one electronvolt."""
    rows = [[exact(0)] * atoms for _ in range(atoms)]
    for i in range(atoms):
        j = (i + 1) % atoms
        rows[i][j] = rows[j][i] = -hops[i % len(hops)]
    return _matrices.Matrix(rows)


def _ring_level_by_table(index, atoms, on_site, hop):
    """Write down the table of hops for a ring of atoms and find one level by bisection.

    No wave is assumed: the level is pinned down by counting the levels below it.
    """
    t = hop.to("eV")
    level = _matrices.eigenvalue(_chain_table(atoms, [t]), index, -5 * t / 2, 3 * t, halvings=40)
    return on_site + level * _eV


def _a_ring_of_three_or_more(index, atoms, on_site, hop):
    """The ring has at least three atoms, the hop is positive, and the index names a level."""
    return atoms >= 3 and 0 <= index < atoms and hop > 0 * hop


@reduction(
    of=_ring_level_by_table,
    when=_a_ring_of_three_or_more,
    tried=[
        (0, 6, quantity("-6 eV"), quantity("1 eV")),
        (3, 6, quantity("-6 eV"), quantity("1 eV")),
        (5, 8, quantity("-2 eV"), quantity("1.5 eV")),
        (6, 8, quantity("-2 eV"), quantity("1.5 eV")),
    ],
    within=exact("1e-9"),
)
def ring_level(index, atoms, on_site, hop):
    """The energy of a level of a ring of atoms, lowest first.

    A ring has Bloch waves with whole turns around it. All but the lowest come in pairs.
    """
    return band_energy(2 * pi * ((index + 1) // 2) / atoms, exact(1), on_site, hop)


# Effective mass.


def band_mass(hop, spacing):
    """The mass of a free particle whose energy rises like the bottom of this band."""
    return _hbar**2 / (2 * hop * spacing**2)


def _near_the_bottom(energy, wave_number, spacing, on_site, hop):
    """The wave number is less than a quarter of one over the spacing."""
    return abs(wave_number * spacing) < exact("1/4")


@law(when=_near_the_bottom)
def effective_mass(energy, wave_number, spacing, on_site, hop):
    """Near the bottom of a band an electron has the energy of a free particle, h² k² / 2 m*, with
    a mass m* that the band sets. A tighter hop is a lighter electron.

    Approximate: within 1%, which is the size of the next term of the cosine.
    """
    rise = energy - (on_site - 2 * hop)
    free = (_hbar * wave_number) ** 2 / (2 * band_mass(hop, spacing))
    return abs(rise - free) < rise / 100


# Metals and insulators, by counting electrons.


def _alternating_levels(cells, hop_inside, hop_between):
    """The levels of a ring of two atoms in each cell, found from the table of hops, in eV."""
    t = [hop_inside.to("eV"), hop_between.to("eV")]
    width = t[0] + t[1]
    table = _chain_table(2 * cells, t)
    return [
        _matrices.eigenvalue(table, i, -21 * width / 10, 13 * width / 10, halvings=30)
        for i in range(2 * cells)
    ]


def conducts(levels, electrons):
    """Whether electrons that fill the lowest levels, two in each, can be moved by a weak push.

    That is so if the highest filled level is half full, or touches the empty one above it.
    """
    if not 0 <= electrons <= 2 * len(levels):
        raise ChemError(f"{len(levels)} levels cannot hold {electrons} electrons")
    full = electrons // 2
    if electrons % 2 == 1:
        return True
    return 0 < full < len(levels) and agrees(levels[full] - levels[full - 1], 0)


def chain_conducts(electrons_per_cell, hop_inside, hop_between):
    """Whether a ring of four cells conducts, if each cell holds two atoms and these electrons.

    A ring of four is small, but its half-filled level is a degenerate pair, so it cannot show a
    gap that is only the size of a level.
    """
    levels = _alternating_levels(4, hop_inside, hop_between)
    return conducts(levels, 4 * electrons_per_cell)


def _settled_by_counting(electrons_per_cell, hop_inside, hop_between, conducting):
    """The cell holds an odd number of electrons, or the two hops differ."""
    return electrons_per_cell % 2 == 1 or hop_inside != hop_between


@law(when=_settled_by_counting)
def counting(electrons_per_cell, hop_inside, hop_between, conducting):
    """Each band holds two electrons per cell. A crystal whose cells hold an odd number of
    electrons conducts, because a band is half full. With an even number whole bands are full, and
    it insulates if a gap separates the next band.

    Two atoms with equal hops are one atom of half the size, so the gap closes and the rule is out
    of range. Crystals whose bands overlap conduct with an even number; the rule cannot see that.
    """
    return conducting == (electrons_per_cell % 2 == 1)


def _gap_of_a_ring_of_eight(hop_inside, hop_between):
    """The gap above the fourth level of a ring of four cells, found from the table of hops."""
    levels = _alternating_levels(4, hop_inside, hop_between)
    return (levels[4] - levels[3]) * _eV


def _unequal_positive_hops(hop_inside, hop_between):
    """Both hops are positive and differ, so that there is a gap."""
    return (
        hop_inside > 0 * hop_inside
        and hop_between > 0 * hop_between
        and (hop_inside != hop_between)
    )


@reduction(
    of=_gap_of_a_ring_of_eight,
    when=_unequal_positive_hops,
    tried=[
        (quantity("1.5 eV"), quantity("0.5 eV")),
        (quantity("1 eV"), quantity("2.5 eV")),
    ],
    within=exact("1e-6"),
)
def alternating_gap(hop_inside, hop_between):
    """The gap of a chain whose hops alternate: twice the difference of the two."""
    return 2 * abs(hop_inside - hop_between)
