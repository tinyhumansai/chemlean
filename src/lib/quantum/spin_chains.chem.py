"""Spins in a row, each linked to its neighbours: magnets small enough to be solved.

A state is a dictionary from the directions of all spins, such as (0, 1, 0), to an amplitude. 0 is
up and 1 is down, as for `qubits`. The chain is closed into a ring, and energies are in units of the
link.
"""

from itertools import product as _product

from chemlean import *
from chemlean.units import middle

_angular = use("angular_momentum")
_ladder = use("ladder_states")
_m = use("matrices")
_superposition = use("superposition")
_one, _none = turn(0), turn(0) * 0
_half = exact("1/2")


def _ring(size):
    """The pairs of neighbours. Two spins are linked once."""
    if size < 2:
        raise ChemError("a ring has at least two spins")
    return [(0, 1)] if size == 2 else [(k, (k + 1) % size) for k in range(size)]


def swapping(state, coupling=1):
    """The energy J S.S added over all neighbours, applied to a state (Heisenberg).

    For two spins one half, S.S is half of swapping them, less a quarter. With a positive
    coupling, neighbours would rather be opposite.
    """
    total = {}
    for spins, x in state.items():
        if not set(spins) <= {0, 1}:
            raise ChemError(f"each spin is 0 for up or 1 for down, unlike {spins}")
        for a, b in _ring(len(spins)):
            other = list(spins)
            other[a], other[b] = spins[b], spins[a]
            other = tuple(other)
            for name, part in ((other, x * _half), (spins, x * -(_half**2))):
                total[name] = total.get(name, 0 * part) + part * coupling
    return {spins: x for spins, x in total.items() if not _m.is_zero(x)}


def one_flipped(size, waves):
    """One spin down among many up, spread out as a wave that fits the ring `waves` times."""
    if waves % 1:
        raise ChemError(f"only a whole number of waves fits into a ring, not {waves}")
    return {
        tuple(int(j == k) for j in range(size)): turn(exact(waves * k) / size) for k in range(size)
    }


def _has_two_neighbours(size, waves, coupling):
    """The ring has at least three spins, so each has two neighbours."""
    return size >= 3


@law(when=_has_two_neighbours)
def flips_travel(size, waves, coupling):
    """In a ring of aligned spins, a single flip moves as a wave (Bloch).

    Its energy above the aligned state is -J (1 - cos k), which is above zero if J is negative.
    """
    state = one_flipped(size, waves)
    level = exact(size) / 4 - (1 - turn(exact(waves) / size).re)
    moved = _ladder.scaled(state, level * coupling * _one)
    return swapping(state, coupling) == _ladder.added(moved)  # This drops what is zero.


# The Ising chain: neighbours would rather be equal, and a field across them flips each.


def _wave_energy(share, field):
    """Half the energy of one wave. `share` is how far its phase turns from spin to spin."""
    return sqrt(1 + field**2 - 2 * field * cos(2 * pi * share))


def _cold_enough(size, field):
    """The ring has from 3 to 7 spins, and the field is above a tenth."""
    return isinstance(size, int) and 3 <= size <= 7 and field > 1 / 10


def _cool_the_ring(size, field):
    """Start with every spin along the field, and take away what has more energy, step by step.

    Each step multiplies the state by a number less the energy. What is left in the end is the
    state of least energy, and its average energy is the answer.
    """
    names = range(2**size)
    links = [bin(n ^ (n >> 1 | (n & 1) << size - 1)).count("1") for n in names]
    inner = [exact(2 * broken - size) for broken in links]
    flips = [1 << k for k in range(size)]
    strength = middle(field) if isinstance(field, Quantity) else exact(field)
    # The highest energy is as far above 0 as the lowest is below. So what is left of the lowest
    # grows most for any number above 0, and the best one is a share of the whole range.
    top, state = size * (1 + strength) / 4, [exact(1)] * len(names)

    def energy(now):
        return [
            middle(inner[n] * now[n] - strength * sum(now[n ^ flip] for flip in flips))
            for n in names
        ]

    for _ in range(60):
        turned_ = energy(state)
        state = [middle(top * x - y) for x, y in zip(state, turned_, strict=True)]
        largest = max(state)
        state = [middle(x / largest) for x in state]
    turned_ = energy(state)
    return sum(x * y for x, y in zip(state, turned_, strict=True)) / sum(x * x for x in state)


@reduction(
    of=_cool_the_ring,
    when=_cold_enough,
    tried=[(5, exact(1)), (4, exact("3/5")), (6, exact(2))],
    within=exact("1e-6"),
)
def lowest_energy(size, field):
    """The least energy of a ring of spins that want to be equal, in a field across them.

    Written as fermions, the spins do not feel each other at all. Each wave that fits adds its own
    energy (Jordan and Wigner, Pfeuty).
    """
    return -sum(_wave_energy(exact(2 * k + 1) / (2 * size), field) for k in range(size))


def gap(field):
    """The energy of the first step up in an endless chain. It vanishes where the field is 1."""
    return 2 * abs(1 - abs(field))


@theorem
def two_spins_make_a_singlet_and_a_triplet():
    """The same -3/4 and 1/4 that `angular_momentum` gives for two spins one half."""
    singlet = {(0, 1): _m.root(1 / 2), (1, 0): -_m.root(1 / 2)}
    triplet = {(0, 1): _m.root(1 / 2), (1, 0): _m.root(1 / 2)}
    low, high = _angular.dot(_half, _half, 0), _angular.dot(_half, _half, 1)
    return (
        (low, high) == (-3 / 4, 1 / 4)
        and swapping(singlet) == _ladder.scaled(singlet, low)
        and swapping(triplet) == _ladder.scaled(triplet, high)
    )


@theorem
def four_spins_share_their_pairs():
    """The lowest state of a ring of four has energy -2, below the -3/2 of two separate pairs.

    It is a superposition of both ways to pair them up.
    """

    def paired(a, b, c, d):
        state = {}
        for (x, s), (y, t) in _product(((0, 1), (1, -1)), repeat=2):
            spins = [0] * 4
            spins[a], spins[b], spins[c], spins[d] = x, 1 - x, y, 1 - y
            state[tuple(spins)] = _one * (s * t)
        return state

    one, other = paired(0, 1, 2, 3), paired(0, 3, 2, 1)
    both = _ladder.added(one, other)
    return swapping(both) == _ladder.scaled(both, -2) and swapping(one) != _ladder.scaled(
        one, -3 / 2
    )


@theorem
def a_flip_in_a_magnet_is_a_wave():
    return all(
        flips_travel(size, waves, -1) for size, waves in ((4, 0), (4, 1), (5, 2), (6, 3), (8, 1))
    ) and not flips_travel.applies(2, 1, -1)


@theorem
def opposite_neighbours_are_not_the_lowest_state():
    """Up, down, up, down looks like the best order, but swapping makes it something else."""
    order = {(0, 1, 0, 1): _one}
    average = _superposition.overlap(order, swapping(order))
    return average == -1 and swapping(order) != _ladder.scaled(order, average)


@theorem
def the_order_is_lost_where_the_field_matches_the_link():
    """The gap closes there, and nowhere else. This is a change of phase without any heat."""
    return gap(exact(1)) == 0 and all(gap(exact(x)) > 0 for x in ("0", "9/10", "11/10", "3"))


@theorem
def at_that_point_each_spin_has_energy_minus_four_over_pi():
    """In rings of 10 and of 40 spins the rest is about pi / (6 n^2), and so ever smaller."""

    def left(size):
        shares = [exact(2 * k + 1) / (2 * size) for k in range(size)]
        each = -sum(_wave_energy(share, exact(1)) for share in shares) / size
        return each + 4 / pi

    return abs(left(10)) < exact("0.006") and abs(left(10) / left(40) - 16) < exact("0.1")


@theorem
def a_ring_that_is_too_large_to_follow_is_refused():
    return not lowest_energy.applies(40, exact(1)) and not lowest_energy.applies(5, exact("1/10"))
