"""Pairs that are created and destroyed together, and the separate excitations they hide.

A cold Bose gas, or a metal with a gap, has terms that add or remove two particles at once. The
Bogoliubov transformation mixes adding and removing, b = u a + v a-dagger, so that the new
operators still follow the rule of swapping (u^2 - v^2 = 1 for bosons, u^2 + v^2 = 1 for
fermions) and the pair energy falls apart into excitations that stand alone. The bosons are a weakly
pushing condensate with E = sqrt(e (e + 2 g n)): sound at small momentum, free atoms at large. The
fermions have E = sqrt(xi^2 + gap^2) (Bogoliubov and Valatin).
"""

from chemlean import *

_cold = use("cold_atoms")
_constants = use("constants")
_isotopes = use("isotopes")
_ladder = use("ladder_states")
_m = use("matrices")
_many = use("many_particles")
_superconductivity = use("superconductivity")
_hbar, _h = _constants.reduced_planck, _constants.planck
_one = turn(0)
# One, give or take 1e-30. A state times this has bounds, so products of roots stay quick.
_ROUND = Quantity.bounded(exact(1), (0,) * 7, exact("1e-30"))
_STEINHAUER = "Steinhauer et al., arXiv:cond-mat/0111438 (PRL 88, 120407)"
_LOPES = "Lopes et al., arXiv:1706.01867 (PRL 119, 190404)"
_JOULE = quantity("1 J").dimension


def _energy(*values):
    """Whether every value is an energy. It never raises, so that a range can use it."""
    return all(isinstance(x, Quantity) and x.dimension == _JOULE for x in values)


def _must_be_energies(**values):
    for name, x in values.items():
        if not _energy(x):
            raise ChemError(f"the {name} must be an energy, such as quantity('1 eV'): {x!r}")


def _is(x, unit):
    return isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension


def _all_above_zero(*values):
    return all(x > 0 * x for x in values)


# ---- The mixing, for bosons and fermions ----


def _operators(kind, u, v):
    """The mixed operator b-dagger = u a1-dagger + v a2 (an annihilator for the other place), and b."""
    if kind not in ("bosons", "fermions"):
        raise ChemError(f"the kind is 'bosons' or 'fermions', not {kind!r}")
    add, remove = (
        (_many.add_boson, _many.remove_boson)
        if kind == "bosons"
        else (_many.add_fermion, _many.remove_fermion)
    )
    up = _many.mixed([(_one * u, add(0)), (_one * v, remove(1))])
    down = _many.mixed([(_one * u, remove(0)), (_one * v, add(1))])
    return up, down, add, remove


def _test_states(kind):
    if kind == "bosons":
        return [{(2, 1): _one}, {(0, 3): _one, (1, 1): turn(1 / 4)}, {(0, 0): _one}]
    return [{(1, 0): _one}, {(1, 1): _one, (0, 0): turn(1 / 3)}, {(0, 1): _one}]


@law
def bogoliubov_keeps_swapping(u, v, kind):
    """The mix b = u a + v a-dagger swaps like a particle of its kind: b b-dagger -/+ b-dagger b = 1.

    The sign is minus for bosons, which needs u^2 - v^2 = 1, and plus for fermions, which needs
    u^2 + v^2 = 1. It is worked out with the operators of `many_particles` on states with
    several particles, so it does not rest on the two sums.
    """
    up, down, _, _ = _operators(kind, u, v)
    sign = -1 if kind == "bosons" else 1
    return all(
        _ladder.added(down(up(s)), _ladder.scaled(up(down(s)), _one * sign)) == s
        for s in _test_states(kind)
    )


def _hamiltonian(kind, kinetic, push):
    """The energy of the pair of places: A (n1 + n2) + B (pair created + pair destroyed).

    For bosons A = e + g n and B = g n. For fermions A = xi (both places have xi) and B = -gap.
    `kinetic` and `push` are numbers in one unit of energy.
    """
    _, _, add, remove = _operators(kind, 1, 0)
    a, b = (kinetic + push, push) if kind == "bosons" else (kinetic, -push)
    count = [_many.one_after_another(add(i), remove(i)) for i in (0, 1)]
    made = _many.one_after_another(add(0), add(1))
    lost = _many.one_after_another(remove(1), remove(0))
    return _many.mixed([(_one * a, count[0]), (_one * a, count[1]), (_one * b, made), (_one * b, lost)])


@law
def bogoliubov_separates_excitations(u, v, kinetic, push, energy, kind):
    """b-dagger = u a1-dagger + v a2 raises the pair energy by exactly `energy`: [H, b-dagger] = E b-dagger.

    H is the pair Hamiltonian of `kind` with `kinetic` and `push` (for fermions, xi and the gap), and
    the check is made with the operators of `many_particles` on states with several particles. So
    the pair energy has become excitations that stand alone, each costing E.
    """
    up, _, _, _ = _operators(kind, u, v)
    h = _hamiltonian(kind, kinetic, push)
    return all(
        _ladder.added(h(up(s)), _ladder.scaled(up(h(s)), -_one))
        == _ladder.scaled(up(s), _one * energy)
        for s in _test_states(kind)
    )


# ---- Bosons: a weakly pushing condensate ----


def excitation_energy(kinetic, push):
    """The energy of one excitation of a weakly pushing gas: sqrt(e (e + 2 g n)) (Bogoliubov).

    `kinetic` is hbar^2 k^2 / 2 m of a free atom and `push` is g n, the energy that one atom
    gains from the others. The two are energies.
    """
    _must_be_energies(kinetic=kinetic, push=push)
    if kinetic < 0 * kinetic or push < 0 * push:
        raise ChemError("the kinetic energy and the push are not below zero")
    return sqrt(kinetic * (kinetic + 2 * push))


def _bose_levels(kinetic, push, sector, index, size):
    """A level of the pair Hamiltonian on a ladder cut after `size` pairs, from its matrix.

    The places are k and -k. Only states with `sector` more atoms in k than in -k mix, so the
    matrix has the states (m + sector, m) for m up to `size`. What lies beyond is dropped.
    """
    ratio = kinetic / push
    names = [(m + sector, m) for m in range(size + 1)]
    energy = _hamiltonian("bosons", ratio, exact(1))
    columns = [energy({name: _one * _ROUND}) for name in names]
    zero = _one * _ROUND * 0
    table = _m.Matrix([c.get(name, zero) for c in columns] for name in names)
    top = (sector + 2 * index + 1) * (ratio + 1)
    return _m.eigenvalue(table, index, exact(-2), top, halvings=40) * push


def _one_excitation_on_a_ladder(kinetic, push):
    """The lowest atom-count-one level less the lowest even one, on a ladder of 20 pairs.

    Each level is the lowest eigenvalue of a matrix built from `add_boson` and `remove_boson`.
    The extra atom in k cannot be paired, so it is an excitation that stands alone.
    """
    return _bose_levels(kinetic, push, 1, 0, 20) - _bose_levels(kinetic, push, 0, 0, 20)


def _ladder_reaches(kinetic, push):
    """The kinetic energy is from a fifth of the push to 50 times it, so 12 pairs are enough."""
    return _energy(kinetic, push) and push > 0 * push and push <= 5 * kinetic <= 250 * push


@reduction(
    of=_one_excitation_on_a_ladder,
    when=_ladder_reaches,
    tried=[
        (quantity("1 eV"), quantity("1 eV")),
        (quantity("3 eV"), quantity("1 eV")),
        (quantity("1 eV"), quantity("4 eV")),
        (quantity("40 eV"), quantity("1 eV")),
    ],
    within=exact("1e-7"),
)
def bogoliubov_energy(kinetic, push):
    """One excitation of a pair of places costs sqrt(e (e + 2 g n)), as the matrix of the pair says.

    Approximate: the ladder is cut, so the pairs of a squeezed ground state are cut with it.
    """
    return excitation_energy(kinetic, push)


def sound_speed(density, mass, length):
    """The speed of sound of a weakly pushing gas: sqrt(g n / m), with g = 4 pi hbar^2 a / m."""
    _positive(density, "m^-3", "density")
    _positive(mass, "kg", "mass")
    _positive(length, "m", "scattering length")
    return _hbar * sqrt(4 * pi * length * density) / mass


def _positive(x, unit, name):
    if not (_is(x, unit) and x > 0 * x):
        raise ChemError(f"the {name} must be a quantity in {unit} above zero: {x!r}")


def push_energy(density, mass, length):
    """g n = 4 pi hbar^2 a n / m: the energy that an atom gains from the others."""
    return mass * sound_speed(density, mass, length) ** 2


def healing_length(density, length):
    """The length 1 / sqrt(8 pi n a) at which kinetic energy and push are equal."""
    _positive(density, "m^-3", "density")
    _positive(length, "m", "scattering length")
    return 1 / sqrt(8 * pi * density * length)


def _weakly_pushing(energy, momentum, mass, density, length):
    """The gas is dilute, n a^3 below 1/1000, and the wave is long, hbar k a below 1/10."""
    return (
        all(_is(x, u) for x, u in ((energy, "J"), (momentum, "kg m/s"), (mass, "kg")))
        and _is(density, "m^-3")
        and _is(length, "m")
        and _all_above_zero(mass, density, length)
        and density * length**3 < exact("1/1000")
        and momentum * length < _hbar / 10
    )


@law(when=_weakly_pushing)
def bogoliubov_spectrum(energy, momentum, mass, density, length):
    """An excitation of momentum p costs sqrt(e (e + 2 g n)), with e = p^2 / 2m (Bogoliubov).

    Approximate: it leaves out terms of order sqrt(n a^3), under 3% in this range.
    """
    kinetic = momentum**2 / (2 * mass)
    return agrees(energy, excitation_energy(kinetic, push_energy(density, mass, length)))


def _dilute(density, length):
    """The gas is dilute: n a^3 is below 1/1000."""
    return (
        _is(density, "m^-3")
        and _is(length, "m")
        and _all_above_zero(density, length)
        and density * length**3 < exact("1/1000")
    )


depletion_coefficient = 8 / (3 * sqrt(pi))
"""8 / (3 sqrt(pi)) = 1.5045: how many atoms leave the condensate, over sqrt(n a^3)."""


def _dilute_share(fraction, density, length):
    """The gas is dilute: n a^3 is below 1/1000."""
    return _dilute(density, length)


@law(when=_dilute_share)
def quantum_depletion(fraction, density, length):
    """Even at zero temperature, the share of atoms out of the condensate is (8 / 3 sqrt(pi)) sqrt(n a^3).

    Approximate: the next terms are of order n a^3, which is under 3% of the whole in this range.
    """
    return agrees(fraction, depletion_coefficient * sqrt(density * length**3))


def _summed_depletion(density, length):
    """Every pair of modes k, -k adds v^2 atoms; this sums v^2 over all of space for the share.

    v^2 follows from the pair Hamiltonian as (A / E - 1) / 2. Lengths are in units of the
    healing length, and the sum is split at 1: Simpson with 20 steps for k up to 1, then 20
    for the rest, with the length turned over so that it is finite.
    """
    scale = sqrt(8 * pi * density * length)

    def v_squared(x):
        ratio = 1 / (x * x + 1)
        root = sqrt(1 - ratio * ratio)
        return ratio * ratio / (2 * root * (1 + root))

    def inner(t):
        return t * t * v_squared(t)

    def outer(u):
        # v^2 / u^4 at x = 1 / u, in a form that stays finite at u = 0.
        ratio = u * u / (1 + u * u)
        root = sqrt(1 - ratio * ratio)
        return 1 / (2 * root * (1 + root) * (1 + u * u) ** 2)

    def simpson(f):
        steps = 20
        weights = [1, *(4 if i % 2 else 2 for i in range(1, steps)), 1]
        return sum(w * f(exact(i) / steps) for i, w in enumerate(weights)) / (3 * steps)

    area = simpson(inner) + simpson(outer)
    return scale**3 * area / (2 * pi**2 * density)


@reduction(
    of=_summed_depletion,
    when=_dilute,
    tried=[
        (quantity("1e20 m^-3"), quantity("5e-9 m")),
        (quantity("1e19 m^-3"), quantity("2e-9 m")),
    ],
    within=exact("1e-4"),
)
def depleted_share(density, length):
    """Zero-temperature depletion is (8 / 3 sqrt(pi)) sqrt(n a^3), as the sum over modes says.

    Approximate: the sum is by Simpson's rule, and the gas is taken as uniform.
    """
    return depletion_coefficient * sqrt(density * length**3)


# ---- Fermions: pairs with a gap ----


def quasiparticle_energy(xi, gap):
    """The energy of an excitation of a paired metal: sqrt(xi^2 + gap^2).

    `xi` is the energy of the electron from the Fermi level. It may be below zero.
    """
    _must_be_energies(xi=xi, gap=gap)
    if xi == 0 * xi and gap == 0 * gap:
        raise ChemError("with no energy and no gap there is nothing to measure: give one of them")
    return sqrt(xi**2 + gap**2)


def _paired_levels(xi, gap):
    """The cost of an unpaired electron, from the four states of a pair of places k-up, -k-down.

    The matrix of the even states (none, or both) is [[0, -gap], [-gap, 2 xi]], and each state with
    one electron costs xi. The cost is the lowest of those less the lowest of the first.
    """
    scale = abs(xi) + abs(gap)
    energy = _hamiltonian("fermions", xi / scale, gap / scale)

    def lowest(names):
        columns = [energy({name: _one}) for name in names]
        table = _m.Matrix([c.get(name, _one * 0) for c in columns] for name in names)
        return _m.eigenvalue(table, 0, exact(-3), exact(3), halvings=40)

    return (lowest([(1, 0), (0, 1)]) - lowest([(0, 0), (1, 1)])) * scale


def _some_energy(xi, gap):
    """Both are energies and at least one is not zero."""
    return _energy(xi, gap) and not (xi == 0 * xi and gap == 0 * gap)


@reduction(
    of=_paired_levels,
    when=_some_energy,
    tried=[
        (quantity("0 meV"), quantity("1 meV")),
        (quantity("3 meV"), quantity("4 meV")),
        (quantity("-5 meV"), quantity("2 meV")),
        (quantity("20 meV"), quantity("0.2 meV")),
    ],
    within=exact("1e-8"),
)
def paired_energy(xi, gap):
    """An unpaired electron in a paired metal costs sqrt(xi^2 + gap^2), as the four states say.

    The gap is given, as in mean-field theory, and not worked out from the attraction.
    """
    return quasiparticle_energy(xi, gap)


