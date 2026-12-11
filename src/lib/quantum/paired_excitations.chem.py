"""Pairs that are created and destroyed together, and the separate excitations they hide.

A cold Bose gas, or a metal with a gap, has terms that add or remove two particles at once. The
Bogoliubov transformation mixes adding and removing, b = u a + v a-dagger, so that the new
operators still follow the rule of swapping (u^2 - v^2 = 1 for bosons, u^2 + v^2 = 1 for
fermions) and the pair energy falls apart into excitations that stand alone. The bosons are a weakly
pushing condensate with E = sqrt(e (e + 2 g n)): sound at small momentum, free atoms at large. The
fermions have E = sqrt(xi^2 + gap^2) (Bogoliubov and Valatin).
"""

from numbers import Rational as _Rational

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
    """Whether every value is an energy, a number or an unknown. It never raises."""
    return all(getattr(x, "dimension", None) == _JOULE for x in values)


def _must_be_energies(**values):
    for name, x in values.items():
        if not _energy(x):
            raise ChemError(f"the {name} must be an energy, such as quantity('1 eV'): {x!r}")


def _is(x, unit):
    return isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension


def _must_be_numbers(**values):
    """The mix and energies of the pair matrix are plain numbers, not units or truth values."""
    plain = quantity("1").dimension
    for name, x in values.items():
        ok = (isinstance(x, _Rational) and not isinstance(x, bool)) or (
            isinstance(x, Quantity) and x.dimension == plain
        )
        if not ok:
            raise ChemError(f"the {name} must be a plain number, such as exact('3/4'): {x!r}")


def _all_above_zero(*values):
    return all(x > 0 * x for x in values)


# ---- The mixing, for bosons and fermions ----


def _operators(kind, u, v):
    """The mix b-dagger = u a1-dagger + v a2 and its partner b, and the adding and removing used."""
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
    """The mix b = u a + v a-dagger swaps like a particle of its kind: [b, b-dagger] = 1.

    For fermions the bracket is a sum. Bosons need u^2 - v^2 = 1, and fermions u^2 + v^2 = 1. It is
    worked out with the operators of `many_particles` on states of
    several particles, so it does not rest on the two sums.
    """
    _must_be_numbers(u=u, v=v)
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
    return _many.mixed(
        [(_one * a, count[0]), (_one * a, count[1]), (_one * b, made), (_one * b, lost)]
    )


@law
def bogoliubov_separates_excitations(u, v, kinetic, push, energy, kind):
    """The mix b-dagger = u a1-dagger + v a2 satisfies [H, b-dagger] = E b-dagger.

    H is the pair Hamiltonian of `kind` with `kinetic` and `push` (for fermions, xi and the
    gap). The check is made with the operators of `many_particles` on states of several
    particles. So the pair energy has become excitations that stand alone, each costing E.
    """
    _must_be_numbers(u=u, v=v, kinetic=kinetic, push=push, energy=energy)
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
    return _m.eigenvalue(table, index, exact(-2), top, halvings=32) * push


def _one_excitation_on_a_ladder(kinetic, push):
    """The lowest level with one atom more in k than in -k, less the lowest with as many.

    The ladder has 14 pairs.

    Each level is the lowest eigenvalue of a matrix built from `add_boson` and `remove_boson`.
    The extra atom in k cannot be paired, so it is an excitation that stands alone.
    """
    return _bose_levels(kinetic, push, 1, 0, 14) - _bose_levels(kinetic, push, 0, 0, 14)


def _ladder_reaches(kinetic, push):
    """The kinetic energy is from a quarter of the push to 50 times it, so 14 pairs are enough."""
    return _energy(kinetic, push) and push > 0 * push and push <= 4 * kinetic <= 200 * push


@reduction(
    of=_one_excitation_on_a_ladder,
    when=_ladder_reaches,
    tried=[
        (quantity("1 eV"), quantity("1 eV")),
        (quantity("3 eV"), quantity("1 eV")),
        (quantity("1 eV"), quantity("4 eV")),
        (quantity("40 eV"), quantity("1 eV")),
    ],
    within=exact("1e-6"),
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


def trapped_sound_speed(chemical_potential, mass):
    """The slope of the spectrum of a condensate in a harmonic trap: (32 / 15 pi) sqrt(mu / m).

    This is not the speed of sound of a uniform gas, sqrt(mu / m), with mu = g n at the centre. A
    Bragg pulse measures the average frequency, which is hbar^2 k^2 / 2 m S(k) from the f-sum
    rule (Steinhauer et al.). At small k the structure factor of each place is hbar k / 2 m c,
    with the local speed c = sqrt(g n / m). So the slope is 1 / (the average of 1 / c over the
    atoms), and for the Thomas-Fermi density n = n0 (1 - r^2 / R^2) that is 32 / (15 pi) of the
    central speed. The potential is an energy and the mass is in kg.
    """
    _must_be_energies(chemical_potential=chemical_potential)
    _positive(mass, "kg", "mass")
    if chemical_potential <= 0 * chemical_potential:
        raise ChemError(f"the chemical potential must be above zero: {chemical_potential!r}")
    return 32 / (15 * pi) * sqrt(chemical_potential / mass)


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

    Approximate: it leaves out terms of relative order sqrt(n a^3), which is below 0.032 here.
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
    """At zero temperature, (8 / 3 sqrt(pi)) sqrt(n a^3) of the atoms are out of the condensate.

    Approximate: it is the first term in sqrt(n a^3), below 0.032 here. The next is not worked out.
    """
    return agrees(fraction, depletion_coefficient * sqrt(density * length**3))


def _summed_depletion(density, length):
    """Every pair of modes k, -k adds v^2 atoms; this sums v^2 over all of space for the share.

    v^2 follows from the pair Hamiltonian as (A / E - 1) / 2. Lengths are in units of the
    healing length, and the sum is split at 1: Simpson with 20 steps for k up to 1, then 20
    for the rest, with the length turned over so that it is finite.
    """
    scale = sqrt(8 * pi * density * length)

    def inner(x):
        # x^2 v^2, with v^2 = (1 / s - 1) / 2 and s = E / A = x sqrt(x^2 + 2) / (x^2 + 1).
        s = x * sqrt(x * x + 2) / (x * x + 1)
        return x / ((x * x + 1) * 2 * sqrt(x * x + 2) * (1 + s))

    def outer(u):
        # x^2 v^2 / u^2 with x = 1 / u, in a form that stays finite at u = 0.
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
    within=exact("1e-6"),
)
def depleted_share(density, length):
    """Zero-temperature depletion is (8 / 3 sqrt(pi)) sqrt(n a^3), as the sum over modes says.

    Approximate: the sum is Simpson's rule, within 3e-7 of the formula, for a uniform gas. The sum
    has no edge of its own, as only Bogoliubov modes enter it: the range is that of the theory.
    """
    return depletion_coefficient * sqrt(density * length**3)


# ---- Fermions: pairs with a gap ----


def quasiparticle_energy(xi, gap):
    """The energy of an excitation of a paired metal: sqrt(xi^2 + gap^2).

    `xi` is the energy of the electron from the Fermi level. It may be below zero.
    """
    _must_be_energies(xi=xi, gap=gap)
    if gap == 0 * gap and xi == 0 * xi:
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


# ---- Theorems ----

_RUBIDIUM = _isotopes.isotope(Rb, 87).mass
_DENSITY, _LENGTH = quantity("1e20 m^-3"), quantity("5e-9 m")
_EV = quantity("1 eV")


@theorem
def mixes_keep_the_rule_of_swapping_only_when_u_and_v_fit_the_kind():
    """On states of several particles: bosons need u^2 - v^2 = 1, fermions u^2 + v^2 = 1."""
    ok = bogoliubov_keeps_swapping
    try:
        ok(1, 0, "anyons")
        refused = False
    except ChemError as error:
        refused = "bosons" in str(error)
    return (
        ok(exact("5/4"), exact("3/4"), "bosons")
        and ok(exact("13/12"), exact("5/12"), "bosons")
        and not ok(exact(1), exact(1), "bosons")
        and not ok(exact("3/5"), exact("4/5"), "bosons")
        and ok(exact("3/5"), exact("4/5"), "fermions")
        and not ok(exact(1), exact(1), "fermions")
        and not ok(exact("5/4"), exact("3/4"), "fermions")
        and refused
    )


@theorem
def the_mix_turns_a_pair_into_excitations_that_stand_alone():
    """Bosons with e = 2 and g n = 15: E = 8, u = 5/4, v = 3/4. Fermions with xi = 7 and gap = 24:
    E = 25, u = 4/5, and the weight of the hole is -3/5. Other mixes and other energies fail."""
    sep = bogoliubov_separates_excitations
    bose = (exact(2), exact(15))
    fermi = (exact(7), exact(24))
    return (
        sep(exact("5/4"), exact("3/4"), *bose, exact(8), "bosons")
        and not sep(exact("5/4"), exact("3/4"), *bose, exact(9), "bosons")
        and not sep(exact(1), exact(0), *bose, exact(8), "bosons")
        and not sep(exact("3/4"), exact("5/4"), *bose, exact(8), "bosons")
        and sep(exact("4/5"), exact("-3/5"), *fermi, exact(25), "fermions")
        and not sep(exact("4/5"), exact("3/5"), *fermi, exact(25), "fermions")
        and not sep(exact(1), exact(0), *fermi, exact(25), "fermions")
    )


@theorem
def levels_of_the_pair_matrix_are_a_ground_energy_plus_whole_numbers_of_excitations():
    """With e = g n: one more atom in k costs E, a second level of the same count costs 2 E, and
    two more atoms in k cost 2 E, from the matrices of 15 states each."""
    level = _bose_levels
    ground = level(_EV, _EV, 0, 0, 14)
    energy = excitation_energy(_EV, _EV)
    return (
        agrees(level(_EV, _EV, 1, 0, 14) - ground, energy)
        and agrees(level(_EV, _EV, 0, 1, 14) - ground, 2 * energy)
        and agrees(level(_EV, _EV, 2, 0, 14) - ground, 2 * energy)
    )


@theorem
def the_pair_matrix_agrees_with_the_formula_up_to_its_edges_and_not_beyond():
    """Six cases just inside each edge are within 1e-6. A tenth of the push is too little
    kinetic energy for a ladder of 14 pairs, and 100 times is too much."""
    low = [_EV * (exact(25 + k) / 100) for k in range(6)]
    high = [_EV * (exact(50) - exact(k) / 2) for k in range(6)]
    return (
        all(abs(bogoliubov_energy.gap(e, _EV)) < exact("1e-6") for e in low + high)
        and bogoliubov_energy.applies(_EV, _EV)
        and not bogoliubov_energy.applies(_EV / 10, _EV)
        and not bogoliubov_energy.applies(100 * _EV, _EV)
        and not bogoliubov_energy.applies(0 * _EV, _EV)
        and not bogoliubov_energy.applies(1, _EV)
    )


@theorem
def sound_is_linear_at_small_momentum_and_free_atoms_at_large():
    """With e at a ten-thousandth of g n, E is c p within 1e-4. With e at ten thousand times g n,
    E less e is g n within 1e-4."""
    push, mass = _EV, quantity("1 kg")
    small, large = push / 10_000, push * 10_000
    speed = sqrt(push / mass)
    return abs(excitation_energy(small, push) / (speed * sqrt(2 * mass * small)) - 1) < exact(
        "1e-4"
    ) and abs((excitation_energy(large, push) - large) / push - 1) < exact("1e-4")


@theorem
def sound_bends_into_free_atoms_at_the_healing_length():
    """There hbar^2 k^2 / 2m = g n. For rubidium 87 at 1e20 per cubic metre with a = 5 nm, that
    length is 0.28 um and sound goes at 1.8 mm/s. Zero density or length is refused."""
    xi = healing_length(_DENSITY, _LENGTH)
    try:
        healing_length(0 * _DENSITY, _LENGTH)
        refused = False
    except ChemError as error:
        refused = "density" in str(error)
    return (
        agrees(_hbar**2 / (2 * _RUBIDIUM * xi**2), push_energy(_DENSITY, _RUBIDIUM, _LENGTH))
        and quantity("0.27 um") < xi < quantity("0.29 um")
        and quantity("1.7 mm/s") < sound_speed(_DENSITY, _RUBIDIUM, _LENGTH) < quantity("1.9 mm/s")
        and refused
    )


@theorem
def nothing_slows_below_the_speed_of_sound_in_this_spectrum_but_free_atoms_slow_at_once():
    """Landau (`cold_atoms`): the least E / p is c, and for free atoms it is nearly 0."""
    push = push_energy(_DENSITY, _RUBIDIUM, _LENGTH)
    speed = sound_speed(_DENSITY, _RUBIDIUM, _LENGTH)
    momenta = [_RUBIDIUM * speed * exact(k) for k in ("1/10", "1/100", "1/1000", "4")]
    spectrum = [(p, excitation_energy(p**2 / (2 * _RUBIDIUM), push)) for p in momenta]
    critical = _cold.landau_speed(spectrum)
    return (
        abs(critical / speed - 1) < exact("1e-3")
        and _cold.landau_speed(_cold.free_spectrum(_RUBIDIUM)) < speed / 1000
    )


@theorem
def wrong_spectra_fail_and_the_range_is_tried_on_both_sides():
    """Without the 2 in e + 2 g n, as a plain sum, or twice as large, the law fails."""
    p = _hbar * quantity("1e6 m^-1")
    e = p**2 / (2 * _RUBIDIUM)
    true = excitation_energy(e, push_energy(_DENSITY, _RUBIDIUM, _LENGTH))
    case = (p, _RUBIDIUM, _DENSITY, _LENGTH)
    return (
        bogoliubov_spectrum(true, *case)
        and not bogoliubov_spectrum(
            sqrt(e * (e + push_energy(_DENSITY, _RUBIDIUM, _LENGTH))), *case
        )
        and not bogoliubov_spectrum(e + push_energy(_DENSITY, _RUBIDIUM, _LENGTH), *case)
        and not bogoliubov_spectrum(2 * true, *case)
        and not bogoliubov_spectrum.applies(true, p, _RUBIDIUM, quantity("1e22 m^-3"), _LENGTH)
        and not bogoliubov_spectrum.applies(true, 100 * p, _RUBIDIUM, _DENSITY, _LENGTH)
    )


@theorem
def depletion_is_half_a_percent_here_and_the_sum_over_modes_agrees_up_to_the_range_edge():
    """For 1e20 per cubic metre and a = 5 nm, n a^3 is 1.25e-5 and 0.53% of the atoms are out. The
    sum over modes is within 1e-6 for n a^3 from 1e-9 to just under 1e-3. The range refuses 8e-2."""
    share = depletion_coefficient * sqrt(_DENSITY * _LENGTH**3)
    edge = [
        (quantity("1e14 m^-3"), quantity("5e-9 m")),
        (quantity("1e22 m^-3"), quantity("4.5e-9 m")),
        (quantity("1e22 m^-3"), quantity("4.6e-9 m")),
    ]
    return (
        quantity("0.0053") < share < quantity("0.0054")
        and quantum_depletion(share, _DENSITY, _LENGTH)
        and not quantum_depletion(2 * share, _DENSITY, _LENGTH)
        and not quantum_depletion(share / 2, _DENSITY, _LENGTH)
        and not quantum_depletion(share * sqrt(pi), _DENSITY, _LENGTH)
        and not quantum_depletion.applies(share, quantity("1e22 m^-3"), quantity("2e-8 m"))
        and not depleted_share.applies(quantity("1e22 m^-3"), quantity("2e-8 m"))
        and all(abs(depleted_share.gap(n, a)) < exact("1e-6") for n, a in edge)
    )


def _bragg_slope_factor(shells):
    """The slope of a trapped condensate over its central sqrt(mu / m), from the shells of a ball.

    In each thin shell at radius r (in units of the radius R), the density is n0 (1 - r^2), so the
    push is mu (1 - r^2). The structure factor of a shell at a tiny kinetic energy is e / E from the
    spectrum of a uniform gas, E = sqrt(e (e + 2 push)), and its weight is the atoms: r^2 n dr.
    The slope is hbar^2 k^2 / 2 m S with S the weighted mean, divided by sqrt(2 mu e) (that is c k).
    """
    mu = _EV
    small = mu / 1_000_000
    top = bottom = exact(0)
    for i in range(shells):
        r2 = (exact(2 * i + 1) / (2 * shells)) ** 2
        weight = r2 * (1 - r2)
        top += weight * small / excitation_energy(small, mu * (1 - r2))
        bottom += weight
    return small * bottom / top / sqrt(2 * mu * small)


@theorem
def the_slope_of_a_trapped_condensate_is_the_harmonic_mean_of_its_local_speeds():
    """The f-sum average of the Bragg response of a Thomas-Fermi ball gives 0.679 of sqrt(mu / m).

    The shells of 400 steps give 0.67903 (100 steps give 0.67881, 200 give 0.67897), within 1e-3 of
    32 / 15 pi = 0.67906. The plain mean of the local speed over the atoms is 15 pi / 64 = 0.736
    and a uniform gas is 1, so each is refused. This does not use the closed form."""
    slope = _bragg_slope_factor(400)
    closed = 32 / (15 * pi)
    return (
        abs(slope / closed - 1) < exact("1e-3")
        and abs(slope / (15 * pi / 64) - 1) > exact("0.05")
        and abs(slope - 1) > exact("0.3")
    )


@theorem
def a_condensate_of_rubidium_87_sounds_as_the_trapped_formula_says_and_not_as_a_uniform_gas():
    """Steinhauer et al. measured the spectrum of a 87Rb condensate by Bragg light: mu / h is
    1.91(9) kHz, the time average during the pulse, and the slope at small k is 2.0(1) mm/s, a
    fit of the trapped spectrum with mu free, so the two are not fully independent. A uniform
    gas would give sqrt(mu / m) = 2.96 mm/s, which the measurement refuses. The trapped speed is
    2.01 mm/s.

    The bounds are three times the printed errors and add up to over a tenth of the speed, so
    `agrees` needs the width stated: 0.6 mm/s, the least round width that works. It refuses the
    uniform gas and a factor of 2. It does not tell the trapped speed from the plain mean of
    0.736 (2.18 mm/s): their bounds overlap, and at 0.6 mm/s `agrees` only stops as too
    uncertain, while 0.7 mm/s would let it pass. That choice rests on the derivation above."""
    potential = _h * measured("1.91(9) kHz", _STEINHAUER + ": time-averaged mu/h during the pulse")
    slope = measured("2.0(1) mm/s", _STEINHAUER + ": c_eff = 2.0 +- 0.1 mm/sec from the fit")
    trapped = trapped_sound_speed(potential, _RUBIDIUM)
    width = quantity("0.6 mm/s")
    return (
        agrees(slope, trapped, within=width)
        and not agrees(slope, sqrt(potential / _RUBIDIUM), within=width)
        and not agrees(slope, 2 * trapped, within=width)
        and not agrees(slope, trapped / 2, within=width)
    )


@theorem
def the_depletion_coefficient_agrees_with_a_box_of_potassium_39():
    """Lopes et al. fit eta (1 - gamma sqrt(n a^3)) to a box-trapped gas and found gamma = 1.5(2);
    the theory is 1.5045. Their own simulation of the finite box and temperature expects 1.2, so
    the fit itself is biased low by about a fifth. The bound is 40% of the value (three times the
    printed error), so `agrees` needs the width stated: 0.7. It lets through anything from 0.9 to
    2.1, and so refuses only a factor of about 1.4 or more: without sqrt(pi) (2.67), or with half
    or twice the coefficient, it fails, but a coefficient of 1.2 or 1 would not."""
    gamma = measured("1.5(2)", _LOPES + ": a linear fit gives eta(0) = 0.954(5) and gamma = 1.5(2)")
    width = exact("0.7")
    return (
        agrees(gamma, depletion_coefficient, within=width)
        and not agrees(gamma, 8 / exact(3), within=width)
        and not agrees(gamma, depletion_coefficient / 2, within=width)
        and not agrees(gamma, depletion_coefficient * 2, within=width)
    )


@theorem
def the_mix_and_its_energies_hold_for_every_pair_of_energies():
    """For any e and g n above zero, any xi, and any gap above zero.

    Bosons, with A = e + g n, u^2 = (A + E) / 2E and v^2 = (A - E) / 2E: u^2 - v^2 = 1,
    u^2 + v^2 = A / E, 2 u v E = g n, E^2 = A^2 - (g n)^2, and the ground energy E - A is below
    zero. The three about u and v give both coefficient equations of [H, b-dagger] = E b-dagger,
    u A - v g n = E u and u g n - v A = E v, in a line each.

    Fermions, with v below zero: u^2 + v^2 = 1, u^2 - v^2 = xi / E and 2 u v E = -gap. They give
    u xi - v gap = E u and -u gap - v xi = E v. And E is at least |xi| and the gap. The operators
    themselves are checked on states in the theorems above."""
    e, push = unknown("e", "J", above=0), unknown("g n", "J", above=0)
    xi, gap = unknown("xi", "J"), unknown("gap", "J", above=0)
    a = e + push
    energy = excitation_energy(e, push)
    u, v = sqrt((a + energy) / (2 * energy)), sqrt((a - energy) / (2 * energy))
    fermi = quasiparticle_energy(xi, gap)
    up, down = sqrt((fermi + xi) / (2 * fermi)), -sqrt((fermi - xi) / (2 * fermi))
    return (
        show(energy**2 == a**2 - push**2)
        and show(u**2 - v**2 == 1)
        and show(u**2 + v**2 == a / energy)
        and show(2 * u * v * energy == push)
        and show(energy - a < 0)
        and show(fermi**2 == xi**2 + gap**2)
        and show(up**2 + down**2 == 1)
        and show(up**2 - down**2 == xi / fermi)
        and show(2 * up * down * fermi == -gap)
        and show(fermi >= gap)
        and show(fermi >= abs(xi))
    )


@theorem
def a_paired_metal_costs_the_gap_at_the_fermi_level_and_a_gap_found_by_the_pairing_theory():
    """For the gap that `superconductivity` finds for strength 0.2 over 30 meV, an unpaired electron
    at xi = 0 costs that gap, one at xi = 3/4 gap costs 5/4 gap, and with no gap it costs |xi|.
    With xi = 3 gap and a gap of 4 gap the matrix of four states gives 5 gap. With no gap and no xi
    it is refused."""
    gap = _superconductivity.gap_of(exact("0.2"), quantity("0.03 eV"))
    try:
        quasiparticle_energy(0 * gap, 0 * gap)
        refused = False
    except ChemError as error:
        refused = "nothing to measure" in str(error)
    return (
        agrees(quasiparticle_energy(0 * gap, gap), gap)
        and agrees(quasiparticle_energy(gap * exact("3/4"), gap), gap * exact("5/4"))
        and agrees(paired_energy(3 * gap, 4 * gap), 5 * gap)
        and agrees(quasiparticle_energy(-gap, 0 * gap), gap)
        and refused
        and not paired_energy.applies(0 * gap, 0 * gap)
    )
