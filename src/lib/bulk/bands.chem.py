"""Bands: how a crystal turns the levels of its atoms into bands, and what that does in silicon.

Every cell of a crystal pulls on an electron alike, so its states are waves that change by one
phase from cell to cell (Bloch). If an electron hops only to the next atom (tight binding), the
levels spread into a band, on_site - 2 t cos(k a). The bottom of a band gives an effective mass,
and counting electrons against the states of the bands tells metals from insulators. Filling the
bands of silicon with heat gives the carriers of a diode.

Approximate: only the nearest atom is reached, and bands are parabolic near their edges. The
carriers of silicon follow from fitted effective masses and come out 15% below what was measured,
for a gap that is 10 meV off changes them by a fifth.
"""

from chemlean import *

_constants = use("constants")
_k, _h, _hbar = _constants.boltzmann, _constants.planck, _constants.reduced_planck
_e = _constants.elementary_charge
_matrices, _conjugation = use("matrices"), use("conjugation")
_identical, _solids = use("identical_particles"), use("solids")
_schrodinger, _calculus = use("schrodinger"), use("calculus")
_electron = use("particles").electron
_eV = quantity("1 eV")
_IOFFE = (
    "Ioffe Institute, NSM Archive, Silicon: http://www.ioffe.ru/SVA/NSM/Semicond/Si/bandstr.html"
)
_PV = "PVEducation, Intrinsic Carrier Concentration, https://www.pveducation.org"


def bloch_wave(order, cells):
    """The state of a ring of cells that turns by `order` whole turns in going once around."""
    return [phase(2 * pi * order * j / cells) for j in range(cells)]


def _alike(x, y):
    return abs((x - y).re) + abs((x - y).im) < exact("1e-6")


@law
def bloch(state, wave_number, spacing):
    """A crystal repeats one cell, so a state can be chosen in which each cell is the one before
    it times one phase, e^(i k a) (Bloch). The state holds the amplitude in each cell of a ring.

    Only whole turns around the ring fit, so a wave number that does not fit is refused.
    """
    step = phase(wave_number * spacing)
    return all(_alike(state[(j + 1) % len(state)], step * state[j]) for j in range(len(state)))


def has_energy(state, energy, on_site, hop):
    """Whether a state of a ring has this energy, if each atom has `on_site` and hops to its
    neighbours, which lowers the energy by `hop`."""
    n, low, wanted = len(state), on_site / hop, energy / hop
    return all(
        _alike(low * state[j] - (state[j - 1] + state[(j + 1) % n]), wanted * state[j])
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
    """Atoms that hop to their nearest neighbours make a cosine band 4 hops wide.

    Approximate: hops to atoms further off are left out.
    """
    return agrees(energy, band_energy(wave_number, spacing, on_site, hop))


def _chain_table(atoms, hops):
    """The table of hops, in eV, for a ring: `hops[i % len(hops)]` joins atom i to the next."""
    rows = [[exact(0)] * atoms for _ in range(atoms)]
    for i in range(atoms):
        j = (i + 1) % atoms
        rows[i][j] = rows[j][i] = -hops[i % len(hops)]
    return _matrices.Matrix(rows)


def _ring_level_by_table(index, atoms, on_site, hop):
    """Write down the table of hops for a ring and find one level by counting the levels below it.

    No wave is assumed, and the answer is bounded.
    """
    t = hop.to("eV")
    level = _matrices.eigenvalue(_chain_table(atoms, [t]), index, -5 * t / 2, 3 * t, halvings=40)
    return on_site + level * _eV


def _a_ring_with_a_hop(index, atoms, on_site, hop):
    """The ring has at least three atoms, the hop is positive, and the index names a level."""
    return atoms >= 3 and 0 <= index < atoms and hop > 0 * hop


@reduction(
    of=_ring_level_by_table,
    when=_a_ring_with_a_hop,
    tried=[
        (0, 6, quantity("-6 eV"), quantity("1 eV")),
        (3, 6, quantity("-6 eV"), quantity("1 eV")),
        (5, 8, quantity("-2 eV"), quantity("1.5 eV")),
        (6, 8, quantity("-2 eV"), quantity("1.5 eV")),
    ],
    within=exact("1e-9"),
)
def ring_level(index, atoms, on_site, hop):
    """The energy of a level of a ring of atoms, lowest first. All but the lowest come in pairs,
    one for each way around."""
    return band_energy(2 * pi * ((index + 1) // 2) / atoms, exact(1), on_site, hop)


def band_mass(hop, spacing):
    """The mass of a free particle whose energy rises like the bottom of this band."""
    return _hbar**2 / (2 * hop * spacing**2)


def _near_the_bottom(energy, wave_number, spacing, on_site, hop):
    """The wave number is less than a quarter of one over the spacing."""
    return abs(wave_number * spacing) < exact("1/4")


@law(when=_near_the_bottom)
def effective_mass(energy, wave_number, spacing, on_site, hop):
    """Near the bottom of a band an electron has the energy of a free particle, h² k² / 2 m*, with
    a mass that the band sets. A tighter hop makes it lighter.

    Approximate: within 1%, which is the size of the next term of the cosine.
    """
    rise = energy - (on_site - 2 * hop)
    return abs(rise - (_hbar * wave_number) ** 2 / (2 * band_mass(hop, spacing))) < rise / 100


def _alternating_levels(cells, hop_inside, hop_between):
    """The levels in eV of a ring of two atoms to a cell, from the table of hops."""
    t = [hop_inside.to("eV"), hop_between.to("eV")]
    width, table = t[0] + t[1], _chain_table(2 * cells, t)
    return [
        _matrices.eigenvalue(table, i, -21 * width / 10, 13 * width / 10, halvings=30)
        for i in range(2 * cells)
    ]


def conducts(levels, electrons):
    """Whether electrons that fill the lowest levels, two in each, move under a weak push.

    That is so if the highest filled level is half full, or touches the empty one above it.
    """
    if not 0 <= electrons <= 2 * len(levels):
        raise ChemError(f"{len(levels)} levels cannot hold {electrons} electrons")
    full = electrons // 2
    return electrons % 2 == 1 or (
        0 < full < len(levels) and agrees(levels[full] - levels[full - 1], 0)
    )


def chain_conducts(electrons_per_cell, hop_inside, hop_between):
    """Whether a ring of four cells conducts, with two atoms and these electrons in each cell.

    Its half-filled level is a degenerate pair, so a gap that is only a level's size cannot show.
    """
    return conducts(_alternating_levels(4, hop_inside, hop_between), 4 * electrons_per_cell)


def _settled_by_counting(electrons_per_cell, hop_inside, hop_between, conducting):
    """The cell holds an odd number of electrons, or the two hops differ."""
    return electrons_per_cell % 2 == 1 or hop_inside != hop_between


@law(when=_settled_by_counting)
def counting(electrons_per_cell, hop_inside, hop_between, conducting):
    """Each band holds two electrons per cell. A crystal whose cells hold an odd number conducts,
    because a band is half full. With an even number whole bands are full, and it insulates.

    Two atoms with equal hops are one atom of half the size, so the gap closes: out of range.
    Crystals whose bands overlap conduct with an even number, which counting cannot see.
    """
    return conducting == (electrons_per_cell % 2 == 1)


def _gap_of_a_ring_of_eight(hop_inside, hop_between):
    """The gap above the fourth level of a ring of four cells, from the table of hops."""
    levels = _alternating_levels(4, hop_inside, hop_between)
    return (levels[4] - levels[3]) * _eV


def _unequal_positive_hops(hop_inside, hop_between):
    """Both hops are positive and differ, so that there is a gap."""
    positive = hop_inside > 0 * hop_inside and hop_between > 0 * hop_between
    return positive and hop_inside != hop_between


@reduction(
    of=_gap_of_a_ring_of_eight,
    when=_unequal_positive_hops,
    tried=[(quantity("1.5 eV"), quantity("0.5 eV")), (quantity("1 eV"), quantity("2.5 eV"))],
    within=exact("1e-6"),
)
def alternating_gap(hop_inside, hop_between):
    """The gap of a chain whose hops alternate: twice the difference of the two."""
    return 2 * abs(hop_inside - hop_between)


_BOX = quantity("50 nm")


def _count_states_in_a_box(mass_, temperature):
    """Add up e^(-E/kT) over the waves that fit a periodic box 50 nm wide, with two spins.

    A wave has n whole turns across the box, in each direction. The three directions are
    independent, so the sum for one is cubed. Terms are added until they fall below e^-80.
    """
    unit = _h**2 / (2 * mass_ * _BOX**2 * _k * temperature)
    total, n = exact(1), 1
    while not unit * n * n > 80:
        total += 2 * exp(-unit * n * n)
        n += 1
    return 2 * total**3 / _BOX**3


def _warm_enough_for_the_box(mass_, temperature):
    """The thermal wavelength, h / sqrt(2 pi m k T), is less than a third of the box."""
    return _h / sqrt(2 * pi * mass_ * _k * temperature) * 3 < _BOX


@reduction(
    of=_count_states_in_a_box,
    when=_warm_enough_for_the_box,
    tried=[
        (_electron.mass, quantity("300 K")),
        (_electron.mass * exact("1.08"), quantity("100 K")),
        (_electron.mass * exact("0.2"), quantity("400 K")),
    ],
    within=exact("1e-8"),
)
def band_states(mass_, temperature):
    """The effective number of states per volume that heat reaches in a band, two spins included:
    the waves in a box of one thermal wavelength per side, 2 (2 pi m k T / h²)^(3/2)."""
    x = 2 * pi * mass_ * _k * temperature / _h**2
    return 2 * x * sqrt(x)


def valley_mass(valleys, longitudinal, transverse):
    """The mass that counts states in a band of several equal valleys, in electron masses.

    Each valley is an ellipsoid, heavy along one axis and light across: N^(2/3) (m_l m_t²)^(1/3).
    """
    return exp((2 * log(valleys) + log(longitudinal) + 2 * log(transverse)) / 3)


def hole_mass(heavy, light):
    """The mass that counts states in two hole bands that meet at the top, in electron masses."""
    return exp(2 * log(heavy * sqrt(heavy) + light * sqrt(light)) / 3)


def silicon_gap(temperature):
    """The gap of silicon, which shrinks as it warms: 1.17 eV - 4.73e-4 eV/K² T² / (T + 636 K).

    A fit to measurements (Ioffe Institute archive).
    """
    t = temperature.to("K")
    return (exact("1.17") - exact("4.73e-4") * t * t / (t + 636)) * _eV


def intrinsic_density(temperature, gap, electron_states, hole_states):
    """The electrons, which equal the holes, in a pure semiconductor: sqrt(Nc Nv) e^(-gap / 2kT)."""
    return sqrt(electron_states * hole_states) * exp(-gap / (2 * _k * temperature))


def doped_electrons(donors, acceptors, intrinsic):
    """The electrons per volume if every dopant gives or takes one and the crystal stays neutral."""
    net = (donors - acceptors) / 2
    return net + sqrt(net**2 + intrinsic**2)


def _sparse(electrons, holes, intrinsic, states):
    """Both carriers are fewer than a twentieth of the states of their band."""
    return electrons * 20 < states and holes * 20 < states


@law(when=_sparse)
def mass_action(electrons, holes, intrinsic, states):
    """Electrons times holes make one number that doping cannot change: n p = n_i².

    More of one means fewer of the other. Where carriers crowd, Pauli's exclusion changes it.
    """
    return agrees(electrons * holes, intrinsic**2)


def thermal_voltage(temperature):
    """The voltage that equals the thermal energy per charge, kT / e."""
    return _k * temperature / _e


def built_in_voltage(temperature, acceptors, donors, intrinsic):
    """The step in potential across a p-n junction, where electrons and holes balance."""
    return thermal_voltage(temperature) * log(acceptors * donors / intrinsic**2)


def _doped_but_not_crowded(voltage, temperature, acceptors, donors, intrinsic, states):
    """Both sides hold more than 100 n_i dopants, and fewer than a twentieth of the states."""
    return min(acceptors, donors) > 100 * intrinsic and max(acceptors, donors) * 20 < states


@law(when=_doped_but_not_crowded)
def junction_voltage(voltage, temperature, acceptors, donors, intrinsic, states):
    """Both sides settle to one filling level, so a step of kT ln(N_A N_D / n_i²) divides them.

    Approximate: carriers are taken as sparse, so the step is a little big for heavy doping.
    """
    return agrees(voltage, built_in_voltage(temperature, acceptors, donors, intrinsic))


def _levels_on_both_sides(temperature, acceptors, donors, electron_states, hole_states, gap):
    """Find the filling level on each side of a junction, and take the difference.

    On a side with a net doping, the level is the one where electrons minus holes equal it. It is
    found by bisection, with e^((level - gap) / kT) states filled in the conduction band and
    e^(-level / kT) emptied in the valence band.
    """
    kt, top = thermal_voltage(temperature).to("V"), gap.to("eV")

    def level(net):
        low, high = exact("-1/2"), top + exact("1/2")
        for _ in range(30):
            middle = (low + high) / 2
            filled = electron_states * exp((middle - top) / kt)
            emptied = hole_states * exp(-middle / kt)
            low, high = (low, middle) if filled - emptied > net else (middle, high)
        return (low + high) / 2

    return (level(donors) - level(-acceptors)) * quantity("1 V")


def _both_sides_doped(temperature, acceptors, donors, electron_states, hole_states, gap):
    """Both sides hold more than 100 n_i dopants."""
    present = intrinsic_density(temperature, gap, electron_states, hole_states)
    return min(acceptors, donors) > 100 * present


_SI = (quantity("2.8e25 m^-3"), quantity("1.0e25 m^-3"), quantity("1.12 eV"))


@reduction(
    of=_levels_on_both_sides,
    when=_both_sides_doped,
    tried=[
        (quantity("300 K"), quantity("1e17 cm^-3"), quantity("1e15 cm^-3"), *_SI),
        (quantity("400 K"), quantity("1e16 cm^-3"), quantity("1e16 cm^-3"), *_SI),
    ],
    within=exact("1e-6"),
)
def junction_step(temperature, acceptors, donors, electron_states, hole_states, gap):
    """The step in potential across a junction, from the dopants and the bands alone."""
    present = intrinsic_density(temperature, gap, electron_states, hole_states)
    return built_in_voltage(temperature, acceptors, donors, present)


def _below_the_built_in_step(current, saturation, voltage, temperature, built_in):
    """The forward voltage is below the built-in step, so a barrier is left."""
    return voltage < built_in


@law(when=_below_the_built_in_step)
def shockley(current, saturation, voltage, temperature, built_in):
    """The current through a p-n junction is I_s (e^(eV/kT) - 1): tenfold for each 59 mV forward
    at room temperature, and levelling off at -I_s backwards (Shockley).

    Approximate: real diodes bend away from it at large currents, where series resistance
    dominates, and at small ones, where electrons and holes meet inside the junction.
    """
    return agrees(current, saturation * (exp(voltage / thermal_voltage(temperature)) - 1))


def forward_voltage(current, saturation, temperature):
    """The voltage that drives this current forward through the diode."""
    return thermal_voltage(temperature) * log(current / saturation + 1)


_room = quantity("300 K")
_ml, _mt, _mh = exact("0.98"), exact("0.19"), exact("0.81")  # _IOFFE, effective masses
_electrons_si = valley_mass(6, _ml, _mt) * _electron.mass
_holes_si = _mh * _electron.mass


def _silicon_density(temperature):
    states = band_states(_electrons_si, temperature), band_states(_holes_si, temperature)
    return intrinsic_density(temperature, silicon_gap(temperature), *states)


@theorem
def bloch_waves_fit_a_ring_and_have_a_cosine_energy():
    """On a ring of 6 atoms each whole turn is a Bloch wave, with the energy of the band. A single
    atom is no Bloch wave, and a wave that does not fit the ring is refused."""
    n, a, on_site, hop = 6, quantity("0.3 nm"), quantity("-6 eV"), quantity("1 eV")
    k = [2 * pi * m / (n * a) for m in range(n)]
    waves = [bloch_wave(m, n) for m in range(n)]
    energies = [band_energy(k[m], a, on_site, hop) for m in range(n)]
    one_atom = [phase(0)] + [phase(0) * 0] * (n - 1)
    return (
        all(
            bloch(w, k[m], a) and has_energy(w, energies[m], on_site, hop)
            for m, w in enumerate(waves)
        )
        and not has_energy(waves[1], energies[2], on_site, hop)
        and not bloch(one_atom, k[1], a)
        and not bloch(waves[1], k[1] * exact("1.5"), a)
    )


@theorem
def a_band_is_a_cosine_four_hops_wide_inside_the_first_zone():
    a, on_site, hop = quantity("0.3 nm"), quantity("-6 eV"), quantity("1 eV")
    k = pi / (3 * a)
    far = 7 * k
    return (
        tight_binding(band_energy(k, a, on_site, hop), k, a, on_site, hop)
        and not tight_binding(on_site + 2 * hop * cos(k * a), k, a, on_site, hop)
        and not tight_binding(on_site - hop * cos(k * a), k, a, on_site, hop)
        and not tight_binding.applies(band_energy(far, a, on_site, hop), far, a, on_site, hop)
        and agrees(ring_level(5, 6, on_site, hop) - ring_level(0, 6, on_site, hop), 4 * hop)
    )


@theorem
def benzene_is_a_ring_of_six_atoms_with_the_levels_of_huckel():
    """The table of hops is the one of `conjugation`, and its levels are the band at six waves."""
    levels = _conjugation.ring_levels(6)
    same_table = _matrices.same(_chain_table(6, [exact(1)]), _matrices.Matrix(_conjugation.ring(6)))
    return same_table and all(
        agrees(ring_level(i, 6, 0 * _eV, _eV) / _eV, levels[i]) for i in range(6)
    )


@theorem
def a_band_bottom_acts_like_a_free_electron_of_the_mass_the_hop_sets():
    a, on_site = quantity("0.25 nm"), quantity("0 eV")
    hop = _hbar**2 / (2 * _electron.mass * a**2)
    k, far = 1 / (8 * a), 1 / (2 * a)
    energy = band_energy(k, a, on_site, hop)
    return (
        agrees(band_mass(hop, a), _electron.mass)
        and agrees(band_mass(hop / 2, a), 2 * _electron.mass)
        and effective_mass(energy, k, a, on_site, hop)
        and not effective_mass(energy * exact("1.2"), k, a, on_site, hop)
        and not effective_mass(energy, k, a, on_site, 2 * hop)
        and not effective_mass.applies(band_energy(far, a, on_site, hop), far, a, on_site, hop)
    )


@theorem
def a_fine_lattice_solves_the_free_equation_of_schrodinger():
    """In atomic units a hop of 1 / (2 a²) gives a mass of 1. The wave sin(x), which `schrodinger`
    checks has the energy 1/2 of a free electron, has the energy that this lattice gives it."""
    a, hop, free = exact("1/20"), exact(200), exact("1/2")
    rise = band_energy(1, a, 0, hop) + 2 * hop

    def sine(x):
        return _calculus.sine(x)

    at = [(exact("5/7"),)]
    return (
        _schrodinger.stationary(sine, lambda x: 0, free, at)
        and not _schrodinger.stationary(sine, lambda x: 0, 1, at)
        and abs(rise - free) < free / 1000
    )


@theorem
def odd_cells_conduct_and_even_cells_insulate():
    """Cells of two atoms with unequal hops: 1 and 3 electrons leave a band half full."""
    near, far = quantity("1.5 eV"), quantity("0.5 eV")
    counts = (1, 2, 3, 4)
    verdicts = [chain_conducts(n, near, far) for n in counts]
    return (
        verdicts == [True, False, True, False]
        and all(counting(n, near, far, v) for n, v in zip(counts, verdicts, strict=True))
        and not counting(2, near, far, True)
        and not counting(1, near, far, False)
        and agrees(alternating_gap(near, far), quantity("2 eV"))
    )


@theorem
def two_electrons_to_a_cell_fill_a_band_only_if_the_gap_is_open():
    """Electrons are fermions, so two fill a level. Equal hops shut the gap, and it conducts."""
    t = quantity("1 eV")
    return (
        _identical.is_fermion(_electron)
        and not _identical.exclusion([2])
        and chain_conducts(2, t, t)
        and not counting.applies(2, t, t, True)
        and counting.applies(1, t, t, True)
    )


@theorem
def the_valleys_of_silicon_set_the_mass_that_counts_its_states():
    """The Ioffe archive lists 0.98 and 0.19 for the heavy and light ends of each of 6 valleys,
    and 0.26 for conduction, which follows. It also lists 1.18 for counting states, which does not
    follow from them: 1.08 does. For holes, its heavy and light bands alone give 0.55, not 0.81."""
    counting_mass = valley_mass(6, _ml, _mt)
    conduction = 3 / (1 / _ml + 2 / _mt)
    return (
        abs(counting_mass - exact("1.08")) < exact("0.01")
        and abs(conduction - exact("0.26")) < exact("0.005")
        and abs(counting_mass - exact("1.18")) > exact("0.05")
        and abs(hole_mass(exact("0.49"), exact("0.16")) - exact("0.55")) < exact("0.01")
    )


@theorem
def silicon_has_about_ten_billion_carriers_per_cubic_centimetre():
    """Altermatt et al. (2003) measured 9.65e9 at 300 K, as printed by PVEducation, and the Ioffe
    archive gives 1e10. The gap, 1.12 eV there, comes from its fit, and the masses are those above.
    Approximate: the model is 15% low. Heavy and light holes alone are 37% low."""
    found = measured("9.65(12)e9 cm^-3", _PV)
    light = band_states(hole_mass(exact("0.49"), exact("0.16")) * _electron.mass, _room)
    few = intrinsic_density(_room, silicon_gap(_room), band_states(_electrons_si, _room), light)
    model = _silicon_density(_room)
    return (
        abs(silicon_gap(_room) - quantity("1.12 eV")) < quantity("0.01 eV")
        and abs(model / found - 1) < exact("0.2")
        and abs(2 * model / found - 1) > exact("0.2")
        and abs(few / found - 1) > exact("0.2")
    )


@theorem
def carriers_rise_with_temperature_as_fitted_to_measurements_from_250_to_340_kelvin():
    """Misiakos and Tsamakis (1993) fitted measurements from 78 to 340 K with
    5.29e19 (T/300)^2.54 e^(-6726/T) cm^-3, as printed by PVEducation. The prefactor has an
    uncertainty of 1% that is my reading of 'within experimental error', not theirs.
    Approximate: the steepness is 7% off."""
    scale = measured("5.29(5)e19 cm^-3", _PV)

    def fit(t):
        return scale * exp(exact("2.54") * log(t / _room) - 6726 * quantity("1 K") / t)

    cold, hot = quantity("250 K"), quantity("340 K")
    steepness = _silicon_density(hot) / _silicon_density(cold)
    return all(abs(_silicon_density(t) / fit(t) - 1) < exact("0.25") for t in (cold, hot)) and abs(
        steepness * fit(cold) / fit(hot) - 1
    ) < exact("0.1")


@theorem
def heat_fills_the_bands_as_solids_says():
    """With the filling level mid-gap, `solids` gives the filling of the lowest band states."""
    gap = silicon_gap(_room)
    states = band_states(_electrons_si, _room) * band_states(_holes_si, _room)
    return abs(_silicon_density(_room) / (sqrt(states) * _solids.carriers(gap, _room)) - 1) < exact(
        "1e-8"
    )


@theorem
def doping_sets_one_carrier_and_the_mass_action_law_the_other():
    ni, states = _silicon_density(_room), band_states(_holes_si, _room)
    donors, acceptors, heavy = (
        quantity("1e16 cm^-3"),
        quantity("1e17 cm^-3"),
        quantity("1e20 cm^-3"),
    )
    electrons = doped_electrons(donors, 0 * donors, ni)
    few = doped_electrons(donors, acceptors, ni)
    return (
        abs(electrons / donors - 1) < exact("1e-9")
        and mass_action(electrons, ni**2 / electrons, ni, states)
        and ni**2 / electrons < ni / 1000
        and few < ni / 1000
        and not mass_action(electrons, ni, ni, states)
        and not mass_action.applies(heavy, ni**2 / heavy, ni, states)
    )


@theorem
def the_step_across_a_silicon_junction_is_below_the_gap():
    nc, nv, gap = (
        band_states(_electrons_si, _room),
        band_states(_holes_si, _room),
        silicon_gap(_room),
    )
    ni, p_side, n_side = _silicon_density(_room), quantity("1e17 cm^-3"), quantity("1e15 cm^-3")
    step = junction_step.raw(_room, p_side, n_side, nc, nv, gap)
    return (
        junction_voltage(step, _room, p_side, n_side, ni, nv)
        and not junction_voltage(gap / _e, _room, p_side, n_side, ni, nv)
        and not junction_voltage.applies(step, _room, quantity("1e20 cm^-3"), n_side, ni, nv)
        and not junction_voltage.applies(step, _room, quantity("1e10 cm^-3"), n_side, ni, nv)
        and quantity("0.6 V") < step < gap / _e
    )


@theorem
def a_diode_passes_ten_times_the_current_for_each_59_millivolts():
    """The thermal voltage is 25.852 mV at 300 K (Wikipedia, Shockley diode equation)."""
    saturation, built_in, low = quantity("1 pA"), quantity("0.7 V"), quantity("0.45 V")
    vt = thermal_voltage(_room)

    def current(volts):
        return saturation * (exp(volts / vt) - 1)

    return (
        abs(vt - quantity("25.852 mV")) < quantity("0.001 mV")
        and shockley(current(low), saturation, low, _room, built_in)
        and abs(current(low + vt * log(10)) / current(low) - 10) < exact("1e-6")
        and abs(current(quantity("-0.3 V")) + saturation) < saturation / 1000
        and not shockley(low / quantity("500 ohm"), saturation, low, _room, built_in)
        and not shockley.applies(
            current(quantity("0.8 V")), saturation, quantity("0.8 V"), _room, built_in
        )
    )


@theorem
def a_silicon_diode_loses_about_2_millivolts_per_kelvin_at_a_steady_current():
    """Wikipedia, Diode: 'typically -2 mV/°C for silicon diodes'. The saturation current is taken
    to follow n_i², which leaves out how the mobility and lifetime change. Approximate: 0.3 mV/K."""
    current = quantity("1 mA")

    def slope(volts):
        room = current / (exp(quantity(volts) / thermal_voltage(_room)) - 1)

        def at(t):
            return forward_voltage(
                current, room * (_silicon_density(t) / _silicon_density(_room)) ** 2, t
            )

        return (at(quantity("305 K")) - at(quantity("295 K"))) / quantity("10 K")

    return all(
        abs(slope(v) + quantity("2 mV/K")) < quantity("0.3 mV/K")
        for v in ("0.6 V", "0.65 V", "0.7 V")
    )


@theorem
def every_shortcut_is_tried_on_both_sides_of_its_range():
    t, hop, nc, nv = quantity("1 eV"), quantity("1 eV"), _SI[0], _SI[1]
    gap = _SI[2]
    return (
        ring_level.applies(2, 6, 0 * hop, hop)
        and not ring_level.applies(6, 6, 0 * hop, hop)
        and alternating_gap.applies(2 * t, t)
        and not alternating_gap.applies(t, t)
        and band_states.applies(_electron.mass, _room)
        and not band_states.applies(_electron.mass, quantity("1 K"))
        and junction_step.applies(
            _room, quantity("1e17 cm^-3"), quantity("1e15 cm^-3"), nc, nv, gap
        )
        and not junction_step.applies(
            _room, quantity("1e9 cm^-3"), quantity("1e15 cm^-3"), nc, nv, gap
        )
    )
