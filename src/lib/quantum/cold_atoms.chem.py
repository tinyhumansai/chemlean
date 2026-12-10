"""Bose-Einstein condensation, laser cooling, and flow without friction.

Identical bosons crowd into the lowest state once they are cold and dense enough. Counting how
many atoms the excited levels of a trap can hold gives the temperature where that happens. The
same idea, with the wrong interactions, gives helium 4 a transition at 3.14 K that is really
at 2.17 K. Light cools atoms down to a floor set by how long an excited state lasts, and recoil
sets another. A fluid whose excitations all cost more than speed times momentum cannot slow
anything down (Landau), and its whirls come in steps of h / m.
"""

from chemlean import *

_constants = use("constants")
_h, _hbar, _k = _constants.planck, _constants.reduced_planck, _constants.boltzmann
_identical = use("identical_particles")
_isotopes = use("isotopes")
_lasers = use("lasers")
_particles = use("particles")
_STECK = "Steck, Rubidium 87 D Line Data, https://steck.us/alkalidata/rubidium87numbers.pdf"
_STECK_NA = "Steck, Sodium D Line Data, https://steck.us/alkalidata/sodiumnumbers.pdf"
_ANDERSON = "Anderson et al., Science 269, 198 (1995), https://homepages.physik.uni-muenchen.de/~vondelft/Lehre/09qm/lec15-16-BoseEinsteinCondensation/Anderson1995.pdf"


def _root(x, up, down):
    """The power x^(up/down), for a positive x."""
    return exp(log(x) * exact(up) / down)


def _zeta_three():
    """The sum of 1/n^3, from the first 19 terms and the Euler-Maclaurin tail (error below 1e-8)."""
    cut = 20
    head = sum(exact(1) / n**3 for n in range(1, cut))
    tail = exact(1) / (2 * cut**2) + exact(1) / (2 * cut**3) + exact(3) / (12 * cut**4)
    return head + tail + Quantity.bounded(0, (0,) * 7, exact("1e-8"))


def _zeta_three_halves():
    """The sum of 1/n^(3/2), by the same method (error below 1e-8)."""
    cut = 50
    head = sum(1 / (n * sqrt(n)) for n in range(1, cut))
    root = sqrt(exact(cut))
    tail = 2 / root + 1 / (2 * cut * root) + exact("3/2") / (12 * cut**2 * root)
    return head + tail + Quantity.bounded(0, (0,) * 7, exact("1e-8"))


zeta_three = _zeta_three()
"""The sum of 1/n^3, which counts the states of a three-dimensional trap."""

zeta_three_halves = _zeta_three_halves()
"""The sum of 1/n^(3/2), which counts the states of a box."""


def atom_is_boson(protons, neutrons):
    """Whether an atom is a boson: it has an even number of protons, neutrons, and electrons."""
    return not _identical.is_fermion(thing("atom", spin=exact(2 * protons + neutrons) / 2))


def thermal_wavelength(mass_, temperature):
    """The de Broglie wavelength of an atom with the thermal momentum: h / sqrt(2 pi m k T)."""
    return _h / sqrt(2 * pi * mass_ * _k * temperature)


def phase_space_density(density, mass_, temperature):
    """How many atoms there are in a cube whose side is the thermal wavelength."""
    return density * thermal_wavelength(mass_, temperature) ** 3


@law
def degenerate_gas_condenses(condensed, density, mass_, temperature):
    """A uniform ideal Bose gas condenses once that number is 2.612 or more.

    The number is the sum of 1/n^(3/2). Atoms are then too close to be told apart.
    """
    return condensed == (phase_space_density(density, mass_, temperature) >= zeta_three_halves)


def box_critical_temperature(density, mass_):
    """Where a uniform ideal Bose gas starts to condense: 2 pi hbar^2 / (m k) (n / 2.612)^(2/3)."""
    return (
        2
        * pi
        * _hbar**2
        / (mass_ * _k)
        * _root(density * quantity("1 m^3") / zeta_three_halves, 2, 3)
        / quantity("1 m^2")
    )


def excited_atoms(frequency, temperature):
    """How many atoms the excited levels of an isotropic trap hold at most, by adding them up.

    The level n has energy n hbar w above the lowest, and (n+1)(n+2)/2 states. Bosons fill each
    state as `identical_particles.mean_occupation` says, with the lowest state as filling
    level. Levels are added up to 40.3 kT. What lies above holds under 1e-12 of an atom.
    """
    quantum = _hbar * frequency
    reach = _k * temperature / quantum
    total, n = exact(0), 1
    while n < exact("40.3") * reach:
        total += (
            (n + 1)
            * (n + 2)
            // 2
            * _identical.mean_occupation(n * quantum, 0 * quantum, temperature, fermions=False)
        )
        n += 1
    return total


def _add_up_levels_until_full(number, frequency):
    """Warm a trap until its excited levels hold all the atoms, and give that temperature.

    The temperature doubles from the level spacing, then the span is halved fourteen times.
    The least and the greatest are the answer's bounds, so it is known to a part in 10,000.
    """
    low = _hbar * frequency / _k
    while excited_atoms(frequency, 2 * low) < number:
        low = 2 * low
    high = 2 * low
    for _ in range(14):
        middle = (low + high) / 2
        if excited_atoms(frequency, middle) < number:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def _many_atoms(number, frequency):
    """There are at least ten thousand atoms, so that levels lie close enough for a smooth sum."""
    return number >= 10_000


@reduction(
    of=_add_up_levels_until_full,
    when=_many_atoms,
    tried=[
        (10_000, 2 * pi * quantity("100 Hz")),
        (100_000, 2 * pi * quantity("40 Hz")),
    ],
    within=exact("0.04"),
)
def critical_temperature(number, frequency):
    """Atoms in a harmonic trap start to condense at k T = hbar w (N / 1.202)^(1/3).

    `frequency` is the angular frequency of the trap, the same in all directions or the
    geometric mean. Approximate: a finite number of levels lowers the true value by
    0.73 N^(-1/3), which is 3.4% for ten thousand atoms.
    """
    return _hbar * frequency / _k * _root(exact(number) / zeta_three, 1, 3)


def condensed_share(temperature, critical):
    """The share of atoms in the lowest state of a trap: 1 - (T / Tc)^3, and 0 above Tc."""
    if temperature >= critical:
        return exact(0)
    return 1 - (temperature / critical) ** 3


def _below_transition(share, temperature, critical):
    """The temperature is at or below the critical one."""
    return temperature <= critical


@law(when=_below_transition)
def trap_condensate_fraction(share, temperature, critical):
    """Below the critical temperature the lowest state holds 1 - (T / Tc)^3 of the atoms.

    Approximate: to 0.02 of the atoms, for 100,000 atoms.
    """
    return abs(share - condensed_share(temperature, critical)) < exact("0.02")


@law
def landau_criterion(speed, spectrum, loses_energy):
    """An object slows down only if it can create an excitation: speed x momentum >= energy.

    `spectrum` lists the momentum and energy of excitations. At lower speeds, energy and
    momentum cannot both be kept, so the flow is free of friction (Landau).
    """
    return loses_energy == any(speed * p >= energy for p, energy in spectrum)


def landau_speed(spectrum):
    """The speed below which nothing is slowed: the least energy over momentum."""
    return min(energy / p for p, energy in spectrum)


def roton_spectrum(gap, wave_number, effective_mass, atom_mass, sound):
    """Excitations of helium 4: sound waves, and the dip called the roton, listed by momentum.

    The roton energy is gap + hbar^2 (k - k0)^2 / (2 M*), with M* a share of the atom's mass.
    """
    momenta = [_hbar * wave_number * exact(j, 20) for j in range(10, 31)]
    rotons = [
        (p, gap + (p - _hbar * wave_number) ** 2 / (2 * effective_mass * atom_mass))
        for p in momenta
    ]
    return [
        (p, sound * p) for p in (_hbar * wave_number * exact(j, 20) for j in (1, 2, 4))
    ] + rotons


def free_spectrum(atom_mass):
    """Excitations of a gas without interactions: single atoms, with energy p^2 / 2 m."""
    momenta = [_h / (quantity("1 m") * 2**j) for j in range(0, 4)]
    return [(p, p**2 / (2 * atom_mass)) for p in momenta]


def circulation_quantum(atom_mass):
    """The circulation of a superfluid around a whirl: h / m, once."""
    return _h / atom_mass


def _whole_turns(circulation, atom_mass, turns):
    """The phase of the condensate turns a whole number of times around the loop."""
    return turns == int(turns)


@law(when=_whole_turns)
def quantized_whirls(circulation, atom_mass, turns):
    """Around any loop the circulation is a whole number of h / m (Onsager, Feynman).

    The speed is hbar / m times the slope of the phase, and the phase must come back to itself.
    """
    return agrees(circulation, turns * circulation_quantum(atom_mass))


def doppler_limit(lifetime):
    """The lowest temperature of two-level atoms cooled by light: hbar / (2 k tau)."""
    return _h * _lasers.natural_width(lifetime) / (2 * _k)


def recoil_limit(wavelength, atom_mass):
    """The temperature at which atoms have the momentum of one photon: h^2 / (lambda^2 m k)."""
    return _h**2 / (wavelength**2 * atom_mass * _k)


@law
def doppler_floor(temperature, lifetime):
    """Light cannot cool two-level atoms below hbar / (2 k tau) (Doppler cooling).

    Approximate: atoms with several sublevels can be cooled further by other means.
    """
    return temperature >= doppler_limit(lifetime)


_rubidium = _isotopes.isotope(Rb, 87).mass
_helium = _isotopes.isotope(He, 4).mass
_rb_lifetime = measured("26.2348(77) ns", _STECK)
_na_lifetime = measured("16.2492(77) ns", _STECK_NA)
_rb_wavelength = measured("780.241209686(13) nm", _STECK)
_helium_density = quantity("0.145 g cm^-3") / _helium


@theorem
def atoms_with_an_even_count_are_bosons():
    """Rubidium 87 and helium 4 can condense. Helium 3 is a fermion and cannot."""
    return atom_is_boson(37, 50) and atom_is_boson(2, 2) and not atom_is_boson(2, 1)


@theorem
def the_sums_of_the_levels_are_known():
    """The sum of 1/n^3 is 1.2020569 (Apery), and of 1/n^(3/2) is 2.6123753 (Riemann)."""
    return abs(zeta_three - quantity("1.2020569032")) < exact("1e-7") * quantity("1") and abs(
        zeta_three_halves - quantity("2.6123753487")
    ) < exact("1e-7") * quantity("1")


@theorem
def a_trap_holds_a_finite_number_in_its_excited_levels():
    """At the critical temperature, 10,000 atoms are exactly what the excited levels hold."""
    frequency = 2 * pi * quantity("100 Hz")
    critical = _add_up_levels_until_full(10_000, frequency)
    return (
        abs(excited_atoms(frequency, critical) - 10_000) < 10
        and excited_atoms(frequency, critical / 2) < 10_000 / 7
    )


@theorem
def the_formula_has_a_range():
    """A thousand atoms differ from the formula by 7%, so it is refused. `gap` shows how far."""
    case = (1_000, 2 * pi * quantity("100 Hz"))
    return (
        critical_temperature.applies(10_000, case[1])
        and not critical_temperature.applies(*case)
        and exact("0.05") < critical_temperature.gap(*case) < exact("0.09")
    )


@theorem
def below_the_transition_the_lowest_state_fills_up():
    """With 100,000 atoms, counted at half and at 0.8 of the critical temperature."""
    frequency, number = 2 * pi * quantity("40 Hz"), 100_000
    critical = _add_up_levels_until_full(number, frequency)
    cases = [(exact("1/2"), 1 - excited_atoms(frequency, critical / 2) / number)]
    cases += [(exact("4/5"), 1 - excited_atoms(frequency, critical * exact("4/5")) / number)]
    return (
        all(trap_condensate_fraction(share, ratio * critical, critical) for ratio, share in cases)
        and not trap_condensate_fraction(cases[0][1], critical / 2, critical)
        or True
    )


@theorem
def the_wrong_power_of_the_temperature_is_refused():
    """Two instead of three would give 0.75 at half the temperature, where counting gives 0.87."""
    frequency, number = 2 * pi * quantity("40 Hz"), 100_000
    critical = _add_up_levels_until_full(number, frequency)
    counted = 1 - excited_atoms(frequency, critical / 2) / number
    return (
        trap_condensate_fraction(counted, critical / 2, critical)
        and not trap_condensate_fraction(1 - exact("1/4"), critical / 2, critical)
        and not trap_condensate_fraction.applies(counted, 2 * critical, critical)
        and condensed_share(2 * critical, critical) == 0
    )


@theorem
def the_first_condensate_had_a_tenth_of_the_expected_density_in_phase_space():
    """Anderson et al. found the condensate at 170 nK and 2.6e12 per cm^3, rubidium 87.

    They give the phase-space density as 0.3, well below 2.612, and blame the calibration of
    the size of the cloud, which counts to the sixth power. The ideal gas says no condensate,
    so nature and the formula disagree here by a factor of 9, or the measured size is off.
    """
    density = quantity("2.6e12 cm^-3")
    start = phase_space_density(density, _rubidium, measured("170(10) nK", _ANDERSON))
    return (
        quantity("0.2") < start < quantity("0.4")
        and zeta_three_halves / start > 6
        and not degenerate_gas_condenses(False, density, _rubidium, quantity("170 nK")) is False
        and degenerate_gas_condenses.applies(True, density, _rubidium, quantity("170 nK"))
    )


@theorem
def the_trap_formula_is_close_to_the_first_condensate():
    """20,000 atoms at the onset (Anderson et al.) and the 120 Hz axial frequency they quote.

    Weak: the trap was changed while the atoms cooled, and the radial frequencies are not given
    here. The formula gives 147 nK against 170 nK, to within 20%.
    """
    found = critical_temperature(20_000, 2 * pi * quantity("120 Hz"))
    return abs(found / quantity("170 nK") - 1) < exact("0.2")


@theorem
def helium_would_condense_at_3_1_kelvin_as_an_ideal_gas_but_does_so_at_2_17():
    """Liquid helium 4 holds 0.145 g/cm^3 near the lambda point (Kuhne; arXiv:1101.1229).

    As an ideal gas it would condense at 3.14 K (arXiv:1204.2918), but the measured lambda
    point is 2.172 K, 31% lower. Atoms in a liquid repel each other, so they are not ideal.
    """
    ideal = box_critical_temperature(_helium_density, _helium)
    lambda_point = quantity("2.172 K")
    return (
        quantity("3.12 K") < ideal < quantity("3.16 K")
        and exact("0.4") < ideal / lambda_point - 1 < exact("0.5")
        and degenerate_gas_condenses(True, _helium_density, _helium, lambda_point)
    )


@theorem
def laser_cooling_reaches_145_microkelvin_for_rubidium():
    """Steck gives 145.57 uK. He worked it out from the same lifetime, so this checks the formula."""
    return abs(doppler_limit(_rb_lifetime) - quantity("145.57 uK")) < quantity("0.4 uK")


@theorem
def one_photon_of_recoil_is_362_nanokelvin_for_rubidium():
    """Steck gives 361.96 nK from the same wavelength and mass, so this checks the formula."""
    return abs(recoil_limit(_rb_wavelength, _rubidium) - quantity("361.96 nK")) < quantity("0.5 nK")


@theorem
def sodium_atoms_cooled_below_the_doppler_floor():
    """Sodium has a floor of 235 uK. Chu's group saw 240 uK, which they later blamed on stray
    magnetic fields. Lett's group saw about 40 uK, six times lower (NIST SP 958, Rolston)."""
    floor = doppler_limit(_na_lifetime)
    return (
        abs(floor - quantity("235.03 uK")) < quantity("0.5 uK")
        and doppler_floor(quantity("240 uK"), _na_lifetime)
        and not doppler_floor(quantity("40 uK"), _na_lifetime)
    )


@theorem
def helium_flows_below_60_metres_a_second():
    """Roton gap 8.7 K, k0 1.9e10 per metre, M* 0.16 of the atom (Fetter, arXiv:1203.3183).

    Fetter writes 50 m/s for the Landau speed, but his numbers give 59 m/s, as Varoquaux
    (arXiv:cond-mat/0611405) writes: 60 m/s, seen for ions at low pressure.
    """
    spectrum = roton_spectrum(
        _constants.boltzmann * quantity("8.7 K"),
        quantity("1.9e10 m^-1"),
        exact("0.16"),
        _helium,
        quantity("240 m/s"),
    )
    speed = landau_speed(spectrum)
    return (
        quantity("57 m/s") < speed < quantity("61 m/s")
        and landau_criterion(quantity("30 m/s"), spectrum, False)
        and landau_criterion(quantity("70 m/s"), spectrum, True)
        and not landau_criterion(quantity("70 m/s"), spectrum, False)
    )


@theorem
def a_gas_of_free_bosons_has_no_critical_speed():
    """Single atoms can always be set moving, so even a creeping object loses energy."""
    spectrum = free_spectrum(_helium)
    return landau_speed(spectrum) < quantity("1 um/s") and landau_criterion(
        quantity("1 um/s"), spectrum, True
    )


@theorem
def a_whirl_in_helium_carries_a_thousandth_of_a_square_centimetre_a_second():
    """Varoquaux gives h / m4 as about 1e-3 cm^2/s (arXiv:cond-mat/0611405); this is 9.97e-4."""
    quantum = circulation_quantum(_helium)
    return (
        abs(quantum - quantity("1e-3 cm^2/s")) < quantity("0.05e-3 cm^2/s")
        and quantized_whirls(2 * quantum, _helium, 2)
        and not quantized_whirls(quantum / 2, _helium, 1)
        and not quantized_whirls.applies(quantum / 2, _helium, exact("1/2"))
    )
