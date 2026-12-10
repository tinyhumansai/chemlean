"""Rates from the top of a barrier: how fast reactions cross it, and what slows them.

Eyring counts the molecules at the top of the barrier and how fast they roll over it. A heavy
isotope has less zero-point energy to lose on the way up, so it reacts more slowly. Reactions in
several steps run at the pace of the slowest, and the fastest reactions are limited only by
how fast molecules find each other (Smoluchowski). `kinetics` has the Arrhenius equation that
these refine, and `statistical_mechanics` the counting that they use.
"""

from chemlean import *

_constants = use("constants")
_R, _k, _h = _constants.gas_constant, _constants.boltzmann, _constants.planck
_c, _avogadro = _constants.speed_of_light, _constants.avogadro
_kinetics = use("kinetics")
_statistical = use("statistical_mechanics")
_diffusion = use("diffusion")
_isotopes = use("isotopes")
_electron = use("particles").electron.mass

_STANDARD = quantity("1 mol/L")


def barrier_energy(enthalpy, entropy, temperature):
    """The free energy of the barrier per mole, from its enthalpy and entropy."""
    return enthalpy - temperature * entropy


def eyring_constant(barrier, temperature, molecularity=1):
    """The rate constant for crossing a barrier of this free energy (Eyring).

    Molecules at the top roll over at kT/h each second. `molecularity` is how many molecules
    meet to climb it, and makes the constant per mole per litre that many times less one.
    """
    return (
        _k
        * temperature
        / _h
        * _STANDARD ** (1 - molecularity)
        * exp(-barrier / (_R * temperature))
    )


def eyring_fit(cold, cold_constant, hot, hot_constant, molecularity=1):
    """The enthalpy and entropy of a barrier, from rate constants at two temperatures."""
    enthalpy = (
        _R
        * log(hot_constant * cold / (cold_constant * hot))
        / (1 / cold - 1 / hot)
    )
    scaled = cold_constant * _STANDARD ** (molecularity - 1)
    barrier = -_R * cold * log(scaled * _h / (_k * cold))
    return enthalpy, (enthalpy - barrier) / cold


def _rare(rate, enthalpy, entropy, temperature, molecularity):
    """The barrier is over ten times the thermal energy, so few molecules are at the top."""
    return barrier_energy(enthalpy, entropy, temperature) > 10 * _R * temperature


@law(when=_rare)
def eyring(rate, enthalpy, entropy, temperature, molecularity):
    """Molecules at the top of a barrier are in balance with those below, and cross at kT/h.

    Approximate: to a third, for reactions that cross once and do not tunnel.
    """
    barrier = barrier_energy(enthalpy, entropy, temperature)
    expected = eyring_constant(barrier, temperature, molecularity)
    return abs(rate - expected) < expected / 3


@law
def arrhenius_from_eyring(arrhenius_energy, enthalpy, temperature):
    """The Arrhenius energy is the enthalpy of the barrier plus RT, in concentration units.

    The enthalpy is the slope of ln(k/T) against 1/T, and holds if it does not change with T.
    The sum is good to a tenth of RT.
    """
    return abs(arrhenius_energy - enthalpy - _R * temperature) < _R * temperature / 10


# Hydrogen iodide coming apart, 2 HI -> H2 + I2: OpenStax, Chemistry 2e, example 12.13,
# https://openstax.org/books/chemistry-2e/pages/12-5-collision-theory
_unit = quantity("1 L/mol/s")
_iodide = {
    quantity("555 K"): exact("3.52e-7") * _unit,
    quantity("575 K"): exact("1.22e-6") * _unit,
    quantity("645 K"): exact("8.59e-5") * _unit,
    quantity("700 K"): exact("1.16e-3") * _unit,
    quantity("781 K"): exact("3.95e-2") * _unit,
}
_cold, _hot = list(_iodide)[0], list(_iodide)[-1]
_iodide_enthalpy, _iodide_entropy = eyring_fit(_cold, _iodide[_cold], _hot, _iodide[_hot], 2)


@theorem
def hydrogen_iodide_crosses_its_barrier_as_eyring_says():
    """The ends give the barrier, and the three rates between fall within a quarter of it."""
    middle = [t for t in _iodide if _cold < t < _hot]
    return all(
        eyring(_iodide[t], _iodide_enthalpy, _iodide_entropy, t, 2)
        and abs(
            eyring_constant(barrier_energy(_iodide_enthalpy, _iodide_entropy, t), t, 2) / _iodide[t]
            - 1
        )
        < exact("1/4")
        for t in middle
    )


@theorem
def a_rate_ten_times_too_fast_is_refused():
    t = quantity("645 K")
    return not eyring(10 * _iodide[t], _iodide_enthalpy, _iodide_entropy, t, 2)


@theorem
def a_low_barrier_is_outside_the_range():
    """A barrier of 2 kJ/mol is under one thermal energy, so molecules do not wait at the top."""
    low = quantity("2 kJ/mol")
    room = quantity("300 K")
    return not eyring.applies(quantity("1e12 s^-1"), low, quantity("0 J/mol/K"), room, 1) and (
        eyring.applies(_iodide[_hot], _iodide_enthalpy, _iodide_entropy, _hot, 2)
    )


@theorem
def hydrogen_iodide_is_a_slow_climb_with_no_room_to_spare():
    """The barrier is about 180 kJ/mol, and the entropy falls as two molecules lock together."""
    return (
        abs(_iodide_enthalpy - quantity("180 kJ/mol")) < quantity("2 kJ/mol")
        and _iodide_entropy < quantity("0 J/mol/K")
        and _hot * _iodide_entropy > -quantity("100 kJ/mol")
    )


@theorem
def eyring_grows_with_temperature_as_arrhenius_with_rt_added():
    """Over 10 K, the rates agree with `kinetics` if its energy is the enthalpy plus RT."""
    cold, hot = quantity("300 K"), quantity("310 K")
    enthalpy, entropy = quantity("80 kJ/mol"), quantity("-20 J/mol/K")
    known = eyring_constant(barrier_energy(enthalpy, entropy, cold), cold)
    exact_one = eyring_constant(barrier_energy(enthalpy, entropy, hot), hot)

    def arrhenius(energy):
        return _kinetics.rate_constant_at(hot, cold, known, energy)

    return abs(arrhenius(enthalpy + _R * cold) / exact_one - 1) < exact("0.01") and (
        abs(arrhenius(enthalpy) / exact_one - 1) > exact("0.02")
    )


@theorem
def the_two_slopes_of_hydrogen_iodide_differ_by_rt():
    """Arrhenius uses ln k and Eyring ln(k/T), both against 1/T, between the hottest and coldest."""
    arrhenius_energy = _kinetics.activation_energy(_cold, _iodide[_cold], _hot, _iodide[_hot])
    middle = (_cold + _hot) / 2
    return arrhenius_from_eyring(arrhenius_energy, _iodide_enthalpy, middle) and (
        not arrhenius_from_eyring(arrhenius_energy, _iodide_enthalpy + 2 * _R * middle, middle)
        and not arrhenius_from_eyring(arrhenius_energy, _iodide_enthalpy, 3 * middle)
    )


# Vibrations of the same bond with a light and a heavy hydrogen, as wavenumbers: omega_e in
# cm^-1 from NIST CCCBDB, "Experimental Diatomic Data", https://cccbdb.nist.gov/expdiatomicsx.asp
# (H2 4401.213, D2 3115.5, HCl 2990.925, DCl 2145.133, CH 2860.751). CD, 2101.05, is from
# Zachwieja et al. 2012, as listed in Table 2 of https://arxiv.org/abs/1501.01141.
_wavenumbers = {"H2": "4401.213", "D2": "3115.5", "HCl": "2990.925", "DCl": "2145.133"}
_wavenumbers.update({"CH": "2860.751", "CD": "2101.05"})


def _per_cm(text):
    return quantity(text + " cm^-1")


def _atom(atom, mass_number):
    """The mass of a neutral atom, from its nucleus and its electrons."""
    return _isotopes.isotope(atom, mass_number).mass + _isotopes.atomic_number(atom) * _electron


def joined_mass(first, second):
    """The mass that a bond swings with, when one end moves against the other."""
    return first * second / (first + second)


def zero_point_energy(wavenumber):
    """The energy per mole that a bond keeps at absolute zero: half a quantum of its swing."""
    return _avogadro * _h * _c * wavenumber / 2


def isotope_ceiling(light, heavy, temperature):
    """How much faster the light isotope reacts, if the whole bond is loose at the top."""
    gap = (zero_point_energy(light) - zero_point_energy(heavy)) / _avogadro
    return 1 / _statistical.boltzmann_ratio(gap, temperature)


@law
def heavier_swings_slower(light, heavy, light_mass, heavy_mass):
    """The same bond swings at a wavenumber that goes as one over the root of its mass.

    The electrons and so the spring are alike. Approximate: to 0.2%, for small swings.
    """
    return abs(heavy - light * sqrt(light_mass / heavy_mass)) < light / 500


@law
def kinetic_isotope_ceiling(observed, light, heavy, temperature):
    """The light isotope reacts faster than the heavy one by at most exp(gap / RT).

    The gap is the zero-point energies of the bond that breaks. It is the ratio when that
    bond is wholly loose at the top, and it counts no tunnelling, which can exceed it.
    """
    return observed < isotope_ceiling(light, heavy, temperature)


_m = {"H": _atom(H, 1), "D": _atom(H, 2), "C": _atom(C, 12), "Cl": _atom(Cl, 35)}


@theorem
def heavy_isotopes_swing_as_the_root_of_the_mass():
    """H2 and D2, HCl and DCl, and CH and CD, all measured."""
    pairs = [
        ("H2", "D2", joined_mass(_m["H"], _m["H"]), joined_mass(_m["D"], _m["D"])),
        ("HCl", "DCl", joined_mass(_m["H"], _m["Cl"]), joined_mass(_m["D"], _m["Cl"])),
        ("CH", "CD", joined_mass(_m["C"], _m["H"]), joined_mass(_m["C"], _m["D"])),
    ]
    return all(
        heavier_swings_slower(_per_cm(_wavenumbers[a]), _per_cm(_wavenumbers[b]), x, y)
        for a, b, x, y in pairs
    )


@theorem
def the_mass_and_not_its_root_gives_a_swing_that_is_wrong():
    light, heavy = joined_mass(_m["C"], _m["H"]), joined_mass(_m["C"], _m["D"])
    return not heavier_swings_slower(
        _per_cm(_wavenumbers["CH"]), _per_cm(_wavenumbers["CD"]), light**2, heavy**2
    )


_room, _warm, _boiling = quantity("298.15 K"), quantity("313.15 K"), quantity("373.15 K")
_ice = quantity("273.15 K")
_ch, _cd = _per_cm(_wavenumbers["CH"]), _per_cm(_wavenumbers["CD"])


@theorem
def a_carbon_hydrogen_bond_gives_at_most_six_at_room_temperature():
    """Its zero-point energy is 17.1 kJ/mol with H, and 12.6 with D."""
    zero_h, zero_d = zero_point_energy(_ch), zero_point_energy(_cd)
    return (
        abs(zero_h - quantity("17.1 kJ/mol")) < quantity("0.1 kJ/mol")
        and abs(zero_d - quantity("12.6 kJ/mol")) < quantity("0.1 kJ/mol")
        and quantity("6.1") < isotope_ceiling(_ch, _cd, _room) < quantity("6.4")
    )


# Hydrogen against deuterium, as kH/kD, from https://en.wikipedia.org/wiki/Kinetic_isotope_effect:
# - 4.86: "PhCH3 brominates 4.86x faster than PhCD3", with N-bromosuccinimide. No temperature.
# - 5.56: bromine and sodium hydroxide on 2,4-dimethyl-3-pentanone. No temperature.
# - 3.2: the leaving hydrogen of 2-phenylethyltrimethylammonium with ethoxide, at 40 C.
# - 25: deprotonation of nitropropane by a hindered pyridine base, at 25 C.
@theorem
def measured_isotope_effects_stay_under_the_ceiling():
    """Where no temperature is given, the ceiling is that of 0 C, as it falls when warmer."""
    return (
        kinetic_isotope_ceiling(quantity("4.86"), _ch, _cd, _ice)
        and kinetic_isotope_ceiling(quantity("5.56"), _ch, _cd, _ice)
        and kinetic_isotope_ceiling(quantity("3.2"), _ch, _cd, _warm)
    )


@theorem
def the_largest_effects_come_within_a_third_of_the_ceiling():
    """This is what keeps the ceiling honest: twice the zero-point gap would be far above."""
    top = isotope_ceiling(_ch, _cd, _ice)
    twice = isotope_ceiling(_ch, 2 * _cd - _ch, _ice)
    return quantity("5.56") > 2 * top / 3 and not quantity("5.56") > 2 * twice / 3


@theorem
def a_proton_that_tunnels_goes_past_the_ceiling():
    """Nitropropane at 25 C gives 25, four times the ceiling, which is not a failure of
    zero-point energy but of the classical climb: the proton goes through the barrier."""
    return not kinetic_isotope_ceiling(quantity("25"), _ch, _cd, _room)


@theorem
def no_difference_between_the_isotopes_would_leave_no_effect():
    return not kinetic_isotope_ceiling(quantity("3.2"), _ch, _ch, _warm)


@theorem
def cold_reactions_show_the_effect_more():
    return isotope_ceiling(_ch, _cd, _ice) > isotope_ceiling(_ch, _cd, _boiling) * exact("1.5")
