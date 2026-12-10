"""Rates from the top of a barrier: how fast reactions cross it, and what slows them.

Eyring counts the molecules at the top of a barrier and how fast they roll over it. A heavy
isotope has less zero-point energy to lose on the way up, so it reacts more slowly. Reactions in
steps run at the pace of the slowest, and the fastest are limited only by how fast molecules find
each other (Smoluchowski). `kinetics` has the Arrhenius equation that these refine, and
`statistical_mechanics` the counting that they use.
"""

from chemlean import *

_constants = use("constants")
_R, _k, _h = _constants.gas_constant, _constants.boltzmann, _constants.planck
_c, _avogadro = _constants.speed_of_light, _constants.avogadro
_kinetics = use("kinetics")
_statistical = use("statistical_mechanics")
_diffusion = use("diffusion")
_isotopes = use("isotopes")

_STANDARD = quantity("1 mol/L")


def barrier_energy(enthalpy, entropy, temperature):
    """The free energy of the barrier per mole, from its enthalpy and entropy."""
    return enthalpy - temperature * entropy


def eyring_constant(barrier, temperature, molecularity=1):
    """The rate constant for crossing a barrier of this free energy (Eyring).

    Molecules at the top roll over at kT/h each second. `molecularity` is how many molecules
    meet to climb it, and sets the unit: per second for one, litre per mole per second for two.
    """
    scale = _k * temperature / _h * _STANDARD ** (1 - molecularity)
    return scale * exp(-barrier / (_R * temperature))


def eyring_fit(cold, cold_constant, hot, hot_constant, molecularity=1):
    """The enthalpy and entropy of a barrier, from rate constants at two temperatures."""
    slope = log(hot_constant * cold / (cold_constant * hot)) / (1 / cold - 1 / hot)
    scaled = cold_constant * _STANDARD ** (molecularity - 1)
    barrier = -_R * cold * log(scaled * _h / (_k * cold))
    return _R * slope, (_R * slope - barrier) / cold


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

    The enthalpy is the slope of ln(k/T) against 1/T, and must not change with temperature.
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
_cold, _hot = min(_iodide), max(_iodide)
_enthalpy, _entropy = eyring_fit(_cold, _iodide[_cold], _hot, _iodide[_hot], 2)


@theorem
def hydrogen_iodide_crosses_its_barrier_as_eyring_says():
    """The ends give the barrier, and the three rates between fall within a quarter of it."""

    def predicted(t):
        return eyring_constant(barrier_energy(_enthalpy, _entropy, t), t, 2)

    return all(
        eyring(_iodide[t], _enthalpy, _entropy, t, 2)
        and abs(predicted(t) / _iodide[t] - 1) < exact("1/4")
        for t in _iodide
        if _cold < t < _hot
    ) and abs(_enthalpy - quantity("180 kJ/mol")) < quantity("1 kJ/mol")


@theorem
def a_rate_ten_times_too_fast_is_refused_and_a_low_barrier_is_outside_the_range():
    """A barrier of 2 kJ/mol is under one thermal energy: nothing waits at the top."""
    t, low = quantity("645 K"), quantity("2 kJ/mol")
    nothing = quantity("0 J/mol/K")
    return (
        not eyring(10 * _iodide[t], _enthalpy, _entropy, t, 2)
        and not eyring.applies(quantity("1e12 s^-1"), low, nothing, quantity("300 K"), 1)
        and eyring.applies(_iodide[t], _enthalpy, _entropy, t, 2)
    )


@theorem
def the_two_slopes_of_hydrogen_iodide_differ_by_rt():
    """Arrhenius uses ln k and Eyring ln(k/T), both against 1/T, between the ends."""
    energy = _kinetics.activation_energy(_cold, _iodide[_cold], _hot, _iodide[_hot])
    middle = (_cold + _hot) / 2
    return (
        arrhenius_from_eyring(energy, _enthalpy, middle)
        and not arrhenius_from_eyring(energy, _enthalpy + 2 * _R * middle, middle)
        and not arrhenius_from_eyring(energy, _enthalpy, 3 * middle)
    )


# Swings of a bond with a light and a heavy hydrogen: omega_e in cm^-1, from NIST CCCBDB,
# "Experimental Diatomic Data", https://cccbdb.nist.gov/expdiatomicsx.asp (H2 4401.213, D2 3115.5,
# HCl 2990.925, DCl 2145.133, CH 2860.751). CD, 2101.05, is from Zachwieja et al. 2012, in
# Table 2 of https://arxiv.org/abs/1501.01141.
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

    The electrons, and so the spring, are alike. Approximate: to 0.2%, for small swings.
    """
    return abs(heavy - light * sqrt(light_mass / heavy_mass)) < light / 500


@law
def kinetic_isotope_ceiling(observed, light, heavy, temperature):
    """The light isotope reacts faster than the heavy one by at most exp(gap / RT).

    The gap is the zero-point energy of the bond that breaks. The ratio is that when the bond
    is wholly loose at the top. Tunnelling, which this does not count, can exceed it.
    """
    return observed < isotope_ceiling(light, heavy, temperature)


_h1, _d = _isotopes.isotope(H, 1).mass, _isotopes.isotope(H, 2).mass
_c12, _cl = _isotopes.isotope(C, 12).mass, _isotopes.isotope(Cl, 35).mass
_ch, _cd = quantity("2860.751 cm^-1"), quantity("2101.05 cm^-1")


@theorem
def heavy_isotopes_swing_as_the_root_of_the_mass():
    """H2 and D2, HCl and DCl, and CH and CD, all measured."""
    swings = [
        ("4401.213", "3115.5", joined_mass(_h1, _h1), joined_mass(_d, _d)),
        ("2990.925", "2145.133", joined_mass(_h1, _cl), joined_mass(_d, _cl)),
        ("2860.751", "2101.05", joined_mass(_c12, _h1), joined_mass(_c12, _d)),
    ]
    return all(
        heavier_swings_slower(quantity(a + " cm^-1"), quantity(b + " cm^-1"), x, y)
        for a, b, x, y in swings
    ) and not heavier_swings_slower(_ch, _cd, _c12 * _h1, _c12 * _d)


_room, _warm, _ice = quantity("298.15 K"), quantity("313.15 K"), quantity("273.15 K")


# Hydrogen against deuterium, as kH/kD, from https://en.wikipedia.org/wiki/Kinetic_isotope_effect:
# - 4.86: "PhCH3 brominates 4.86x faster than PhCD3", with N-bromosuccinimide. No temperature.
# - 5.56: bromine and sodium hydroxide on 2,4-dimethyl-3-pentanone. No temperature.
# - 3.2: the leaving hydrogen of 2-phenylethyltrimethylammonium with ethoxide, at 40 C.
# - 25: deprotonation of nitropropane by a hindered pyridine base, at 25 C.
@theorem
def measured_isotope_effects_lie_below_the_ceiling_and_near_it():
    """With no temperature given, the ceiling is that of 0 C, as it falls when warmer.

    The largest are over two thirds of it. Twice the zero-point gap would put them far below.
    """
    top = isotope_ceiling(_ch, _cd, _ice)
    twice = isotope_ceiling(_ch, 2 * _cd - _ch, _ice)
    return (
        kinetic_isotope_ceiling(quantity("4.86"), _ch, _cd, _ice)
        and kinetic_isotope_ceiling(quantity("5.56"), _ch, _cd, _ice)
        and kinetic_isotope_ceiling(quantity("3.2"), _ch, _cd, _warm)
        and quantity("5.56") > 2 * top / 3
        and not quantity("5.56") > 2 * twice / 3
    )


@theorem
def a_proton_that_tunnels_goes_past_the_ceiling():
    """Nitropropane at 25 C gives 25, four times the ceiling: the proton tunnels."""
    return not kinetic_isotope_ceiling(quantity("25"), _ch, _cd, _room) and (
        not kinetic_isotope_ceiling(quantity("3.2"), _ch, _ch, _warm)
    )


def meeting_rate(rate_a, rate_b, radius_a, radius_b):
    """How often, per mole and litre, molecules that spread at these rates come within reach.

    `rate_a` and `rate_b` are their diffusion coefficients, and the radii add up to how close
    they must come (Smoluchowski).
    """
    return 4 * pi * (rate_a + rate_b) * (radius_a + radius_b) * _avogadro


def _unattracted(rate, rate_a, rate_b, radius_a, radius_b, charge_a, charge_b):
    """At least one of the two is uncharged, so nothing pulls them together or pushes them apart."""
    return charge_a * charge_b == 0


@law(when=_unattracted)
def diffusion_limit(rate, rate_a, rate_b, radius_a, radius_b, charge_a, charge_b):
    """Molecules that react at every meeting go as fast as they can find each other.

    Approximate: to 30%, for molecules in a liquid that are much bigger than its own.
    """
    expected = meeting_rate(rate_a, rate_b, radius_a, radius_b)
    return abs(rate - expected) < expected * exact("0.3")


# Buxton et al., J. Phys. Chem. Ref. Data 17, 513 (1988), https://srd.nist.gov/jpcrdreprint/1.555805.pdf.
# Table 1: radius of OH 2.2e-8 cm, of the hydrated electron 2.98e-8 cm; diffusion coefficient of OH
# 2.3e-5 cm^2/s, of the hydrated electron 4.90e-5 cm^2/s. Table 2, in water: OH + OH -> H2O2 at
# 2k = 1.1e10 L/mol/s, and e_aq + OH -> OH- at 3.0e10 L/mol/s.
_d_oh, _d_e = quantity("2.3e-5 cm^2/s"), quantity("4.90e-5 cm^2/s")
_r_oh, _r_e = quantity("2.2e-8 cm"), quantity("2.98e-8 cm")


@theorem
def hydroxyl_radicals_react_at_the_diffusion_limit_and_ten_times_that_is_refused():
    """For two hydroxyls, the rate of loss, 2k, is the rate of meeting: 1.1e10 against 1.5e10."""
    both = (_d_oh, _d_oh, _r_oh, _r_oh)
    return (
        diffusion_limit(quantity("1.1e10 L/mol/s"), *both, 0, 0)
        and not diffusion_limit(quantity("1.1e11 L/mol/s"), *both, 0, 0)
        and not diffusion_limit(quantity("1.1e9 L/mol/s"), *both, 0, 0)
        and quantity("1.4e10 L/mol/s") < meeting_rate(*both) < quantity("1.6e10 L/mol/s")
    )


@theorem
def a_hydrated_electron_finds_a_hydroxyl_as_fast_as_diffusion_allows():
    """Ions that attract each other meet more often, so the range ends where charges differ."""
    args = (_d_e, _d_oh, _r_e, _r_oh)
    return diffusion_limit(quantity("3.0e10 L/mol/s"), *args, -1, 0) and (
        not diffusion_limit.applies(quantity("3.0e10 L/mol/s"), *args, -1, 1)
    )


# Water at 25 C is "about 0.89 mPa s", https://en.wikipedia.org/wiki/Viscosity, to two digits.
_water = measured("0.89(1) mPa s", "Wikipedia, Viscosity: about 0.89 mPa s at 25 C")


def stokes_einstein(radius, temperature, viscosity):
    """How fast a ball spreads in a liquid, from the drag on it (see `diffusion`)."""
    return _diffusion.spread_rate(temperature, _diffusion.friction(viscosity, radius))


@theorem
def balls_meet_at_two_rt_over_three_viscosity_times_a_plus_b_squared_over_ab():
    """For balls of one size this is 8RT/3 viscosity, whatever the size."""
    small, big = quantity("0.2 nm"), quantity("2 nm")
    spreads = {r: stokes_einstein(r, _room, _water) for r in (small, big)}

    def meet(a, b):
        return meeting_rate(spreads[a], spreads[b], a, b)

    unit = 2 * _R * _room / (3 * _water)
    return (
        agrees(meet(small, big), unit * (small + big) ** 2 / (small * big))
        and agrees(meet(small, small), 4 * unit)
        and agrees(meet(big, big), 4 * unit)
        and quantity("7e9 L/mol/s") < 4 * unit < quantity("7.8e9 L/mol/s")
    )


@theorem
def stokes_and_einstein_are_too_slow_for_a_small_radical():
    """For hydroxyl, drag on a ball gives under 60% of the measured spread."""
    spread = stokes_einstein(_r_oh, _room, _water)
    both = (spread, spread, _r_oh, _r_oh)
    return spread < _d_oh * exact("0.6") and not diffusion_limit(
        quantity("1.1e10 L/mol/s"), *both, 0, 0
    )


def _near(x):
    """A number rounded to 1e-20, which keeps the fractions of a long run short."""
    return exact(round(x * 10**20)) / 10**20


def _step(state, flows, size):
    """One step of Runge and Kutta, for amounts that move as `flows` says."""

    def slope(at):
        return [sum(rate * at[i] for i, rate in row) for row in flows]

    def shift(by, k):
        return [a + b * by for a, b in zip(state, k, strict=True)]

    k1 = slope(state)
    k2 = slope(shift(size / 2, k1))
    k3 = slope(shift(size / 2, k2))
    k4 = slope(shift(size, k3))
    return [
        _near(a + size * (b + 2 * c + 2 * d + e) / 6)
        for a, b, c, d, e in zip(state, k1, k2, k3, k4, strict=True)
    ]


def _let_the_intermediate_come_and_go(first, back, second, time):
    """Follow a reactant, an intermediate that it makes and unmakes, and the product.

    Nothing is said of the intermediate staying small. Each step is a quarter of the time that
    the intermediate lives for, and the answer is the share that has become product.
    """
    a, b, c = (first * time).value, (back * time).value, (second * time).value
    steps = int(4 * (b + c)) + 1
    flows = [[(0, -a), (1, b)], [(0, a), (1, -b - c)], [(1, c)]]
    state = [exact(1), exact(0), exact(0)]
    for _ in range(steps):
        state = _step(state, flows, exact(1) / steps)
    return state[2]


def _steady(first, back, second, time):
    """The intermediate goes 20 times as fast as it comes, and the time is 50 times its life."""
    return 20 * first <= back + second and time * (back + second) >= 50


@reduction(
    of=_let_the_intermediate_come_and_go,
    tried=[
        (quantity("0.5 s^-1"), quantity("4 s^-1"), quantity("6 s^-1"), quantity("5 s")),
        (quantity("0.1 s^-1"), quantity("1 s^-1"), quantity("1 s^-1"), quantity("30 s")),
        (quantity("1 s^-1"), quantity("30 s^-1"), quantity("10 s^-1"), quantity("2 s")),
    ],
    within=exact("0.03"),
    when=_steady,
)
def steady_state_product(first, back, second, time):
    """The share that has become product after a time, if the intermediate is at steady state.

    Bodenstein: the intermediate is made as fast as it goes, so it is a fixed share of what is
    left, and the reactant fades at `first * second / (back + second)` each second.
    """
    return 1 - exp(-first * second / (back + second) * time)


def _let_three_steps_follow_each_other(first, second, third):
    """Follow a reactant through two intermediates to the product, until half is product.

    Each step goes one way. Steps are a quarter of the time that the fastest takes, and the
    moment half has arrived is found between the two steps that it falls in.
    """
    fastest = max(first, second, third)
    a, b, c = ((k / fastest).value for k in (first, second, third))
    flows = [[(0, -a)], [(0, a), (1, -b)], [(1, b), (2, -c)], [(2, c)]]
    state, step, steps = [exact(1), exact(0), exact(0), exact(0)], exact("1/4"), 0
    while state[3] < exact("1/2"):
        before = state[3]
        state = _step(state, flows, step)
        steps += 1
    early = (exact("1/2") - before) / (state[3] - before)
    return (steps - 1 + early) * step / fastest


def _one_is_far_slower(first, second, third):
    """One step is 100 times slower than each of the other two."""
    ks = (first, second, third)
    slowest = min(ks)
    return sum(k == slowest for k in ks) == 1 and all(
        100 * slowest <= k for k in ks if k != slowest
    )


@reduction(
    of=_let_three_steps_follow_each_other,
    tried=[
        (quantity("1 s^-1"), quantity("100 s^-1"), quantity("100 s^-1")),
        (quantity("300 s^-1"), quantity("2 s^-1"), quantity("300 s^-1")),
        (quantity("400 s^-1"), quantity("300 s^-1"), quantity("3 s^-1")),
    ],
    within=exact("0.04"),
    when=_one_is_far_slower,
)
def slowest_step_half_time(first, second, third):
    """The time for half of the reactant to reach the product, if one step is far the slowest.

    It is the time that the slowest step alone needs, ln 2 over its rate constant. The faster
    steps only add a little delay, each about one over its rate constant.
    """
    return log(2) / min(first, second, third)


@theorem
def an_intermediate_that_piles_up_or_has_not_yet_formed_is_outside_the_steady_state():
    """Made ten times faster than it goes, or looked at too soon, the formula is far off."""
    piles = (quantity("10 s^-1"), quantity("1 s^-1"), quantity("1 s^-1"), quantity("0.3 s"))
    early = (quantity("0.5 s^-1"), quantity("4 s^-1"), quantity("6 s^-1"), quantity("0.2 s"))
    return all(
        not steady_state_product.applies(*case) and steady_state_product.gap(*case) > exact("0.3")
        for case in (piles, early)
    )


@theorem
def three_equal_steps_are_outside_the_slowest_step_rule_and_a_slow_one_sets_the_pace():
    """With no step slower than the rest each adds its share, and the raw half-time is much
    longer than the one step that the formula counts. With one far slower, it is `kinetics`."""
    equal = (quantity("1 s^-1"),) * 3
    slow = (quantity("2 s^-1"), quantity("300 s^-1"), quantity("300 s^-1"))
    return (
        not slowest_step_half_time.applies(*equal)
        and slowest_step_half_time.gap(*equal) > exact("0.5")
        and agrees(slowest_step_half_time(*slow), _kinetics.half_life_first_order(slow[0]))
    )
