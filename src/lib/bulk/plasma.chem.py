"""Gas so hot that its atoms are torn apart, and what the freed charges do together.

Free electrons and ions shield each other's charge, swing together at one frequency, turn back
radio waves, drag a magnetic field along, and push on it. Two formulas are held against raw
physics: sheets of electrons pulled back from their ions and followed in time, and the states of
a box counted one by one. Saha's equation says how hot a gas must be to ionize, and Lawson's
condition when a fusion plasma holds its own heat.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_e, _k, _h = _constants.elementary_charge, _constants.boltzmann, _constants.planck
_eps, _mu = _constants.vacuum_permittivity, _constants.vacuum_permeability
_particles = use("particles")
_m_e, _m_p = _particles.electron.mass, _particles.proton.mass
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_expansion = use("expansion")
_calculus = use("calculus")
_electromagnetism = use("electromagnetism")
_statistical = use("statistical_mechanics")

_PLANCK = "Planck 2018 results VI, table 2, https://arxiv.org/abs/1807.06209"
_JET = "Keilhacker et al., JET-P(98)36, https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP98036.pdf"
_NRL = "NRL Plasma Formulary, as printed in UWFDM-1268, https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fdm1268.pdf"
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))


def debye_length(density, temperature):
    """How far a charge is felt in electrons that move, against ions that stay put."""
    return sqrt(_eps * _k * temperature / (density * _e**2))


def debye_number(density, temperature):
    """How many electrons are in a sphere with the Debye length as its radius."""
    return 4 * pi / 3 * density * debye_length(density, temperature) ** 3


def _many_in_the_sphere(potential, charge_, distance, density, temperature):
    """The Debye sphere holds at least ten electrons, so charges feel a smooth cloud."""
    return debye_number(density, temperature) >= 10


@law(when=_many_in_the_sphere)
def debye_shielding(potential, charge_, distance, density, temperature):
    """A charge has the Coulomb potential times exp(-distance / Debye length), as seen in a plasma.

    Approximate: it takes the charge to be small, so that e times the potential is below k T.
    The correction to the cloud is of the order of one over the electrons in the sphere.
    """
    reach = debye_length(density, temperature)
    return agrees(potential, _constants.coulomb * charge_ / distance * exp(-distance / reach))


def plasma_frequency(density):
    """How many radians a second the electrons swing, when pulled back from the ions."""
    return sqrt(density * _e**2 / (_eps * _m_e))


def _pull_back_a_slab(density):
    """Six sheets of electrons sit among ions that stay still, and are pulled back and let go.

    Each sheet feels half the charge on its left less half the charge on its right, over the
    permittivity (Gauss). The sheets start 2% to 12% of their spacing from rest, and are followed
    in small steps until the mean of their places crosses zero. That takes a quarter of the swing.
    """
    sheets, gap = 6, quantity("1 mm")
    length, charge = sheets * gap, _e * density * gap
    rest = [(2 * i + 1) * gap / 2 for i in range(sheets)]
    place = [(r + gap * (1 + i) / 50) * _ROUND for i, r in enumerate(rest)]

    def pushes(place):
        total = []
        for i, x in enumerate(place):
            left = _e * density * x - charge * i
            right = _e * density * (length - x) - charge * (sheets - 1 - i)
            total.append(-_e * (left - right) / (2 * _eps) / _m_e)
        return total

    speed = [quantity("0 m/s")] * sheets
    rate = pushes(place)
    step, passed = sqrt(gap / 50 / abs(rate[0])) / 40, 0
    while True:
        speed = [v + a * step / 2 for v, a in zip(speed, rate, strict=True)]
        place = [x + v * step for x, v in zip(place, speed, strict=True)]
        rate = pushes(place)
        speed = [v + a * step / 2 for v, a in zip(speed, rate, strict=True)]
        passed += 1
        away = sum(x - r for x, r in zip(place, rest, strict=True)) / sheets
        if away < 0 * away:
            return 4 * (passed * step - away / (sum(speed) / sheets))


@reduction(
    of=_pull_back_a_slab,
    tried=[quantity("1e10 m^-3"), quantity("1e12 m^-3"), quantity("3e17 m^-3")],
    within=exact("1e-4"),
)
def plasma_period(density):
    """Electrons pulled back from the ions swing at the plasma frequency, whatever the size.

    The electrons are cold: they move only because of the pull. Warm ones also carry the swing
    along as a wave, which this leaves out.
    """
    return 2 * pi / plasma_frequency(density)


@law
def radio_reflection(reflected, frequency, peak_density):
    """A wave sent up is turned back exactly when its frequency is below the plasma frequency.

    Approximate: it leaves out the magnetic field of the Earth and collisions, which absorb waves.
    """
    return reflected == (2 * pi * frequency < plasma_frequency(peak_density))


def thermal_density(temperature):
    """The density of electrons at which one fits in the room that heat gives each (de Broglie)."""
    base = 2 * pi * _m_e * _k * temperature / _h**2
    return base * sqrt(base)


ionization_energy = -_hydrogen.energy(1, _isotopes.isotope(H, 1))
"""What it takes to pull the electron off a hydrogen atom, which is 13.6 eV."""


def saha_share(density, temperature):
    """The share of hydrogen that is ionized, for `density` atoms and ions together per volume."""
    ratio = thermal_density(temperature) * exp(-ionization_energy / (_k * temperature)) / density
    return (sqrt(ratio**2 + 4 * ratio) - ratio) / 2


def _hot_enough_to_be_ionic(share, density, temperature):
    """The Debye sphere of the freed electrons holds at least ten of them."""
    return debye_number(share * density, temperature) >= 10


@law(when=_hot_enough_to_be_ionic)
def saha_equation(share, density, temperature):
    """Electrons times ions over atoms equals thermal density times exp(-energy / k T) (Saha).

    Approximate: it holds in equilibrium, which a gas that cools quickly does not reach.
    The ground state of hydrogen has two states and a free electron two, which cancel.
    """
    rest = 1 - share
    ratio = share * share * density / rest
    return agrees(
        ratio, thermal_density(temperature) * exp(-ionization_energy / (_k * temperature))
    )


def _count_states_of_a_box(side, temperature):
    """Add up exp(-E / k T) over every state of an electron in a box with hard walls.

    A state is three whole numbers, and E is h^2 (a^2 + b^2 + c^2) / (8 m side^2). The sum is a
    cube of one sum, which stops when the terms are below one in 10^26.
    """
    step = _h**2 / (8 * _m_e * side**2 * _k * temperature)
    total, number = exact(0), 1
    while True:
        term = exp(-step * number**2)
        total += term
        if term < exact("1e-26"):
            return total**3
        number += 1


def _box_is_large(side, temperature):
    """The box is at least 100 thermal wavelengths wide."""
    return side * sqrt(2 * pi * _m_e * _k * temperature) >= 100 * _h


@reduction(
    of=_count_states_of_a_box,
    when=_box_is_large,
    tried=[(quantity("100 nm"), quantity("5777 K")), (quantity("60 nm"), quantity("20000 K"))],
    within=exact("0.02"),
)
def states_of_a_box(side, temperature):
    """The number of states that a free electron can use is the room it has over a cube of
    one thermal wavelength: side^3 times the thermal density.

    Counting leaves the walls out of reach by half a wavelength, which costs 1.5% at the edge.
    """
    return side**3 * thermal_density(temperature)


_HELIUM_SHARE = exact("0.2454")  # Planck 2018 VI, the helium mass fraction from nucleosynthesis.
_BARYONS = measured("0.02237(15)", _PLANCK)  # Omega_b h^2, where h is the Hubble rate over 100.
_FLAT_AT_UNIT_H = _expansion.critical_density(quantity("100 km/s") / _expansion.megaparsec)


def early_hydrogen_density(temperature, baryons=exact("0.02237")):
    """Hydrogen atoms and ions per volume when the background glow had this temperature.

    The baryons of today (`baryons` is their share times h squared, Planck's 0.02237 unless
    told) dilute as the cube of the size, and the glow cools as one over it. Helium is left out:
    it is neutral then.
    """
    today = (1 - _HELIUM_SHARE) * baryons * _FLAT_AT_UNIT_H / (_m_p + _m_e)
    return today * (temperature / _expansion.background_temperature) ** 3


def half_ionized_temperature(density_at):
    """The temperature at which Saha's equation leaves half the hydrogen ionized.

    `density_at(T)` gives the hydrogen per volume at that temperature. It is found by halving
    the range from 2000 K to 6000 K, which leaves it to about 0.02 K. The shares are taken at
    their middle values, so the doubt in the constants is not carried: try other inputs to see
    how much it matters.
    """
    low, high = quantity("2000 K"), quantity("6000 K")
    for _ in range(18):
        half = (low + high) / 2
        if middle(saha_share(density_at(half), half)) < exact("1/2"):
            low = half
        else:
            high = half
    return (low + high) / 2


def magnetic_pressure(field):
    """The push of a magnetic field, which is also its energy per volume."""
    return field**2 / (2 * _mu)


def alfven_speed(field, mass_density):
    """How fast a kink travels along a field line that is loaded with matter (Alfven)."""
    return field / sqrt(_mu * mass_density)


def plasma_beta(pressure, field):
    """How the pressure of the plasma compares with that of the field."""
    return pressure / magnetic_pressure(field)


def magnetic_reynolds(conductivity, speed, length):
    """How many times longer a field takes to seep through the matter than the matter to move."""
    return _mu * conductivity * speed * length


def _field_does_not_slip(before, after, reynolds):
    """Seeping through takes at least 100 times longer than the flow, so the field is dragged."""
    return reynolds >= 100


@law(when=_field_does_not_slip)
def frozen_in_field(before, after, reynolds):
    """When matter is squeezed across a field, the field grows with the density (Alfven).

    Each case is a pair of the field and the density of the matter that carries it. The field
    over the density does not change. Approximate: the seep makes up about one part in the
    Reynolds number.
    """
    (field_a, density_a), (field_b, density_b) = before, after
    return agrees(field_a / density_a, field_b / density_b)


@law
def pressure_balance(inside_pressure, inside_field, outside_field):
    """In a long column held by a field along it, pressure plus field pressure is the same.

    The field must not change along the column, and the plasma does not flow.
    """
    return agrees(
        inside_pressure + magnetic_pressure(inside_field), magnetic_pressure(outside_field)
    )


def alpha_energy():
    """The energy of the helium nucleus from deuterium and tritium, from their masses.

    The neutron takes the rest of the energy, and they share it in inverse to their mass
    (momentum is conserved).
    """
    deuteron, triton = _isotopes.isotope(H, 2).mass, _isotopes.isotope(H, 3).mass
    helium, neutron = _isotopes.isotope(He, 4).mass, _particles.neutron.mass
    freed = (deuteron + triton - helium - neutron) * _constants.speed_of_light**2
    return freed * neutron / (neutron + helium)


def ignition_product(temperature, reactivity):
    """The density times confinement time that a deuterium-tritium plasma needs to ignite.

    A fifth of the energy of each reaction heats the plasma (the helium nuclei), and the rest
    escapes with the neutrons. Half the ions are deuterium and half tritium, and the heat of
    the plasma is 3 n k T for ions and electrons together. `temperature` is an energy.
    """
    return 12 * temperature / (reactivity * alpha_energy())


def _table_of_reactivities(ignites, density, temperature, confinement, reactivity):
    """The temperature is between 1 and 100 keV, where the reactivity table reaches."""
    return quantity("1 keV") <= temperature <= quantity("100 keV")


@law(when=_table_of_reactivities)
def lawson_criterion(ignites, density, temperature, confinement, reactivity):
    """A deuterium-tritium plasma ignites exactly when n T tau is at least 12 T^2 / (<sigma v> E).

    E is the energy of the helium nucleus. Approximate: light given off by the electrons is left
    out, and it would make the condition harder to meet.
    """
    needed = ignition_product(temperature, reactivity) * temperature
    return ignites == (density * temperature * confinement >= needed)


# The middle of the JET deuterium-tritium discharge with the highest fusion power, pulse 42976,
# at 13.13 s (table II). The paper gives some of these with a range and some without.
_JET_FIELD = quantity("3.6 T")
_JET_ELECTRONS = quantity("4.1e19 m^-3")
_JET_FUEL = measured("3.3(3)e19 m^-3", _JET)
_JET_ION_TEMPERATURE = measured("28(2) keV", _JET)
_JET_ELECTRON_TEMPERATURE = quantity("14 keV")
_JET_TRIPLE_PRODUCT = measured("8.7(17)e20 keV s m^-3", _JET)  # The paper says 8.7e20, +-20%.
_keV, _per_k = quantity("1 keV"), 1 / _k


@theorem
def a_charge_is_shielded_within_a_seventh_of_a_millimetre_at_the_centre_of_jet():
    """Electrons at 4.1e19 per cubic metre and 14 keV have a Debye length of 0.137 mm.

    About 4.5e8 electrons share it, far above ten, so the law applies. The potential keeps the
    form of Coulomb's, cut off by an exponential, as Poisson's equation with Boltzmann's electrons
    needs: r times the potential obeys u'' = u / length^2. A bare Coulomb potential does not.
    """
    temperature = _JET_ELECTRON_TEMPERATURE * _per_k
    reach = debye_length(_JET_ELECTRONS, temperature)
    charge_, far = _e, 3 * reach

    def cloud(r):
        return _constants.coulomb * charge_ * _calculus.exponential(-r / reach)

    def bare(r):
        return _constants.coulomb * charge_ * (r / r)

    obeys = agrees(_calculus.slope(cloud, far, 2), cloud(far) / reach**2)
    bare_obeys = agrees(_calculus.slope(bare, far, 2), bare(far) / reach**2)
    shielded = _constants.coulomb * charge_ / far * exp(-3)
    return (
        quantity("0.137 mm") < reach < quantity("0.138 mm")
        and debye_number(_JET_ELECTRONS, temperature) > exact("4e8")
        and debye_shielding(shielded, charge_, far, _JET_ELECTRONS, temperature)
        and not debye_shielding(shielded * 20, charge_, far, _JET_ELECTRONS, temperature)
        and obeys
        and not bare_obeys
    )


@theorem
def a_gas_of_a_million_million_electrons_in_a_speck_is_not_a_plasma():
    """With 1e28 electrons per cubic metre at 1000 K the Debye sphere holds under one electron.

    Shielding is not used there: it is an error, because screening by a cloud of electrons needs
    a cloud. (Such dense electrons also obey quantum statistics, which this leaves out.)
    """
    density, temperature = quantity("1e28 m^-3"), quantity("1000 K")
    return debye_number(density, temperature) < 1 and not debye_shielding.applies(
        quantity("1 V"), _e, quantity("1 nm"), density, temperature
    )


@theorem
def electrons_swing_56_kilorad_per_second_for_each_root_of_a_million_per_cubic_metre():
    """The NRL formulary writes it omega = 5.64e4 sqrt(n) per second, for n in cm^-3.

    Not independent of the formula. Pulling the electron slab back and following it gives the
    same swing, within 0.01%, at the three densities that the program tried.
    """
    published = quantity("5.64e4 s^-1")
    omega = plasma_frequency(quantity("1 cm^-3"))
    swing = plasma_period(quantity("1e12 m^-3"))
    return (
        abs(omega - published) < published / 1000
        and abs(plasma_period.raw(quantity("1e12 m^-3")) / swing - 1) < exact("1e-4")
        and abs(plasma_period.gap(quantity("1e10 m^-3"))) < exact("1e-4")
    )


@theorem
def waves_below_ten_megahertz_cannot_pass_a_layer_of_a_million_million_electrons():
    """A layer at 1e12 per cubic metre has a plasma frequency of 8.98 MHz.

    The high-frequency band that skywaves carry is 2 to 30 MHz (Wikipedia, Ionosphere), and the
    peak of the F2 layer holds several million electrons per cubic centimetre (same page),
    so between 1e12 and 1e13 per cubic metre. The edge then falls between 9 and 28 MHz, inside
    the band. Both are typical values, and not a measurement of one layer. A cutoff that missed the
    factor 2 pi would fall at 56 MHz, outside it.
    """
    low, high = quantity("1e12 m^-3"), quantity("1e13 m^-3")
    edge = plasma_frequency(low) / (2 * pi)
    top = plasma_frequency(high) / (2 * pi)
    return (
        quantity("8.9 MHz") < edge < quantity("9 MHz")
        and quantity("2 MHz") < edge < top < quantity("30 MHz")
        and radio_reflection(True, quantity("5 MHz"), low)
        and radio_reflection(False, quantity("15 MHz"), low)
        and not radio_reflection(True, quantity("15 MHz"), low)
    )


@theorem
def the_sun_holds_one_atom_in_ten_thousand_ionized_at_its_surface():
    """At 5777 K and about 1e23 particles per cubic metre (Wikipedia, Sun) Saha gives 1.2e-4.

    The density is given to an order of magnitude, and the share goes as its root, so the claim
    is to a factor of 2. Most free electrons of the real surface come from metals instead.
    """
    temperature, density = quantity("5777 K"), quantity("1e23 m^-3")
    share = saha_share(density, temperature)
    return (
        exact("6e-5") < share < exact("2.4e-4")
        and saha_equation(share, density, temperature)
        and not saha_equation(share * 10, density, temperature)
        and not saha_equation.applies(exact("1/10"), quantity("1e28 m^-3"), quantity("1e4 K"))
    )


@theorem
def saha_adds_the_boltzmann_factor_of_statistical_mechanics():
    """Ionization costs 13.6 eV, and the chance of that much energy is the Boltzmann factor."""
    temperature = quantity("6000 K")
    factor = thermal_density(temperature) * _statistical.boltzmann_ratio(
        ionization_energy, temperature
    )
    return abs(ionization_energy - quantity("13.598 eV")) < quantity("0.001 eV") and agrees(
        factor, thermal_density(temperature) * exp(-ionization_energy / (_k * temperature))
    )


@theorem
def hydrogen_in_the_early_universe_is_half_ionized_at_3730_kelvin():
    """Saha puts half the hydrogen ionized at 3734 K, which is a redshift of 1369.

    That uses Planck's baryon density, 0.02237 plus or minus 0.00015 times 3 for the bound,
    and helium share. The mid-point moves by under 0.3% over that range.
    """
    middle_, spread = _BARYONS.value, _BARYONS.error
    low = half_ionized_temperature(lambda t: early_hydrogen_density(t, middle_ - spread))
    mid = half_ionized_temperature(early_hydrogen_density)
    high = half_ionized_temperature(lambda t: early_hydrogen_density(t, middle_ + spread))
    return (
        quantity("3700 K") < mid < quantity("3770 K")
        and low < mid < high
        and (high - low) / mid < exact("0.003")
    )


@theorem
def saha_is_a_quarter_too_hot_for_when_the_universe_became_clear():
    """Light last scattered at a redshift of 1089.92 +- 0.25 (Planck), or 2973 K, and not 3734 K.

    Saha is off by 26%, and does not hold it back by widening a tolerance. It takes the gas to be
    in equilibrium. The gas was not: it cooled faster than it could recombine, so it stayed
    ionized longer (Peebles, 1968, not tested here). The last scattering also comes when some tenth
    of the hydrogen is free and not half. The same law holds at the cooler 5777 K of the Sun.
    """
    redshift = measured("1089.92(25)", _PLANCK)
    cooler = _expansion.background_temperature * (1 + redshift)
    saha = half_ionized_temperature(early_hydrogen_density)
    gap = saha / cooler - 1
    return (
        quantity("2960 K") < cooler < quantity("2990 K")
        and exact("0.2") < gap < exact("0.3")
        and not agrees(saha, cooler, within=quantity("100 K"))
    )


@theorem
def a_box_has_as_many_states_as_wavelengths_cubed_in_it():
    """Counting the states of an electron in a box agrees with the formula once the box is large.

    A box 10 wavelengths wide is outside the range, where the walls remove a sixth of the states.
    """
    small = (quantity("10 nm"), quantity("5777 K"))
    return not states_of_a_box.applies(*small) and states_of_a_box.gap(*small) < -exact("0.1")


@theorem
def a_field_of_3_6_tesla_pushes_like_51_atmospheres():
    """It is also the energy per volume that fields hold, from `electromagnetism`."""
    push = magnetic_pressure(_JET_FIELD)
    return (
        quantity("5.15 MPa") < push < quantity("5.17 MPa")
        and 50 * quantity("1 atm") < push < 52 * quantity("1 atm")
        and agrees(push, _electromagnetism.energy_density(quantity("0 V/m"), _JET_FIELD))
    )


@theorem
def the_middle_of_jet_holds_a_few_percent_of_the_pressure_of_its_field():
    """From the density and temperature of electrons and fuel ions, beta is about 4.6%.

    The ions of impurities are left out, which would add a little. The pressure then needs a
    column's field to be 1.2% stronger outside than the field inside it (pressure balance).
    """
    pressure = _JET_ELECTRONS * _JET_ELECTRON_TEMPERATURE + _JET_FUEL * _JET_ION_TEMPERATURE
    beta = plasma_beta(pressure, _JET_FIELD)
    outside = _JET_FIELD * sqrt(1 + beta)
    return (
        exact("0.02") < beta < exact("0.08")
        and pressure_balance(pressure, _JET_FIELD, outside)
        and not pressure_balance(pressure, _JET_FIELD, _JET_FIELD)
    )


@theorem
def a_kink_in_galinstan_at_13_tesla_runs_at_145_metres_a_second():
    """Alboussiere and others filled a cylinder with galinstan (6370 kg/m^3, 3.35e6 S/m).

    Their paper gives 144.5 m/s from the formula, and a Lundquist number of 61.2 which gives
    145.3 m/s. Their signals arrived at the time of flight along the 10 cm, by their account in
    section 4, but they list no number to compare. So the speed is not a measurement, and the
    two figures disagree by 0.5%, on the paper's own side.
    """
    field, density = quantity("13 T"), quantity("6370 kg m^-3")
    speed = alfven_speed(field, density)
    reynolds = magnetic_reynolds(quantity("3.35e6 ohm^-1 m^-1"), speed, quantity("10 cm"))
    return (
        abs(speed - quantity("145 m/s")) < quantity("1 m/s")
        and abs(speed / quantity("144.5 m/s") - 1) < exact("0.01")
        and abs(reynolds - exact("61.2")) < exact("0.2")
        and agrees(speed**2, 2 * magnetic_pressure(field) / density)
    )


@theorem
def a_field_is_dragged_by_matter_only_if_it_does_not_seep_away():
    """The galinstan, at 61, is below the limit: the waves died away there. A corona is far above.

    Squeezing matter to twice the density doubles the field, but not at Lundquist number 61.
    """
    before, after = (quantity("1 T"), quantity("1 g/cm^3")), (quantity("2 T"), quantity("2 g/cm^3"))
    wrong = (quantity("1 T"), quantity("2 g/cm^3"))
    return (
        frozen_in_field(before, after, exact("1e8"))
        and not frozen_in_field(before, wrong, exact("1e8"))
        and not frozen_in_field.applies(before, after, exact("61"))
    )


@theorem
def lawson_needs_3_times_10_to_the_21_at_the_tabulated_temperatures():
    """The NRL values of 1.1e-16 and 4.2e-16 cm^3/s at 10 and 20 keV give 3.08e21 and 3.23e21.

    Each is within 10% of the 3e21 keV s/m^3 that Wikipedia gives at 14 keV. The energy of the
    helium nucleus, 3.54 MeV, comes from the masses of deuterium, tritium, helium and the neutron.
    Forgetting that half the ions are tritium would make it 4 times more.
    """
    unit = quantity("1 keV s m^-3")
    needs = [
        ignition_product(quantity(t), quantity(r)) * quantity(t)
        for t, r in (("10 keV", "1.1e-16 cm^3/s"), ("20 keV", "4.2e-16 cm^3/s"))
    ]
    return all(abs(x / (exact("3e21") * unit) - 1) < exact("0.1") for x in needs) and (
        quantity("3.53 MeV") < alpha_energy() < quantity("3.55 MeV")
    )


@theorem
def jet_made_a_third_of_what_ignition_needs():
    """The record JET discharge had 8.7e20 keV s/m^3 (the paper), and JT-60 1.53e21 (Wikipedia).

    At 28 keV the table gives a reactivity somewhere from 4.2e-22 (20 keV) to 8.7e-22 (50 keV)
    m^3/s, and the need is at least 3e21 even with the larger. Both machines are below it.
    Tokamaks were not designed to ignite, and these are fusion gains well below 1.
    """
    unit = quantity("1 m^3/s")
    reactivity = Quantity.bounded(exact("6.45e-22") * unit.value, unit.dimension, exact("2.25e-22"))
    density, temperature = _JET_FUEL, _JET_ION_TEMPERATURE
    needed = ignition_product(temperature, reactivity) * temperature
    held = _JET_TRIPLE_PRODUCT
    return (
        needed > exact("3e21") * quantity("1 keV s m^-3") * exact("0.99")
        and held < needed / 2
        and not lawson_criterion(True, density, temperature, quantity("0.94 s"), reactivity)
        and lawson_criterion(False, density, temperature, quantity("0.94 s"), reactivity)
        and lawson_criterion(
            True,
            quantity("1e20 m^-3"),
            quantity("10 keV"),
            quantity("5 s"),
            quantity("1.1e-22 m^3/s"),
        )
        and not lawson_criterion.applies(
            True, density, quantity("500 eV"), quantity("1 s"), reactivity
        )
        and quantity("1.53e21 keV s m^-3") < needed
    )
