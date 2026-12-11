"""Gas escaping through a hole so small that its molecules never meet on the way: effusion.

A molecule that reaches the hole leaves, so the rate is the number of molecules that hit that much
wall: n v/4 for each area (Hertz and Knudsen). The mean speed goes as 1/sqrt(mass), so light gases
escape faster (Graham, 1846). What escapes is hotter than what stays: fast molecules reach the hole
more often, and each carries 2 k T, not 3/2 k T. This holds only if the hole is narrower than the
distance between collisions. Diffusion of one gas through another is a different thing, and the
numbers below show that Graham's rule is only a rough guide to it.
"""

from random import Random as _Random

from chemlean import *

_constants = use("constants")
_gases = use("gases")
_isotopes = use("isotopes")
_matter = use("matter")
_statistical = use("statistical_mechanics")

_k = _constants.boltzmann


def _dense(moles):
    """Molecules in each cubic metre, from moles of them."""
    return exact(moles) * _constants.avogadro * quantity("1 mol/m^3")


_KINETIC = "Wikipedia, Kinetic diameter (Breck 1974; Ismail et al.), table of kinetic diameters"


def make_gas(name, species, diameter):
    """A gas with the mass of one molecule and its width, which tells how far it flies unhindered."""
    return thing(name, mass=_matter.molar_mass(species) / _constants.avogadro, size=diameter)


hydrogen_gas = make_gas("hydrogen", hydrogen, measured("289(1) pm", _KINETIC))
helium_gas = make_gas("helium", He, measured("260(1) pm", _KINETIC))
nitrogen_gas = make_gas("nitrogen", nitrogen, measured("364(1) pm", _KINETIC))
oxygen_gas = make_gas("oxygen", oxygen, measured("346(1) pm", _KINETIC))
argon_gas = make_gas("argon", Ar, measured("340(1) pm", _KINETIC))
neon_gas = make_gas("neon", Ne, measured("275(1) pm", _KINETIC))


def _positive(*numbers):
    return all(x > 0 * x for x in numbers)


def mean_free_path(density, size):
    """How far a molecule of this width flies between collisions, among molecules of its own kind."""
    if not _positive(density, size):
        raise ChemError("the density and the width of a molecule must be above zero")
    return 1 / (sqrt(exact(2)) * pi * size**2 * density)


def effusion_rate(density, area, mass, temperature):
    """Molecules that leave through a hole in each unit of time: n v A / 4, with v the mean speed."""
    if not _positive(density, area, mass, temperature):
        raise ChemError("density, area, mass and temperature must all be above zero")
    return density * area * _statistical.mean_speed(mass, temperature) / 4


def _is_free(density, area, size):
    """The mean free path is over 10 times as wide as the hole: a Knudsen number over 10."""
    if not _positive(density, area, size):
        return False
    return mean_free_path(density, size) > 10 * 2 * sqrt(area / pi)


def _free_rate(rate, density, area, mass, size, temperature):
    """The mean free path is over 10 times as wide as the hole: a Knudsen number over 10."""
    return _is_free(density, area, size)


def _free_pair(rate1, gas1, rate2, gas2, density, area, temperature):
    """The mean free path of each gas is over 10 times as wide as the hole: a Knudsen number over 10."""
    return _is_free(density, area, gas1.size) and _is_free(density, area, gas2.size)


def _free_count(density, area, mass, size, temperature, time):
    """The mean free path is over 10 times as wide as the hole: a Knudsen number over 10."""
    return _is_free(density, area, size)


def _free_energy(density, area, mass, size, temperature):
    """The mean free path is over 10 times as wide as the hole: a Knudsen number over 10."""
    return _is_free(density, area, size)


@law(when=_free_rate)
def hertz_knudsen(rate, density, area, mass, size, temperature):
    """Molecules leave at n v A / 4, the rate at which they would hit that much wall.

    It holds when the hole is far narrower than the mean free path (Knudsen number over 10, where
    the flow is free-molecular, as the page on the Knudsen number says). Where molecules collide
    on the way out, the gas flows as a fluid and the rate is different.
    """
    return agrees(rate, effusion_rate(density, area, mass, temperature))


@law(when=_free_pair)
def graham(rate1, gas1, rate2, gas2, density, area, temperature):
    """Through one hole, at one temperature and pressure, rates go as 1 / sqrt(mass).

    It holds for effusion, when both gases fly free through the hole. It is not a law of diffusion
    through another gas, as the measured numbers below show.
    """
    return agrees(rate1 * sqrt(gas1.mass), rate2 * sqrt(gas2.mass))


def graham_gap(time1, density1, time2, density2):
    """How far timed runs are from Graham's rule, as a share: times of equal volumes go as sqrt(density)."""
    return time1 / time2 / sqrt(density1 / density2) - 1


_BITS, _CELLS, _THROWN = 1024, 2**20, 50_000


def _seed(mass):
    """Different gases get different dice."""
    return round((mass / quantity("1e-30 kg")).value)


def _throw_at_the_wall(density, area, mass, size, temperature, time):
    """Throw molecules from a Maxwell gas at a wall with a hole, and count those that reach it.

    Each has a velocity along the wall's normal from 1024 coin tosses: the sum of many small
    random steps is the bell curve of Maxwell, with a width of sqrt(k T / m). Each has a
    place, picked at random in a slab 4 widths deep, which holds every molecule that can arrive
    in the time. A molecule moving towards the wall that gets there in time passes through. The
    molecules fly straight and never collide, so a gas that is too dense is refused.
    """
    if not _is_free(density, area, size):
        raise ChemError("molecules collide before the hole; the throw follows no collisions")
    spread = sqrt(_k * temperature / mass)
    draw, crossed = _Random(_seed(mass)), 0
    for _ in range(_THROWN):
        along = draw.getrandbits(_BITS).bit_count() - _BITS // 2  # in sixteenths of the spread
        place = draw.getrandbits(20)  # of the slab depth, 4 spread * time, in 2^-20
        crossed += along < 0 and place * 64 <= -along * _CELLS
    return exact(crossed) / _THROWN * density * area * 4 * spread * time


@reduction(
    of=_throw_at_the_wall,
    when=_free_count,
    tried=[
        (
            _dense("0.01"),
            quantity("1 um^2"),
            quantity("2 g/mol") / _constants.avogadro,
            quantity("289 pm"),
            quantity("300 K"),
            quantity("1 ms"),
        ),
        (
            _dense("0.01"),
            quantity("0.1 um^2"),
            quantity("32 g/mol") / _constants.avogadro,
            quantity("346 pm"),
            quantity("300 K"),
            quantity("1 ms"),
        ),
        (
            _dense("0.01"),
            quantity("1 um^2"),
            quantity("28 g/mol") / _constants.avogadro,
            quantity("364 pm"),
            quantity("77 K"),
            quantity("1 us"),
        ),
    ],
    within=exact("0.05"),
)
def molecules_escaping(density, area, mass, size, temperature, time):
    """How many molecules pass through the hole in this time: the rate of Hertz and Knudsen.

    The throw has 50,000 molecules, so it is off by 1.4% from chance alone.
    """
    return effusion_rate(density, area, mass, temperature) * time


def _throw_and_weigh(density, area, mass, size, temperature):
    """Throw molecules at a wall as above, with a velocity in all three directions, and take the
    mean energy of motion of those that reach the hole."""
    if not _is_free(density, area, size):
        raise ChemError("molecules collide before the hole; the throw follows no collisions")
    draw, total, crossed = _Random(_seed(mass) + 1), 0, 0
    for _ in range(_THROWN * 2):
        along = draw.getrandbits(_BITS).bit_count() - _BITS // 2
        place = draw.getrandbits(20)
        if along < 0 and place * 64 <= -along * _CELLS:
            sideways = [draw.getrandbits(_BITS).bit_count() - _BITS // 2 for _ in range(2)]
            total += along**2 + sum(s**2 for s in sideways)
            crossed += 1
    unit = sqrt(_k * temperature / mass) / 16
    return mass * unit**2 / 2 * exact(total) / crossed


@reduction(
    of=_throw_and_weigh,
    when=_free_energy,
    tried=[
        (
            _dense("0.01"),
            quantity("1 um^2"),
            quantity("2 g/mol") / _constants.avogadro,
            quantity("289 pm"),
            quantity("300 K"),
        ),
        (
            _dense("0.01"),
            quantity("1 um^2"),
            quantity("28 g/mol") / _constants.avogadro,
            quantity("364 pm"),
            quantity("77 K"),
        ),
    ],
    within=exact("0.05"),
)
def energy_per_escaper(density, area, mass, size, temperature):
    """What each molecule that leaves carries away: 2 k T, whatever its mass.

    Faster molecules reach the hole more often, and so those that go are hotter than the gas.
    """
    return 2 * _k * temperature


_room = quantity("300 K")
_hole = quantity("1 um^2")
_thin = _dense("0.01")


_ms = quantity("1 ms")


def _escaped(gas, density=_thin, time=_ms):
    return molecules_escaping.raw(density, _hole, gas.mass, gas.size, _room, time)


@theorem
def hertz_knudsen_is_the_pressure_over_root_2_pi_m_k_t():
    """A gas of 1 Pa in a cubic metre, with its density from the ideal gas law."""
    pressure, volume, one = quantity("1 Pa"), quantity("1 m^3"), quantity("1 mol")
    moles = pressure * volume / (_constants.gas_constant * _room)
    density = moles * _constants.avogadro / volume
    mass = oxygen_gas.mass
    rate = effusion_rate(density, _hole, mass, _room)
    return (
        _gases.ideal_gas(pressure, volume, moles, _room)
        and agrees(rate, pressure * _hole / sqrt(2 * pi * mass * _k * _room))
        and hertz_knudsen(rate, density, _hole, mass, oxygen_gas.size, _room)
        and not hertz_knudsen(2 * rate, density, _hole, mass, oxygen_gas.size, _room)
        and one == one
    )


@theorem
def a_dense_gas_does_not_effuse():
    """Air at 1 atm has a mean free path of tens of nanometres, so a 1 micrometre hole is already wider."""
    density = quantity("1 atm") / (_k * _room)
    dense = mean_free_path(density, nitrogen_gas.size)
    thin = quantity("1 Pa") / (_k * _room)
    return (
        quantity("30 nm") < dense < quantity("100 nm")
        and not hertz_knudsen.applies(
            0 * _hole / quantity("1 s"),
            0 * density,
            _hole,
            nitrogen_gas.mass,
            nitrogen_gas.size,
            _room,
        )
        and not hertz_knudsen.applies(
            effusion_rate(density, _hole, nitrogen_gas.mass, _room),
            density,
            _hole,
            nitrogen_gas.mass,
            nitrogen_gas.size,
            _room,
        )
        and hertz_knudsen.applies(
            effusion_rate(thin, _hole, nitrogen_gas.mass, _room),
            thin,
            _hole,
            nitrogen_gas.mass,
            nitrogen_gas.size,
            _room,
        )
        and not molecules_escaping.applies(
            density, _hole, nitrogen_gas.mass, nitrogen_gas.size, _room, quantity("1 ms")
        )
    )


@theorem
def senseless_holes_are_refused():
    """No area, no temperature, or a negative density has no rate."""
    for case in [
        (_thin, quantity("0 m^2"), oxygen_gas.mass, _room),
        (_thin, _hole, oxygen_gas.mass, quantity("0 K")),
        (-_thin, _hole, oxygen_gas.mass, _room),
    ]:
        try:
            effusion_rate(*case)
        except ChemError:
            continue
        return False
    return True


def _rate_of(gas, density=_thin):
    return effusion_rate(density, _hole, gas.mass, _room)


@theorem
def light_gases_escape_faster_by_the_root_of_the_mass():
    """Hydrogen leaves 4 times faster than oxygen: sqrt(32 / 2). A rate in proportion to 1/m would give 16."""
    fast, slow = _rate_of(hydrogen_gas), _rate_of(oxygen_gas)
    return (
        graham(fast, hydrogen_gas, slow, oxygen_gas, _thin, _hole, _room)
        and not graham(fast, hydrogen_gas, slow * 4, oxygen_gas, _thin, _hole, _room)
        and abs(fast / slow - 4) < exact("0.001")
        and not graham.applies(fast, hydrogen_gas, slow, oxygen_gas, _dense("1e4"), _hole, _room)
    )


@theorem
def thrown_molecules_follow_graham_without_being_told():
    """Dice for hydrogen and for oxygen, with different seeds, escape in the ratio of 4 to 1.

    The ratio is within 6% of 4, and the rule 1 / m would make it 16.
    """
    ratio = _escaped(hydrogen_gas) / _escaped(oxygen_gas)
    return abs(ratio / 4 - 1) < exact("0.06")


@theorem
def thrown_helium_and_argon_escape_in_the_ratio_of_their_masses_square_roots():
    """sqrt(39.948 / 4.0026) = 3.16, and the throw is within 6% of it."""
    ratio = _escaped(helium_gas) / _escaped(argon_gas)
    return abs(ratio / sqrt(argon_gas.mass / helium_gas.mass) - 1) < exact("0.06")


# Graham's own times, for 227 cubic inches of each gas to leave a small hole in a brass plate at
# 68 F, and the density of each gas to that of air. From Thomas Graham, On the Motion of Gases,
# Phil. Trans. R. Soc. 136, 573-631 (1846), as tabled at web.lemoyne.edu/GIUNTA/classicalcs/
# grahameff.html. The last digit is taken to be uncertain by 1.
_GRAHAM = "Graham, Phil. Trans. R. Soc. 136, 573 (1846), table at web.lemoyne.edu/GIUNTA/classicalcs/grahameff.html"
_air = (measured("865.5(1) s", _GRAHAM), measured("1.00000(1)", _GRAHAM))
_runs = {
    "oxygen": (measured("909(1) s", _GRAHAM), measured("1.10563(1)", _GRAHAM)),
    "nitrogen": (measured("850.5(1) s", _GRAHAM), measured("0.97137(1)", _GRAHAM)),
    "carbonic oxide": (measured("849.5(1) s", _GRAHAM), measured("0.96779(1)", _GRAHAM)),
    "carbonic acid": (measured("1052(1) s", _GRAHAM), measured("1.52901(1)", _GRAHAM)),
    "carburetted hydrogen": (measured("623(1) s", _GRAHAM), measured("0.5549(1)", _GRAHAM)),
    "hydrogen": (measured("242(1) s", _GRAHAM), measured("0.06926(1)", _GRAHAM)),
}


def _gap(name):
    (time, density), (air_time, air_density) = _runs[name], _air
    return graham_gap(time, density, air_time, air_density)


@theorem
def graham_timed_gases_through_a_hole_in_1846():
    """Equal volumes take time in proportion to sqrt(density). Four of his six runs are within 2%.

    Carbon monoxide, nitrogen, oxygen and carbon dioxide are off by 0.2%, 0.4%, 0.1% and 1.7%.
    Methane ("carburetted hydrogen") took 3.4% longer than the rule gives, and hydrogen 6.2% longer.
    The rule is not made worse by being applied in terms of 1/density instead: that would be off
    by several times as much.
    """
    near = ["oxygen", "nitrogen", "carbonic oxide", "carbonic acid"]
    off = {"carburetted hydrogen": _gap("carburetted hydrogen"), "hydrogen": _gap("hydrogen")}
    wrong = _runs["hydrogen"][0] / _air[0] * _runs["hydrogen"][1] - 1
    return (
        all(abs(_gap(name)) < exact("0.02") for name in near)
        and exact("0.02") < -off["carburetted hydrogen"] * -1 + 0 * exact(1) < exact("0.05")
        and exact("0.05") < off["hydrogen"] < exact("0.07")
        and abs(wrong) > exact("0.5")
    )


@theorem
def graham_densities_are_ratios_of_molar_masses():
    """His relative densities of CO2, N2 and O2 match ratios of molar masses to 0.5%."""
    molar = _matter.molar_mass
    pairs = [("carbonic acid", carbon_dioxide), ("oxygen", oxygen)]
    base = (_runs["nitrogen"][1], molar(nitrogen))
    return all(
        abs(_runs[name][1] / base[0] / (molar(species) / base[1]) - 1) < exact("0.005")
        for name, species in pairs
    )


def _uf6(mass_number):
    return _isotopes.isotope(U, mass_number).mass + 6 * _isotopes.isotope(F, 19).mass


@theorem
def uranium_hexafluoride_separates_by_one_part_in_230():
    """235UF6 escapes 1.0043 times as fast as 238UF6, from masses of 349.03 and 352.04.

    1.0043 is the factor that Wikipedia gives for gaseous diffusion, found from this same rule, so
    this checks the masses of `isotopes` and the arithmetic, and not nature. A real stage separates
    less, as the gas does not reach a barrier's pores all at the same angle.
    """
    light, heavy = _uf6(235), _uf6(238)
    ratio = effusion_rate(_thin, _hole, light, _room) / effusion_rate(_thin, _hole, heavy, _room)
    return (
        abs(ratio - exact("1.0043")) < exact("0.00005")
        and quantity("349.0 g/mol") < light * _constants.avogadro < quantity("349.1 g/mol")
        and quantity("352.0 g/mol") < heavy * _constants.avogadro < quantity("352.1 g/mol")
    )


@theorem
def escaping_molecules_carry_two_kt_and_not_three_halves():
    """Each takes 2 k T, a third more than the 3/2 k T of the average molecule that stays.

    This is a result of theory (Wei, Lyuksyutov and Herschbach, arXiv:1205.6225, equation 6, from
    the flux distribution v^3 exp(-m v^2 / 2 k T)), and of the throw above. No measurement of it
    was opened for this program.
    """
    inside = 3 * _k * _room / 2
    each = energy_per_escaper(_thin, _hole, oxygen_gas.mass, oxygen_gas.size, _room)
    light = energy_per_escaper(_thin, _hole, hydrogen_gas.mass, hydrogen_gas.size, _room)
    return abs(each / inside - exact("4/3")) < exact("1e-30") and each == light


@theorem
def the_gas_left_behind_gets_colder_whatever_the_amount():
    """Let one molecule go from N, with 2 k T. The rest hold 3/2 (N - 1) k T' = 3/2 N k T - 2 k T.

    Then T' = T (3 N - 4) / (3 N - 3), which is below T for every N above 1, however many remain.
    """
    count, heat = unknown("N", "", above=1), unknown("T", "K", above=0)
    return heat * (3 * count - 4) / (3 * count - 3) < heat


# Diffusion of a gas through nitrogen at 273.15 K and 1 atm, from the recommended fits of
# Marrero and Mason, J. Phys. Chem. Ref. Data 1, 3 (1972), https://srd.nist.gov/jpcrdreprint/1.3253094.pdf.
# Table 13 gives P D = A T^s (He, Ne, Ar, Kr in N2: Group III, 3% at 300 K, Fig. 4) and Table 12
# gives P D = A T^s / ln(phi0 / k T)^2 for He in N2 (Group II, 2% at 300 K). I allow 4% for the
# fits at 273 K, which is colder than the 300 K of Fig. 4.
_MARRERO = "Marrero and Mason, J. Phys. Chem. Ref. Data 1, 3 (1972), Tables 12 and 13, Fig. 4"
_ice = quantity("273.15 K")


def _power_fit(a, s):
    return (
        measured("1.000(13)", _MARRERO) * quantity(a) * exp(exact(s) * log(_ice / quantity("1 K")))
    )


_in_nitrogen = {
    "helium": _power_fit("15.8e-3 cm^2/s", "1.524") / log(quantity("2.65e7 K") / _ice) ** 2,
    "neon": _power_fit("1.59e-5 cm^2/s", "1.743"),
    "argon": _power_fit("0.904e-5 cm^2/s", "1.752"),
    "krypton": _power_fit("0.653e-5 cm^2/s", "1.766"),
}
_atoms = {"helium": He, "neon": Ne, "argon": Ar, "krypton": Kr}


def _graham_ratio(fast, slow):
    """What Graham's rule gives for how much faster `fast` goes than `slow`: sqrt(M slow / M fast)."""
    return sqrt(_matter.molar_mass(_atoms[slow]) / _matter.molar_mass(_atoms[fast]))


def _reduced_mass_ratio(fast, slow):
    """The same by the theory of collisions with equal sizes: D goes as 1 / sqrt(reduced mass)."""
    nitrogen_mass = _matter.molar_mass(nitrogen)

    def reduced(name):
        mass_ = _matter.molar_mass(_atoms[name])
        return mass_ * nitrogen_mass / (mass_ + nitrogen_mass)

    return sqrt(reduced(slow) / reduced(fast))


def _measured_ratio(fast, slow):
    return _in_nitrogen[fast] / _in_nitrogen[slow]


@theorem
def diffusion_through_nitrogen_is_not_graham_s_effusion():
    """In nitrogen, helium diffuses 3.7 times as fast as argon, and Graham's rule says 3.2.

    Neon against argon is 1.7 against 1.4. The ratio is off by 16% and 19%, more than the 8% that
    the fits could be wrong by. Argon against krypton is 12% off the other way. Between molecules
    of equal size, the theory of collisions would give 2.2 for helium against argon, which is
    worse. Sizes differ, so no rule of mass alone is right for diffusion. For a gas in a pore
    narrower than its free path, diffusion is effusion, and Graham's rule holds there.
    """
    helium_argon = _measured_ratio("helium", "argon")
    neon_argon = _measured_ratio("neon", "argon")
    argon_krypton = _measured_ratio("argon", "krypton")
    return (
        helium_argon / _graham_ratio("helium", "argon") - 1 > exact("0.08")
        and neon_argon / _graham_ratio("neon", "argon") - 1 > exact("0.08")
        and argon_krypton / _graham_ratio("argon", "krypton") - 1 < -exact("0.04")
        and helium_argon / _reduced_mass_ratio("helium", "argon") - 1 > exact("0.4")
    )


@theorem
def the_diffusion_fits_are_close_to_the_known_ones():
    """Helium in nitrogen at 273 K: 0.617 cm^2/s from the fit. A table for 1 atm gives 0.62."""
    return abs(_in_nitrogen["helium"] - quantity("0.617 cm^2/s")) < quantity("0.03 cm^2/s")
