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
    """A gas, by the mass of one molecule and its width, which sets how far it flies unhindered."""
    return thing(name, mass=_matter.molar_mass(species) / _constants.avogadro, size=diameter)


hydrogen_gas = make_gas("hydrogen", hydrogen, measured("289(1) pm", _KINETIC))
helium_gas = make_gas("helium", He, measured("260(1) pm", _KINETIC))
nitrogen_gas = make_gas("nitrogen", nitrogen, measured("364(1) pm", _KINETIC))
oxygen_gas = make_gas("oxygen", oxygen, measured("346(1) pm", _KINETIC))
argon_gas = make_gas("argon", Ar, measured("340(1) pm", _KINETIC))


def _positive(*numbers):
    return all(x > 0 * x for x in numbers)


def mean_free_path(density, size):
    """How far a molecule of this width flies between collisions with its own kind."""
    if not _positive(density, size):
        raise ChemError("the density and the width of a molecule must be above zero")
    return 1 / (sqrt(exact(2)) * pi * size**2 * density)


def effusion_rate(density, area, mass, temperature):
    """Molecules that leave through a hole each unit of time: n v A / 4, v being the mean speed."""
    if not _positive(density, area, mass, temperature):
        raise ChemError("density, area, mass and temperature must all be above zero")
    return density * area * _statistical.mean_speed(mass, temperature) / 4


def _is_free(density, area, size):
    """The mean free path is over 10 times as wide as the hole: a Knudsen number over 10."""
    if not _positive(density, area, size):
        return False
    return mean_free_path(density, size) > 10 * 2 * sqrt(area / pi)


def _free(density, area, mass, size, temperature, *more):
    """The mean free path is over 10 times as wide as the hole: a Knudsen number over 10."""
    return _is_free(density, area, size)


def _free_pair(gas1, gas2, density, area, temperature, *more):
    """Each gas has a mean free path over 10 times the hole's width (Knudsen number over 10)."""
    return _is_free(density, area, gas1.size) and _is_free(density, area, gas2.size)


@law(when=_free)
def hertz_knudsen(density, area, mass, size, temperature, rate):
    """Molecules leave at n v A / 4, the rate at which they would hit that much wall.

    It holds when the hole is far narrower than the mean free path (Knudsen number over 10, where
    the flow is free-molecular, as the page on the Knudsen number says). Where molecules collide
    on the way out, the gas flows as a fluid and the rate is different.
    """
    return agrees(rate, effusion_rate(density, area, mass, temperature))


@law(when=_free_pair)
def graham(gas1, gas2, density, area, temperature, rate1, rate2):
    """Through one hole, at one temperature and pressure, rates go as 1 / sqrt(mass).

    It holds for effusion, when both gases fly free through the hole. It is not a law of diffusion
    through another gas, as the measured numbers below show.
    """
    return agrees(rate1**2 * gas1.mass, rate2**2 * gas2.mass)


def graham_gap(time1, density1, time2, density2):
    """How far timed runs are from Graham's rule, as a share. Times go as sqrt(density)."""
    return time1 / time2 / sqrt(density1 / density2) - 1


_BITS, _CELLS, _THROWN = 1024, 2**20, 50_000


def _toss(draw):
    """A velocity along one line, in sixteenths of sqrt(k T / m), from 1024 coin tosses.

    Many small random steps add up to the bell curve that Maxwell found for each direction.
    """
    return draw.getrandbits(_BITS).bit_count() - _BITS // 2


def _throw_at_the_wall(density, area, mass, size, temperature, time):
    """Throw molecules from a Maxwell gas at a wall with a hole, and count those that reach it.

    Each has a velocity towards the wall from coin tosses and a place in a slab 4 widths of
    speed deep, which holds every molecule that can arrive in the time. One that gets to the
    wall in time passes through. The molecules fly straight and never collide, so a gas that
    is too dense is refused.
    """
    if not _is_free(density, area, size):
        raise ChemError("molecules collide before the hole; the throw follows no collisions")
    draw, crossed = _Random(round((mass / quantity("1e-30 kg")).value)), 0
    for _ in range(_THROWN):
        along, place = _toss(draw), draw.getrandbits(20)  # place: 2^-20 of the slab depth
        crossed += along < 0 and place * 64 <= -along * _CELLS
    spread = sqrt(_k * temperature / mass)
    return exact(crossed) / _THROWN * density * area * 4 * spread * time


def _at(moles, area, molar_mass, size, temperature):
    """A case: a gas of this density, in front of a hole, with these molecules."""
    return (
        _dense(moles),
        quantity(area),
        quantity(molar_mass) / _constants.avogadro,
        quantity(size),
        quantity(temperature),
    )


@reduction(
    of=_throw_at_the_wall,
    when=_free,
    tried=[
        (*_at("0.01", "1 um^2", "2 g/mol", "289 pm", "300 K"), quantity("1 ms")),
        (*_at("0.01", "0.1 um^2", "32 g/mol", "346 pm", "300 K"), quantity("1 ms")),
        (*_at("0.01", "1 um^2", "28 g/mol", "364 pm", "77 K"), quantity("1 us")),
    ],
    within=exact("0.03"),
)
def molecules_escaping(density, area, mass, size, temperature, time):
    """How many molecules pass through the hole in this time: the rate of Hertz and Knudsen.

    The throw has 50,000 molecules, so it is off by 1.4% from chance alone.
    """
    return effusion_rate(density, area, mass, temperature) * time


def _throw_and_weigh(density, area, mass, size, temperature):
    """Throw molecules as above, with a velocity in three directions, and average the energy
    of motion of those that reach the hole."""
    if not _is_free(density, area, size):
        raise ChemError("molecules collide before the hole; the throw follows no collisions")
    draw, total, crossed = _Random(round((mass / quantity("1e-30 kg")).value) + 1), 0, 0
    for _ in range(_THROWN * 2):
        along, place = _toss(draw), draw.getrandbits(20)
        if along < 0 and place * 64 <= -along * _CELLS:
            total += along**2 + _toss(draw) ** 2 + _toss(draw) ** 2
            crossed += 1
    unit = sqrt(_k * temperature / mass) / 16
    return mass * unit**2 / 2 * exact(total) / crossed


@reduction(
    of=_throw_and_weigh,
    when=_free,
    tried=[
        _at("0.01", "1 um^2", "2 g/mol", "289 pm", "300 K"),
        _at("0.01", "1 um^2", "28 g/mol", "364 pm", "77 K"),
    ],
    within=exact("0.03"),
)
def energy_per_escaper(density, area, mass, size, temperature):
    """What each molecule that leaves carries away: 2 k T, whatever its mass.

    Faster molecules reach the hole more often, and so those that go are hotter than the gas.
    """
    return 2 * _k * temperature


_room, _hole, _thin, _ms = quantity("300 K"), quantity("1 um^2"), _dense("0.01"), quantity("1 ms")


def _case(gas, density=_thin):
    return density, _hole, gas.mass, gas.size, _room


@theorem
def hertz_knudsen_is_the_pressure_over_root_2_pi_m_k_t():
    """A gas of 1 Pa in a cubic metre, with its density from the ideal gas law."""
    pressure, volume = quantity("1 Pa"), quantity("1 m^3")
    moles = pressure * volume / (_constants.gas_constant * _room)
    density = moles * _constants.avogadro / volume
    mass, size = oxygen_gas.mass, oxygen_gas.size
    rate = effusion_rate(density, _hole, mass, _room)
    case = density, _hole, mass, size, _room
    return (
        _gases.ideal_gas(pressure, volume, moles, _room)
        and agrees(rate, pressure * _hole / sqrt(2 * pi * mass * _k * _room))
        and hertz_knudsen(*case, rate)
        and not hertz_knudsen(*case, 2 * rate)
    )


@theorem
def a_dense_gas_does_not_effuse():
    """Air at 1 atm has a mean free path of tens of nanometres, less than a 1 micrometre hole."""
    dense = quantity("1 atm") / (_k * _room)
    gas = nitrogen_gas
    rate = effusion_rate(dense, _hole, gas.mass, _room)
    return (
        quantity("30 nm") < mean_free_path(dense, gas.size) < quantity("100 nm")
        and not hertz_knudsen.applies(*_case(gas, dense), rate)
        and not hertz_knudsen.applies(*_case(gas, 0 * dense), rate)
        and hertz_knudsen.applies(*_case(gas), rate)
        and not molecules_escaping.applies(*_case(gas, dense), _ms)
    )


@theorem
def senseless_holes_are_refused():
    """No area, no temperature, or a negative density has no rate."""
    mass = oxygen_gas.mass
    for case in [
        (_thin, quantity("0 m^2"), mass, _room),
        (_thin, _hole, mass, quantity("0 K")),
        (-_thin, _hole, mass, _room),
    ]:
        try:
            effusion_rate(*case)
        except ChemError:
            continue
        return False
    return True


@theorem
def light_gases_escape_faster_by_the_root_of_the_mass():
    """Hydrogen leaves 3.98 times faster than oxygen: sqrt(31.998 / 2.016). A rate
    going as 1/m would give 16."""
    fast = effusion_rate(*_case(hydrogen_gas)[:2], hydrogen_gas.mass, _room)
    slow = effusion_rate(*_case(oxygen_gas)[:2], oxygen_gas.mass, _room)
    pair, free = (hydrogen_gas, oxygen_gas), (_thin, _hole, _room)
    return (
        graham(*pair, *free, fast, slow)
        and not graham(*pair, *free, fast, slow * 4)
        and abs(fast / slow / 4 - 1) < exact("0.01")
        and not graham.applies(*pair, _dense("1e4"), _hole, _room, fast, slow)
    )


@theorem
def thrown_molecules_follow_graham_without_being_told():
    """Dice for hydrogen and for oxygen, with different seeds, escape in the ratio of 4 to 1.

    The ratio is within 6% of 4 (chance alone moves it by about 2%), and a rate going as 1/m
    would make it 16.
    """
    ratio = molecules_escaping.raw(*_case(hydrogen_gas), _ms) / molecules_escaping.raw(
        *_case(oxygen_gas), _ms
    )
    return abs(ratio / 4 - 1) < exact("0.06")


# Graham's own times, for 227 cubic inches of each gas to leave a small hole in a brass plate at
# 68 F, and the density of each gas to that of air. From Thomas Graham, On the Motion of Gases,
# Phil. Trans. R. Soc. 136, 573-631 (1846), as tabled at web.lemoyne.edu/GIUNTA/classicalcs/
# grahameff.html. The last digit is taken to be uncertain by 1.
_GRAHAM = (
    "Graham, Phil. Trans. R. Soc. 136, 573 (1846), "
    "table at web.lemoyne.edu/GIUNTA/classicalcs/grahameff.html"
)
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
    """Equal volumes take time in proportion to sqrt(density). Four of his six runs are within 2.5%.

    Against the rule, oxygen is 0.1% off, carbon monoxide 0.2%, nitrogen 0.3% and carbon dioxide
    1.7%. Methane ("carburetted hydrogen") took 3.4% less time than the rule gives, and hydrogen
    6.2% more, so the rule is not exact for his runs. Time in proportion to density would be off
    by a factor of 4 for hydrogen.
    """
    near = ["oxygen", "nitrogen", "carbonic oxide", "carbonic acid"]
    off = {"carburetted hydrogen": _gap("carburetted hydrogen"), "hydrogen": _gap("hydrogen")}
    wrong = _runs["hydrogen"][0] / _air[0] / _runs["hydrogen"][1] - 1
    return (
        all(abs(_gap(name)) < exact("0.025") for name in near)
        and exact("0.02") < -off["carburetted hydrogen"] < exact("0.05")
        and exact("0.04") < off["hydrogen"] < exact("0.09")
        and wrong > exact("2")
    )


def _uf6(mass_number):
    return _isotopes.isotope(U, mass_number).mass + 6 * _isotopes.isotope(F, 19).mass


@theorem
def uranium_hexafluoride_separates_by_one_part_in_230():
    """235UF6 escapes 1.0043 times as fast as 238UF6, from masses of 349.03 and 352.04.

    1.0043 is the factor that Wikipedia gives for gaseous diffusion, found from this same rule, so
    this checks the masses of `isotopes` and the arithmetic, and not nature. A real cascade needs
    thousands of stages, as the page says, since one pass separates very little.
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
    thrown = energy_per_escaper.raw(_thin, _hole, oxygen_gas.mass, oxygen_gas.size, _room)
    return (
        abs(each / inside - exact("4/3")) < exact("1e-30")
        and each == light
        and thrown / inside > exact("1.25")
    )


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
    """What Graham's rule gives for how much faster `fast` goes than `slow`."""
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

    Neon against argon is 1.7 against 1.4. Both are above the rule, by 17% and 19%, though the
    bounds of these ratios are up to 10%. Argon against krypton is 1.28 against 1.45, 12% below
    it. Between
    molecules of equal size, the theory of collisions would give 2.2 for helium against argon,
    which is worse. Sizes differ, so no rule of mass alone is right for diffusion. For a gas in
    a pore narrower than its free path, diffusion is effusion, and Graham's rule holds there.
    """
    helium_argon = _measured_ratio("helium", "argon")
    neon_argon = _measured_ratio("neon", "argon")
    argon_krypton = _measured_ratio("argon", "krypton")
    return (
        helium_argon / _graham_ratio("helium", "argon") - 1 > exact("0.05")
        and neon_argon / _graham_ratio("neon", "argon") - 1 > exact("0.05")
        and argon_krypton / _graham_ratio("argon", "krypton") - 1 < -exact("0.03")
        and helium_argon / _reduced_mass_ratio("helium", "argon") - 1 > exact("0.4")
    )
