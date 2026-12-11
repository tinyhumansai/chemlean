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


def _is(value, unit):
    """Whether this is a quantity of the kind that `unit` is."""
    return isinstance(value, Quantity) and value.dimension == quantity(f"1 {unit}").dimension


def _above_zero(value):
    """Whether a quantity is above zero (false if its bound reaches zero)."""
    try:
        return bool(value > 0 * value)
    except ChemError:
        return False


def _need(name, value, unit):
    """Refuse anything but a quantity of this kind that is above zero."""
    if not _is(value, unit):
        raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind: {value!r}")
    if not _above_zero(value):
        raise ChemError(f"the {name} must be above zero: it is {value}")


def _need_gas(gas):
    """Refuse something that is not a gas made by `make_gas`."""
    mass, size = getattr(gas, "mass", None), getattr(gas, "size", None)
    _need("mass of a molecule", mass, "kg")
    _need("width of a molecule", size, "m")


def make_gas(name, species, diameter):
    """A gas, by the mass of one molecule and its width, which sets how far it flies unhindered."""
    if not isinstance(name, str):
        raise ChemError(f"the name of a gas must be text: {name!r}")
    _need("width of a molecule", diameter, "m")
    return thing(name, mass=_matter.molar_mass(species) / _constants.avogadro, size=diameter)


hydrogen_gas = make_gas("hydrogen", hydrogen, measured("289(1) pm", _KINETIC))
nitrogen_gas = make_gas("nitrogen", nitrogen, measured("364(1) pm", _KINETIC))
oxygen_gas = make_gas("oxygen", oxygen, measured("346(1) pm", _KINETIC))


def mean_free_path(density, size):
    """How far a molecule of this width flies between collisions with its own kind."""
    _need("density", density, "m^-3")
    _need("width of a molecule", size, "m")
    return 1 / (sqrt(exact(2)) * pi * size**2 * density)


def effusion_rate(density, area, mass, temperature):
    """Molecules that leave through a hole each unit of time: n v A / 4, v being the mean speed."""
    _need("density", density, "m^-3")
    _need("area of the hole", area, "m^2")
    _need("mass of a molecule", mass, "kg")
    _need("temperature", temperature, "K")
    return density * area * _statistical.mean_speed(mass, temperature) / 4


def _need_case(density, area, mass, size, temperature):
    """Refuse a gas, hole and temperature that are not all quantities above zero."""
    _need("density", density, "m^-3")
    _need("area of the hole", area, "m^2")
    _need("mass of a molecule", mass, "kg")
    _need("width of a molecule", size, "m")
    _need("temperature", temperature, "K")


def _is_free(density, area, size):
    """The mean free path is over 10 times as wide as the hole: a Knudsen number over 10."""
    if not (_is(density, "m^-3") and _is(area, "m^2") and _is(size, "m")):
        return False
    if not (_above_zero(density) and _above_zero(area) and _above_zero(size)):
        return False
    return mean_free_path(density, size) > 10 * 2 * sqrt(area / pi)


def _free(density, area, mass, size, temperature, *more):
    """The mean free path is over 10 times as wide as the hole: a Knudsen number over 10."""
    return _is_free(density, area, size)


def _free_pair(gas1, gas2, density, area, temperature, *more):
    """Each gas has a mean free path over 10 times the hole's width (Knudsen number over 10)."""
    sizes = getattr(gas1, "size", None), getattr(gas2, "size", None)
    return _is_free(density, area, sizes[0]) and _is_free(density, area, sizes[1])


@law(when=_free)
def hertz_knudsen(density, area, mass, size, temperature, rate):
    """Molecules leave at n v A / 4, the rate at which they would hit that much wall.

    Approximate: to 2%. It holds when the hole is far narrower than the mean free path (Knudsen
    number over 10, where the flow is free-molecular, as the page on the Knudsen number says).
    Ten is a convention. Willis (J. Fluid Mech. 21, 1965) finds that collisions on the way out
    add a share 0.083 Re to the flow through a thin round hole, with
    Re = 2 R rho sqrt(k T / m) / viscosity, which is 1% to 1.5% at Knudsen number 10. The 2% is
    that, and a hole with thickness adds more. Where molecules collide on the way out, the gas
    flows as a fluid and the rate is different.
    """
    _need("rate", rate, "s^-1")
    return abs(rate / effusion_rate(density, area, mass, temperature) - 1) < exact("0.02")


@law(when=_free_pair)
def graham(gas1, gas2, density, area, temperature, rate1, rate2):
    """Through one hole, at one temperature and pressure, rates go as 1 / sqrt(mass).

    Approximate: to 4%, twice the 2% of `hertz_knudsen`, which each rate may be off by. It holds
    for effusion, when both gases fly free through the hole. It is not a law of diffusion through
    another gas, as the measured numbers below show.
    """
    _need_gas(gas1)
    _need_gas(gas2)
    _need("rate", rate1, "s^-1")
    _need("rate", rate2, "s^-1")
    return abs(rate1 / rate2 * sqrt(gas1.mass / gas2.mass) - 1) < exact("0.04")


def graham_gap(time1, density1, time2, density2):
    """How far timed runs are from Graham's rule, as a share. Times go as sqrt(density)."""
    _need("first time", time1, "s")
    _need("second time", time2, "s")
    for name, density in (("first", density1), ("second", density2)):
        if not (
            _is(density, "kg/m^3")
            or (isinstance(density, Quantity) and density.dimension == pi.dimension)
        ):
            raise ChemError(f"the {name} density must be in kg/m^3 or relative to air: {density!r}")
        if not _above_zero(density):
            raise ChemError(f"the {name} density must be above zero: it is {density}")
    if density1.dimension != density2.dimension:
        raise ChemError("the two densities must be both in kg/m^3 or both relative to air")
    return time1 / time2 / sqrt(density1 / density2) - 1


_BITS, _CELLS, _THROWN = 1024, 2**20, 200_000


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
    _need_case(density, area, mass, size, temperature)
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

    The throw has 200,000 molecules, so chance alone moves it by 0.7%. Over 25 other seeds the worst
    was 1.7% off this formula (2.3% with half the molecules, 1.1% with double), with no bias.
    """
    _need_case(density, area, mass, size, temperature)
    _need("time", time, "s")
    return effusion_rate(density, area, mass, temperature) * time


def _throw_and_weigh(density, area, mass, size, temperature):
    """Throw molecules as above, with a velocity in three directions, and average the energy
    of motion of those that reach the hole."""
    _need_case(density, area, mass, size, temperature)
    if not _is_free(density, area, size):
        raise ChemError("molecules collide before the hole; the throw follows no collisions")
    draw, total, crossed = _Random(round((mass / quantity("1e-30 kg")).value) + 1), 0, 0
    for _ in range(_THROWN * 2):  # about a tenth of them cross, so 40,000 are weighed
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
    _need_case(density, area, mass, size, temperature)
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
    """Air at 1 atm flies 70 nm between collisions, far less than a 1 micrometre hole is wide.

    Wikipedia (Mean free path, table of pressures) gives 64 to 68 nm for ambient air. From the
    kinetic diameter of nitrogen it is 69.5 nm, within 10% of that.
    """
    dense = quantity("1 atm") / (_k * _room)
    gas = nitrogen_gas
    rate = effusion_rate(dense, _hole, gas.mass, _room)
    return (
        quantity("62 nm") < mean_free_path(dense, gas.size) < quantity("75 nm")
        and not hertz_knudsen.applies(*_case(gas, dense), rate)
        and not hertz_knudsen.applies(*_case(gas, 0 * dense), rate)
        and hertz_knudsen.applies(*_case(gas), rate)
        and not molecules_escaping.applies(*_case(gas, dense), _ms)
        and not energy_per_escaper.applies(*_case(gas, dense))
    )


@theorem
def the_range_ends_at_a_knudsen_number_of_10():
    """A gas whose mean free path is 11 hole widths is in the range, and 9 hole widths is not."""
    gas, width = oxygen_gas, 2 * sqrt(_hole / pi)

    def density(widths):
        return 1 / (sqrt(exact(2)) * pi * gas.size**2 * widths * width)

    rate = effusion_rate(density(11), _hole, gas.mass, _room)
    return (
        hertz_knudsen.applies(*_case(gas, density(11)), rate)
        and not hertz_knudsen.applies(*_case(gas, density(9)), rate)
        and agrees(mean_free_path(density(11), gas.size) / width, exact(11))
    )


@theorem
def senseless_holes_are_refused():
    """No area, no temperature, or a negative density has no rate."""
    mass, none = oxygen_gas.mass, quantity("0 m^2")

    def refused(density, area, temperature):
        try:
            effusion_rate(density, area, mass, temperature)
        except ChemError:
            return True
        return False

    return (
        refused(_thin, none, _room)
        and refused(_thin, _hole, quantity("0 K"))
        and refused(-_thin, _hole, _room)
    )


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

    The ratio is within 3% of 4 (chance alone moves it by about 1%), and a rate going as 1/m
    would make it 16.
    """
    ratio = molecules_escaping.raw(*_case(hydrogen_gas), _ms) / molecules_escaping.raw(
        *_case(oxygen_gas), _ms
    )
    return abs(ratio / 4 - 1) < exact("0.03")


# Graham's own times for 65 cubic inches of each gas to pass through the hole of plate E, a platinum
# foil 1/765 inch thick with a round hole 1/360 inch across (measured by a micrometer), into a
# sustained vacuum, with the gas under the whole atmosphere (barometer 30.4 inches, 68 F), and the
# density of each gas to that of air (Regnault's, which Graham used). From Thomas Graham, On the
# Motion of Gases, Phil. Trans. R. Soc. 136, 573-631 (1846), Table V, Section I, and the text
# before it (jimclifford.ca/philosophical-transactions-ocr-1665-1869/articles/jstor-108332/); the
# times and densities as tabled at web.lemoyne.edu/GIUNTA/classicalcs/grahameff.html, which wrongly
# says a brass plate and 227 cubic inches (those belong to Graham's earlier runs). The source gives
# no uncertainty, so the last digit is taken to be uncertain by 1.
_GRAHAM = (
    "Graham, Phil. Trans. R. Soc. 136, 573 (1846), Table V, Section I, plate E; "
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
# 1/360 inch = 70.56 micrometres; the paper gives no error, so one unit of the last digit.
_graham_hole = measured("70.6(1) um", _GRAHAM)


def _gap(name):
    (time, density), (air_time, air_density) = _runs[name], _air
    return graham_gap(time, density, air_time, air_density)


@theorem
def graham_s_runs_of_1846_were_a_jet_and_not_in_the_range_of_effusion():
    """His hole was 70.6 micrometres across, under 1 atm: 1000 times too wide for effusion.

    Air at that pressure flies about 70 nm between collisions, so the Knudsen number is about
    0.001, and neither `hertz_knudsen` nor `graham` applies. The gas went through as a jet, whose
    rate also depends on the ratio of heat capacities, and a fast jet through a wide hole goes as
    1/sqrt(density) for gases of one kind as well. So his times do not test the range of effusion
    or n v A / 4, and they are given here only as a record. Against sqrt(density): oxygen is
    0.1% off, carbon monoxide 0.2%, nitrogen 0.3%, carbon dioxide 1.7%, methane ("carburetted
    hydrogen") 3.4% quicker, hydrogen 6.2% slower. Four of six are within 2.5%, two are not.
    """
    dense = quantity("1 atm") / (_k * quantity("293 K"))
    area = pi * (_graham_hole / 2) ** 2
    gas, light = nitrogen_gas, hydrogen_gas
    case = dense, area, gas.mass, gas.size, quantity("293 K")
    rate = effusion_rate(dense, area, gas.mass, quantity("293 K"))
    near = ["oxygen", "nitrogen", "carbonic oxide", "carbonic acid"]
    off = {"carburetted hydrogen": _gap("carburetted hydrogen"), "hydrogen": _gap("hydrogen")}
    return (
        mean_free_path(dense, gas.size) < _graham_hole / 500
        and not hertz_knudsen.applies(*case, rate)
        and not graham.applies(gas, light, dense, area, quantity("293 K"), rate, rate)
        and all(abs(_gap(name)) < exact("0.025") for name in near)
        and exact("0.02") < -off["carburetted hydrogen"] < exact("0.05")
        and exact("0.04") < off["hydrogen"] < exact("0.09")
    )


def _uf6(mass_number):
    return _isotopes.isotope(U, mass_number).mass + 6 * _isotopes.isotope(F, 19).mass


@theorem
def the_ideal_factor_of_uranium_hexafluoride_is_the_rule_worked_out_and_not_a_measurement():
    """The rule gives 1.004298 for 235UF6 against 238UF6, from masses of 349.03 and 352.04 g/mol.

    This is arithmetic, and not a test of nature: Wikipedia's factor of 1.0043 is the same rule
    worked out on the same masses (352.041206 / 349.034348, under a square root), no measurement
    of a membrane. It checks the masses of `isotopes` and `effusion_rate` against that page's
    number. A real stage separates less than this ideal, and a cascade needs thousands of stages.
    """
    light, heavy = _uf6(235), _uf6(238)
    ratio = effusion_rate(_thin, _hole, light, _room) / effusion_rate(_thin, _hole, heavy, _room)
    return (
        abs(ratio - exact("1.004298")) < exact("0.000001")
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


# Diffusion of a gas through nitrogen at 273.15 K and 1 atm, from the recommended fits of Marrero
# and Mason, J. Phys. Chem. Ref. Data 1, 3 (1972), https://srd.nist.gov/jpcrdreprint/1.3253094.pdf.
# Table 13 gives P D = A T^s for Ne, Ar and Kr in N2 (Group III), and Table 12 gives
# P D = A T^s / ln(phi0 / k T)^2 for He in N2 (Group II). Fig. 4 gives limits of error for each
# group: 1% at 300 K for Group I, and more
# for II and III, whose numbers I could not read from the figure. I allow 4% at 273 K (the bound of
# `measured` is 3 times the 1.3% given). This is a choice, and the claims below need only that the
# ratios differ from Graham's by far more than the bounds that follow from it.
_MARRERO = "Marrero and Mason, J. Phys. Chem. Ref. Data 1, 3 (1972), Tables 12 and 13, Fig. 4"
_ice = quantity("273.15 K")


def _power_fit(a, s):
    kelvins = _ice / quantity("1 K")
    return measured("1.000(13)", _MARRERO) * quantity(a) * exp(exact(s) * log(kelvins))


_in_nitrogen = {
    "helium": _power_fit("15.8e-3 cm^2/s", "1.524") / log(quantity("2.65e7 K") / _ice) ** 2,
    "neon": _power_fit("1.59e-5 cm^2/s", "1.743"),
    "argon": _power_fit("0.904e-5 cm^2/s", "1.752"),
    "krypton": _power_fit("0.653e-5 cm^2/s", "1.766"),
}
_atoms = {"helium": He, "neon": Ne, "argon": Ar, "krypton": Kr}


def _beyond_graham(fast, slow):
    """How far the measured ratio of diffusion rates is above what Graham's rule gives."""
    graham_ratio = sqrt(_matter.molar_mass(_atoms[slow]) / _matter.molar_mass(_atoms[fast]))
    return _in_nitrogen[fast] / _in_nitrogen[slow] / graham_ratio - 1


@theorem
def diffusion_through_nitrogen_is_not_graham_s_effusion():
    """In nitrogen, helium diffuses 3.7 times as fast as argon, and Graham's rule says 3.2.

    Neon against argon is 1.7 against 1.4. Both are above the rule, by 17% and 19%, though the
    bounds of these ratios are up to 10%. Argon against krypton is 1.28 against 1.45, 12% below
    it. The sizes of the molecules differ, so no rule of mass alone is right for diffusion.
    """
    return (
        _beyond_graham("helium", "argon") > exact("0.05")
        and _beyond_graham("neon", "argon") > exact("0.05")
        and _beyond_graham("argon", "krypton") < -exact("0.03")
    )
