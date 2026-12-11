"""A temperature difference along two different metals makes a voltage (Seebeck, 1821).

The voltage is the sum, along the loop, of the coefficient of each metal times the temperature step.
A loop of one metal therefore gives nothing, whatever the temperatures. Heat carried with the
current gives the reverse effect (Peltier), and the two are tied by Kelvin's relations: the
Peltier coefficient is S T. For free electrons Mott's formula gives the size, S = -(pi^2/3) (k/e)
(k T / E) times a number that depends on how collisions change with energy, and it was checked
against a sum over the Fermi function. It gives the right sign and order for sodium and potassium,
and the wrong sign for copper, silver, and gold. The best share of heat that a generator turns into
current, with the Ioffe formula, is checked against a search over the load of a thermocouple.
"""

from chemlean import *

_constants = use("constants")
_identical = use("identical_particles")
_thermodynamics = use("thermodynamics")
_conduction = use("conduction")
_k, _e = _constants.boltzmann, _constants.elementary_charge

_NIST = (
    "G. W. Burns, M. G. Scroger, G. F. Strouse, M. C. Croarkin, W. F. Guthrie, NIST Monograph 175, "
    "Temperature-Electromotive Force Reference Functions and Tables for the Letter-Designated "
    "Thermocouple Types Based on the ITS-90 (1993), https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nistmonograph175.pdf"
)
_WIKI = (
    "Wikipedia, Seebeck coefficient, table of room-temperature values relative to platinum, "
    "https://en.wikipedia.org/wiki/Seebeck_coefficient"
)
_BURKOV = (
    "A. T. Burkov, A. I. Fedotov, S. V. Novikov, Methods and Apparatus for Measuring "
    "Thermopower and Electrical Conductivity of Thermoelectric Materials at High Temperatures, "
    "in Thermoelectrics for Power Generation (InTech, 2016), Table 1 "
    "(R. B. Roberts' absolute scale), "
    "https://www.intechopen.com/chapters/53165"
)
_KASAP = (
    "Seebeck coefficients table (S at 0 C and 27 C) from Kasap, Principles of Electronic Materials "
    "and Devices, in lecture slides MTLE-6120, http://abinitiomp.org/teaching/mtle6120/slides/metalMetal.pdf"
)
_AMAGAI = (
    "Y. Amagai, T. Shimazaki, K. Okawa, H. Fujiki, T. Kawae, AIP Advances 9, 065312 (2019), "
    "https://pubs.aip.org/aip/adv/article/9/6/065312/22205/Precise-measurement-of-absolute-Seebeck"
)
_LATTICE = "Wikipedia, infobox of the element: lattice constant at 20 C (Arblaster 2018)"

_PLAIN = pi.dimension  # the dimension of a number with no unit


def _is(x, unit):
    """Whether x is a quantity in `unit` (or of its kind); `None` asks for a plain number.

    It never raises.

    A bare 0 fits every unit (the proofs write 0 for "no coefficient"), and so does an unknown
    of the proofs of its unit.
    """
    if isinstance(x, bool):
        return False
    wanted = _PLAIN if unit is None else quantity(f"1 {unit}").dimension
    if isinstance(x, int | type(exact(1))):
        return unit is None or x == 0
    return isinstance(getattr(x, "dimension", None), tuple) and x.dimension == wanted


def _in(unit, **values):
    """Refuse a value that is not a quantity in `unit` (or of its kind), naming it."""
    for name, x in values.items():
        if not _is(x, unit):
            how = (
                "a plain number" if unit is None else f"a quantity in {unit} or a unit of its kind"
            )
            raise ChemError(f"the {name} must be {how}: it is {x!r}")


def _need(unit, **values):
    """Refuse a value of the wrong kind (see `_in`), or one that is not above zero."""
    _in(unit, **values)
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def pair_voltage(s_cold, s_mid, s_hot, cold, hot):
    """The voltage of two metals joined at two temperatures: the area under S(T) from cold to hot.

    S is the coefficient of the second metal minus that of the first. It is known at the cold end,
    halfway, and at the hot end, and the area is taken with Simpson's rule.
    """
    _in("V/K", s_cold=s_cold, s_mid=s_mid, s_hot=s_hot)
    _need("K", cold=cold, hot=hot)
    if not hot > cold:
        raise ChemError(f"the hot junction must be hotter than the cold one: {hot} and {cold}")
    return (hot - cold) / 6 * (s_cold + 4 * s_mid + s_hot)


def _heated(voltage, s_cold, s_mid, s_hot, cold, hot):
    """The cold junction is at 0 C or more, the hot one is hotter, up to 1372 C, and
    at most 200 K apart."""
    return (
        _is(voltage, "V")
        and all(_is(x, "V/K") for x in (s_cold, s_mid, s_hot))
        and _is(cold, "K")
        and _is(hot, "K")
        and _ZERO <= cold < hot <= _ZERO + quantity("1372 K")
        and hot - cold <= quantity("200 K")
    )


@law(when=_heated)
def seebeck(voltage, s_cold, s_mid, s_hot, cold, hot):
    """The voltage of a pair of metals is the area under their coefficient between the junctions.

    Approximate: to 1%. Simpson's rule on three values is exact if S changes like a parabola.
    Type K is not a parabola: its S bends at 150 C. Over every cold junction from 0 C to 1172 C,
    the worst error of the rule with spans of 150 K and 200 K is 0.2% and 0.5% (found with the
    NIST reference function, which the tables of the monograph print), and over 300 K it is 1.2%,
    and 1.8% from 0 C to 400 C. Type T stays under 0.15% for every span up to 400 K.
    The range stops at 200 K for that reason. Only types K and T were tried, from 0 C to 1372 C.
    """
    return abs(voltage - pair_voltage(s_cold, s_mid, s_hot, cold, hot)) < abs(voltage) / 100


# Free electrons. A part of the current carried at each energy is weighted by how many electrons
# are there and how far each goes before a collision.
def _conductivity_at(energy_share, scattering):
    """The share of the conductivity at an energy: the energy to the power `scattering`.

    A power of 3/2 is a collision time that does not depend on energy, and 1 is a path between
    collisions that does not.
    """
    if scattering == 1:
        return energy_share
    return energy_share * sqrt(energy_share)


def free_electron_thermopower(temperature, filling_level, scattering):
    """Mott's formula: S = -(pi^2/3) (k/e) (k T / filling level) * scattering."""
    _need("K", temperature=temperature)
    _need("J", filling_level=filling_level)
    _need(None, scattering=scattering)
    return -(pi**2) / 3 * (_k / _e) * (_k * temperature / filling_level) * scattering


# The weight of energies further than this many k T from the filling level is below 1e-13.
_SPREAD = 30
# Steps in each k T. Four times and eight times as many move the answer by less than 1e-11 of it.
_PER_KT = 2


def _sum_over_the_fermi_function(temperature, filling_level, scattering):
    """The heat that each electron carries, averaged as the current is carried, over all energies.

    S = -(k/e) times the mean of (E - mu)/(k T), when each energy counts as often as electrons
    can change there, f (1 - f), times the conductivity at that energy. The energies run from 30
    k T below the filling level to 30 k T above it in steps of half a k T. The occupation f is the
    Fermi function of `identical_particles`. Nothing of the formula is used.
    """
    _need("K", temperature=temperature)
    _need("J", filling_level=filling_level)
    _need(None, scattering=scattering)
    ratio = _k * temperature / filling_level
    if not ratio * _SPREAD < 1:
        raise ChemError(f"the band bottom is within {_SPREAD} k T of the filling level")
    top = bottom = 0
    for i in range(-_PER_KT * _SPREAD, _PER_KT * _SPREAD + 1):
        x = exact(i) / _PER_KT
        f = _identical.mean_occupation(
            filling_level * (1 + ratio * x), filling_level, temperature, True
        )
        weight = f * (1 - f) * _conductivity_at(1 + ratio * x, scattering)
        top, bottom = top + weight * x, bottom + weight
    return -(_k / _e) * top / bottom


def _degenerate(temperature, filling_level, scattering):
    """The filling level is above 50 k T, so electrons are packed, and `scattering` is 1 or 3/2."""
    return (
        _is(temperature, "K")
        and _is(filling_level, "J")
        and _is(scattering, None)
        and temperature > 0 * temperature
        and filling_level > 50 * _k * temperature
        and scattering in (1, exact("3/2"))
    )


@reduction(
    of=_sum_over_the_fermi_function,
    tried=[
        (quantity("300 K"), quantity("3.24 eV"), exact(1)),
        (quantity("300 K"), quantity("2.12 eV"), exact("3/2")),
        (quantity("300 K"), quantity("1.3 eV"), exact("3/2")),
        (quantity("300 K"), quantity("1.3 eV"), exact(1)),
        (quantity("20 K"), quantity("7 eV"), exact("3/2")),
    ],
    within=exact("0.0008"),
    when=_degenerate,
)
def mott_thermopower(temperature, filling_level, scattering):
    """Electrons packed far below the filling level give Mott's formula, with 1 or 3/2.

    Approximate: the sum has corrections of the order of (k T / mu)^2, 0.07% at the edge of the
    range for a power of 3/2, and none for a power of 1 (the sum is then exact).
    """
    return free_electron_thermopower(temperature, filling_level, scattering)


def _packed(seebeck_coefficient, temperature, filling_level, scattering):
    """The filling level is above 50 k T, and `scattering` is 1 or 3/2."""
    return _is(seebeck_coefficient, "V/K") and _degenerate(temperature, filling_level, scattering)


@law(when=_packed)
def mott(seebeck_coefficient, temperature, filling_level, scattering):
    """The thermopower of free electrons is -(pi^2/3) (k/e) (k T / filling level) times 1 or 3/2.

    The 1 is for a path between collisions that does not depend on the energy of an electron,
    and the 3/2 is for a time between collisions that does not. It is negative, as the carriers
    are. It needs electrons packed far below the filling level. It is no claim about a metal:
    the size of a real metal's number is for the theorems of measured metals below.
    """
    return agrees(
        seebeck_coefficient, free_electron_thermopower(temperature, filling_level, scattering)
    )


def peltier_coefficient(seebeck_coefficient, temperature):
    """The heat that a current carries from one metal into another, per charge: S T."""
    _in("V/K", seebeck_coefficient=seebeck_coefficient)
    _need("K", temperature=temperature)
    return seebeck_coefficient * temperature


def thomson_coefficient(seebeck_slope, temperature):
    """The heat that a current takes up along a metal, per charge and per degree: T dS/dT."""
    _in("V/K^2", seebeck_slope=seebeck_slope)
    _need("K", temperature=temperature)
    return temperature * seebeck_slope


@law
def kelvin_relations(peltier, thomson, seebeck_coefficient, seebeck_slope, temperature):
    """Kelvin's relations: the Peltier coefficient is S T, and the Thomson coefficient is T dS/dT.

    Kelvin got them from energy and entropy balance round a lossless thermocouple. The theorems
    below show for every case that these two coefficients satisfy those balances, which is algebra
    and not a derivation from thermodynamics. A measured Thomson coefficient (platinum) is held
    against the second relation, to 10%. No measured Peltier coefficient was found, so the first
    relation has no measurement here.
    """
    _in("V", peltier=peltier)
    _in("V/K", thomson=thomson, seebeck_coefficient=seebeck_coefficient)
    _in("V/K^2", seebeck_slope=seebeck_slope)
    _need("K", temperature=temperature)
    return agrees(peltier, peltier_coefficient(seebeck_coefficient, temperature)) and agrees(
        thomson, thomson_coefficient(seebeck_slope, temperature)
    )


def electronic_figure_of_merit(seebeck_coefficient):
    """S^2 sigma T / kappa when electrons carry all the heat: S^2 over the Lorenz number."""
    _in("V/K", seebeck_coefficient=seebeck_coefficient)
    return seebeck_coefficient**2 / _conduction.lorenz_sommerfeld


def _best_load_efficiency(merit, hot, cold):
    """The best share of heat that a thermocouple generator turns into current, over all loads.

    One leg pair has a coefficient S, a resistance R, and a heat conductance K, all fixed, with ZT =
    S^2 T / (R K) at the mean temperature. A load of m times R gives a current I = S (hot - cold) /
    (R (1 + m)). The power is I^2 m R, and the heat taken from the hot side is K (hot - cold) + S I
    hot - I^2 R / 2 (conduction, Peltier heat, and half of the Joule heat). Every load m from 1/100
    to 15 in steps of 1/100 is tried, and the best share is kept."""
    _need(None, merit=merit)
    _need("K", hot=hot, cold=cold)
    ratio = cold / hot  # plain number below 1
    z_hot = 2 * merit / (1 + ratio)  # Z times the hot temperature
    z_drop = z_hot * (1 - ratio)  # Z times the temperature difference
    best = 0 * merit
    for i in range(1, 15 * _LOADS + 1):
        m = exact(i) / _LOADS
        power = z_drop * m / (1 + m) ** 2
        heat = 1 + z_hot / (1 + m) - z_drop / (2 * (1 + m) ** 2)
        if power / heat > best:
            best = power / heat
    return best


# Loads tried in each unit of the load ratio. Twice and four times as many move the answer by
# at most 6e-6 of it, at the edges of the range.
_LOADS = 100


def _workable(merit, hot, cold):
    """The figure of merit is above 0 and at most 10, and the hot side is above the
    colder side, which is above 0 K."""
    return (
        _is(merit, None)
        and _is(hot, "K")
        and _is(cold, "K")
        and 0 < merit <= 10
        and 0 * cold < cold < hot
    )


@reduction(
    of=_best_load_efficiency,
    tried=[
        (exact(1), quantity("500 K"), quantity("300 K")),
        (exact("0.1"), quantity("400 K"), quantity("300 K")),
        (exact(10), quantity("1000 K"), quantity("300 K")),
        (exact(3), quantity("320 K"), quantity("300 K")),
        (exact("0.02"), quantity("500 K"), quantity("300 K")),
    ],
    within=exact("0.00002"),
    when=_workable,
)
def generator_efficiency(merit, hot, cold):
    """The best share of heat that a generator turns into current, for a figure of merit ZT.

    (hot - cold) / hot times (s - 1) / (s + cold / hot), with s = sqrt(1 + ZT) for the mean
    temperature (Ioffe). It holds for a thermocouple whose S, resistance, and conductance do not
    change with temperature, and it is no claim about a measured generator.

    Approximate: to 0.002% for ZT up to 10 (the worst of 36 cases at the edges is 0.0006%), the
    search over loads being in steps of 1/100.
    """
    _need(None, merit=merit)
    _need("K", hot=hot, cold=cold)
    if not cold < hot:
        raise ChemError(
            f"a generator needs a hot side above a colder side above 0 K: {hot}, {cold}"
        )
    root = sqrt(1 + merit)
    return (hot - cold) / hot * (root - 1) / (root + cold / hot)


# Type K and T thermocouples. Each row: the junction temperatures in C, the coefficient S in uV/K at
# the cold end, halfway, and at the hot end, and the voltage in uV, all read from NIST Monograph 175
# (the tables of E, S, and dS/dT for every C). The voltages were read again in the plain-text tables
# of NIST SRD 60, https://its90.nist.gov/downloadFiles/type_k.tab.txt and type_t.tab.txt, which
# print mV to 1 uV: all agree to that (voltages that are differences of two rows were compared as
# differences). The tables print no uncertainty, so the standard uncertainty is taken as one unit of
# the last digit, which `measured` triples into the bound: 0.003 uV/K for S and 0.3 uV for a
# voltage. The monograph's S is the derivative of the same reference function as its E, so the area
# under S is the voltage by construction: the rows check Simpson's rule on three values, and only
# that.
_ZERO = quantity("273.15 K")
_TABLES = [
    ("K", 0, 100, ("39.450", "41.246", "41.369"), "4096.2"),
    ("K", 0, 200, ("39.450", "41.369", "39.965"), "8138.5"),
    ("K", 100, 300, ("41.369", "39.965", "41.446"), "8112.4"),
    ("K", 50, 250, ("41.246", "40.279", "40.710"), "8130.3"),
    ("K", 800, 1000, ("41.000", "40.005", "38.981"), "8000.2"),
    ("T", 0, 100, ("38.748", "42.820", "46.785"), "4278.5"),
    ("T", 0, 200, ("38.748", "46.785", "53.150"), "9288.1"),
    ("T", 100, 300, ("46.785", "53.150", "58.088"), "10583.4"),
]
# Over 400 K the rule is off by 1.8% for type K, which is why the range of `seebeck` ends at 200 K.
_TOO_WIDE = ("K", 0, 400, ("39.450", "39.965", "42.241"), "16397.1")


def _from_the_table(kind, cold, hot, coefficients, voltage):
    """The arguments of `seebeck` for one row."""
    s = [measured(f"{x}(1) uV/K", f"{_NIST}, table {kind}") for x in coefficients]
    volts = measured(f"{voltage}(1) uV", f"{_NIST}, table {kind}")
    return volts, *s, _ZERO + quantity(f"{cold} K"), _ZERO + quantity(f"{hot} K")


@theorem
def simpsons_rule_on_three_nist_coefficients_gives_the_voltage_of_types_k_and_t_to_1_percent():
    """Eight rows of NIST Monograph 175, spans of 100 K and 200 K, cold junctions 0 C to 800 C.

    This checks the three-value rule against tabulated voltages. The coefficients and the voltages
    of one table come from the same reference function, so it is no test of the law that voltage
    is the area under S: that is how S is defined.
    """
    return all(seebeck(*_from_the_table(*row)) for row in _TABLES)


@theorem
def a_voltage_a_tenth_too_high_or_a_wrong_sign_is_false_and_a_reversed_pair_is_refused():
    """The voltage of type K from 0 to 200 C is 8.1385 mV, and not 10% over or with its sign."""
    volts, *rest = _from_the_table(*_TABLES[1])
    hot, cold = rest[-1], rest[-2]
    return (
        seebeck(volts, *rest)
        and not seebeck(volts * exact("1.1"), *rest)
        and not seebeck(-volts, *rest)
        and not seebeck.applies(volts, *rest[:3], hot, cold)
        and not seebeck.applies(volts, *rest[:3], _ZERO, _ZERO + quantity("1500 K"))
        and not seebeck.applies(volts, *rest[:3], quantity("200 K"), quantity("300 K"))
    )


@theorem
def over_400_k_the_three_value_rule_is_off_by_1_8_percent_for_type_k():
    """Type K from 0 C to 400 C is 16.3971 mV; the rule gives 16.10 mV. Hence the range."""
    volts, *rest = _from_the_table(*_TOO_WIDE)
    rule = pair_voltage(*rest)
    return (
        not seebeck.applies(volts, *rest)
        and abs(volts - rule) > volts * exact("0.015")
        and abs(volts - rule) < volts * exact("0.02")
    )


@theorem
def a_loop_of_one_metal_gives_nothing_whatever_the_coefficients_and_temperatures():
    """Where both wires are one metal, S of the pair is 0 all along, so the voltage is 0."""
    s0, s1, s2 = (unknown(name, "V/K") for name in ("S0", "S1", "S2"))
    cold, hot = unknown("cold", "K", above=0), unknown("hot", "K", above=0)
    with given(hot > cold):
        return show(pair_voltage(s0 - s0, s1 - s1, s2 - s2, cold, hot) == 0 * quantity("1 V"))


@theorem
def swapping_the_metals_reverses_the_voltage_and_a_third_metal_cancels():
    """For every case: V(A,B) = -V(B,A), and V(A,B) + V(B,C) = V(A,C) (Magnus, intermediate metals).

    S of a pair is S of the second metal minus S of the first, so this is algebra of the sum.
    """
    a, b, c = ([unknown(f"{m}{i}", "V/K") for i in range(3)] for m in "abc")
    cold, hot = unknown("cold", "K", above=0), unknown("hot", "K", above=0)

    def pair(first, second):
        return pair_voltage(*(y - x for x, y in zip(first, second, strict=True)), cold, hot)

    with given(hot > cold):
        return show(pair(a, b) == -pair(b, a)) and show(pair(a, b) + pair(b, c) == pair(a, c))


@theorem
def kelvin_relations_keep_energy_and_entropy_for_every_case():
    """Round a lossless thermocouple, dPi/dT - tau = S (energy) and d(Pi/T)/dT = tau/T (entropy).

    With Pi = S T and tau = T dS/dT, the change of S T with T is S + T dS/dT, so the energy
    balance holds, and Pi / T = S changes at tau / T. Each side is worked from the coefficients.
    """
    s, slope, t = unknown("S", "V/K"), unknown("dS/dT", "V/K^2"), unknown("T", "K", above=0)
    peltier_slope = s + t * slope  # d(S T)/dT, with S changing at `slope`
    tau = thomson_coefficient(slope, t)
    return show(peltier_slope - tau == s) and show(slope == tau / t)


@theorem
def kelvin_relations_accept_the_coefficients_they_imply_and_refuse_wrong_ones():
    """With S = 39.450 uV/K and dS/dT = 48.85 nV/K^2 (type K at 0 C), twice S T is not Peltier's.

    This shows that the law is no empty one. The coefficients it accepts are computed from S and its
    slope, so it is no measurement of either of Kelvin's relations (the next theorem is).
    """
    s = measured("39.450(1) uV/K", _NIST + ", table 7.3.2, ice melting point")
    slope = measured("48.85(1) nV/K^2", _NIST + ", table 7.3.2, ice melting point")
    pi, tau = peltier_coefficient(s, _ZERO), thomson_coefficient(slope, _ZERO)
    return (
        kelvin_relations(pi, tau, s, slope, _ZERO)
        and not kelvin_relations(2 * pi, tau, s, slope, _ZERO)
        and not kelvin_relations(pi, tau / 2, s, slope, _ZERO)
        and quantity("10.77 mV") < pi < quantity("10.78 mV")  # 39.450 uV/K times 273.15 K
        and quantity("13.3 uV/K") < tau < quantity("13.4 uV/K")  # 48.85 nV/K^2 times 273.15 K
    )


@theorem
def the_measured_thomson_coefficient_of_platinum_is_300_k_times_the_slope_of_its_absolute_s():
    """Platinum at 300 K: measured tau = -8.6 uV/K, against T dS/dT = -9.2 uV/K from Roberts' scale.

    Amagai and others measured the Thomson heat of a platinum wire directly (ac-dc method): -8.6
    uV/K with an expanded uncertainty (2 sigma) of 0.4, so the standard uncertainty is 0.2. The
    slope is a four-point difference of the absolute S of Roberts' scale at 300, 350, 400, and 450
    K, printed to 0.01 uV/K, with an error of at most 0.01 at room temperature (Burkov). The two
    differ by 7%, which is inside their bounds added, 1.0 uV/K at most as asked, but the truncation
    of a difference over a 50 K table is not in the bounds. Roberts' scale was itself built with the
    second Kelvin relation, from Thomson heats of lead and copper, so this holds one lab's direct
    Thomson heat against another lab's scale: it tests the relation only if that scale is trusted. A
    Thomson coefficient with T left out (-0.03 uV/K) or a factor 2 (-18 uV/K) is false. Their S of
    -4.8 uV/K at 300 K (also 2 sigma 0.2) agrees with Roberts' -4.92. There is no measured Peltier
    coefficient here: the first relation is shown by the algebra above only."""
    # Roberts' error of at most 0.01 uV/K is the bound, so the standard uncertainty is 0.0033.
    table = [
        measured(f"{x}(3) uV/K", _BURKOV + ", platinum, Roberts")
        for x in ("-4.920", "-6.330", "-7.530", "-8.590")
    ]
    slope = (-11 * table[0] + 18 * table[1] - 9 * table[2] + 2 * table[3]) / (6 * quantity("50 K"))
    kelvin = thomson_coefficient(slope, quantity("300 K"))
    direct = measured("-8.6(2) uV/K", _AMAGAI + ", Thomson coefficient of Pt at 300 K")
    s_amagai = measured("-4.8(1) uV/K", _AMAGAI + ", absolute S of Pt at 300 K")
    wide = quantity("5 uV/K")  # only the bounds are asked to exclude the wrong ones
    return (
        agrees(kelvin, direct, within=quantity("1 uV/K"))
        and not agrees(slope * quantity("1 K"), direct, within=wide)
        and not agrees(2 * kelvin, direct, within=wide)
        and agrees(table[0], s_amagai)
    )


@theorem
def a_generator_never_beats_carnot_for_any_figure_of_merit_and_temperatures():
    """For every ZT and temperatures: s = sqrt(1 + ZT) is over 1, so (s - 1)/(s + r) < 1.

    The share is below 1 of the Carnot share (hot - cold)/hot, which is `carnot_efficiency`.
    """
    s, r = unknown("s", above=1), unknown("r", above=0)
    return show((s - 1) / (s + r) < 1)


@theorem
def a_merit_of_one_gives_8_percent_between_500_and_300_k_and_ten_gives_24_percent():
    """ZT = 1 gives 0.4 (sqrt 2 - 1)/(sqrt 2 + 0.6) = 8.2%, Carnot 40%; ZT = 10, 23.7%."""
    hot, cold = quantity("500 K"), quantity("300 K")
    carnot = _thermodynamics.carnot_efficiency(hot, cold)
    one, ten = generator_efficiency(exact(1), hot, cold), generator_efficiency(exact(10), hot, cold)
    return (
        exact("0.08") < one < exact("0.083")
        and exact("0.23") < ten < exact("0.24")
        and one < ten < carnot
        and not generator_efficiency.applies(exact(1000), hot, cold)
    )


_ELECTRON = use("particles").electron.mass
_ROOM = quantity("300 K")
# Absolute S at 300 K of platinum, on Roberts' scale (the bound is Burkov's largest error, 0.01).
_PLATINUM = measured("-4.920(3) uV/K", _BURKOV + ", platinum at 300 K")
_METALS = {  # electrons per cubic metre: one per atom, two atoms in a body-centred cube
    "Na": 2 / measured("428.74(1) pm", _LATTICE) ** 3,
    "K": 2 / measured("532.69(1) pm", _LATTICE) ** 3,
    "Cu": 4 / measured("361.50(1) pm", _LATTICE) ** 3,
    "Ag": 4 / measured("408.60(1) pm", _LATTICE) ** 3,
    "Au": 4 / measured("407.86(1) pm", _LATTICE) ** 3,
}
# The page prints S relative to platinum, to one decimal, for room temperature without saying which.
# For copper it prints 6.5, and Roberts' scale gives 1.94 + 4.92 = 6.86, so the page is off by 0.4
# for that one. The standard uncertainty is taken as 0.13, which `measured` triples to that 0.4. The
# numbers are written with a second decimal only to carry it. Silver is on the same row of the page
# as copper and gold.
_ALKALI = {  # absolute, as the page's S against platinum plus platinum's own
    "Na": measured("-2.00(13) uV/K", _WIKI) + _PLATINUM,
    "K": measured("-9.00(13) uV/K", _WIKI) + _PLATINUM,
}
# Copper at 300 K on Roberts' scale. Burkov gives its error as 0.1 uV/K from 70 K to 900 K: standard
# uncertainty 0.033.
_COPPER = measured("1.94(3) uV/K", _BURKOV + ", copper at 300 K")
# Gold at 27 C, from the older Cusack and Kendall scale, which for copper gives 1.84, 0.1 under
# Roberts. The same bound.
_GOLD = measured("1.94(3) uV/K", _KASAP + ", gold at 27 C")
_SILVER = measured("6.50(13) uV/K", _WIKI + ", gold, silver, copper") + _PLATINUM
_NOBLE = {"Cu": _COPPER, "Ag": _SILVER, "Au": _GOLD}


def _free(metal, scattering):
    """What free electrons give at 300 K, for one electron per atom at its filling level."""
    return mott_thermopower(
        _ROOM, _identical.fermi_energy(_METALS[metal], _ELECTRON), exact(scattering)
    )


@theorem
def sodium_and_potassium_have_the_sign_of_free_electrons_and_a_few_times_the_size():
    """At 300 K the measured numbers are -6.9 and -13.9 uV/K, against -2.3 to -3.5 and -3.6 to -5.4.

    The filling level is the Fermi energy of one electron per atom, from the lattice constant. The
    measured numbers are the page's S against platinum, made absolute with Roberts' -4.92 uV/K for
    platinum, with a bound of 0.4 for the page's rounding (see the constants above). So the formula
    is right in sign, and its size is too small by 2.0 to 3.9 times (the ratios of the measured
    number to the two free-electron ones are 2.0 and 3.0 for sodium, 2.6 and 3.9 for potassium).
    That is all that is claimed."""
    nothing = quantity("0 uV/K")
    for metal, measured_s in _ALKALI.items():
        slow, fast = _free(metal, 1), _free(metal, "3/2")
        if not (slow < nothing and fast < nothing and measured_s < nothing):
            return False
        if not abs(fast) < abs(measured_s) < 4 * abs(slow):
            return False
    return True


@theorem
def copper_silver_and_gold_have_the_wrong_sign_for_free_electrons():
    """Free electrons give -1.0 to -1.6 uV/K for copper, and the measured number is +1.94 uV/K.

    Their electrons at the filling level move through bands that are not free, and the sign of
    S follows how the conductivity changes with energy there. The same is true of silver and
    gold: one electron per atom does not make them behave as the alkali metals do. So Mott's
    formula is a statement about free electrons and not about a metal because it has one
    electron per atom. Copper is Roberts' absolute scale, gold is the older scale of Cusack
    and Kendall, and silver has no absolute number found: it is the page's number against
    platinum plus platinum's, so only its sign is of use.
    """
    nothing = quantity("0 uV/K")
    return all(
        _free(m, "1") < nothing < _NOBLE[m] and _free(m, "3/2") < nothing
        for m in ("Cu", "Ag", "Au")
    )


@theorem
def metals_make_poor_generators_because_the_lorenz_number_is_large():
    """With heat carried by electrons, ZT = S^2 / L is under 0.02 for sodium, potassium, and copper.

    L is `conduction`'s Sommerfeld Lorenz number. A generator of ZT = 0.02 between 500 K and
    300 K turns about 0.25% of heat into current, against the Carnot 40%.
    """
    merits = [electronic_figure_of_merit(s) for s in (*_ALKALI.values(), _COPPER)]
    one_percent = generator_efficiency(exact("0.02"), quantity("500 K"), quantity("300 K"))
    return all(m < exact("0.02") for m in merits) and one_percent < exact("0.003")


@theorem
def the_formula_is_refused_outside_its_range_and_for_senseless_input():
    """Not within 50 k T of the filling level, nor for a power other than 1 or 3/2."""
    hot, mu = quantity("300 K"), quantity("3 eV")
    near = quantity("1 eV")
    refused = [
        mott_thermopower.applies(hot, near, exact(1)),
        mott_thermopower.applies(hot, mu, exact(2)),
        mott_thermopower.applies(quantity("0 K"), mu, exact(1)),
        mott.applies(quantity("-1 uV/K"), hot, near, exact(1)),
        mott.applies(quantity("-1 uV/K"), quantity("-5 K"), mu, exact(1)),
    ]
    low = mott(free_electron_thermopower(hot, mu, exact(1)) * exact("1.5"), hot, mu, exact(1))
    return (
        not any(refused)
        and not low
        and mott(free_electron_thermopower(hot, mu, exact(1)), hot, mu, exact(1))
    )


@theorem
def a_generator_between_the_wrong_temperatures_or_below_zero_merit_is_refused():
    """The hot side must be above the cold side, which is above 0 K, and ZT cannot be negative."""
    hot, cold = quantity("500 K"), quantity("300 K")
    problems = 0
    for arguments in (
        (exact(1), cold, hot),
        (exact(1), hot, quantity("0 K")),
        (exact(-1), hot, cold),
    ):
        try:
            generator_efficiency(*arguments)
        except ChemError:
            problems += 1
    return problems == 3
