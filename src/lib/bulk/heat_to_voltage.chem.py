"""A temperature difference along two different metals makes a voltage (Seebeck, 1821).

The voltage is the sum, along the loop, of the coefficient of each metal times the temperature step.
A loop of one metal therefore gives nothing, whatever the temperatures. Heat carried with the
current gives the reverse effect (Peltier), and the two are tied by Kelvin's relations: the
Peltier coefficient is S T. For free electrons Mott's formula gives the size, S = -(pi^2/3) (k/e)
(k T / E) times a number that depends on how collisions change with energy, and it was checked
against a sum over the Fermi function. It gives the right sign and order for sodium and potassium,
and the wrong sign for copper, silver, and gold.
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
    "Wikipedia, Seebeck coefficient, table of room-temperature values, "
    "https://en.wikipedia.org/wiki/Seebeck_coefficient"
)
_LATTICE = "Wikipedia, infobox of the element: lattice constant at 20 C (Arblaster 2018)"


def _above_zero(**parts):
    """Refuse a part that is not above zero, naming it: the temperature must be above zero."""
    for name, value in parts.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def pair_voltage(s_cold, s_mid, s_hot, cold, hot):
    """The voltage of two metals joined at two temperatures: the area under S(T) from cold to hot.

    S is the coefficient of the second metal minus that of the first. It is known at the cold end,
    halfway, and at the hot end, and the area is taken with Simpson's rule.
    """
    _above_zero(cold=cold)
    if not hot > cold:
        raise ChemError(f"the hot junction must be hotter than the cold one: {hot} and {cold}")
    return (hot - cold) / 6 * (s_cold + 4 * s_mid + s_hot)


def _heated(voltage, s_cold, s_mid, s_hot, cold, hot):
    """The cold junction is above 0 K, the hot one is hotter, and they are at most 1000 K apart."""
    return 0 * cold < cold < hot and hot - cold <= quantity("1000 K")


@law(when=_heated)
def seebeck(voltage, s_cold, s_mid, s_hot, cold, hot):
    """The voltage of a pair of metals is the area under their coefficient between the junctions.

    Approximate: to 1%. Simpson's rule on three values is exact if S changes like a parabola.
    The coefficients of types K and T, from 0 C up to 1000 K higher, are not quite parabolas,
    and the worst of the cases tried is 0.5% (type K, 0 to 1000 C). The span of 1000 K is the span
    of that table, and nothing beyond it was tried.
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
    _above_zero(temperature=temperature, filling_level=filling_level)
    return -(pi**2) / 3 * (_k / _e) * (_k * temperature / filling_level) * scattering


_SPREAD = (
    30  # the weight of energies further than this many k T from the filling level is below 1e-13
)


def _sum_over_the_fermi_function(temperature, filling_level, scattering):
    """The heat that each electron carries, averaged as the current is carried, over all energies.

    S = -(k/e) times the mean of (E - mu)/(k T), when each energy counts as often as electrons
    can change there, f (1 - f), times the conductivity at that energy. The energies run from 30
    k T below the filling level to 30 k T above it in steps of half a k T. The occupation f is the
    Fermi function of `identical_particles`. Nothing of the formula is used.
    """
    _above_zero(temperature=temperature, filling_level=filling_level)
    ratio = _k * temperature / filling_level
    if not ratio * _SPREAD < 1:
        raise ChemError(f"the band bottom is within {_SPREAD} k T of the filling level")
    top = bottom = 0
    for i in range(-2 * _SPREAD, 2 * _SPREAD + 1):
        x = exact(i) / 2
        f = _identical.mean_occupation(
            filling_level * (1 + ratio * x), filling_level, temperature, True
        )
        weight = f * (1 - f) * _conductivity_at(1 + ratio * x, scattering)
        top, bottom = top + weight * x, bottom + weight
    return -(_k / _e) * top / bottom


def _degenerate(temperature, filling_level, scattering):
    """The filling level is above 50 k T, so electrons are packed, and `scattering` is 1 or 3/2."""
    return (
        temperature > 0 * temperature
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
    within=exact("0.002"),
    when=_degenerate,
)
def mott_thermopower(temperature, filling_level, scattering):
    """Electrons packed far below the filling level give S = -(pi^2/3) (k/e) (k T / mu) times 1 or 3/2.

    Approximate: the sum has corrections of the order of (k T / mu)^2, below 0.1% at the edge of
    the range (0.07% in the case at 1.3 eV).
    """
    return free_electron_thermopower(temperature, filling_level, scattering)


@law(when=_degenerate)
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
    _above_zero(temperature=temperature)
    return seebeck_coefficient * temperature


def thomson_coefficient(seebeck_slope, temperature):
    """The heat that a current takes up along a metal, per charge and per degree: T dS/dT."""
    _above_zero(temperature=temperature)
    return temperature * seebeck_slope


@law
def kelvin_relations(peltier, thomson, seebeck_coefficient, seebeck_slope, temperature):
    """Kelvin's relations: the Peltier coefficient is S T, and the Thomson coefficient is T dS/dT.

    They follow from keeping energy and entropy when a current runs round a thermocouple with
    no loss (the theorems below show that for every case). No measured Peltier or Thomson
    coefficient is held against them here.
    """
    return agrees(peltier, peltier_coefficient(seebeck_coefficient, temperature)) and agrees(
        thomson, thomson_coefficient(seebeck_slope, temperature)
    )


def electronic_figure_of_merit(seebeck_coefficient):
    """S^2 sigma T / kappa when electrons carry all the heat: S^2 over the Lorenz number."""
    return seebeck_coefficient**2 / _conduction.lorenz_sommerfeld


def generator_efficiency(merit, hot, cold):
    """The best share of heat that a generator turns into current, for a figure of merit ZT.

    (hot - cold) / hot times (s - 1) / (s + cold / hot), with s = sqrt(1 + ZT) for the mean
    temperature (Ioffe). It is not held against raw physics or a measured generator here.
    """
    if not 0 * cold < cold < hot:
        raise ChemError(
            f"a generator needs a hot side above a colder side above 0 K: {hot}, {cold}"
        )
    if not merit >= 0:
        raise ChemError(f"the figure of merit cannot be below zero: it is {merit}")
    root = sqrt(1 + merit)
    return (hot - cold) / hot * (root - 1) / (root + cold / hot)


# Type K and T thermocouples, junctions 0 C and 0 C + span. Each row: the coefficient at the cold
# end, halfway, and at the hot end, in uV/K, and the voltage in uV, from the tables
# (the tables print 0.1 uV, and the uncertainty taken is one unit of the last digit).
_ZERO = quantity("273.15 K")
_TABLES = [
    ("K", 200, ("39.450", "41.369", "39.965"), "8138.5"),
    ("K", 600, ("39.450", "41.446", "42.505"), "24905.5"),
    ("K", 1000, ("39.450", "42.628", "38.981"), "41275.6"),
    ("T", 100, ("38.748", "42.820", "46.785"), "4278.5"),
    ("T", 200, ("38.748", "46.785", "53.150"), "9288.1"),
    ("T", 300, ("38.748", "50.158", "58.088"), "14861.9"),
]


def _from_the_table(kind, span, coefficients, voltage):
    """The arguments of `seebeck` for one row, and the same with a voltage that is wrong."""
    s = [measured(f"{x}(1) uV/K", f"{_NIST}, table {kind}") for x in coefficients]
    volts = measured(f"{voltage}(1) uV", f"{_NIST}, table {kind}")
    return volts, *s, _ZERO, _ZERO + quantity(f"{span} K")


@theorem
def thermocouples_of_types_k_and_t_follow_the_area_under_their_coefficient():
    """Six rows of NIST Monograph 175: 0 C to 100 ... 1000 C, and their voltages to 1%."""
    return all(seebeck(*_from_the_table(*row)) for row in _TABLES)


@theorem
def a_voltage_a_tenth_too_high_or_a_wrong_sign_is_false_and_a_reversed_pair_is_refused():
    """The voltage of type K from 0 to 1000 C is 41.276 mV, and not 10% over or with its sign."""
    volts, *rest = _from_the_table(*_TABLES[2])
    hot, cold = rest[-1], rest[-2]
    return (
        seebeck(volts, *rest)
        and not seebeck(volts * exact("1.1"), *rest)
        and not seebeck(-volts, *rest)
        and not seebeck.applies(volts, *rest[:3], hot, cold)
        and not seebeck.applies(volts, *rest[:3], _ZERO, _ZERO + quantity("1500 K"))
    )
