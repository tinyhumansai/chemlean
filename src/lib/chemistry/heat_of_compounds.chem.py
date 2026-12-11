"""Kopp's law: a solid compound holds about as much heat as its elements put together.

Neumann and Kopp found that the molar heat capacity of a solid compound is close to the sum of
those of its atoms. A sum of one number per atom follows from Dulong and Petit: warm atoms hold
3R each, whatever they are bound to. This program holds Kopp's law against measured heat
capacities of nineteen solids, shows with a chain of springs why warm atoms all hold alike, and
says where it fails: compounds of light and stiff atoms, which are cold at room temperature, and
sulfides, where Kopp's table counts sulfur too high. There are two ways to count the atoms. The
Neumann-Kopp way adds the measured heats of the elements as solids, which is possible only when
every element of the compound is a solid at room temperature (here PbS, MoS2 and Mg2Si). Kopp's
own values per atom let a compound with oxygen or a halogen be counted too, but Kopp fitted them
to compounds, so a test of them against compounds is not independent.
"""

from chemlean import *
from chemlean.elements import ELEMENTS
from chemlean.units import middle

_constants = use("constants")
_R, _k, _hbar = _constants.gas_constant, _constants.boltzmann, _constants.reduced_planck
_solids = use("solids")
_atoms = use("waves_of_atoms")

_J = quantity("1 J/mol/K")


def _heat(number):
    """A molar heat capacity at 298 K from NIST-JANAF. Its tables give no uncertainty, so the
    bound is only the rounding of the last digit."""
    return measured(f"{number}(1) J/mol/K", "NIST-JANAF tables, row 298 K, webbook.nist.gov")


# Kopp's values in J/mol/K for one atom of a solid: Perry's table as given in "Estimating Heat
# Capacities and Latent Heats", pages.hmc.edu/spjut/E82. Every other atom counts 26.
_KOPP = {"C": "7.5", "H": "9.6", "B": "11", "Si": "16", "O": "17", "F": "21", "P": "23", "S": "26"}


def kopp_atom(symbol):
    """Kopp's own heat capacity for one atom of a solid: C, H, B, Si, O, F, P and S have values,
    and every other atom counts 26 J/mol/K, close to 3R."""
    if not isinstance(symbol, str) or symbol not in ELEMENTS:
        raise ChemError(f"give the atom as its symbol in text, such as 'Mg': it is {symbol!r}")
    return exact(_KOPP.get(symbol, "26")) * _J


# Solid elements at 298 K, NIST-JANAF (webbook.nist.gov, "Solid Phase Heat Capacity" table), in
# the first listed phase: alpha for Ca, orthorhombic for S. Oxygen, the halogens and the other
# gases and liquids at room temperature have no entry.
_ELEMENTS = {
    "Al": _heat("24.20"),
    "Ca": _heat("25.93"),
    "Cu": _heat("24.47"),
    "K": _heat("29.57"),
    "Mg": _heat("24.85"),
    "Mo": _heat("23.91"),
    "Na": _heat("28.15"),
    "Pb": _heat("26.84"),
    "S": _heat("22.70"),  # orthorhombic sulfur, the stable form at 298 K
    "Si": _heat("19.99"),
}


def kopp_sum(atoms):
    """The sum of Kopp's values for the atoms of a compound, in J/mol/K per formula unit.

    `atoms` maps a symbol to how many of them the formula has.
    """
    _check(atoms)
    return sum(kopp_atom(s) * n for s, n in atoms.items())


def neumann_sum(atoms):
    """The sum of the measured heats of the elements as solids, in J/mol/K per formula unit.

    This is the Neumann-Kopp rule as it was first stated. It needs every element of the compound
    to be a solid at 298 K with a measured heat here, so oxygen, fluorine and chlorine are
    refused, and so is any element not yet listed.
    """
    _check(atoms)
    missing = sorted(s for s in atoms if s not in _ELEMENTS)
    if missing:
        raise ChemError(
            f"no measured heat as a solid at 298 K for {', '.join(missing)}: "
            f"use kopp_sum, or only these elements: {', '.join(sorted(_ELEMENTS))}"
        )
    return sum(_ELEMENTS[s] * n for s, n in atoms.items())


def _check(atoms):
    if (
        not isinstance(atoms, dict)
        or not atoms
        or any(not isinstance(s, str) or s not in ELEMENTS for s in atoms)
        or any(type(n) is not int or n < 1 for n in atoms.values())
    ):
        raise ChemError(
            f"give the atoms as symbols with whole numbers above zero: {{'Na': 1}}, not {atoms!r}"
        )


_K = quantity("1 K")


def _is(x, unit):
    """Whether x is a quantity of the kind of `unit`. It never raises."""
    return isinstance(x, Quantity) and x.dimension == unit.dimension


def _warm(heat, parts, temperature, debye_temperature):
    """The temperature is at least half the Debye temperature of the compound.

    The Debye temperature is the one fitted to the heat capacity at low temperature (or to the
    elastic constants), not the acoustic one of Slack, which is lower: for LiF it is 500 K by that
    count and 732 K by this one, and only the second keeps LiF out of the range, where it belongs.
    """
    return (
        _is(temperature, _K)
        and _is(debye_temperature, _K)
        and middle(temperature) > 0 * middle(temperature)
        and middle(temperature) * 2 >= middle(debye_temperature)
    )


@law(when=_warm)
def neumann_kopp(heat, parts, temperature, debye_temperature):
    """The heat capacity of a solid compound is the sum of the heats of its atoms (Kopp).

    `parts` holds the heat of each atom, counted once per atom: Kopp's values or the measured
    heats of the elements as solids. Approximate: to 10%, which is not derived: it was chosen
    after seeing the cases. For atoms counted by Kopp's table it holds for NaCl, KCl, CaF2, NaF
    and LiCl (0.3% to 8.3% off) but not for sulfides: MoS2, which is warm, is 23% off,
    and FeS2 25% (no Debye temperature found for it), because the table counts sulfur at 26 and
    solid sulfur holds 22.7. With the measured heats of the elements PbS is 0.2% off and MoS2
    9.1%. Below half the Debye temperature stiff, light atoms hold much less than 3R, and the
    sum is too high: 16% for MgO and 31% for Al2O3 at room temperature.
    """
    if not _is(heat, _J) or not middle(heat) > 0 * middle(heat):
        raise ChemError(f"the heat of the compound must be above zero, in J/mol/K: it is {heat!r}")
    if (
        not isinstance(parts, list | tuple)
        or not parts
        or any(not _is(x, _J) or not middle(x) > 0 * middle(x) for x in parts)
    ):
        raise ChemError("give the heat of each atom of the compound, in J/mol/K, as a list")
    return abs(sum(parts) / heat - 1) < exact("0.1")


# Measured at 298 K: the compound's atoms, its heat (NIST-JANAF) and, if a source was opened,
# its Debye temperature. Debye temperatures are fits, and they only decide the range:
# - NaCl 321 K, KCl 235 K, LiCl 422 K and LiF 732 K from Ibach and Luth, as listed at
#   github.com/peeterjoot/mathematica (phy487, deybeTemperatureTable.nb);
# - CaF2 510 K, MgO 945 K and LiF 732 K from Landolt-Boernstein and sapphire 990 K from Archer
#   1993, as cited at photonicscalculators.com/materials/heat-capacity;
# - NaF 491 K as listed at www.homepages.ucl.ac.uk/~ucapahh/research/crystal/naf.htm, which gives
#   no source for it;
# - MoS2 320 K: its page of arXiv:1509.01391 says 260-320 K was estimated from specific heat, and
#   the top of that span is the one used, as it is the closer to the edge of the range.
# KBr, NaBr and PbS have only Slack's acoustic Debye temperatures, 117, 150 and 115 K (Table II
# of arXiv:1407.7789): they are below the caloric ones, but every Debye temperature of these
# three that was found is far below 596 K, so they are in the range with either.
_SOLIDS = {
    "NaCl": ({"Na": 1, "Cl": 1}, _heat("50.50"), quantity("321 K")),
    "KCl": ({"K": 1, "Cl": 1}, _heat("51.29"), quantity("235 K")),
    "CaF2": ({"Ca": 1, "F": 2}, _heat("68.63"), quantity("510 K")),
    "MgO": ({"Mg": 1, "O": 1}, _heat("37.01"), quantity("945 K")),
    "Al2O3": ({"Al": 2, "O": 3}, _heat("78.77"), quantity("990 K")),
    "NaF": ({"Na": 1, "F": 1}, _heat("46.85"), quantity("491 K")),
    "LiCl": ({"Li": 1, "Cl": 1}, _heat("48.03"), quantity("422 K")),
    "LiF": ({"Li": 1, "F": 1}, _heat("41.89"), quantity("732 K")),
    "MoS2": ({"Mo": 1, "S": 2}, _heat("63.54"), quantity("320 K")),
    "KBr": ({"K": 1, "Br": 1}, _heat("52.32"), quantity("117 K")),
    "NaBr": ({"Na": 1, "Br": 1}, _heat("51.42"), quantity("150 K")),
    "PbS": ({"Pb": 1, "S": 1}, _heat("49.43"), quantity("115 K")),
    "CsCl": ({"Cs": 1, "Cl": 1}, _heat("52.43"), None),
    "CaO": ({"Ca": 1, "O": 1}, _heat("42.09"), None),
    "CuO": ({"Cu": 1, "O": 1}, _heat("42.24"), None),
    "MgF2": ({"Mg": 1, "F": 2}, _heat("61.46"), None),
    "SiO2": ({"Si": 1, "O": 2}, _heat("44.57"), None),
    "FeS2": ({"Fe": 1, "S": 2}, _heat("62.38"), None),
    "Mg2Si": ({"Mg": 2, "Si": 1}, _heat("67.84"), None),
}
_room = quantity("298.15 K")


def _off(name, by_elements=False):
    """How far above the measured heat the sum for a compound lies, as a share.

    By Kopp's table, or, with `by_elements`, by the measured heats of the elements as solids."""
    atoms, heat, _ = _SOLIDS[name]
    return (neumann_sum(atoms) if by_elements else kopp_sum(atoms)) / heat - 1


def _parts(name):
    """The heat of each atom of a compound by Kopp's table, one entry per atom."""
    return [kopp_atom(s) for s, n in _SOLIDS[name][0].items() for _ in range(n)]


def _element_parts(name):
    """The measured heat of each element of a compound as a solid, one entry per atom."""
    return [_ELEMENTS[s] for s, n in _SOLIDS[name][0].items() for _ in range(n)]


def _case(name, by_elements=False):
    _, heat, debye = _SOLIDS[name]
    return heat, (_element_parts(name) if by_elements else _parts(name)), _room, debye


@theorem
def kopp_holds_for_salts_that_are_warm_at_room_temperature():
    """NaCl, KCl, CaF2, NaF and LiCl are warm at 298 K, and Kopp's sum is within 10% of their heat.

    Kopp fitted his values to compounds, so this is not an independent test of them.
    """
    names = ("NaCl", "KCl", "CaF2", "NaF", "LiCl")
    return all(neumann_kopp.applies(*_case(n)) and neumann_kopp(*_case(n)) for n in names)


@theorem
def the_window_holds_for_salts_nobody_chose_it_from():
    """KBr, NaBr and PbS, tried after the 10% window was set, are warm and within 1% to 6%."""
    return all(
        neumann_kopp.applies(*_case(n)) and neumann_kopp(*_case(n)) and abs(_off(n)) < exact("0.06")
        for n in ("KBr", "NaBr", "PbS")
    )


@theorem
def the_sum_of_measured_solid_elements_holds_for_sulfides_and_silicides():
    """Measured heats of the elements as solids add up to PbS and Mg2Si within 3%, MoS2 within 10%.

    Neumann and Kopp's rule as stated, with no value fitted to compounds. MoS2 is warm and it is
    9.1% off, near the edge of the window; Mg2Si has no Debye temperature here.
    """
    return (
        all(neumann_kopp(*_case(n, True)) for n in ("PbS", "MoS2"))
        and abs(_off("PbS", True)) < exact("0.01")
        and abs(_off("Mg2Si", True)) < exact("0.03")
        and abs(_off("MoS2", True) - exact("0.091")) < exact("0.005")
    )


@theorem
def kopps_table_counts_sulfur_too_high_for_molybdenum_disulfide():
    """MoS2 is warm and Kopp's sum is 23% high: the law is false there, and stops short of sulfides.

    Kopp's table gives sulfur 26 J/mol/K and sulfur as a solid holds 22.7. The window is not
    widened for this: sulfides are an exception to the law, and the docstring says so.
    """
    return (
        neumann_kopp.applies(*_case("MoS2"))
        and not neumann_kopp(*_case("MoS2"))
        and abs(_off("MoS2") - exact("0.228")) < exact("0.005")
        and _off("FeS2") > exact("0.2")
    )


@theorem
def kopp_does_not_apply_to_stiff_light_oxides_at_room_temperature():
    """MgO and Al2O3 are below half their Debye temperature, and Kopp's sum is too high there."""
    return all(not neumann_kopp.applies(*_case(n)) for n in ("MgO", "Al2O3")) and all(
        _off(n) > exact("0.15") for n in ("MgO", "Al2O3")
    )


@theorem
def lithium_fluoride_is_stiff_and_outside_the_range_where_the_sum_is_12_percent_high():
    """LiF is below half its Debye temperature (732 K), and Kopp's sum is 12.2% high there."""
    return not neumann_kopp.applies(*_case("LiF")) and abs(_off("LiF") - exact("0.122")) < exact(
        "0.005"
    )


@theorem
def kopp_is_too_high_by_a_third_for_sapphire():
    """The sum of Kopp's values for Al2O3 is 31% above the measured heat, not within 10%."""
    return abs(_off("Al2O3") - exact("0.31")) < exact("0.005")


@theorem
def kopp_over_nineteen_solids_spreads_from_minus_one_to_plus_thirty_one_percent():
    """By Kopp's table the sums run from 1% below to 31% above: ten within 3.5%, seven over 10%."""
    off = [_off(n) for n in _SOLIDS]
    return (
        all(x > exact("-0.02") for x in off)
        and all(x < exact("0.32") for x in off)
        and any(x > exact("0.3") for x in off)
        and sum(1 for x in off if abs(x) < exact("0.035")) == 10
        and sum(1 for x in off if x > exact("0.1")) == 7
    )


@theorem
def a_wrong_sum_is_not_kopp():
    """Counting every atom twice, or leaving one out, is far from the measured heat of NaCl."""
    heat, parts, temperature, debye = _case("NaCl")
    return not neumann_kopp(heat, parts * 2, temperature, debye) and not neumann_kopp(
        heat, parts[:1], temperature, debye
    )


def _refused(call, *words):
    try:
        call()
    except ChemError as error:
        return all(w in str(error) for w in words)
    return False


@theorem
def kopp_refuses_what_it_cannot_sum():
    """No atoms, a zero or bool count, a symbol that is no element, or text is refused."""
    bad = ({}, {"Na": 0}, {"Na": exact("1.5")}, {5: 1}, {"Na": True}, {"Xx": 1}, "NaCl", None)
    return all(_refused(lambda b=b: kopp_sum(b), "symbols") for b in bad) and all(
        _refused(lambda b=b: neumann_sum(b), "symbols") for b in bad
    )


@theorem
def the_sum_of_solid_elements_refuses_gases_and_says_what_to_use():
    """Oxygen and chlorine are no solids at 298 K, so Neumann's sum for NaCl is refused."""
    return _refused(lambda: neumann_sum({"Na": 1, "Cl": 1}), "Cl", "kopp_sum") and _refused(
        lambda: kopp_atom(5), "symbol"
    )


@theorem
def the_law_refuses_a_heat_of_the_wrong_kind_and_the_range_does_not_raise():
    """Text, None, True, a length, zero and a negative number are refused; the range says no."""
    heat, parts, temperature, debye = _case("NaCl")
    wrong = ("NaCl", None, True, quantity("1 m"), quantity("0 J/mol/K"), -heat)
    return (
        all(_refused(lambda w=w: neumann_kopp(w, parts, temperature, debye), "heat") for w in wrong)
        and all(
            _refused(lambda w=w: neumann_kopp(heat, w, temperature, debye), "heat")
            for w in (None, "x", [], [quantity("1 m")], [True], [-parts[0]])
        )
        and not any(
            neumann_kopp.applies(heat, parts, t, debye)
            for t in (None, "298 K", True, quantity("1 m"), quantity("0 K"), -temperature)
        )
        and not any(
            neumann_kopp.applies(heat, parts, temperature, d)
            for d in (None, "321 K", True, quantity("1 m"))
        )
    )


@theorem
def kopp_is_much_the_same_as_dulong_and_petit_for_the_heavy_ones():
    """Kopp's 26 for a heavy atom is 3R within 5%, which is what Dulong and Petit say."""
    return abs(kopp_atom("Pb") / (3 * _R) - 1) < exact("0.05")


# Why: in a warm solid every swing holds the same, whatever the atoms are.


def _add_up_the_quanta(light, heavy, stiffness, temperature):
    """Add the quanta of every wave on a chain of 8 cells of two kinds of atoms, in 3 directions.

    Waves have the frequencies of the chain of alternating atoms: 8 acoustic and 8 optical ones,
    at wavenumbers in the middle of eight equal parts of half the zone, so that none is a
    motion of the whole chain. Each swing holds R times x^2 e^x / (e^x - 1)^2 per mole, with x
    its energy over kT. The result is the heat per mole of atoms. Nothing here assumes 3R.
    """
    cells = 8
    cell = quantity("1 m")
    total = exact(0)
    for j in range(cells):
        q = pi * (2 * j + 1) / (4 * cells * cell)
        for optical in (False, True):
            omega = _atoms.diatomic_frequency(light, heavy, stiffness, cell, q, optical)
            x = _hbar * omega / (_k * temperature)
            total += x**2 * exp(x) / (exp(x) - 1) ** 2
    return 3 * _R * total / (2 * cells)


_kg, _spring = quantity("1 kg"), quantity("1 N/m")


def _above_zero(light, heavy, stiffness, temperature):
    """The masses, the stiffness and the temperature are quantities of the right kind above zero."""
    return (
        all(_is(v, u) for v, u in ((light, _kg), (heavy, _kg), (stiffness, _spring)))
        and _is(temperature, _K)
        and all(middle(v) > 0 * middle(v) for v in (light, heavy, stiffness, temperature))
    )


def _top_temperature(light, heavy, stiffness):
    """The temperature of the fastest swing, hbar times its frequency over k."""
    omega = sqrt(2 * stiffness * (1 / light + 1 / heavy))
    return _hbar * omega / _k


def _hot(light, heavy, stiffness, temperature):
    """The temperature is at least twice that of the fastest swing."""
    return _above_zero(light, heavy, stiffness, temperature) and middle(temperature) >= 2 * middle(
        _top_temperature(light, heavy, stiffness)
    )


_A = quantity("1 g/mol") / _constants.avogadro
_N = quantity("1 N/m")


@reduction(
    of=_add_up_the_quanta,
    when=_hot,
    tried=[
        (23 * _A, 35 * _A, 10 * _N, quantity("500 K")),
        (23 * _A, 35 * _A, 10 * _N, quantity("1000 K")),
        (16 * _A, 24 * _A, 30 * _N, quantity("940 K")),
        (16 * _A, 200 * _A, 30 * _N, quantity("1200 K")),
    ],
    within=exact("0.011"),
)
def warm_atoms_hold_3r(light, heavy, stiffness, temperature):
    """Once the temperature is twice that of the fastest swing, a mole of atoms holds 3R.

    Every swing then holds about k, and each atom has three, whatever its mass and whatever its
    bonds. This is why the heat of a compound is a sum over its atoms. Approximate: the swings
    hold slightly less than k, by about x^2 / 12 for a swing of energy x kT. At the edge of the
    range the chain as a whole is 1.04% short, and 0.46% at 1.5 times that temperature.
    """
    if not _above_zero(light, heavy, stiffness, temperature):
        raise ChemError("give masses, a stiffness and a temperature above zero")
    return 3 * _R


@theorem
def a_light_stiff_chain_is_far_from_3r_when_cold():
    """At a fifth of the temperature of its fastest swing the chain holds under half of 3R."""
    light, heavy, stiffness = 16 * _A, 24 * _A, 30 * _N
    cold = _top_temperature(light, heavy, stiffness) / 5
    return not warm_atoms_hold_3r.applies(light, heavy, stiffness, cold) and warm_atoms_hold_3r.gap(
        light, heavy, stiffness, cold
    ) > exact("0.5")


@theorem
def just_below_the_edge_the_formula_is_off_by_more_than_its_bound():
    """At 1.5 times the temperature of the fastest swing the range says no, and 3R is 1.5% off."""
    light, heavy, stiffness = 16 * _A, 24 * _A, 30 * _N
    warm = _top_temperature(light, heavy, stiffness) * exact("1.5")
    return not warm_atoms_hold_3r.applies(light, heavy, stiffness, warm) and warm_atoms_hold_3r.gap(
        light, heavy, stiffness, warm
    ) > exact("0.015")


@theorem
def one_formula_serves_atoms_of_very_different_mass():
    """A chain of 16 and 200 holds as much as one of 23 and 35 in the same warm range."""
    a = warm_atoms_hold_3r.raw(23 * _A, 35 * _A, 10 * _N, quantity("1000 K"))
    b = warm_atoms_hold_3r.raw(16 * _A, 200 * _A, 30 * _N, quantity("1200 K"))
    return abs(a / b - 1) < exact("0.02")


# Ties to Debye.


@theorem
def debye_says_why_magnesia_and_sapphire_fall_short_of_3r_per_atom():
    """With their Debye temperatures, per atom MgO and Al2O3 hold under 0.8 of 3R, as measured.

    The measured heat per atom is 0.74 and 0.63 of 3R. Debye's curve gives 0.63 and 0.61.
    """
    result = True
    for name in ("MgO", "Al2O3"):
        atoms, heat, debye = _SOLIDS[name]
        n = sum(atoms.values())
        debye_heat = _atoms.debye_heat_capacity(_room, debye)
        result = result and heat / n < exact("0.8") * 3 * _R and debye_heat < exact("0.8") * 3 * _R
    return result


@theorem
def debye_curve_lies_below_the_measured_heat_by_3_to_15_percent_for_four_solids():
    """Debye's curve times the atoms is below the measured heat by 3.5% to 14.5%, for four solids.

    The largest is MgO, where one Debye temperature fits the whole curve less well. Part of the gap
    is that Debye's curve is the heat at constant volume and the table gives it at constant
    pressure, which is a few percent more for these solids; its size was not measured here.
    """
    result = True
    for name in ("NaCl", "CaF2", "Al2O3", "MgO"):
        atoms, heat, debye = _SOLIDS[name]
        n = sum(atoms.values())
        ratio = _atoms.debye_heat_capacity(_room, debye) * n / heat
        result = result and ratio < 1 and ratio > exact("0.85")
    return result
