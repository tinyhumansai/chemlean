"""Things dissolved in water: Henry, Raoult, solubility products, and the colligative properties.

A solute lowers the chemical potential of its solvent, and that one fact gives the lowered vapour
pressure, the raised boiling point, the lowered freezing point, and osmotic pressure. The
formulas for these are held against a count of the ways to arrange solute and solvent. Ions
shield one another, which the Debye-Hueckel law says in the dilute limit and which the rest
breaks down beyond.
"""

from math import comb as _comb

from chemlean import *

_constants = use("constants")
_equilibrium = use("equilibrium")
_phases = use("phases")
_thermodynamics = use("thermodynamics")

_R = _constants.gas_constant
_ROOM = quantity("298.15 K")
_ATMOSPHERE = quantity("1 atm")
_STANDARD = quantity("1 mol/L")
_GRAM_PER_MOLE = quantity("1 g/mol")
_NONE = quantity("0 mol/L")

# Water at 25 degrees Celsius. The density is from the NIST tables of IAPWS-95, NISTIR 5078,
# Table 1. The relative permittivity is from Fernandez et al., J. Phys. Chem. Ref. Data 26, 1125
# (1997), Table 7: 78.41 at 298.14 K and 0.1 MPa, where four earlier formulations gave 78.38 to
# 78.47. The bound covers that spread.
_WATER_DENSITY = quantity("997.00 kg/m^3")
_PERMITTIVITY = measured("78.41(3)", "Fernandez et al. 1997, Table 7")

# Heats of fusion: water from OpenStax, Chemistry 2e, section 10.3; benzene from the NIST
# Chemistry WebBook (Domalski and Hearing 1996). Benzene's heat of boiling at its boiling point
# is from OpenStax, Chemistry 2e, example 10.8.
_FUSION = {water: quantity("6.01 kJ/mol"), benzene: quantity("9.87 kJ/mol")}
_BOILING = {benzene: quantity("30.8 kJ/mol")}


def _of(table, solvent):
    for known, found in table.items():
        if known == solvent:
            return found
    raise ChemError(f"{solvent} is not listed: use water or benzene")


def _molar_mass(solvent):
    return mass(solvent) * _GRAM_PER_MOLE


# Vapour pressure.


def _mostly_solvent(solution_pressure, pure_pressure, solvent_fraction):
    """The solvent is more than nine tenths of the molecules."""
    return solvent_fraction > exact("9/10")


@law(when=_mostly_solvent)
def raoult(solution_pressure, pure_pressure, solvent_fraction):
    """A solvent's vapour pressure falls in proportion to its share of the molecules.

    Approximate: the lowering is right to a fifth. It treats solute and solvent as alike in how
    they pull on each other, so it fails for strongly interacting mixtures.
    """
    lowering = pure_pressure - solvent_fraction * pure_pressure
    return abs(pure_pressure - solution_pressure - lowering) < lowering / 5


def boiling_point_of_solution(solute_per_kg, solvent=water):
    """The temperature at which a solution of a nonvolatile solute boils at one atmosphere.

    The solution boils when its vapour pressure, by Raoult's law, reaches the atmosphere.
    """
    moles = 1 / _molar_mass(solvent).to("kg/mol")
    share = moles / (moles + solute_per_kg.to("mol/kg"))
    return _phases.boiling_point(_ATMOSPHERE / share, solvent)


def boiling_constant(solvent):
    """The rise in boiling point per mole of solute per kilogram: R T^2 M / (heat of boiling)."""
    known = _phases.points(solvent)
    heat = known.boiling_heat if solvent == water else _of(_BOILING, solvent)
    return _R * known.boils**2 * _molar_mass(solvent) / heat


def freezing_constant(solvent):
    """The drop in freezing point per mole of solute per kilogram: R T^2 M / (heat of fusion)."""
    return _R * _phases.points(solvent).melts ** 2 * _molar_mass(solvent) / _of(_FUSION, solvent)


# Counting arrangements.


def _counted_ratio(solvents, solutes):
    """How many more arrangements there are on a lattice with one more solvent molecule.

    Put `solvents` solvent molecules and `solutes` solute molecules on sites, one to a site.
    There are `comb(solvents + solutes, solutes)` ways. Taking one solvent molecule away leaves
    fewer, and this is the ratio. Its logarithm, times kT, is the entropy that the molecule gains
    by being in the mix, which lowers its chemical potential.
    """
    return exact(_comb(solvents + solutes, solutes)) / exact(_comb(solvents - 1 + solutes, solutes))


def _solutes_for(share, solvents):
    return round(share * solvents)


def _counted_freezing_drop(solvent, molality):
    """Find where ice and a counted solution have the same chemical potential.

    A lattice of 100,000 solvent molecules holds the solutes (rounded to a whole number). Ice and
    the pure liquid differ in Gibbs energy by their heat of fusion less T times its entropy,
    which `thermodynamics` gives. The liquid in the mix is lower by kT times the log of the count
    ratio. The temperature at which the two meet is found by halving an interval 30 times.
    """
    heat, melts = _of(_FUSION, solvent), _phases.points(solvent).melts
    solvents = 100_000
    solutes = _solutes_for(molality.to("mol/kg") * mass(solvent) / 1000, solvents)
    mixing = log(_counted_ratio(solvents, solutes))
    low, high = melts / 2, melts
    for _ in range(30):
        middle = (low + high) / 2
        ice_to_liquid = _thermodynamics.gibbs_change(heat, middle, heat / melts)
        if ice_to_liquid - _R * middle * mixing > 0 * heat:
            low = middle
        else:
            high = middle
    return melts - (low + high) / 2


def _dilute_solute(solvent, molality):
    """The solute is under 2% of the molecules."""
    return molality.to("mol/kg") * mass(solvent) < 20


@reduction(
    of=_counted_freezing_drop,
    tried=[
        (water, quantity("0.1 mol/kg")),
        (water, quantity("1 mol/kg")),
        (benzene, quantity("0.1 mol/kg")),
        (benzene, quantity("0.25 mol/kg")),
    ],
    within=exact("0.03"),
    when=_dilute_solute,
)
def freezing_drop(solvent, molality):
    """A solute lowers the freezing point in proportion to its molality.

    The constant is R T^2 M / (heat of fusion), so it needs only the solvent. Approximate: the
    counted answer is lower by about 1% in the first 1% of solute, and by a tenth at 12%.
    """
    return freezing_constant(solvent) * molality


def _counted_osmotic_pressure(concentration, temperature):
    """Push pure water through a membrane until its chemical potential matches the solution's.

    The solution is the solute in 100,000 lattice sites of water, with `concentration` per litre
    of water. Pure water at a higher pressure has a chemical potential higher by its molar volume
    times the pressure. The solution's is lower by kT times the log of the count ratio, so the
    pressure that evens them is kT over the molar volume times that log. The density is taken at
    25 degrees Celsius.
    """
    solvents = 100_000
    volume = _molar_mass(water) / _WATER_DENSITY
    solutes = _solutes_for(concentration.to("mol/L") * volume.to("L/mol"), solvents)
    return _R * temperature / volume * log(_counted_ratio(solvents, solutes))


def _dilute_in_water(concentration, temperature):
    """The solute is under 2% of the molecules: under 1.1 mol per litre of water."""
    return concentration.to("mol/L") < exact("1.1")


@reduction(
    of=_counted_osmotic_pressure,
    tried=[
        (quantity("0.1 mol/L"), quantity("273.15 K")),
        (quantity("0.5 mol/L"), quantity("310 K")),
        (quantity("1 mol/L"), quantity("298.15 K")),
    ],
    within=exact("0.03"),
    when=_dilute_in_water,
)
def osmotic_pressure(concentration, temperature):
    """The pressure that stops water crossing a membrane is the solute's, as if it were a gas.

    This is van 't Hoff's c R T, with the concentration taken per litre of the solvent.
    Approximate: the ideal answer runs 1% low in a 0.1 mol/L solution, and 3% low at 1 mol/L.
    """
    return concentration * _R * temperature


def _dilute_osmosis(pressure, concentration, temperature):
    """The solute is under 2% of the molecules: under 1.1 mol per litre of water."""
    return _dilute_in_water(concentration, temperature)


@law(when=_dilute_osmosis)
def van_t_hoff(pressure, concentration, temperature):
    """The osmotic pressure of a dilute solution is c R T, with c per litre of solvent.

    Approximate: to an eighth. Sugar in water measured 3% above it at 0.3 mol/kg and 10% above
    at 1 mol/kg, because sugar and water molecules are not alike.
    """
    ideal = osmotic_pressure(concentration, temperature)
    return abs(pressure - ideal) < ideal / 8


# Gases and salts in water.


def _dilute_gas(concentration, pressure, constant):
    """The dissolved gas is under 0.1 mol/L, which is under 0.2% of the molecules."""
    return concentration < quantity("0.1 mol/L")


@law(when=_dilute_gas)
def henry(concentration, pressure, constant):
    """The amount of a gas that dissolves is in proportion to its pressure above the liquid.

    Approximate: to a twentieth. It fails if the gas reacts with the solvent, as ammonia does.
    """
    return abs(concentration - constant * pressure) < concentration / 20


def _dilute_ions(r, concentrations, ksp):
    """The ionic strength is under 0.01 mol/L, where concentrations stand in for activities."""
    strength = sum(c * charge(s) ** 2 for s, c in concentrations.items()) / 2
    return strength < quantity("0.01 mol/L")


@law(when=_dilute_ions)
def solubility_product(r, concentrations, ksp):
    """In a saturated solution, the ion product of a sparingly soluble salt is its constant.

    Pass the salt dissolving, and give the solid a concentration of 1 mol/L, since a pure solid
    has no say. Approximate: to a fifth, because it uses concentrations and not activities.
    """
    quotient = _equilibrium.reaction_quotient(r, concentrations)
    return abs(quotient / ksp - 1) < exact("1/5")


def solubility(ksp, cations, anions, added=_NONE):
    """How much of a salt dissolves, in mol/L, when some of its anion is already there.

    Each formula unit gives `cations` and `anions` ions. This halves an interval 40 times to
    solve (cations s)^cations (anions s + added)^anions = ksp.
    """
    extra, low, high = added.to("mol/L"), exact(0), exact(1)
    for _ in range(40):
        middle = (low + high) / 2
        if (cations * middle) ** cations * (anions * middle + extra) ** anions < ksp:
            low = middle
        else:
            high = middle
    return (low + high) / 2 * _STANDARD


def _dilute_salt(dissolved, ksp, cations, anions, added):
    """The ionic strength, with the added salt and its partner ion, is under 0.01 mol/L."""
    return (cations * dissolved + anions * dissolved + 2 * added) / 2 < quantity("0.01 mol/L")


@law(when=_dilute_salt)
def common_ion_effect(dissolved, ksp, cations, anions, added):
    """A salt dissolves less in water that already holds one of its ions.

    The ion product still equals the constant, so the new ions must come out of the old ones.
    Approximate: to a tenth.
    """
    expected = solubility(ksp, cations, anions, added)
    return abs(dissolved - expected) < expected / 10


# Ions shielding one another.


def _bjerrum_length():
    """How near two charges can come before their repulsion equals the thermal energy."""
    return _constants.elementary_charge**2 / (
        4 * pi * _constants.vacuum_permittivity * _PERMITTIVITY * _constants.boltzmann * _ROOM
    )


def activity_coefficient(ionic_strength, z_plus, z_minus):
    """The mean activity coefficient of a salt in water at 25 degrees (Debye-Hueckel).

    Each ion gathers a cloud of opposite charge about it, of thickness 1/kappa, with
    kappa^2 = 8 pi (Bjerrum length) N_A (density) (ionic strength). The cloud lowers the ion's
    energy by (charge product) (Bjerrum length) kappa / 2, in units of kT.
    """
    kappa = sqrt(8 * pi * _bjerrum_length() * _constants.avogadro * _WATER_DENSITY * ionic_strength)
    return exp(-abs(z_plus * z_minus) * _bjerrum_length() * kappa / 2)


def _dilute_electrolyte(gamma, ionic_strength, z_plus, z_minus):
    """The ionic strength is at most 0.01 mol/kg."""
    return ionic_strength <= quantity("0.01 mol/kg")


@law(when=_dilute_electrolyte)
def debye_hueckel(gamma, ionic_strength, z_plus, z_minus):
    """Ions in a very dilute solution are less active than their concentration says.

    Approximate: to 2% below 0.01 mol/kg. Above it, the cloud around each ion is no longer small
    next to the ion, and the law reads 11% low for sodium chloride at 0.1 mol/kg.
    """
    expected = activity_coefficient(ionic_strength, z_plus, z_minus)
    return abs(gamma - expected) < expected / 50


# Claims.

_PURE_VAPOUR = quantity("3169.9 Pa")  # water at 25 C, NISTIR 5078, Table 1


@theorem
def a_solute_lowers_the_vapour_pressure_by_its_share():
    """One mole in a kilogram of water leaves 98.2% of the molecules, so 56 Pa less at 25 C."""
    share = 1 / (1 + _molar_mass(water).to("kg/mol"))
    right = _PURE_VAPOUR * share
    return (
        raoult(right, _PURE_VAPOUR, share)
        and not raoult(_PURE_VAPOUR - 2 * (_PURE_VAPOUR - right), _PURE_VAPOUR, share)
        and not raoult(_PURE_VAPOUR, _PURE_VAPOUR, share)
        and not raoult.applies(_PURE_VAPOUR / 2, _PURE_VAPOUR, exact("1/2"))
    )


@theorem
def the_solution_boils_where_its_vapour_pressure_meets_the_atmosphere():
    """With `phases`: at the new boiling point, Raoult's law gives one atmosphere."""
    molal = quantity("1 mol/kg")
    hotter = boiling_point_of_solution(molal)
    share = 1 / (1 + _molar_mass(water).to("kg/mol"))
    return raoult(_ATMOSPHERE, _phases.vapour_pressure(hotter, water), share) and not raoult(
        _ATMOSPHERE, _phases.vapour_pressure(quantity("373.15 K"), water), share
    )


@theorem
def water_boils_half_a_degree_higher_per_mole_per_kilogram():
    """Measured: Kb = 0.512 K kg/mol, OpenStax, Chemistry 2e, table 11.2."""
    measured_constant = measured("512(1)e-3 K kg mol^-1", "OpenStax Chemistry 2e, table 11.2")
    rise = boiling_point_of_solution(quantity("1 mol/kg")) - quantity("373.15 K")
    return abs(rise - measured_constant * quantity("1 mol/kg")) < quantity("0.01 K") and abs(
        boiling_constant(water) - measured_constant
    ) < quantity("0.01 K kg mol^-1")


@theorem
def freezing_constants_follow_from_the_heat_of_fusion():
    """Measured: Kf is 1.86 for water and 5.12 for benzene, OpenStax Chemistry 2e, table 11.2.

    The heats are calorimetric, so the constants are not worked backwards.
    """
    water_kf = measured("186(1)e-2 K kg mol^-1", "OpenStax Chemistry 2e, table 11.2")
    benzene_kf = measured("512(1)e-2 K kg mol^-1", "OpenStax Chemistry 2e, table 11.2")
    return agrees(freezing_constant(water), water_kf) and agrees(
        freezing_constant(benzene), benzene_kf
    )


@theorem
def benzene_boils_four_percent_less_than_its_heat_says():
    """Table 11.2 gives Kb = 2.53, and the heat of boiling at its boiling point gives 2.63.

    The two heats disagree between sources (the NIST Chemistry WebBook lists 30.7 to 33.9 kJ/mol),
    so this is the size of the gap and not a claim that either is right.
    """
    table = measured("253(1)e-2 K kg mol^-1", "OpenStax Chemistry 2e, table 11.2")
    ratio = boiling_constant(benzene) / table
    return exact("1.02") < ratio < exact("1.06")


@theorem
def seawater_freezes_a_tenth_less_than_ideal():
    """Counting every ion of seawater (1.160581 mol/kg, IAPWS 2008, table 1) gives 2.12 K.

    The measured drop is 1.922 K at practical salinity 35 (UNESCO technical paper 44, Fofonoff
    and Millard 1983, via KCl-normalised seawater). Ions pull on one another, and the
    Debye-Hueckel law is far out of range: the ionic strength is at least half the molality.
    """
    ideal = freezing_drop.raw(water, quantity("1.160581 mol/kg"))
    drop = measured("1922(1)e-3 K", "UNESCO technical paper 44, 1983, p. 29")
    return (
        exact("1.05") * drop < ideal < exact("1.15") * drop
        and not freezing_drop.applies(water, quantity("1.160581 mol/kg"))
        and not debye_hueckel.applies(exact("0.9"), quantity("0.58 mol/kg"), 1, 1)
    )


@theorem
def the_formulas_are_exact_enough_for_a_tenth_molal_solution():
    return abs(freezing_drop(water, quantity("0.1 mol/kg")) - quantity("0.186 K")) < quantity(
        "0.001 K"
    ) and abs(freezing_drop.gap(water, quantity("5 mol/kg")) - 1) > exact("1/10")


_COLD = quantity("273.15 K")
_WATER_AT_0 = quantity("999.79 kg/m^3")  # NISTIR 5078, Table 1


def _sugar(grams_per_100g, atmospheres):
    """Sucrose in water: Berkeley and Hartley's direct osmotic pressure, and the ideal one."""
    molality = exact(grams_per_100g) * 10 / mass(sucrose) * quantity("1 mol/kg")
    return measured(atmospheres, "Berkeley and Hartley 1916, table III"), molality * _WATER_AT_0


@theorem
def sugar_water_follows_van_t_hoff_when_dilute_and_then_departs():
    """Measured at 0 C, Proc. R. Soc. A 92, 477 (1916), table III, the apparatus kept in ice.

    Sucrose is 3.39 to 34 g per 100 g of water. The ideal pressure is 0.4% low at the first point
    and 10% low at the last, which `van_t_hoff` accepts only to an eighth.
    """
    rows = [
        ("3.3927", "223(1)e-2 atm"),
        ("10.184", "685(1)e-2 atm"),
        ("20.525", "1421(1)e-2 atm"),
        ("30.608", "2187(1)e-2 atm"),
        ("33.945", "2455(1)e-2 atm"),
    ]
    pairs = [_sugar(*row) for row in rows]
    ratios = [p / osmotic_pressure(c, _COLD) for p, c in pairs]
    return (
        all(van_t_hoff(p, c, _COLD) for p, c in pairs)
        and abs(ratios[0] - 1) < exact("3/100")
        and ratios[-1] > exact("21/20")
        and not van_t_hoff(pairs[0][0] / 2, pairs[0][1], _COLD)
        and not van_t_hoff.applies(pairs[0][0], 2 * _STANDARD, _COLD)
    )


@theorem
def oxygen_in_water_follows_henry_and_dalton():
    """Air-saturated water at 20 C and one atmosphere holds 9.1 mg/L of oxygen.

    Measured: USGS TWRI 9-A6, section 6.2, table 6.2-6 (Weiss 1970), 9.1 mg/L. Henry's constant is
    1.38 mmol/L at 101.3 kPa of oxygen, OpenStax Chemistry 2e, example 11.1. Dry air is 20.946%
    oxygen (NIST, Jones 1978), and the water vapour above the water is 2.3393 kPa, NISTIR 5078.
    """
    constant = measured("1.380(5)e-3 mol/L", "OpenStax Chemistry 2e, example 11.1") / quantity(
        "101.3 kPa"
    )
    pressure = exact("0.20946") * (quantity("101.325 kPa") - quantity("2.3393 kPa"))
    dissolved = constant * pressure
    in_air = dissolved * _molar_mass(oxygen)
    saturated = measured("91(1)e-1 mg/L", "USGS TWRI 9-A6, table 6.2-6")
    return (
        henry(dissolved, pressure, constant)
        and agrees(in_air, saturated)
        and not henry(2 * dissolved, pressure, constant)
        and not henry.applies(quantity("0.5 mol/L"), quantity("1 atm"), constant)
    )


_silver_chloride, _silver, _chloride = molecule(Ag + Cl), ion(Ag, 1), ion(Cl, -1)
_lead_chloride, _lead = molecule(Pb + Cl * 2), ion(Pb, 2)
_dissolve_silver_chloride = reaction(_silver_chloride >> _silver + _chloride)
_dissolve_lead_chloride = reaction(_lead_chloride >> _lead + 2 * _chloride)

# Standard Gibbs energies of formation, 25 C, OpenStax Chemistry 2e, appendix G.
_FORMATION = {
    _silver_chloride: quantity("-109.8 kJ/mol"),
    _silver: quantity("77.11 kJ/mol"),
    _chloride: quantity("-131.2 kJ/mol"),
    _lead_chloride: quantity("-314.1 kJ/mol"),
    _lead: quantity("-24.43 kJ/mol"),
}


def _constant_from_gibbs(r):
    energy = _thermodynamics.reaction_enthalpy(r, _FORMATION)
    return _thermodynamics.equilibrium_constant(energy, _ROOM)


@theorem
def thermochemistry_gives_the_solubility_products():
    """Measured: Ksp of AgCl is 1.6e-10 and of PbCl2 is 1.6e-5, OpenStax Chemistry 2e, appendix J.

    Gibbs energies of formation give 1.75e-10 and 1.67e-5. The table value for silver chloride
    is 9% below, and other tables list it near 1.8e-10, so this is as close as the data go.
    """
    silver = measured("160(2)e-12", "OpenStax Chemistry 2e, appendix J")
    lead = measured("160(2)e-7", "OpenStax Chemistry 2e, appendix J")
    from_silver = _constant_from_gibbs(_dissolve_silver_chloride)
    from_lead = _constant_from_gibbs(_dissolve_lead_chloride)
    return abs(from_silver - silver) < silver / 8 and abs(from_lead - lead) < lead / 8


@theorem
def a_saturated_silver_chloride_solution_obeys_its_product():
    """It holds 1.3e-5 mol/L of each ion, and one with ten times as much silver does not."""
    root = solubility(exact("16/100000000000"), 1, 1)
    full = {_silver_chloride: _STANDARD, _silver: root, _chloride: root}
    rich = {_silver_chloride: _STANDARD, _silver: 10 * root, _chloride: root}
    constant = exact("16/100000000000")
    return (
        solubility_product(_dissolve_silver_chloride, full, constant)
        and not solubility_product(_dissolve_silver_chloride, rich, constant)
        and abs(root - quantity("1.265e-5 mol/L")) < quantity("0.001e-5 mol/L")
    )


@theorem
def lead_chloride_is_too_concentrated_for_concentrations():
    """Saturated PbCl2 has an ionic strength near 0.05 mol/L, outside the range of the law."""
    root = solubility(exact("16/100000"), 1, 2)
    full = {_lead_chloride: _STANDARD, _lead: root, _chloride: 2 * root}
    return not solubility_product.applies(_dissolve_lead_chloride, full, exact("16/100000"))


@theorem
def salt_already_in_the_water_cuts_the_solubility():
    """With 0.005 mol/L of chloride, silver chloride dissolves 400 times less."""
    constant, salt = exact("16/100000000000"), quantity("0.005 mol/L")
    closed_form = (sqrt(salt**2 + 4 * constant * _STANDARD**2) - salt) / 2
    pure = solubility(constant, 1, 1)
    return (
        common_ion_effect(closed_form, constant, 1, 1, salt)
        and not common_ion_effect(pure, constant, 1, 1, salt)
        and not common_ion_effect.applies(closed_form, constant, 1, 1, quantity("0.1 mol/L"))
        and pure / closed_form > 300
    )


@theorem
def sodium_chloride_follows_the_limiting_law_when_dilute():
    """Measured mean activity coefficients at 25 C, CRC Handbook, 93rd ed., after Hamer and Wu.

    That is the Journal of Physical and Chemical Reference Data 1, 1047 (1972). The law is within
    2% from 0.001 to 0.01 mol/kg, and 11% off at 0.1 mol/kg, which it refuses.
    """
    rows = {"0.001": "965(1)e-3", "0.005": "928(1)e-3", "0.01": "903(1)e-3"}
    close = all(
        debye_hueckel(measured(gamma, "CRC Handbook, NaCl table"), quantity(f"{m} mol/kg"), 1, 1)
        for m, gamma in rows.items()
    )
    tenth = measured("779(1)e-3", "CRC Handbook, NaCl table")
    law = activity_coefficient(quantity("0.1 mol/kg"), 1, 1)
    return (
        close
        and not debye_hueckel.applies(tenth, quantity("0.1 mol/kg"), 1, 1)
        and exact("0.10") < 1 - law / tenth < exact("0.12")
        and not debye_hueckel(exact("0.85"), quantity("0.001 mol/kg"), 1, 1)
    )


@theorem
def doubly_charged_ions_are_shielded_twice_as_hard():
    """Sodium sulfate at 0.001 mol/kg has ionic strength 0.003, and measured 0.886 (CRC).

    One charge on each ion would give 0.963 here, so the charge product matters.
    """
    gamma = measured("886(1)e-3", "CRC Handbook, Na2SO4 table")
    strength = quantity("0.003 mol/kg")
    return debye_hueckel(gamma, strength, 1, 2) and not debye_hueckel(gamma, strength, 1, 1)


@theorem
def the_limiting_slope_matches_the_published_one():
    """The slope of ln(gamma) against the root of the ionic strength is 3 A, with A = 0.39126.

    That value is from Fernandez et al. (1997), table 17, and it is worked out from the same
    permittivity as here. So this checks the arithmetic in the constants and not nature.
    """
    strength = exact("1/1000")
    slope = -log(activity_coefficient(strength * quantity("1 mol/kg"), 1, 1)) / sqrt(strength)
    return abs(slope - 3 * exact("0.39126")) < exact("0.005")
