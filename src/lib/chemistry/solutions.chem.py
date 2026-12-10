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
    return freezing_constant(solvent) * molality.to("mol/kg")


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


@law(when=_dilute_in_water)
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


def solubility(ksp, cations, anions, added=quantity("0 mol/L")):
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
    """The ionic strength of the dissolved ions, and the added ones, is under 0.01 mol/L."""
    return (cations * dissolved + added + anions * dissolved) / 2 < quantity("0.01 mol/L")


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
    kappa = sqrt(
        8
        * pi
        * _bjerrum_length()
        * _constants.avogadro
        * _WATER_DENSITY
        * ionic_strength.to("mol/kg")
        * quantity("1 mol/kg")
        / quantity("1 mol/kg")
    )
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
