"""What the solution, bonding, and spectrum programs refuse, and the cases that used to be wrong."""

import pytest

from chemlean import ChemError, exact, measured, quantity, use

K = quantity("1 K")


def _refused(match: str, ask: object) -> None:
    with pytest.raises(ChemError, match=match):
        ask()  # type: ignore[operator]


@pytest.mark.parametrize("seed", range(1, 7))
def test_the_dice_of_langmuir_stay_within_three_percent_of_the_formula_at_the_edge(
    seed: int,
) -> None:
    """The first gas has half of the landings; 117,000 events keep every seed inside `within`."""
    c = use("catalysts")
    ads = [quantity("2 bar^-1 s^-1")] * 2
    off = [quantity("4 s^-1")] * 2
    bar = [quantity("1 bar")] * 2
    shares = c.shares_covered(ads, off, bar)
    dice = c.share_covered.raw(ads, off, bar, seed=seed)
    assert abs(dice / shares[0].value - 1) < exact("0.03")
    assert c.share_covered.within == exact("0.03")


def test_langmuir_dice_are_refused_where_the_first_gas_has_under_half_of_the_landings() -> None:
    c = use("catalysts")
    quarter = (
        [quantity("2 bar^-1 s^-1"), quantity("6 bar^-1 s^-1")],
        [quantity("4 s^-1"), quantity("2 s^-1")],
        [quantity("1 bar"), quantity("1 bar")],
    )
    assert not c.share_covered.applies(*quarter)


def test_the_brusselator_needs_a_feed_above_zero() -> None:
    c = use("catalysts")
    _refused("above zero", lambda: c.steady_point(exact(0), exact(1)))
    _refused("above zero", lambda: c.swing(exact(-1), exact(3)))
    one, three = exact(1), exact(3)
    assert not c.sustained_swing.applies(-one, three, one, three)
    assert not c.sustained_swing(one, three, -one, one)


def test_a_negative_distance_is_refused_by_the_weak_pulls() -> None:
    w = use("weak_attractions")
    sigma, eps = quantity("0.335 nm"), quantity("2e-21 J")
    _refused("sigma must be above zero", lambda: w.lennard_jones_energy(eps, 0 * sigma, sigma))
    _refused("distance must be above zero", lambda: w.lennard_jones_energy(eps, sigma, -sigma))
    _refused(
        "temperature must be above zero",
        lambda: w.keesom_c6(quantity("1 C m"), quantity("1 C m"), 0 * K),
    )


def test_the_bent_atom_formula_needs_25_gaps_of_distance() -> None:
    """At 0.2 nm the raw side was 1.04e-3 away, over its `within` of 1e-3."""
    w = use("weak_attractions")
    p = 2 * exact("1e-21") / 299792458 * quantity("1 C m")
    a = quantity("1.5e-30 m^3")
    assert not w.debye_induction.applies(p, a, quantity("0.2 nm"))
    assert w.debye_induction.applies(p, a, quantity("0.2501 nm"))
    assert w.debye_induction.gap(p, a, quantity("0.2501 nm")).value < exact("0.001")


def test_a_small_molality_is_counted_without_rounding_the_solute_to_whole_molecules() -> None:
    """At 0.001 mol/kg the lattice held 1.8 solutes, rounded to 2, and the gap was 2.4%."""
    s = use("solutions")
    assert s.freezing_drop.gap(s.water, quantity("0.001 mol/kg")).value < exact("0.001")
    assert s.osmotic_pressure.gap(quantity("0.001 mol/L"), quantity("350 K")).value < exact("0.001")


def test_a_negative_amount_of_solute_or_a_fraction_over_one_is_refused() -> None:
    s = use("solutions")
    _refused("below zero", lambda: s.freezing_drop.formula(s.water, quantity("-1 mol/kg")))
    _refused("above zero", lambda: s.osmotic_pressure.formula(quantity("1 mol/L"), -300 * K))
    _refused("above zero", lambda: s.solubility(quantity("0"), 1, 1))
    _refused("below zero", lambda: s.activity_coefficient(quantity("-0.001 mol/kg"), 1, 1))
    assert not s.raoult.applies(quantity("3000 Pa"), quantity("3000 Pa"), exact("11/10"))


def test_a_reaction_cannot_be_added_zero_times_and_no_electrons_gives_no_voltage() -> None:
    o = use("oxidation")
    _refused("at least 1", lambda: o.voltage_from_gibbs(0, quantity("-100 kJ/mol")))
    _refused(
        "at least 1",
        lambda: o.add_reactions(o.half_reaction("Cu2+/Cu"), o.half_reaction("Zn2+/Zn"), 0, 1),
    )


def test_the_strongest_line_is_not_offered_where_the_61_levels_cannot_hold_it() -> None:
    """At 8000 times hcB the peak is past J = 60 and the raw side ran off its table."""
    m = use("molecular_spectra")
    b = m.co_turn
    k = use("constants")
    hot = 8000 * k.planck * k.speed_of_light * b / k.boltzmann
    assert not m.strongest_line.applies(b, hot)
    assert not m.strongest_line.applies(-b, quantity("300 K"))
    assert not m.strongest_line.applies(b, -quantity("300 K"))


def test_a_turn_number_must_be_a_whole_number_from_zero() -> None:
    m = use("molecular_spectra")
    _refused(
        "J must be",
        lambda: m.rotation_lines_are_two_b_apart(m.co_turn, m.co_turn, m.co_stretch, -1),
    )
    _refused("J must be", lambda: m.rotor_level(m.co_turn, m.co_stretch, exact("1/2")))
    _refused("above zero", lambda: m.well_depth(m.co_swing, 0 * m.co_anharmonic))


def test_a_born_exponent_of_one_and_an_unknown_salt_are_refused() -> None:
    i = use("ionic_crystals")
    pm = quantity("282 pm")
    _refused("above 1", lambda: i.allowed_gap(1))
    _refused("above 1", lambda: i.born_lande_energy(i.rock_salt_madelung, 1, 1, pm, 0))
    _refused("must be under", lambda: i.born_mayer_energy(i.rock_salt_madelung, 1, 1, pm, pm))
    _refused("not one of the salts", lambda: i.radius_ratio_rule("NaI3"))
    _refused("at least 1", lambda: i.naive_sum(0))


def test_eleven_d_electrons_and_an_unknown_ligand_are_refused() -> None:
    c = use("metal_complexes")
    gap, pairing = quantity("20000 m^-1"), quantity("15000 m^-1")
    _refused("0 to 10", lambda: c.ground_filling("octahedral", 11, gap, pairing))
    _refused("0 to 10", lambda: c.ground_filling("octahedral", -1, gap, pairing))
    _refused("must be above zero", lambda: c.ground_filling("octahedral", 5, -gap, pairing))
    _refused("unknown arrangement", lambda: c.ground_filling("cubic", 5, gap, pairing))


def _p():
    return quantity("3169.9 Pa")


def test_a_pure_solvent_obeys_raoult_with_nothing_dissolved() -> None:
    """Both sides of the check were 0 and the test was 0 < 0."""
    s = use("solutions")
    p = _p()
    assert s.raoult.applies(p, p, exact(1))
    assert s.raoult(p, p, exact(1))
    assert not s.raoult(p, p, exact("98/100"))


def test_solubility_finds_constants_far_below_and_above_one() -> None:
    """The halving began at 1 mol/L and ended after 40 steps, so it saw only 1e-12 and up."""
    s = use("solutions")
    tiny = s.solubility(exact("1e-38"), 1, 1) / quantity("1 mol/L")
    big = s.solubility(exact(100), 1, 1) / quantity("1 mol/L")
    assert abs(tiny / exact("1e-19") - 1) < exact("1e-9")
    assert abs(big / 10 - 1) < exact("1e-9")
    lead = s.solubility(exact("1e-30"), 1, 2) / quantity("1 mol/L")  # 4 s^3 = 1e-30
    assert abs(lead / exact("6.2996052494743658e-11") - 1) < exact("1e-9")


def _silver_chloride_in_salt(extra: str):
    """Silver chloride dissolving in a solution of KBr that sets the ionic strength."""
    from chemlean import Ag, Br, Cl, K, ion, molecule, reaction

    chloride, silver = ion(Cl, -1), ion(Ag, 1)
    salt = molecule(Ag + Cl)
    r = reaction(salt >> silver + chloride)
    one = quantity("1 mol/L")
    background = quantity(extra + " mol/L")
    return r, salt, silver, chloride, {ion(K, 1): background, ion(Br, -1): background}, one


@pytest.mark.parametrize("strength", ["0.0099", "0.0065", "0.0099"])
def test_the_solubility_product_is_not_offered_where_activities_are_over_a_fifth_away(
    strength: str,
) -> None:
    """By the program's own activity coefficient, AgCl is 18% off at 0.005 and 26% at 0.0099."""
    s = use("solutions")
    r, salt, silver, chloride, others, one = _silver_chloride_in_salt(strength)
    ksp = measured("160(2)e-12", "test")
    root = s.solubility(exact("16/100000000000") * exact("1.26"), 1, 1)
    concentrations = {salt: one, silver: root, chloride: root, **others}
    assert not s.solubility_product.applies(r, concentrations, ksp)


def test_the_solubility_product_holds_to_a_fifth_where_it_is_offered() -> None:
    s = use("solutions")
    r, salt, silver, chloride, others, one = _silver_chloride_in_salt("0.005")
    ksp = measured("160(2)e-12", "test")
    # Saturated at activity: the ion product is Ksp over gamma squared, 1.18 times Ksp here.
    root = s.solubility(exact("16/100000000000") * exact("1.18"), 1, 1)
    concentrations = {salt: one, silver: root, chloride: root, **others}
    assert s.solubility_product.applies(r, concentrations, ksp)
    assert s.solubility_product(r, concentrations, ksp)


def test_the_common_ion_effect_is_not_offered_where_activities_are_over_a_tenth_away() -> None:
    """With 0.003 mol/L of chloride, 1/gamma^2 is 13.7% above 1, and the claim is a tenth."""
    s = use("solutions")
    ksp, added = exact("16/100000000000"), quantity("0.003 mol/L")
    dissolved = s.solubility(ksp, 1, 1, added)
    assert not s.common_ion_effect.applies(dissolved, ksp, 1, 1, added, 1, 1)
    assert s.common_ion_effect.applies(dissolved, ksp, 1, 1, quantity("0.001 mol/L"), 1, 1)


def test_the_common_ion_effect_counts_the_charges_of_its_ions() -> None:
    """Ions of charge two make the cloud stronger, so the same amount of salt is further out."""
    s = use("solutions")
    ksp, added = exact("1e-10"), quantity("0.001 mol/L")
    dissolved = s.solubility(ksp, 1, 1, added)
    assert s.common_ion_effect.applies(dissolved, ksp, 1, 1, added, 1, 1)
    assert not s.common_ion_effect.applies(dissolved, ksp, 1, 1, added, 2, 2)


def _enzyme_case(substrate: str, enzyme: str, binds: str, unbinds: str, turns: str) -> tuple:
    return (
        quantity(substrate),
        quantity(enzyme),
        quantity(binds + " L/mol/s"),
        quantity(unbinds + " s^-1"),
        quantity(turns + " s^-1"),
    )


def test_the_enzyme_rate_is_not_offered_where_the_substrate_runs_down_while_it_is_measured() -> None:
    """With kon 1e6, koff 1, kcat 1000 and 1 umol/L of enzyme, the steps were 0.82% from the formula."""
    c = use("catalysts")
    runs_down = _enzyme_case("10 umol/L", "1 umol/L", "1000000", "1", "1000")
    assert not c.turnover_rate.applies(*runs_down)
    assert abs(c.turnover_rate.gap(*runs_down)) > c.turnover_rate.within
    kept = _enzyme_case("10 umol/L", "0.3 umol/L", "1000000", "1", "1000")
    assert c.turnover_rate.applies(*kept)
    assert abs(c.turnover_rate.gap(*kept)) < c.turnover_rate.within
