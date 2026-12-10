"""Acids and bases among carbon compounds: which way a proton goes, which one leaves, and Hammett.

A proton moves from an acid to a base along a curly arrow, and the difference of two measured pKa
values says how far the transfer goes, in one solvent. A molecule with several hydrogens can lose
any of them: the mechanism lists them, and the law takes the one with the lowest measured pKa.
Hammett's relation says that a group on a benzene ring acts alike on benzoic acids and on phenols,
up to a factor that belongs to the reaction. It is held where the group acts only through the ring.
"""

from chemlean import *

_acids = use("acids")
_equilibrium = use("equilibrium")

_REICH = "Reich, pKa tables, organicchemistrydata.org/hansreich/resources/pka (DMSO, page 7; water, page 9)"
_WILLIAMS = "Williams, pKa Data, organicchemistrydata.org/hansreich/resources/pka, pages 7 and 9"
_MOLAR = quantity("1 mol/L")
# The sources give each pKa to its last digit and no uncertainty. One unit of that digit is taken
# as the standard uncertainty, so a bound is three units.


def _log10(x):
    return log(x) / log(10)


class Acid:
    """An acid and its measured pKa. The scale belongs to the solvent it was measured in."""

    def __init__(self, species, pka, solvent):
        """Give the molecule, its pKa made with `measured`, and the name of the solvent."""
        self.species, self.pka, self.solvent = species, pka, solvent


def _ring(group):
    return ring(C(H) - double - C(H) - C(H) - double - C(H) - C(H) - double - C(group))


phenol = molecule(_ring(O - H))
ethoxide = ion(C(H * 3) - C(H * 2) - O(charge=-1))
hydroxide = ion(O(H, charge=-1))
phenoxide = ion(_ring(O(charge=-1)))
acetate = ion(C(H * 3) - C(double - O) - O(charge=-1))
ammonium = ion(N(H * 4, charge=1))
ammonia = molecule(N(H * 3))
phenylacetylene = molecule(_ring(C(triple - C(H))))
hydroxamic = molecule(_ring(C(double - O) - N(H) - O - H))
fluoride, hydrofluoric = ion(F, -1), molecule(F - H)

# Acids in DMSO (Bordwell's scale) and in water, from Reich's tables.
in_dmso = {
    "ethanol": Acid(ethanol, measured("29.8(1)", _REICH), "DMSO"),
    "water": Acid(water, measured("31.4(1)", _REICH), "DMSO"),
    "phenol": Acid(phenol, measured("18.0(1)", _REICH), "DMSO"),
    "acetic acid": Acid(acetic_acid, measured("12.6(1)", _REICH), "DMSO"),
    "ammonium": Acid(ammonium, measured("10.5(1)", _REICH), "DMSO"),
    "acetone": Acid(acetone, measured("26.5(1)", _REICH), "DMSO"),
    "phenylacetylene": Acid(phenylacetylene, measured("28.8(1)", _REICH), "DMSO"),
}
# Water as an acid is 14.0 here: the constant of H+ times OH-, as the table says. 15.7 is the same
# acid on the scale that counts water as a solute.
in_water = {
    "acetic acid": Acid(acetic_acid, measured("4.8(1)", _REICH), "water"),
    "ammonium": Acid(ammonium, measured("9.2(1)", _REICH), "water"),
    "phenol": Acid(phenol, measured("10.0(1)", _REICH), "water"),
    "hydrofluoric acid": Acid(hydrofluoric, measured("3.2(1)", _REICH), "water"),
    "water": Acid(water, measured("14.0(1)", _REICH), "water"),
}


def _transfer(giver, acid_charge, base_charge):
    acid, proton, base = giver, site(H), site(O, N, charge=base_charge)
    return mechanism((acid - proton, base), arrow(base, base - proton), arrow(acid - proton, acid))


_heteroatom = [site(O, N, charge=0), site(O, N, charge=1)]
_alkyne = site(C, joined=2)
_by_atom = [_transfer(giver, 0, -1) for giver in (_heteroatom[0], _heteroatom[1], _alkyne)]
_by_atom += [_transfer(_heteroatom[1], 1, 0)]
_base, _hydrogen, _alpha, _carbonyl, _oxygen = (
    site(O, N, charge=-1),
    site(H),
    site(C),
    site(C),
    site(O),
)
_enolize = mechanism(
    (_base, _hydrogen - _alpha - _carbonyl - double - _oxygen),
    arrow(_base, _base - _hydrogen),
    arrow(_hydrogen - _alpha, _alpha - _carbonyl),
    arrow(_carbonyl - _oxygen, _oxygen),
)


def transfers(acid, base):
    """Every way one proton can go from a molecule to a base, with O or N, or an alkyne C, as giver.

    This says what is possible on paper. The laws below say which way it goes.
    """
    found = [r for step in _by_atom + [_enolize] for r in step(acid, base)]
    different = []
    for r in found:
        if r not in different:
            different.append(r)
    return tuple(different)


def transfer_log(used, formed):
    """The log of the constant of acid + base -> conjugate acid + conjugate base: a difference of pKa."""
    return formed.pka - used.pka


def transfer_constant(used, formed):
    """The constant of that transfer. Its bound is wide, as the bound of the log is the exponent."""
    return exp(transfer_log(used, formed) * log(10))


def _one_solvent(log_constant, used, formed):
    """Both acids were measured in one solvent, water or DMSO, where their pKa share a scale."""
    return used.solvent == formed.solvent and used.solvent in ("water", "DMSO")


@law(when=_one_solvent)
def proton_transfer(log_constant, used, formed):
    """The log of the constant for giving up a proton is the pKa of the acid formed less that of the acid used.

    Approximate: it uses concentrations in place of activities, so it suits dilute solutions.
    The sum of the two bounds, up to two units, is the most it can be off.
    """
    return agrees(log_constant, formed.pka - used.pka, within=exact(2))


def _clear(gap, least):
    """The gap is settled as above the least, which a gap with overlapping bounds is not."""
    try:
        return gap > least
    except ChemError:
        return False


def _apart(candidates, chosen):
    """All were measured in one solvent, and one has a pKa at least two units below every other."""
    if len({c.solvent for c in candidates}) != 1 or chosen not in candidates:
        return False
    return any(
        all(_clear(o.pka - c.pka, exact(2)) for o in candidates if o is not c) for c in candidates
    )


@law(when=_apart)
def lowest_pka_leaves(candidates, chosen):
    """Of the hydrogens a base could take, the one with the lowest pKa is the one that leaves.

    It speaks of equilibrium, not of speed: the hydrogen that comes off fastest can be another.
    """
    return all(chosen.pka < c.pka for c in candidates if c is not chosen)


# Benzohydroxamic acid has an N-H and an O-H. Each pKa is of a model compound with the other
# hydrogen replaced, in DMSO, from Reich's table (page 7).
_N_H = Acid(None, measured("14.4(1)", _REICH), "DMSO")  # PhC(O)NHOBn
_O_H = Acid(None, measured("18.0(1)", _REICH), "DMSO")  # PhC(O)NMeOH
_WHOLE = measured("13.7(1)", _REICH)  # PhC(O)NHOH itself
_N_ANION = ion(_ring(C(double - O) - N(O - H, charge=-1)))
_O_ANION = ion(_ring(C(double - O) - N(H) - O(charge=-1)))

# Benzoic acids and phenols in water, from Williams's tables, as (meta, para). The first column
# of each pair is the benzoic acid. Thermodynamic values, except that the table marks 3-CN and
# 4-NH2 phenols as taken from another source.
_CASES = {  # substituent, position: (benzoic acid pKa, phenol pKa)
    ("NO2", "meta"): ("3.45", "8.35"),
    ("CN", "meta"): ("3.60", "8.61"),
    ("Cl", "meta"): ("3.83", "9.02"),
    ("Br", "meta"): ("3.81", "9.11"),
    ("F", "meta"): ("3.87", "9.28"),
    ("I", "meta"): ("3.86", "9.17"),
    ("CH3", "meta"): ("4.24", "10.08"),
    ("OCH3", "meta"): ("4.09", "9.65"),
    ("Cl", "para"): ("3.99", "9.38"),
    ("Br", "para"): ("4.00", "9.34"),
    ("F", "para"): ("4.14", "9.95"),
    ("CH3", "para"): ("4.34", "10.19"),
    ("OCH3", "para"): ("4.47", "10.20"),
    ("NH2", "para"): ("4.92", "10.30"),
    ("OH", "para"): ("4.58", "9.96"),
    ("NO2", "para"): ("3.44", "7.14"),
    ("CN", "para"): ("3.55", "7.95"),
    ("CH3", "ortho"): ("3.91", "10.28"),
    ("Cl", "ortho"): ("2.94", "8.48"),
    ("NO2", "ortho"): ("2.17", "7.23"),
}
_BENZOIC_H = measured("4.20(1)", _WILLIAMS)
_PHENOL_H = measured("9.95(1)", _WILLIAMS)


def sigma(substituent, position):
    """The constant of a group, by definition: pKa of benzoic acid less that of the substituted one."""
    if (substituent, position) not in _CASES:
        raise ChemError(f"no benzoic acid with {position}-{substituent} is listed: see _CASES")
    return _BENZOIC_H - measured(_CASES[substituent, position][0] + "(1)", _WILLIAMS)


def phenol_shift(substituent, position):
    """How far a group lowers the pKa of phenol, the log of K over K0, measured."""
    return _PHENOL_H - measured(_CASES[substituent, position][1] + "(1)", _WILLIAMS)


def hammett_miss(log_ratio, sigma_, anchor_log_ratio, anchor_sigma):
    """How far the log of K over K0 is from rho times sigma, where rho is the anchor's own ratio."""
    return abs(log_ratio * anchor_sigma - anchor_log_ratio * sigma_) / anchor_sigma


def _through_the_ring(log_ratio, sigma_, anchor_log_ratio, anchor_sigma, position, solvent="water"):
    """The group is meta, or para with sigma between -0.25 and 0.3, in water, and the anchor is above 0.3."""
    if (
        solvent != "water"
        or position not in ("meta", "para")
        or not _clear(anchor_sigma, exact("0.3"))
    ):
        return False
    return position == "meta" or (
        _clear(sigma_ + exact("0.25"), 0) and _clear(exact("0.3") - sigma_, 0)
    )


@law(when=_through_the_ring)
def hammett(log_ratio, sigma_, anchor_log_ratio, anchor_sigma, position, solvent="water"):
    """The log of K over K0 is rho times sigma, with sigma from benzoic acids in water at 25 C.

    Rho is the reaction's own number, found from one group, the anchor: the anchor's log of K over
    K0 divided by its sigma. Approximate: to half a unit in the log, which is the scatter seen
    (up to 0.2) with the bounds of the measurements on top. Para-methoxy, at the edge of the range,
    misses by 0.33 with a bound of 0.29, so it is neither settled as holding nor as failing. A para group that gives or takes a
    pair of electrons straight through the ring to the oxygen (nitro, cyano, amino, hydroxy) breaks
    it, and so does any ortho group.
    """
    return hammett_miss(log_ratio, sigma_, anchor_log_ratio, anchor_sigma) < exact("0.5")


_ANCHOR = ("NO2", "meta")


def _case(group):
    return (phenol_shift(*group), sigma(*group), phenol_shift(*_ANCHOR), sigma(*_ANCHOR), group[1])


_ROOM = "water"
_ethanol, _water_d = in_dmso["ethanol"], in_dmso["water"]


def _forward(r, quantities):
    return _equilibrium.moves_forward(r, quantities, 1)


@theorem
def phenol_gives_its_proton_to_ethoxide_in_dmso():
    """Arrows make the transfer, and the pKa values say it runs far forward: by about 10^12."""
    used, formed = in_dmso["phenol"], in_dmso["ethanol"]
    constant = transfer_log(used, formed)
    (found,) = [r for r in transfers(phenol, ethoxide) if phenoxide in r.products.amounts]
    return (
        found == phenol + ethoxide >> phenoxide + ethanol
        and proton_transfer(constant, used, formed)
        and not proton_transfer(constant, formed, used)
        and _clear(constant, 10)
    )


@theorem
def ethoxide_takes_a_hydrogen_of_acetone_and_makes_an_enolate():
    """The mechanism moves three pairs. The constant is 10^3.3, with a bound of 0.6 in the log."""
    used, formed = in_dmso["acetone"], in_dmso["ethanol"]
    (found,) = transfers(acetone, ethoxide)
    enolate = ion(C(H * 2) - double - C(C(H * 3)) - O(charge=-1))
    return (
        found == acetone + ethoxide >> enolate + ethanol
        and proton_transfer(transfer_log(used, formed), used, formed)
        and in_dmso["acetone"].pka < in_dmso["ethanol"].pka
    )


@theorem
def a_terminal_alkyne_goes_to_ethoxide_only_about_tenfold():
    """Phenylacetylene is 1.0 below ethanol in the log, with a bound of 0.6: above 0, and not above 2."""
    used, formed = in_dmso["phenylacetylene"], in_dmso["ethanol"]
    constant = transfer_log(used, formed)
    (found,) = transfers(phenylacetylene, ethoxide)
    anion = ion(_ring(C(triple - C(charge=-1))))
    return (
        anion in found.products.amounts
        and proton_transfer(constant, used, formed)
        and _clear(constant, 0)
        and not _clear(constant, 2)
    )


@theorem
def acetic_acid_is_the_stronger_acid_in_water_and_ammonium_in_dmso():
    """Neither scale is the other's: the order of two acids can turn over when the solvent does."""
    water_order = in_water["acetic acid"].pka < in_water["ammonium"].pka
    dmso_order = in_dmso["ammonium"].pka < in_dmso["acetic acid"].pka
    mixed = transfer_log(in_water["acetic acid"], in_dmso["ammonium"])
    return (
        water_order
        and dmso_order
        and not proton_transfer.applies(mixed, in_water["acetic acid"], in_dmso["ammonium"])
    )


@theorem
def acetic_acid_and_hydroxide_in_water_agree_with_the_constants_of_acids():
    """Two sources: the pKa table gives 10^9.2, and Ka over Kw from OpenStax gives 1.8e9."""
    used, formed = in_water["acetic acid"], in_water["water"]
    constant = _acids.acetic_constant / _acids.water_constant()
    r = reaction(acetic_acid + hydroxide >> acetate + water)
    one = _MOLAR
    at_rest = {acetic_acid: one / 1000, hydroxide: one / 1000, acetate: one / 10, water: one}
    past = {acetic_acid: one / 10**6, hydroxide: one / 10**6, acetate: one / 10, water: one}
    equilibrium_mix = {
        acetic_acid: sqrt(one**2 / 10 / constant),
        hydroxide: sqrt(one**2 / 10 / constant),
        acetate: one / 10,
        water: one,
    }
    return (
        proton_transfer(_log10(constant), used, formed)
        and _equilibrium.mass_action(r, equilibrium_mix, constant)
        and _equilibrium.moves_forward(r, at_rest, constant)
        and not _equilibrium.moves_forward(r, past, constant)
    )


@theorem
def hydrofluoric_acid_gives_a_proton_to_acetate_by_about_36():
    """Ka of HF over Ka of acetic acid (OpenStax) against the two pKa values (Reich)."""
    used, formed = in_water["hydrofluoric acid"], in_water["acetic acid"]
    constant = _acids.hydrofluoric_constant / _acids.acetic_constant
    return proton_transfer(_log10(constant), used, formed) and not proton_transfer(
        _log10(constant), formed, used
    )


@theorem
def the_mechanism_lists_two_hydrogens_of_hydroxamic_acid_and_the_lower_pka_wins():
    """The N-H and the O-H are the only ones that O or N can give, and the N-H is 3.6 lower."""
    ones = transfers(hydroxamic, ethoxide)
    bases = {p for r in ones for p in r.products.amounts if p not in (ethanol,)}
    candidates = [_N_H, _O_H]
    return (
        bases == {_N_ANION, _O_ANION}
        and lowest_pka_leaves(candidates, _N_H)
        and not lowest_pka_leaves(candidates, _O_H)
    )


@theorem
def the_whole_molecule_sits_near_its_nitrogen_model_and_far_from_its_oxygen_model():
    """The parent, 13.7, is 0.7 below the N-H model, which has a group on O, and 4.3 below the O-H one."""
    return (
        abs(_WHOLE - _N_H.pka) < exact("1.5") and _O_H.pka - _WHOLE > exact(3) and _WHOLE < _N_H.pka
    )


@theorem
def two_hydrogens_two_and_a_half_units_apart_are_outside_the_rule():
    """In acetohydroxamic acid the models give 17.1 and 19.6: the gap of 2.5 is within its bounds of 2."""
    nitrogen = Acid(None, measured("17.1(1)", _REICH), "DMSO")
    oxygen = Acid(None, measured("19.6(1)", _REICH), "DMSO")
    return not lowest_pka_leaves.applies(
        [nitrogen, oxygen], nitrogen
    ) and not lowest_pka_leaves.applies(
        [Acid(None, measured("5.0(1)", _REICH), "water"), _O_H], _O_H
    )


@theorem
def sigma_is_the_shift_in_benzoic_acid_and_matches_hammetts_table_roughly():
    """Hammett's 1937 table (via Wikipedia) has 0.710 for m-nitro and 0.227 for p-chloro."""
    return agrees(sigma("NO2", "meta"), exact("0.710"), within=exact("0.1")) and agrees(
        sigma("Cl", "para"), exact("0.227"), within=exact("0.1")
    )


@theorem
def rho_of_phenols_from_one_group_matches_hammetts_2_008():
    """Hammett's own value for phenols in water is 2.008 (Hammett 1937, listed on Wikipedia)."""
    rho = phenol_shift(*_ANCHOR) / sigma(*_ANCHOR)
    return agrees(rho, exact("2.008"), within=exact(1))


@theorem
def sigma_from_benzoic_acids_predicts_phenols_for_groups_it_was_not_fitted_on():
    """Eleven groups other than the anchor, meta and para, each within half a unit in the log."""
    tested = [g for g in _CASES if g != _ANCHOR and hammett.applies(*_case(g))]
    return len(tested) == 11 and all(hammett(*_case(g)) for g in tested)


@theorem
def a_wrong_sigma_is_false():
    """The sigma of m-chloro with the phenol shift of m-methyl misses by 0.9."""
    _, _, anchor_log, anchor_sigma, _ = _case(_ANCHOR)
    return not hammett(
        phenol_shift("CH3", "meta"), sigma("Cl", "meta"), anchor_log, anchor_sigma, "meta"
    )


@theorem
def strong_pi_groups_and_ortho_groups_are_outside_and_do_miss():
    """Para nitro and amino, and ortho methyl, chloro and nitro, miss by 0.9 to 1.6, and are outside. Para cyano (0.61 with a bound of 0.5) and hydroxy (0.80, 0.32) are outside too, but their bounds do not settle a miss above 0.5."""
    out = [("NO2", "para"), ("NH2", "para")]
    out += [("CH3", "ortho"), ("Cl", "ortho"), ("NO2", "ortho")]
    return all(
        not hammett.applies(*_case(g)) and _clear(hammett_miss(*_case(g)[:4]), exact("0.5"))
        for g in out
    )


@theorem
def hammett_is_refused_in_another_solvent_or_for_an_anchor_that_is_too_weak():
    log_ratio, sigma_, anchor_log, anchor_sigma, position = _case(("Cl", "meta"))
    weak = _case(("CH3", "meta"))
    return not hammett.applies(log_ratio, sigma_, anchor_log, anchor_sigma, position, "DMSO") and (
        not hammett.applies(log_ratio, sigma_, weak[0], weak[1], position)
    )
