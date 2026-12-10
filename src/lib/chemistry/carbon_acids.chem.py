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
    return mechanism(
        (acid - proton, base), arrow(base, base - proton), arrow(acid - proton, acid)
    )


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
    return tuple(dict.fromkeys(found))


def transfer_constant(used, formed):
    """The constant of acid + base -> conjugate acid + conjugate base, from two pKa values."""
    return exp((formed.pka - used.pka) * log(10))


def _one_solvent(constant, used, formed):
    """Both acids were measured in one solvent, water or DMSO, where their pKa share a scale."""
    return used.solvent == formed.solvent and used.solvent in ("water", "DMSO")


@law(when=_one_solvent)
def proton_transfer(constant, used, formed):
    """The constant for giving up a proton is 10 to the pKa of the acid formed minus that of the acid used.

    Approximate: it uses concentrations in place of activities, so it suits dilute solutions.
    The sum of the two pKa bounds, up to a unit, is the most it can be off.
    """
    return agrees(_log10(constant), formed.pka - used.pka, within=exact(1))


def _clear(gap, least):
    """The gap is settled as above the least, which a gap with overlapping bounds is not."""
    try:
        return gap > least
    except ChemError:
        return False


def _apart(candidates, chosen):
    """All were measured in one solvent, and the lowest pKa is at least two units below the next."""
    solvents = {c.solvent for c in candidates}
    if len(solvents) != 1 or chosen not in candidates:
        return False
    return all(_clear(c.pka - chosen.pka, exact(2)) for c in candidates if c is not chosen)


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
    """The group is meta, or para with sigma between -0.35 and 0.3, in water, and the anchor is above 0.3."""
    if solvent != "water" or position not in ("meta", "para") or not _clear(anchor_sigma, exact("0.3")):
        return False
    return position == "meta" or (
        _clear(sigma_ + exact("0.35"), 0) and _clear(exact("0.3") - sigma_, 0)
    )


@law(when=_through_the_ring)
def hammett(log_ratio, sigma_, anchor_log_ratio, anchor_sigma, position, solvent="water"):
    """The log of K over K0 is rho times sigma, with sigma from benzoic acids in water at 25 C.

    Rho is the reaction's own number, found from one group, the anchor: the anchor's log of K over
    K0 divided by its sigma. Approximate: to half a unit in the log, which is the scatter seen
    (up to 0.2) with the bounds of the measurements on top. A para group that gives or takes a
    pair of electrons straight through the ring to the oxygen (nitro, cyano, amino, hydroxy) breaks
    it, and so does any ortho group.
    """
    return hammett_miss(log_ratio, sigma_, anchor_log_ratio, anchor_sigma) < exact("0.5")


_ANCHOR = ("NO2", "meta")


def _case(group):
    return (phenol_shift(*group), sigma(*group), phenol_shift(*_ANCHOR), sigma(*_ANCHOR), group[1])


@theorem
def probe():
    for k in _CASES:
        print(k, hammett_miss(*_case(k)[:4]), hammett.applies(*_case(k)))
    return True
