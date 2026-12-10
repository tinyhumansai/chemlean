"""Acids and bases among carbon compounds: which way a proton goes, and which one leaves.

A proton moves from an acid to a base along a curly arrow, and the difference of two measured pKa
values says how far the transfer goes. A molecule with several hydrogens can lose any of them; the
mechanism lists them all, and the law takes the one with the lowest measured pKa. The last law is
Hammett's: the effect of a group on a benzene ring, read off from benzoic acids, carries over to
phenols, in the cases where nothing but that group's pull through the ring matters.
"""

from chemlean import *

_acids = use("acids")
_equilibrium = use("equilibrium")

_REICH = "Reich, pKa tables, organicchemistrydata.org/hansreich/resources/pka (DMSO, page 7; H2O, page 9)"
_WILLIAMS = "Williams, pKa Data, organicchemistrydata.org/hansreich/resources/pka, pages 7 and 9"
_MOLAR = quantity("1 mol/L")
# Each value is quoted to its last digit and no uncertainty is given. One unit of that digit is
# taken as the standard uncertainty, so the bound is three units.


def _log10(x):
    return log(x) / log(10)


class Acid:
    """An acid, with its measured pKa in one solvent. The scale belongs to the solvent."""

    def __init__(self, species, pka, solvent):
        """Say which molecule it is, its pKa as `measured(...)`, and the solvent it was found in."""
        self.species, self.pka, self.solvent = species, pka, solvent


def _dmso(species, text):
    return Acid(species, measured(text, _REICH), "DMSO")


def _water(species, text):
    return Acid(species, measured(text, _REICH), "water")


# Species. The ions are drawn once, so a mechanism's products can be compared with them.
phenylacetylene = molecule(C(H) - triple - C - C(H) * 1 - C(H)) if False else None
phenol = molecule(ring(C(H) - double - C(H) - C(H) - double - C(H) - C(H) - double - C(O - H)))
phenoxide = ion(ring(C(H) - double - C(H) - C(H) - double - C(H) - C(H) - double - C(O(charge=-1))))
ethoxide = ion(C(H * 3) - C(H * 2) - O(charge=-1))
hydroxide = ion(O(H, charge=-1))
acetate = ion(C(H * 3) - C(double - O) - O(charge=-1))
enolate = ion(C(H * 2) - double - C(C(H * 3)) - O(charge=-1))
ammonium = ion(N(H * 4, charge=1))
ammonia = molecule(N(H * 3))
fluoride, hydrofluoric = ion(F, -1), molecule(F - H)

# Acids in DMSO (Bordwell's scale, from Reich's table) and in water.
in_dmso = {
    "ethanol": _dmso(ethanol, "29.8(1)"),
    "water": _dmso(water, "31.4(1)"),
    "phenol": _dmso(phenol, "18.0(1)"),
    "acetic acid": _dmso(acetic_acid, "12.6(1)"),
    "ammonium": _dmso(ammonium, "10.5(1)"),
    "acetone": _dmso(acetone, "26.5(1)"),
}
in_water = {
    "acetic acid": _water(acetic_acid, "4.8(1)"),
    "ammonium": _water(ammonium, "9.2(1)"),
    "phenol": _water(phenol, "10.0(1)"),
    "hydrofluoric acid": _water(hydrofluoric, "3.2(1)"),
    # Water as an acid is 14.0 here, the constant of H+ times OH-, as the table says; 15.7 is
    # the same acid on the scale that counts water as a solute.
    "water": _water(water, "14.0(1)"),
}


# A proton goes along one arrow: the base's pair makes a bond to H, and the old bond to H leaves
# with its pair. An acid is neutral or a cation, a base an anion or neutral.
def _transfer(acid_charge, base_charge):
    giver, proton, taker = site(O, N, charge=acid_charge), site(H), site(O, N, charge=base_charge)
    return mechanism(
        (giver - proton, taker),
        arrow(taker, taker - proton),
        arrow(giver - proton, giver),
    )


_STEPS = [_transfer(0, -1), _transfer(1, -1), _transfer(1, 0)]
_carbon, _pair, _carbonyl, _oxygen = site(C), site(H), site(C), site(O)
_enolize = mechanism(
    (site(O, N, charge=-1), _pair - _carbon - _carbonyl - double - _oxygen),
    arrow(site(O, N, charge=-1), site(O, N, charge=-1) - _pair),
    arrow(_pair - _carbon, _carbon - _carbonyl),
    arrow(_carbonyl - _oxygen, _oxygen),
) if False else None
