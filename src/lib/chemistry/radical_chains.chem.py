"""Chain reactions carried by atoms and molecules with an unpaired electron.

Light splits a halogen molecule into two atoms. Each atom takes a hydrogen from an alkane, and the
alkyl radical that is left takes a halogen atom from another halogen molecule, which sets a new
atom free. These two steps repeat until two radicals meet. Each is a `mechanism` with one-electron
arrows, so the products follow from the arrows. Here the heat of each step comes from measured bond
energies, the share of each product from the number of each kind of hydrogen times a reactivity,
and the speed of the chain from following every concentration step by step. It says what a kind of
reaction does with a stated alkane and halogen, and not what any flask will give.
"""

from chemlean import *

_constants = use("constants")
_barriers = use("barriers")
_R, _k, _h = _constants.gas_constant, _constants.boltzmann, _constants.planck
_ROOM = quantity("298 K")

# ---- The steps, as arrows of one electron each.


def _halogen_atom():
    return site(F, Cl, Br, I, unpaired=1)


def _light_splits():
    """A halogen molecule falls apart, and each atom keeps one electron of the bond."""
    one, other = site(F, Cl, Br, I), site(F, Cl, Br, I)
    return mechanism(
        one - other,
        arrow(one - other, one, electrons=1),
        arrow(one - other, other, electrons=1),
    )


def _atom_takes_hydrogen():
    """A halogen atom pairs its odd electron with one from a C-H bond, leaving a carbon radical."""
    halogen, hydrogen, carbon = _halogen_atom(), site(H), site(C)
    return mechanism(
        (halogen, hydrogen - carbon),
        arrow(halogen, halogen - hydrogen, electrons=1),
        arrow(hydrogen - carbon, hydrogen - halogen, electrons=1),
        arrow(hydrogen - carbon, carbon, electrons=1),
    )


def _radical_takes_halogen():
    """A carbon radical pairs its odd electron with one from X-X, which leaves an atom."""
    carbon, near, far = site(C, unpaired=1), site(F, Cl, Br, I), site(F, Cl, Br, I)
    return mechanism(
        (carbon, near - far),
        arrow(carbon, carbon - near, electrons=1),
        arrow(near - far, carbon - near, electrons=1),
        arrow(near - far, far, electrons=1),
    )


def _radicals_meet():
    """Two radicals pair their odd electrons into a bond, and the chain ends."""
    one, other = site(F, Cl, Br, I, C, unpaired=1), site(F, Cl, Br, I, C, unpaired=1)
    return mechanism(
        (one, other),
        arrow(one, one - other, electrons=1),
        arrow(other, one - other, electrons=1),
    )


light_splits = _light_splits()
atom_takes_hydrogen = _atom_takes_hydrogen()
radical_takes_halogen = _radical_takes_halogen()
radicals_meet = _radicals_meet()

_halogens = {"F": fluorine, "Cl": chlorine, "Br": bromine, "I": iodine}
_atoms = {"F": F, "Cl": Cl, "Br": Br, "I": I}


def _alone(symbol):
    return molecule(_atoms[symbol](unpaired=1))


def _unpaired(species):
    return species.graph.unpaired if species.graph is not None else 0


def _electrons_alone(mixture):
    return sum(_unpaired(s) * n for s, n in mixture.amounts.items())


def carrying_steps(alkane, symbol):
    """The two steps that repeat: the atom takes a hydrogen, then the radical takes a halogen.

    Each step is a list of what the mechanism found, one reaction for each different product.
    """
    taken = atom_takes_hydrogen(_alone(symbol), alkane)
    given = [radical_takes_halogen(_radical_of(r), _halogens[symbol]) for r in taken]
    return taken, given


def _radical_of(found):
    (radical,) = (s for s in found.products.amounts if _unpaired(s))
    return radical


def net_of(first, second):
    """What two steps do together, with what the first makes and the second uses crossed out."""
    start, end = {}, {}
    for into, steps in ((start, "reactants"), (end, "products")):
        for step in (first, second):
            for species, n in getattr(step, steps).amounts.items():
                into[species] = into.get(species, 0) + n
    left = {s: n - end.get(s, 0) for s, n in start.items() if n > end.get(s, 0)}
    right = {s: n - start.get(s, 0) for s, n in end.items() if n > start.get(s, 0)}
    return left, right


@theorem
def the_two_carrying_steps_add_up_to_the_whole_reaction_and_keep_the_radicals():
    """Cl + CH4 then CH3 + Cl2 make CH4 + Cl2 -> CH3Cl + HCl, with one radical before and after."""
    (first,), (second,) = [found for found in carrying_steps(methane, "Cl")]
    (second,) = second
    left, right = net_of(first, second)
    methyl_chloride = molecule(C(H * 3) - Cl)
    return (
        dict(left) == {methane: 1, chlorine: 1}
        and dict(right) == {methyl_chloride: 1, hydrogen_chloride: 1}
        and _electrons_alone(first.reactants) == _electrons_alone(first.products) == 1
        and _electrons_alone(second.reactants) == _electrons_alone(second.products) == 1
    )


@theorem
def light_and_meeting_make_and_end_two_radicals_and_chlorine_gives_two_atoms():
    """Splitting Cl2 makes two atoms with an odd electron each, and two methyls meeting end both."""
    (split,) = light_splits(chlorine)
    methyl = molecule(C(H * 3, unpaired=1))
    (met,) = radicals_meet(methyl, methyl)
    return (
        _electrons_alone(split.reactants) == 0
        and _electrons_alone(split.products) == 2
        and dict(met.products.amounts) == {ethane: 1}
        and _electrons_alone(met.reactants) == 2
        and _electrons_alone(met.products) == 0
    )


# ---- Heats of the carrying steps, from bond energies.

# CRC Handbook of Chemistry and Physics, "Bond Dissociation Energies" (Yu-Ran Luo), D(298 K) in
# kJ/mol, read from the copy at https://wiki.ch.ic.ac.uk/images/5/54/CCbonddiss.pdf. Table 1 has
# the diatomics, Table 3 the polyatomic ones. Cl-Cl is twice the enthalpy of formation of a gas
# Cl atom in its Table 2, 121.301(8), because the Cl-Cl row of the copy that was read is garbled.
_CRC = "CRC Handbook, Bond Dissociation Energies (Luo): copy at wiki.ch.ic.ac.uk CCbonddiss.pdf"
_H_X = {  # D(H-X), Table 1
    "F": measured("569.680(11) kJ/mol", _CRC + ", Table 1, F-H"),
    "Cl": measured("431.361(13) kJ/mol", _CRC + ", Table 1, Cl-H"),
    "Br": measured("366.16(20) kJ/mol", _CRC + ", Table 1, Br-H"),
    "I": measured("298.26(10) kJ/mol", _CRC + ", Table 1, H-I"),
}
_X_X = {  # D(X-X), Table 1, and Table 2 for chlorine
    "F": measured("158.670(96) kJ/mol", _CRC + ", Table 1, F-F"),
    "Cl": measured("242.602(16) kJ/mol", _CRC + ", Table 2, 2 x 121.301(8) for Cl"),
    "Br": measured("193.859(120) kJ/mol", _CRC + ", Table 1, Br-Br"),
    "I": measured("152.25(57) kJ/mol", _CRC + ", Table 1, I-I"),
}
_CH3_X = {  # D(CH3-X), Table 3
    "F": measured("460.2(84) kJ/mol", _CRC + ", Table 3, F-CH3"),
    "Cl": measured("350.2(17) kJ/mol", _CRC + ", Table 3, Cl-CH3"),
    "Br": measured("294.1(21) kJ/mol", _CRC + ", Table 3, Br-CH3"),
    "I": measured("238.9(21) kJ/mol", _CRC + ", Table 3, I-CH3"),
}
_CH3_H = measured("439.3(4) kJ/mol", _CRC + ", Table 3, CH3-H")


def step_heat(broken, formed):
    """The heat taken in by a step: the bond that it breaks less the bond that it makes."""
    return broken - formed


def first_step_heat(symbol):
    """X + CH4 -> HX + CH3: breaks C-H and makes H-X."""
    return step_heat(_CH3_H, _H_X[symbol])


def second_step_heat(symbol):
    """CH3 + X2 -> CH3X + X: breaks X-X and makes C-X."""
    return step_heat(_X_X[symbol], _CH3_X[symbol])


@law
def heat_of_a_step(heat, broken, formed):
    """A step takes in the energy of the bond that it breaks and gives out that of the one it makes.

    This holds for bonds measured in the same state, as these are (gases at 298 K); the heats are
    as exact as the bond energies, which are known to a few kJ/mol (to 25 for C-F), so a heat
    closer than that to another is not told apart from it.
    """
    return agrees(heat, step_heat(broken, formed), within=quantity("30 kJ/mol"))


@law
def a_step_climbs_at_least_its_heat(barrier, heat):
    """The barrier of a step is no lower than its heat, and no lower than zero.

    An uphill step must climb to its end, so its barrier is at least what it takes in. Nothing
    is said of how much higher.
    """
    return barrier >= heat and barrier >= 0 * heat


@theorem
def chlorine_takes_a_hydrogen_a_little_uphill_and_each_chain_turn_gives_off_heat():
    """The heats of both steps of each halogen, from the bond energies of the CRC Handbook.

    First step, in kJ/mol: F -130.4, Cl +7.9, Br +73.1, I +141.0. Second step: F -301.5,
    Cl -107.6, Br -100.2, I -86.7. A turn of the chain gives out 431.9 (F), 99.7 (Cl), 27.1 (Br),
    and takes in 54.3 (I).
    """
    first = {s: first_step_heat(s) for s in ("F", "Cl", "Br", "I")}
    second = {s: second_step_heat(s) for s in first}
    turn = {s: first[s] + second[s] for s in first}
    kj = quantity("1 kJ/mol")
    return (
        agrees(first["F"], -exact("130.4") * kj, within=exact("2") * kj)
        and agrees(first["Cl"], exact("7.9") * kj, within=exact("2") * kj)
        and agrees(first["Br"], exact("73.1") * kj, within=exact("2") * kj)
        and agrees(first["I"], exact("141.0") * kj, within=exact("2") * kj)
        and second["F"] < -exact("250") * kj
        and turn["F"] < turn["Cl"] < turn["Br"] < 0 * kj < turn["I"]
        and heat_of_a_step(first["Cl"], _CH3_H, _H_X["Cl"])
        and not heat_of_a_step(-first["Cl"], _CH3_H, _H_X["Cl"])
    )


# Cl + CH4 -> HCl + CH3, measured from 200 to 500 K by flash photolysis and resonance
# fluorescence (14 temperatures), fitted to k = 5.44e-19 T^2.50 exp(-608/T) cm^3/molecule/s:
# Whytock, Lee, Michael, Payne, Stief, J. Chem. Phys. 66 (1977), abstract opened at
# https://ntrs.nasa.gov/citations/19770044144 . Only the fit is given there, with no error bar
# on it, so the uncertainty here is the last digit of each number.
_WHYTOCK = "Whytock et al., J. Chem. Phys. 66 (1977), NTRS 19770044144: k = 5.44e-19 T^2.50 exp(-608/T)"


def chlorine_atom_on_methane(temperature):
    """The measured rate constant of Cl + CH4, in L/mol/s, from the fit that covers 200 to 500 K."""
    if not quantity("200 K") <= temperature <= quantity("500 K"):
        raise ChemError(
            f"the fit covers 200 K to 500 K, and the temperature is {temperature}: ask for one in it"
        )
    t = temperature / quantity("1 K")
    per_molecule = measured("5.44(1)e-19", _WHYTOCK) * t**2 * sqrt(t) * exp(-measured("608(1)", _WHYTOCK) / t)
    return per_molecule * _constants.avogadro * quantity("1e-3 L/mol/s") / quantity("1 mol^-1")


def _ceiling(heat, temperature):
    """The fastest a step can go: Eyring's rate for a barrier no lower than its heat."""
    return _barriers.eyring_constant(heat, temperature, 2)


@theorem
def iodine_cannot_carry_the_chain_and_chlorine_runs_far_below_its_ceiling():
    """Iodine takes a hydrogen no faster than once in 1e11 seconds at 1 mol/L, as measured for Cl is 1e8 times that.

    The barrier of an uphill step is at least its heat (+141 kJ/mol for iodine). At 298 K that
    caps the rate constant near 1e-12 L/mol/s. Chlorine, with a heat of +7.9, is capped at 2e11,
    and is measured at 6.5e7 L/mol/s: well under its ceiling, as a barrier above the heat needs.
    """
    kj = quantity("1 kJ/mol")
    iodine_cap = _ceiling(first_step_heat("I"), _ROOM)
    chlorine_cap = _ceiling(first_step_heat("Cl"), _ROOM)
    measured_chlorine = chlorine_atom_on_methane(_ROOM)
    per_second = quantity("1 L/mol/s")
    return (
        iodine_cap < exact("1e-10") * per_second
        and measured_chlorine < chlorine_cap
        and iodine_cap < measured_chlorine / exact("1e15")
        and a_step_climbs_at_least_its_heat(quantity("28 kJ/mol"), first_step_heat("Cl"))
        and not a_step_climbs_at_least_its_heat(quantity("3 kJ/mol"), first_step_heat("Cl"))
        and not a_step_climbs_at_least_its_heat(-1 * kj, first_step_heat("F"))
    )


@theorem
def fluorine_gives_out_more_heat_in_one_turn_than_the_carbon_carbon_bond_of_ethane_holds():
    """One turn of the chain with F gives out 432 kJ/mol; ethane's C-C bond holds 377.4 kJ/mol.

    So the heat of one turn, kept in the molecule that it is made in, could break a bond between
    carbons. For Cl it is 100 and for Br 27. It says nothing of how fast heat leaves. The
    C-C energy is from the CRC Handbook, Table 3, CH3-CH3, 377.4(8) kJ/mol.
    """
    carbon_carbon = measured("377.4(8) kJ/mol", _CRC + ", Table 3, CH3-CH3")
    turn = {s: -(first_step_heat(s) + second_step_heat(s)) for s in ("F", "Cl", "Br")}
    return turn["F"] > carbon_carbon > turn["Cl"] > turn["Br"]
