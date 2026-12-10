"""Oxidation numbers, half-reactions, and standard potentials.

An oxidation number is the charge that an atom would have if every bond gave both of its
electrons to the more electronegative atom of the pair. They are worked out here from drawn
molecules, so the sum is the charge, and a reaction shows what lost electrons and what gained
them. Half-reactions add up to whole ones, a table of standard potentials says which metal
dissolves in which acid, and Gibbs energies (not volts) add along a chain of steps.
"""

from math import lcm as _lcm

from chemlean import *

_trends = use("periodic_trends")
_isotopes = use("isotopes")
_electrochemistry = use("electrochemistry")
_faraday = use("constants").faraday

# Pauling electronegativity of the elements that `periodic_trends` leaves out, from the same
# source as its table: https://pubchem.ncbi.nlm.nih.gov/periodic-table (the PUG REST periodic
# table, column Electronegativity).
_MORE = {
    Cr: "1.66",
    Mn: "1.55",
    Fe: "1.83",
    Cu: "1.9",
    Zn: "1.65",
    Ag: "1.93",
    Au: "2.54",
    Hg: "2",
    Pb: "2.33",
    Br: "2.96",
    I: "2.66",
}
# Two different atoms closer than this are a close call: Pauling's phosphorus (2.19) is below
# hydrogen (2.2), yet phosphine is written with phosphorus at -3.
_CLOSE = exact("0.05")


def electronegativity(atom):
    """How strongly an atom pulls shared electrons, on Pauling's scale."""
    if atom in _trends.elements:
        return _trends.electronegativity(atom)
    if atom in _MORE:
        return exact(_MORE[atom])
    raise ChemError(f"no electronegativity is listed for {atom}")


def _atom(drawn):
    return _isotopes.elements[drawn.element.number]


def _elements(species):
    """The element of each atom of a species, in the order it was drawn."""
    if species.graph is not None:
        return tuple(_atom(a) for a in species.graph.atoms)
    return tuple(species.atoms)


def _number(graph, i):
    here = graph.atoms[i]
    total = here.charge
    for j in graph.neighbours[i]:
        there = graph.atoms[j]
        if there.element.number == here.element.number:
            continue
        gap = electronegativity(_atom(there)) - electronegativity(_atom(here))
        if abs(gap) < _CLOSE:
            raise ChemError(
                f"{_atom(here)} and {_atom(there)} in {graph.elements} differ by less than "
                f"{_CLOSE} in electronegativity, so which one takes the electrons is a close call"
            )
        order = graph.orders[frozenset((i, j))]
        total += order if gap > 0 else -order
    return total


def oxidation_numbers(species):
    """The oxidation number of each atom, in the order the species was drawn.

    Each bond gives its electrons to the more electronegative atom, and a bond between two
    atoms of one element gives one to each. A single atom or ion has its charge.
    """
    if not species.atoms:
        return ()
    if species.graph is None:
        if sum(species.atoms.values()) == 1:
            return (charge(species),)
        raise ChemError(f"the bonds of {species} are not known; draw it, as in H - O - H")
    return tuple(_number(species.graph, i) for i in range(len(species.graph.atoms)))


def oxidation_state(species, element):
    """The oxidation number of an element in a species, if all its atoms agree."""
    found = [n for a, n in zip(_elements(species), oxidation_numbers(species)) if a == element]
    if not found:
        raise ChemError(f"{species} has no {element}")
    if len(set(found)) > 1:
        raise ChemError(
            f"the {element} atoms of {species} differ ({sorted(found)}); "
            "use oxidation_numbers for one number each"
        )
    return found[0]


def _decidable(species, element, number):
    """The species is drawn (or is one atom), and no bond in it is a close call."""
    try:
        oxidation_numbers(species)
    except ChemError:
        return False
    return True


@law(when=_decidable)
def oxidation_number_of(species, element, number):
    """An atom's oxidation number is its charge after each bond gives its electrons away.

    The more electronegative atom of a bond gets both electrons. Approximate: it is a
    bookkeeping rule, and in a bond between close atoms, such as C and S, it is only a convention.
    """
    return oxidation_state(species, element) == number


def _one_for_each_atom(species, numbers):
    """There is one number for each atom of the species."""
    return len(numbers) == sum(species.atoms.values())


@law(when=_one_for_each_atom)
def numbers_add_up_to_the_charge(species, numbers):
    """The oxidation numbers of all atoms of a species add up to its charge."""
    return sum(numbers) == charge(species)


# What changed in a reaction, element by element.
def _by_element(mixture):
    found = {}
    for species, times in mixture.amounts.items():
        for atom_, number in zip(_elements(species), oxidation_numbers(species)):
            found.setdefault(str(atom_), []).extend([number] * times)
    return found


def number_changes(reaction):
    """For each element, the oxidation numbers of its atoms after, minus before, added up."""
    before, after = _by_element(reaction.reactants), _by_element(reaction.products)
    return {
        e: sum(after.get(e, [])) - sum(before.get(e, []))
        for e in sorted(before.keys() | after.keys())
    }


def disproportionated(reaction):
    """The elements that one species, with all its atoms alike, turns into a higher and a lower state."""
    before, after = _by_element(reaction.reactants), _by_element(reaction.products)
    split = []
    for e in sorted(before):
        holders = [s for s in reaction.reactants.amounts if e in [str(a) for a in _elements(s)]]
        start = before[e][0]
        if len(holders) == 1 and set(before[e]) == {start}:
            if any(n > start for n in after.get(e, [])) and any(
                n < start for n in after.get(e, [])
            ):
                split.append(e)
    return tuple(split)


def oxidized(reaction):
    """The elements whose oxidation numbers rise, which is losing electrons."""
    split = disproportionated(reaction)
    return tuple(e for e, change in number_changes(reaction).items() if change > 0 or e in split)


def reduced(reaction):
    """The elements whose oxidation numbers fall, which is gaining electrons."""
    split = disproportionated(reaction)
    return tuple(e for e, change in number_changes(reaction).items() if change < 0 or e in split)


def electrons_transferred(reaction):
    """The electrons that the changes in oxidation number need, per firing of the reaction.

    For a half-reaction this is what it takes up or gives off. Atoms of an element that
    disproportionates are counted one by one, not by their sum.
    """
    before, after = _by_element(reaction.reactants), _by_element(reaction.products)
    split = disproportionated(reaction)
    lost = gained = 0
    for e, change in number_changes(reaction).items():
        if e in split:
            start = before[e][0]
            lost += sum(n - start for n in after[e] if n > start)
            gained += sum(start - n for n in after[e] if n < start)
        else:
            lost += max(change, 0)
            gained += max(-change, 0)
    return max(lost, gained)


def _numbered(reaction):
    """Every species in the reaction is drawn (or one atom), and no bond is a close call."""
    try:
        number_changes(reaction)
    except ChemError:
        return False
    return True


@law(when=_numbered)
def electrons_lost_equal_electrons_gained(reaction):
    """In a balanced reaction, the oxidation numbers that rise do so by as much as the others fall."""
    changes = list(number_changes(reaction).values())
    return sum(c for c in changes if c > 0) == -sum(c for c in changes if c < 0)


# Half-reactions, written as what takes electrons up.
def _mix(amounts):
    parts = [s * n for s, n in amounts.items() if n > 0]
    if not parts:
        raise ChemError("nothing is left after what is on both sides cancels")
    total = parts[0]
    for part in parts[1:]:
        total = total + part
    return total


def add_reactions(first, second, first_times=1, second_times=1):
    """Add two reactions side by side, and cancel what stands on both sides."""
    left, right = {}, {}
    for r, k in ((first, first_times), (second, second_times)):
        for s, n in r.reactants.amounts.items():
            left[s] = left.get(s, 0) + k * n
        for s, n in r.products.amounts.items():
            right[s] = right.get(s, 0) + k * n
    for s in list(left):
        common = min(left[s], right.get(s, 0))
        left[s] -= common
        if s in right:
            right[s] -= common
    return _mix(left) >> _mix(right)


def combine(giving, taking):
    """Add a half-reaction that gives off electrons to one that takes them up, so they cancel."""
    given, taken = amount(electron, giving.products), amount(electron, taking.reactants)
    if not given or not taken:
        raise ChemError(
            "combine needs one half that gives off electrons and one that takes them up"
        )
    both = _lcm(given, taken)
    return add_reactions(giving, taking, both // given, both // taken)


def _swap_electrons(giving, taking, whole):
    """The first half gives off electrons and the second takes them up."""
    return amount(electron, giving.products) > 0 and amount(electron, taking.reactants) > 0


@law(when=_swap_electrons)
def half_reactions_add_up(giving, taking, whole):
    """Half-reactions, with the electrons made equal, add up to the whole reaction."""
    return combine(giving, taking) == whole


# Species with their bonds, so that their oxidation numbers can be worked out.
_H = ion(H, 1)
_sulfite = ion(S(double - O, O(charge=-1), O(charge=-1)))
_sulfate = ion(S(double - O, double - O, O(charge=-1), O(charge=-1)))
_nitrate = ion(N(double - O, O(charge=-1), O(charge=-1), charge=1))
_ammonium = ion(N(H * 4, charge=1))
_phosphate = ion(P(double - O, O(charge=-1), O - H, O - H))
_permanganate = ion(Mn(double - O, double - O, double - O, O(charge=-1)))
_mercurous = ion(Hg(charge=1) - Hg(charge=1))
_alane = molecule(Al(H, H, H))
_phosphine = molecule(P(H, H, H))

# Standard potentials of half-reactions in acid, at 25 degrees Celsius, against hydrogen, in
# volts, from OpenStax, Chemistry 2e, appendix L (https://openstax.org/books/chemistry-2e/pages/
# l-standard-electrode-half-cell-potentials). H+ stands for the H3O+ that it prints.
_TABLE = {
    "Ag+/Ag": (reaction(ion(Ag, 1) + electron >> molecule(Ag)), "0.7996"),
    "Au3+/Au": (reaction(ion(Au, 3) + 3 * electron >> molecule(Au)), "1.498"),
    "Cu2+/Cu": (reaction(ion(Cu, 2) + 2 * electron >> molecule(Cu)), "0.337"),
    "Cu2+/Cu+": (reaction(ion(Cu, 2) + electron >> ion(Cu, 1)), "0.153"),
    "Cu+/Cu": (reaction(ion(Cu, 1) + electron >> molecule(Cu)), "0.521"),
    "Zn2+/Zn": (reaction(ion(Zn, 2) + 2 * electron >> molecule(Zn)), "-0.7618"),
    "Fe2+/Fe": (reaction(ion(Fe, 2) + 2 * electron >> molecule(Fe)), "-0.447"),
    "Fe3+/Fe2+": (reaction(ion(Fe, 3) + electron >> ion(Fe, 2)), "0.771"),
    "Pb2+/Pb": (reaction(ion(Pb, 2) + 2 * electron >> molecule(Pb)), "-0.1262"),
    "Mg2+/Mg": (reaction(ion(Mg, 2) + 2 * electron >> molecule(Mg)), "-2.372"),
    "Al3+/Al": (reaction(ion(Al, 3) + 3 * electron >> molecule(Al)), "-1.662"),
    "Ni2+/Ni": (reaction(ion(Ni, 2) + 2 * electron >> molecule(Ni)), "-0.257"),
    "Cr3+/Cr2+": (reaction(ion(Cr, 3) + electron >> ion(Cr, 2)), "-0.407"),
    "Cr2+/Cr": (reaction(ion(Cr, 2) + 2 * electron >> molecule(Cr)), "-0.913"),
    "Cr3+/Cr": (reaction(ion(Cr, 3) + 3 * electron >> molecule(Cr)), "-0.744"),
    "Hg2+/Hg2^2+": (reaction(2 * ion(Hg, 2) + 2 * electron >> _mercurous), "0.92"),
    "Hg2^2+/Hg": (reaction(_mercurous + 2 * electron >> 2 * molecule(Hg)), "0.7973"),
    "Hg2+/Hg": (reaction(ion(Hg, 2) + 2 * electron >> molecule(Hg)), "0.851"),
    "H+/H2": (reaction(2 * _H + 2 * electron >> hydrogen), "0"),
    "NO3-/NO": (reaction(_nitrate + 4 * _H + 3 * electron >> nitric_oxide + 2 * water), "0.957"),
    "MnO4-/Mn2+": (
        reaction(_permanganate + 8 * _H + 5 * electron >> ion(Mn, 2) + 4 * water),
        "1.507",
    ),
    "O2/H2O2": (reaction(oxygen + 2 * _H + 2 * electron >> hydrogen_peroxide), "0.695"),
    "H2O2/H2O": (reaction(hydrogen_peroxide + 2 * _H + 2 * electron >> 2 * water), "1.776"),
}
couples = tuple(_TABLE)


def half_reaction(couple):
    """The half-reaction of a couple such as "Cu2+/Cu", written as electrons taken up."""
    if couple not in _TABLE:
        raise ChemError(f"{couple} is not in the table; the couples are {', '.join(_TABLE)}")
    return _TABLE[couple][0]


def standard_potential(couple):
    """The standard potential of a couple against hydrogen."""
    half_reaction(couple)
    return quantity(f"{_TABLE[couple][1]} V")


def electrons_taken(couple):
    """How many electrons the half-reaction of a couple takes up."""
    return amount(electron, half_reaction(couple).reactants)


def cell_voltage(taking, giving):
    """The standard voltage of a cell where the first couple takes electrons from the second."""
    return standard_potential(taking) - standard_potential(giving)


def cell_energy(taking, giving):
    """The change in Gibbs energy per mole of the cell's reaction, which moves the electrons
    that both half-reactions can share."""
    moved = _lcm(electrons_taken(taking), electrons_taken(giving))
    return _electrochemistry.cell_gibbs_change(moved, cell_voltage(taking, giving))


def voltage_from_gibbs(electrons, gibbs):
    """The voltage of a cell from the Gibbs energy change of its reaction (the reverse of
    `cell_gibbs_change` in `electrochemistry`)."""
    return -gibbs / (electrons * _faraday)


def _listed(metal, acid):
    """Both couples are in the table."""
    return metal in _TABLE and acid in _TABLE


@law(when=_listed)
def dissolves_in(metal, acid):
    """A metal dissolves in an acid if the acid's oxidant takes its electrons with a falling Gibbs energy.

    Approximate: only the energy is looked at, at standard concentrations. A coating, such as
    the oxide on aluminium, or a slow step can stop what the energy allows.
    """
    return cell_energy(acid, metal) < quantity("0 J/mol")


def latimer_voltage(steps):
    """The potential of the couple that a chain of steps adds up to, by adding Gibbs energies."""
    gibbs = sum(
        (
            _electrochemistry.cell_gibbs_change(electrons_taken(c), standard_potential(c))
            for c in steps
        ),
        quantity("0 J/mol"),
    )
    return voltage_from_gibbs(sum(electrons_taken(c) for c in steps), gibbs)


def _chain(steps, whole):
    """The half-reactions of the steps, added up, are the half-reaction of the whole, or a whole number of times it."""
    total = half_reaction(steps[0])
    for step in steps[1:]:
        total = add_reactions(total, half_reaction(step))
    n, k = amount(electron, total.reactants), electrons_taken(whole)
    if n % k:
        return False
    half = half_reaction(whole)
    return total == (n // k * half.reactants >> n // k * half.products)


@law(when=_chain)
def gibbs_energy_adds(steps, whole):
    """Along a chain of steps, Gibbs energies add, not volts (Latimer).

    Approximate: tabulated potentials are rounded, and agree to 1 mV for copper and chromium.
    The mercury rows of the table are 7.6 mV apart, which is more than rounding.
    """
    return abs(latimer_voltage(steps) - standard_potential(whole)) < quantity("1 mV")


def _meets(species, producing, reducing):
    """The first half-reaction makes the species, and the second uses it up."""
    return (
        producing in _TABLE
        and reducing in _TABLE
        and species in half_reaction(producing).products.amounts
        and species in half_reaction(reducing).reactants.amounts
    )


@law(when=_meets)
def disproportionates(species, producing, reducing):
    """A species splits into a higher and a lower state if it is easier to reduce than to make.

    Approximate: it tells only that the energy allows it, in acid at standard concentrations.
    """
    return standard_potential(reducing) > standard_potential(producing)


# Oxidation numbers from OpenStax, Chemistry 2e, section 4.2 (https://openstax.org/books/
# chemistry-2e/pages/4-2-classifying-chemical-reactions), examples 4.5 and 4.6 and the exercise
# after them: (species, element, number).
_BOOK = [
    (hydrogen_sulfide, S, -2),
    (_sulfite, S, 4),
    (_sulfate, S, 6),
    (_nitrate, N, 5),
    (_ammonium, N, -3),
    (_phosphate, P, 5),
    (_alane, Al, 3),
    (_alane, H, -1),
    (hydrogen_peroxide, O, -1),
    (ethylene, C, -2),
    (carbon_dioxide, C, 4),
    (water, O, -2),
    (oxygen, O, 0),
]


@theorem
def oxidation_numbers_match_the_textbook():
    return all(oxidation_number_of(*row) for row in _BOOK)


@theorem
def a_wrong_oxidation_number_is_false():
    return not (oxidation_number_of(carbon_dioxide, C, 2) or oxidation_number_of(_sulfate, S, 4))


@theorem
def oxidation_numbers_need_bonds_and_a_clear_winner():
    """Formula-only species, and phosphine with its close call, are outside the range."""
    formula_only = molecule(H * 2 + O)
    return not (
        oxidation_number_of.applies(formula_only, O, -2)
        or oxidation_number_of.applies(_phosphine, P, -3)
    )


@theorem
def ethanol_has_two_different_carbons():
    """Each carbon has its own number, so one number for the element is refused."""
    ethanol_ = molecule(C(H * 3) - C(H * 2) - O - H)
    numbers = sorted(n for a, n in zip(_elements(ethanol_), oxidation_numbers(ethanol_)) if a == C)
    try:
        oxidation_state(ethanol_, C)
    except ChemError:
        return numbers == [-3, -1]
    return False


@theorem
def numbers_add_up_for_every_species_here():
    species = [x for x, _, _ in _BOOK] + [_permanganate, _mercurous, nitric_oxide, ozone]
    return all(numbers_add_up_to_the_charge(x, oxidation_numbers(x)) for x in species)


@theorem
def wrong_numbers_do_not_add_up():
    """Water with every atom at +1 is not neutral, and one number short is outside the range."""
    return not numbers_add_up_to_the_charge(water, (1, 1, 1)) and not (
        numbers_add_up_to_the_charge.applies(water, (1, 1))
    )


@theorem
def permanganate_manganese_is_plus_seven_and_ozone_is_balanced():
    """Manganese takes the electrons of four oxygens; ozone's charges are formal, its atoms cancel."""
    return oxidation_state(_permanganate, Mn) == 7 and sorted(oxidation_numbers(ozone)) == [0, 0, 0]


_ethylene_burns = reaction(ethylene + 3 * oxygen >> 2 * carbon_dioxide + 2 * water)
_peroxide_splits = reaction(2 * hydrogen_peroxide >> oxygen + 2 * water)


@theorem
def burning_ethylene_oxidizes_carbon_and_reduces_oxygen():
    """OpenStax example 4.6e: carbon goes from -2 to +4, oxygen from 0 to -2. Twelve electrons."""
    return (
        oxidized(_ethylene_burns) == ("C",)
        and reduced(_ethylene_burns) == ("O",)
        and electrons_transferred(_ethylene_burns) == 12
    )


@theorem
def hydrogen_peroxide_oxidizes_and_reduces_itself():
    """OpenStax example 4.6c: oxygen goes from -1 to 0 and to -2. Two electrons move."""
    return (
        disproportionated(_peroxide_splits) == ("O",)
        and oxidized(_peroxide_splits) == ("O",)
        and reduced(_peroxide_splits) == ("O",)
        and electrons_transferred(_peroxide_splits) == 2
    )


@theorem
def electrons_lost_equal_electrons_gained_only_when_balanced():
    unbalanced = molecule(Zn) + ion(Ag, 1) >> ion(Zn, 2) + molecule(Ag)
    formulas = molecule(H * 2) + molecule(O * 2) >> molecule(H * 2 + O * 2)
    return (
        electrons_lost_equal_electrons_gained(_ethylene_burns)
        and electrons_lost_equal_electrons_gained(_peroxide_splits)
        and not electrons_lost_equal_electrons_gained(unbalanced)
        and not electrons_lost_equal_electrons_gained.applies(formulas)
    )


@theorem
def oxidation_numbers_give_the_electrons_of_every_half_reaction():
    """The table's electron counts come from balancing charge; these come from electronegativity."""
    return all(electrons_transferred(half_reaction(c)) == electrons_taken(c) for c in couples)


@theorem
def the_solver_balances_electrons_as_the_numbers_say():
    """`balance` knows nothing of electronegativity, yet it finds five electrons for manganese."""
    solved = balance(_permanganate + _H + electron >> ion(Mn, 2) + water)
    return amount(electron, solved.reactants) == electrons_transferred(solved) == 5


_zinc_gives = half_reaction("Zn2+/Zn").reverse()
_copper_takes = half_reaction("Cu2+/Cu")
_daniell = reaction(molecule(Zn) + ion(Cu, 2) >> ion(Zn, 2) + molecule(Cu))
_silver_cell = reaction(molecule(Zn) + 2 * ion(Ag, 1) >> ion(Zn, 2) + 2 * molecule(Ag))
_iron_by_permanganate = reaction(
    5 * ion(Fe, 2) + _permanganate + 8 * _H >> 5 * ion(Fe, 3) + ion(Mn, 2) + 4 * water
)


@theorem
def half_reactions_make_the_daniell_cell_and_a_silver_cell():
    return half_reactions_add_up(_zinc_gives, _copper_takes, _daniell) and half_reactions_add_up(
        _zinc_gives, half_reaction("Ag+/Ag"), _silver_cell
    )


@theorem
def five_iron_ions_for_each_permanganate():
    """The electrons are made equal at five, the least common multiple of one and five."""
    iron_gives = half_reaction("Fe3+/Fe2+").reverse()
    return half_reactions_add_up(iron_gives, half_reaction("MnO4-/Mn2+"), _iron_by_permanganate)


@theorem
def mismatched_half_reactions_do_not_add_up():
    """Zinc and copper do not make the silver cell, and two reductions are outside the range."""
    return not half_reactions_add_up(_zinc_gives, _copper_takes, _silver_cell) and not (
        half_reactions_add_up.applies(_copper_takes, half_reaction("Ag+/Ag"), _daniell)
    )


@theorem
def a_daniell_cell_agrees_with_electrochemistry():
    """`electrochemistry` has its own potentials, from the same book, and its own cell energy."""
    taking, giving = ion(Cu, 2), ion(Zn, 2)
    return (
        cell_voltage("Cu2+/Cu", "Zn2+/Zn") == _electrochemistry.standard_voltage(taking, giving)
        and cell_energy("Cu2+/Cu", "Zn2+/Zn")
        == _electrochemistry.cell_gibbs_change(2, cell_voltage("Cu2+/Cu", "Zn2+/Zn"))
        and standard_potential("Ag+/Ag") == _electrochemistry.potentials[ion(Ag, 1)]
        and standard_potential("Pb2+/Pb") == _electrochemistry.potentials[ion(Pb, 2)]
    )


# Gibbs energy of formation of aqueous ions in kJ/mol, from OpenStax, Chemistry 2e, appendix G
# (https://openstax.org/books/chemistry-2e/pages/g-standard-thermodynamic-properties-for-
# selected-substances). They were measured by heat and entropy, not by volts.
_FORMATION = {
    "Cu2+/Cu": "65.49",
    "Cu+/Cu": "50.2",
    "Zn2+/Zn": "-147.1",
    "Ag+/Ag": "77.11",
    "Pb2+/Pb": "-24.43",
    "Mg2+/Mg": "-454.8",
    "Al3+/Al": "-485",
    "Ni2+/Ni": "-46.4",
}


def _from_heat(couple):
    """M^n+ + n/2 H2 -> M + n H+ has the formation energy of the ion, turned around."""
    gibbs = -quantity(f"{_FORMATION[couple]} kJ/mol")
    return voltage_from_gibbs(electrons_taken(couple), gibbs)


@theorem
def potentials_follow_from_formation_energies_to_3_millivolts():
    """Copper, zinc, silver, and lead: a second route to the same number, by thermochemistry."""
    return all(
        abs(_from_heat(c) - standard_potential(c)) < quantity("3 mV")
        for c in ("Cu2+/Cu", "Cu+/Cu", "Zn2+/Zn", "Ag+/Ag", "Pb2+/Pb")
    )


@theorem
def magnesium_aluminium_and_nickel_disagree_by_about_15_millivolts():
    """The two tables of one book differ by 10 to 20 mV for these, more than their rounding."""
    gaps = [abs(_from_heat(c) - standard_potential(c)) for c in ("Mg2+/Mg", "Al3+/Al", "Ni2+/Ni")]
    return all(quantity("10 mV") < g < quantity("20 mV") for g in gaps)


@theorem
def the_daniell_cell_energy_agrees_with_heat_to_a_kilojoule():
    """Zn + Cu2+ -> Zn2+ + Cu from formation energies is -147.1 - 65.49 = -212.59 kJ/mol."""
    heat = quantity("-147.1 kJ/mol") - quantity("65.49 kJ/mol")
    return abs(cell_energy("Cu2+/Cu", "Zn2+/Zn") - heat) < quantity("1 kJ/mol")


@theorem
def a_wrong_electron_count_in_the_heat_route_is_far_off():
    """Reading copper as one electron instead of two gives twice the voltage."""
    gibbs = -quantity(f"{_FORMATION['Cu2+/Cu']} kJ/mol")
    return voltage_from_gibbs(1, gibbs) - standard_potential("Cu2+/Cu") > quantity("0.3 V")


# What happens to a metal in a bath of acid, with where each was seen. H+ is a non-oxidizing
# acid such as hydrochloric or dilute sulfuric acid, and NO3- is nitric acid.
_SEEN = [
    # OpenStax 4.2: Zn(s) + 2 HCl(aq) -> ZnCl2(aq) + H2(g)
    ("Zn2+/Zn", "H+/H2", True),
    # Wikipedia, Reactivity series: Fe(s) + H2SO4(aq) -> FeSO4(aq) + H2(g)
    ("Fe2+/Fe", "H+/H2", True),
    # Wikipedia, Silver: "not attacked by non-oxidising acids", but "dissolves readily in
    # ... dilute or concentrated nitric acid"
    ("Ag+/Ag", "H+/H2", False),
    ("Ag+/Ag", "NO3-/NO", True),
    # Wikipedia, Reactivity series: "Copper and silver will react with nitric acid"
    ("Cu2+/Cu", "NO3-/NO", True),
    # Wikipedia, Aqua regia: "neither constituent acid can dissolve significant quantities
    # [of gold] alone"
    ("Au3+/Au", "H+/H2", False),
    ("Au3+/Au", "NO3-/NO", False),
]


@theorem
def the_metals_that_dissolve_are_those_seen_to():
    return all(dissolves_in(metal, acid) == seen for metal, acid, seen in _SEEN)


@theorem
def dissolving_needs_a_couple_in_the_table():
    """Sodium is not listed, so the law has nothing to say about it."""
    return not dissolves_in.applies("Na+/Na", "H+/H2") and dissolves_in("Zn2+/Zn", "H+/H2")


@theorem
def copper_has_two_halves_that_add_by_gibbs_energy():
    """Copper(II) to copper(I) to copper, and chromium(III) to (II) to the metal."""
    return gibbs_energy_adds(("Cu2+/Cu+", "Cu+/Cu"), "Cu2+/Cu") and gibbs_energy_adds(
        ("Cr3+/Cr2+", "Cr2+/Cr"), "Cr3+/Cr"
    )


@theorem
def adding_volts_or_averaging_them_is_wrong():
    """Copper's volts add to 0.674, and chromium's plain average is -0.66, not -0.744."""
    copper = standard_potential("Cu2+/Cu+") + standard_potential("Cu+/Cu")
    chromium = (standard_potential("Cr3+/Cr2+") + standard_potential("Cr2+/Cr")) / 2
    return (
        copper == quantity("0.674 V")
        and chromium == quantity("-0.66 V")
        and abs(copper - standard_potential("Cu2+/Cu")) > quantity("0.3 V")
        and abs(chromium - standard_potential("Cr3+/Cr")) > quantity("80 mV")
    )


@theorem
def steps_that_do_not_make_the_whole_are_outside_the_range():
    """Copper's two steps do not make silver, and one step of three electrons is not two."""
    return not gibbs_energy_adds.applies(("Cu2+/Cu+", "Cu+/Cu"), "Ag+/Ag") and not (
        gibbs_energy_adds.applies(("Cr3+/Cr2+", "Cr2+/Cr"), "Cu2+/Cu")
    )


@theorem
def the_mercury_rows_of_the_table_are_not_quite_consistent():
    """Two steps add to 0.8587 V, but the table says 0.851 V: 7.6 mV, beyond its rounding."""
    steps = ("Hg2+/Hg2^2+", "Hg2^2+/Hg")
    gap = latimer_voltage(steps) - standard_potential("Hg2+/Hg")
    return not gibbs_energy_adds(steps, "Hg2+/Hg") and quantity("7 mV") < gap < quantity("8 mV")


@theorem
def copper_one_and_hydrogen_peroxide_disproportionate():
    """Copper(I) is easier to reduce (0.521 V) than to make (0.153 V), as is hydrogen peroxide.

    Wikipedia, Copper(I) chloride: in water it "slowly undergoes disproportionation", and
    OpenStax example 4.6c does the same for hydrogen peroxide.
    """
    cuprous = ion(Cu, 1)
    copper = combine(half_reaction("Cu2+/Cu+").reverse(), half_reaction("Cu+/Cu"))
    peroxide = combine(half_reaction("O2/H2O2").reverse(), half_reaction("H2O2/H2O"))
    return (
        disproportionates(cuprous, "Cu2+/Cu+", "Cu+/Cu")
        and disproportionates(hydrogen_peroxide, "O2/H2O2", "H2O2/H2O")
        and copper == reaction(2 * cuprous >> ion(Cu, 2) + molecule(Cu))
        and peroxide == _peroxide_splits
        and disproportionated(copper) == ("Cu",)
    )


@theorem
def iron_two_and_chromium_two_do_not_disproportionate():
    """Iron(II) and chromium(II) sit lower than what makes them, and outside the range
    is a species that neither half-reaction mentions."""
    return (
        not disproportionates(ion(Fe, 2), "Fe3+/Fe2+", "Fe2+/Fe")
        and not disproportionates(ion(Cr, 2), "Cr3+/Cr2+", "Cr2+/Cr")
        and not disproportionates.applies(ion(Zn, 2), "Fe3+/Fe2+", "Fe2+/Fe")
    )
