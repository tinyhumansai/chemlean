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
_ions = {"Zn": 2, "Cu": 2, "Mg": 2, "Al": 3, "Ni": 2, "Pb": 2, "Fe": 2, "Ag": 1, "Hg": 2, "Au": 3}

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
