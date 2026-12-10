"""How electrons fill an atom, for neutral atoms in their lowest state.

A configuration is a dictionary from each subshell, written (n, angular), to its electrons. The
letters s, p, d, and f stand for angular = 0, 1, 2, and 3.
"""

from chemlean import *

_hydrogen = use("hydrogen")
_identical = use("identical_particles")
_isotopes = use("isotopes")

# Subshells fill in order of n + angular, and then of n (Madelung's rule).
_ORDER = sorted(
    ((n, angular) for n in range(1, 9) for angular in range(min(n, 4))),
    key=lambda s: (s[0] + s[1], s[0]),
)

# Where nature departs from the rule: electrons moved, as (from, to, how many). These are all
# the differences from the table at https://pubchem.ncbi.nlm.nih.gov/periodic-table. The
# heaviest atoms there are predicted, not measured, and for lawrencium sources disagree.
_MOVED = {
    "Cr": ((4, 0), (3, 2), 1),
    "Cu": ((4, 0), (3, 2), 1),
    "Nb": ((5, 0), (4, 2), 1),
    "Mo": ((5, 0), (4, 2), 1),
    "Ru": ((5, 0), (4, 2), 1),
    "Rh": ((5, 0), (4, 2), 1),
    "Pd": ((5, 0), (4, 2), 2),
    "Ag": ((5, 0), (4, 2), 1),
    "La": ((4, 3), (5, 2), 1),
    "Ce": ((4, 3), (5, 2), 1),
    "Gd": ((4, 3), (5, 2), 1),
    "Pt": ((6, 0), (5, 2), 1),
    "Au": ((6, 0), (5, 2), 1),
    "Ac": ((5, 3), (6, 2), 1),
    "Th": ((5, 3), (6, 2), 2),
    "Pa": ((5, 3), (6, 2), 1),
    "U": ((5, 3), (6, 2), 1),
    "Np": ((5, 3), (6, 2), 1),
    "Cm": ((5, 3), (6, 2), 1),
}


def capacity(angular):
    """How many electrons a subshell holds: one for each state, with two directions of spin."""
    return 2 * (2 * angular + 1)


def filling_order(electrons):
    """The configuration that the filling rule predicts."""
    filled = {}
    for n, angular in _ORDER:
        if here := min(electrons, capacity(angular)):
            filled[n, angular] = here
            electrons -= here
    return filled


def configuration(atom):
    """The configuration of an element, with the known exceptions."""
    filled = filling_order(_isotopes.atomic_number(atom))
    if str(atom) in _MOVED:
        source, target, moved = _MOVED[str(atom)]
        filled[source] -= moved
        filled[target] = filled.get(target, 0) + moved
    return {subshell: number for subshell, number in filled.items() if number}


def unpaired(number, angular):
    """How many electrons of a subshell are alone in their orbital.

    Hund's rule: electrons spread over the orbitals of a subshell before they pair up.
    """
    orbitals = 2 * angular + 1
    return number if number <= orbitals else 2 * orbitals - number


def unpaired_electrons(atom):
    """How many unpaired electrons an atom has. Any at all make it magnetic."""
    return sum(unpaired(number, angular) for (_, angular), number in configuration(atom).items())


def period(atom):
    """The row of the periodic table: the highest n in use."""
    if str(atom) == "Pd":
        return 5
    return max(n for n, _ in configuration(atom))


def valence_electrons(atom):
    """The outer s and p electrons of a main-group element, which form its bonds."""
    filled = configuration(atom)
    last = max(filled, key=_ORDER.index)
    if last[1] > 1:
        raise ChemError(f"{atom} is not a main-group element")
    outer = period(atom)
    return sum(number for (n, _), number in filled.items() if n == outer)


def is_noble(atom):
    """Whether the outer shell is full, which leaves an element almost inert."""
    return str(atom) == "He" or (
        (period(atom), 1) in configuration(atom) and valence_electrons(atom) == 8
    )


@law
def respects_exclusion(filled):
    """No subshell holds more electrons than it has states."""
    return all(number <= capacity(angular) for (_, angular), number in filled.items())


@law
def filling_rule(atom):
    """Subshells fill in order of n + angular, and then of n.

    Approximate: 19 elements depart from it, because nearby subshells have similar energies.
    """
    return configuration(atom) == filling_order(_isotopes.atomic_number(atom))


@theorem
def capacities_come_from_exclusion():
    """One electron for each state that `hydrogen` lists, as `identical_particles` demands."""
    in_level_4 = _hydrogen.states(4)
    counted = [sum(1 for state in in_level_4 if state[1] == angular) for angular in range(4)]
    return counted == [capacity(angular) for angular in range(4)] and all(
        _identical.exclusion([in_level_4.count(state)]) for state in in_level_4
    )


@theorem
def iron_has_four_unpaired_electrons():
    return (
        configuration(Fe)
        == {(1, 0): 2, (2, 0): 2, (2, 1): 6, (3, 0): 2, (3, 1): 6} | {(4, 0): 2, (3, 2): 6}
        and unpaired_electrons(Fe) == 4
    )


@theorem
def chromium_and_copper_break_the_rule():
    return filling_rule(Fe) and not filling_rule(Cr) and not filling_rule(Cu)


@theorem
def exceptions_still_respect_exclusion():
    return all(respects_exclusion(configuration(atom)) for atom in (Cr, Cu, Pd, Gd, Au, Th, Cm))


@theorem
def noble_gases_have_full_shells():
    return all(is_noble(a) for a in (He, Ne, Ar, Kr, Xe, Rn)) and not any(
        is_noble(a) for a in (H, O, Cl, Na, Ca)
    )


@theorem
def carbon_has_four_outer_electrons_and_oxygen_six():
    return valence_electrons(C) == 4 and valence_electrons(O) == 6 and period(O) == 2
