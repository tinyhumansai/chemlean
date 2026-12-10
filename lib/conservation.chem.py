"""What a chemical reaction cannot change."""

from chemlean import *


@law
def atoms_are_conserved(r):
    """A chemical reaction rearranges atoms and never makes, destroys, or converts them."""
    left, right = r.reactants.atoms, r.products.atoms
    return all(left[element] == right[element] for element in left | right)


@law
def charge_is_conserved(r):
    """The net charge before a reaction equals the net charge after it."""
    return charge(r.reactants) == charge(r.products)


@law
def mass_is_conserved(r):
    """The mass of the reactants equals the mass of the products.

    The mass equivalent of the energy released is neglected, as is usual in chemistry.
    """
    return mass(r.reactants) == mass(r.products)


_hydrogen, _oxygen, _water = molecule(H * 2), molecule(O * 2), molecule(H * 2 + O)
_burn = reaction(molecule(C + H * 4) + 2 * _oxygen >> molecule(C + O * 2) + 2 * _water)
_lopsided = _hydrogen >> _water


@theorem
def burning_methane_obeys_all_three():
    return atoms_are_conserved(_burn) and charge_is_conserved(_burn) and mass_is_conserved(_burn)


@theorem
def atoms_cannot_appear():
    return not atoms_are_conserved(_lopsided) and not mass_is_conserved(_lopsided)


@theorem
def charge_cannot_appear():
    return not charge_is_conserved(ion(Fe, +2) >> ion(Fe, +3))
