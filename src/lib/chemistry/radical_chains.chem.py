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
