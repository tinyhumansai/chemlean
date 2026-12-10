"""Where a reversible reaction settles."""

from chemlean import *

_STANDARD = quantity("1 mol/L")


def reaction_quotient(r, concentrations):
    """Products over reactants, each raised to its coefficient.

    `concentrations` maps each species to its concentration. Leave pure
    solids, pure liquids, and solvents out of the reaction you pass in.
    """

    def side(contents):
        result = exact(1)
        for s, n in contents.amounts.items():
            result = (concentrations[s] / _STANDARD) ** n * result
        return result

    return side(r.products) / side(r.reactants)


@law
def mass_action(r, concentrations, constant):
    """At equilibrium the reaction quotient equals the equilibrium constant.

    Approximate: it uses concentrations in place of activities, which suits dilute mixtures.
    """
    return reaction_quotient(r, concentrations) == constant


@law
def moves_forward(r, concentrations, constant):
    """A reaction makes more product while its quotient is below the equilibrium constant."""
    return reaction_quotient(r, concentrations) < constant


_pair, _single = molecule(N * 2 + O * 4), molecule(N + O * 2)
_split = reaction(_pair >> 2 * _single)
_mixture = {_pair: quantity("0.5 mol/L"), _single: quantity("0.1 mol/L")}


@theorem
def quotient_uses_the_coefficients():
    return mass_action(_split, _mixture, exact("0.02"))


@theorem
def too_little_product_makes_more():
    return moves_forward(_split, _mixture, exact("0.05"))
