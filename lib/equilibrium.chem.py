"""Where a reversible reaction settles."""

from chemlean import *

_STANDARD = quantity("1 mol/L")


def reaction_quotient(r, concentrations):
    """Products over reactants, each raised to its coefficient.

    `concentrations` maps each species, as written, to its concentration. Leave pure
    solids, pure liquids, and solvents out of the reaction you pass in.
    """

    def side(contents):
        result = exact(1)
        for s, n in contents.amounts.items():
            result = (concentrations[str(s)] / _STANDARD) ** n * result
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


_split = reaction("N2O4 -> 2 NO2")
_mixture = {"N2O4": quantity("0.5 mol/L"), "NO2": quantity("0.1 mol/L")}


@theorem
def quotient_uses_the_coefficients():
    return mass_action(_split, _mixture, exact("0.02"))


@theorem
def too_little_product_makes_more():
    return moves_forward(_split, _mixture, exact("0.05"))
