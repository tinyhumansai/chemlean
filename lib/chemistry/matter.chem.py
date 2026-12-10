"""Matter: moles, mass, and the number of particles."""

from chemlean import *

constants = use("constants")


def molar_mass(x):
    """The mass of one mole, with its unit."""
    return mass(x) * quantity("1 g/mol")


def moles(of, sample_mass):
    """How many moles a mass of a substance is."""
    return sample_mass / molar_mass(of)


def particles(n):
    """How many particles are in an amount of substance."""
    return n * constants.avogadro


@law
def definite_proportions(element, x, element_mass, total_mass):
    """A pure compound always holds each element in the same proportion by mass."""
    return element_mass * mass(x) == total_mass * count(element, x) * mass(element)


_water = molecule(H * 2 + O)


@theorem
def a_mole_of_water():
    return moles(_water, quantity("18.015 g")) == quantity("1 mol")


@theorem
def water_holds_oxygen():
    return definite_proportions(O, _water, quantity("15.999 g"), quantity("18.015 g"))
