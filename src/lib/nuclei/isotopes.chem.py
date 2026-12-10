"""Isotopes: atoms of one element with different numbers of neutrons.

Masses are of neutral atoms, electrons included, and come from AME2020. Half-lives and
abundances come from NUBASE2020 (both at https://www-nds.iaea.org/amdc/). Abundances vary a
little from place to place, so they are written as plain representative numbers. Only
isotopes that this library uses are listed.

To find a small difference between masses, subtract `daltons` rather than `mass`. The dalton
has an uncertainty of its own, which would otherwise count once for each mass.
"""

from chemlean import *

_dalton = use("constants").dalton
_particles = use("particles")
_AME = "AME2020"
_NUBASE = "NUBASE2020"


def atomic_number(atom):
    """How many protons the nucleus of an element has."""
    if len(atom.atoms) != 1:
        raise ChemError(f"{atom} is not one element")
    return next(iter(atom.atoms)).number


def nucleus(protons, mass_number):
    """Look up an isotope by its protons and its total number of protons and neutrons."""
    key = (protons, mass_number)
    if key not in _found:
        known = dict(_nuclides.nuclide(*key).properties)
        if "daltons" in known:
            known["mass"] = known["daltons"] * _dalton
        _found[key] = thing(_nuclides.nuclide(*key).name, **known)
    return _found[key]


def isotope(atom, mass_number):
    """Look up an isotope, such as `isotope(C, 14)`."""
    return nucleus(atomic_number(atom), mass_number)


def isotopes_of(atom):
    """Every known isotope of an element, from the lightest."""
    protons = atomic_number(atom)
    return [nucleus(protons, n.mass_number) for n in _nuclides.nuclides(protons)]


@law
def mass_number_counts_nucleons(isotope_):
    """The mass number is the number of protons plus neutrons."""
    return isotope_.mass_number == isotope_.protons + isotope_.neutrons


def average_weight(atom):
    """The average atomic weight of an element, from the isotopes listed here."""
    found = [
        i for i in isotopes if i.protons == atomic_number(atom) and "abundance" in i.properties
    ]
    total = sum(i.abundance for i in found)
    if abs(total - 1) > exact("0.001"):
        raise ChemError(f"the isotopes of {atom} listed here make up only {float(total):.1%} of it")
    return sum(i.daltons * i.abundance for i in found) / total


@law
def isotopes_give_the_atomic_weight(atom, weight):
    """The weight of an element is the average over its isotopes, by how common each is.

    Good to about one part in 2000, because abundances vary between samples.
    """
    return abs(average_weight(atom) - weight) < weight / 2000


@theorem
def every_isotope_counts_its_nucleons():
    return all(mass_number_counts_nucleons(i) for i in isotopes)


@theorem
def chlorine_weighs_35_45_because_it_is_a_mixture():
    return all(isotopes_give_the_atomic_weight(atom, mass(atom)) for atom in (H, C, N, O, Cl))


@theorem
def an_atom_weighs_less_than_its_parts():
    """The missing mass is the energy that binds the nucleus."""
    helium = isotope(He, 4)
    parts = 2 * _particles.proton.mass + 2 * _particles.neutron.mass + 2 * _particles.electron.mass
    return parts * exact("0.992") < helium.mass < parts * exact("0.993")


@theorem
def chlorine_does_not_weigh_a_whole_number():
    return not isotopes_give_the_atomic_weight(Cl, exact(35))
