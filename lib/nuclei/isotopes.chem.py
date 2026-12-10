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


def _isotope(atom, mass_number, daltons, abundance=None, half_life=None):
    protons = atomic_number(atom)
    known = {"protons": protons, "neutrons": mass_number - protons, "mass_number": mass_number}
    # Carbon-12 defines the scale on which the others are measured, so it is exact.
    known["daltons"] = measured(daltons, _AME) if "(" in daltons else exact(daltons)
    known["mass"] = known["daltons"] * _dalton
    if abundance:
        known["abundance"] = exact(abundance)
    if half_life:
        known["half_life"] = measured(half_life, _NUBASE)
    return thing(f"{atom}-{mass_number}", **known)


isotopes = (
    _isotope(H, 1, "1.007825031898(14)", abundance="0.999855"),
    _isotope(H, 2, "2.014101777844(15)", abundance="0.000145"),
    _isotope(H, 3, "3.01604928132(8)", half_life="12.32(2) yr"),
    _isotope(He, 3, "3.01602932197(6)", abundance="0.000002"),
    _isotope(He, 4, "4.00260325413(16)", abundance="0.999998"),
    _isotope(C, 12, "12", abundance="0.9894"),
    _isotope(C, 13, "13.00335483534(25)", abundance="0.0106"),
    _isotope(C, 14, "14.00324198862(403)", half_life="5.70(3)e3 yr"),
    _isotope(N, 14, "14.00307400425(24)", abundance="0.996205"),
    _isotope(N, 15, "15.00010889827(62)", abundance="0.003795"),
    _isotope(O, 16, "15.99491461926(32)", abundance="0.99757"),
    _isotope(O, 17, "16.99913175595(69)", abundance="0.0003835"),
    _isotope(O, 18, "17.99915961214(69)", abundance="0.002045"),
    _isotope(Cl, 35, "34.968852694(38)", abundance="0.758"),
    _isotope(Cl, 37, "36.965902573(55)", abundance="0.242"),
    _isotope(Ar, 40, "39.96238312204(234)", abundance="0.996035"),
    _isotope(K, 40, "39.963998165(60)", abundance="0.000117", half_life="1.248(3)e9 yr"),
    _isotope(Fe, 56, "55.934935537(287)", abundance="0.91754"),
    _isotope(Ni, 62, "61.928344753(455)", abundance="0.036345"),
    _isotope(Kr, 92, "91.926173092(2900)", half_life="1.840(8) s"),
    _isotope(Ba, 141, "140.914403653(5709)", half_life="18.27(7) min"),
    _isotope(Au, 197, "196.966570103(581)", abundance="1"),
    _isotope(Pb, 206, "205.974465210(1228)", abundance="0.241"),
    _isotope(Rn, 222, "222.017576017(2086)", half_life="3.8215(2) day"),
    _isotope(Ra, 226, "226.025408186(2068)", half_life="1.600(7)e3 yr"),
    _isotope(Th, 234, "234.043599801(2779)", half_life="24.107(24) day"),
    _isotope(U, 235, "235.043928117(1198)", abundance="0.007204", half_life="704(1)e6 yr"),
    _isotope(U, 238, "238.050786936(1601)", abundance="0.992742", half_life="4.463(3)e9 yr"),
)


def nucleus(protons, mass_number):
    """Look up an isotope by its protons and its total number of protons and neutrons."""
    for isotope_ in isotopes:
        if (isotope_.protons, isotope_.mass_number) == (protons, mass_number):
            return isotope_
    raise ChemError(f"no isotope with {protons} protons and mass number {mass_number} is listed")


def isotope(atom, mass_number):
    """Look up an isotope, such as `isotope(C, 14)`."""
    return nucleus(atomic_number(atom), mass_number)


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
