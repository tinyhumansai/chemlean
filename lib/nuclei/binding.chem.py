"""The energy that holds nuclei together, and what fission and fusion release."""

from chemlean import *

_c = use("constants").speed_of_light
_isotopes = use("isotopes")
_neutron = use("particles").neutron
_hydrogen = _isotopes.isotope(H, 1)


def binding_energy(isotope_):
    """The energy needed to take a nucleus apart, from the mass it lacks."""
    parts = isotope_.protons * _hydrogen.mass + isotope_.neutrons * _neutron.mass
    return (parts - isotope_.mass) * _c**2


def binding_per_nucleon(isotope_):
    """The binding energy shared out over every proton and neutron."""
    return binding_energy(isotope_) / isotope_.mass_number


def energy_released(before, after):
    """The energy freed when nuclei change, from the mass that disappears.

    Each side is a list of isotopes and neutrons. Both sides must hold the same electrons.
    """
    return (sum(x.mass for x in before) - sum(x.mass for x in after)) * _c**2


def _root(x, n):
    return exp(log(x) / n)


def estimated_binding(protons, mass_number):
    """The binding energy from the semi-empirical mass formula, with Rohlf's coefficients.

    It treats the nucleus as a drop of liquid: neighbours attract, the surface has fewer of
    them, protons repel, and equal and even numbers of protons and neutrons are favoured.
    """
    a, z = mass_number, protons
    evenness = {(0, 0): 1, (1, 1): -1}.get((z % 2, (a - z) % 2), 0)
    megaelectronvolts = (
        exact("15.75") * a
        - exact("17.8") * _root(a, 3) ** 2
        - exact("0.711") * z * (z - 1) / _root(a, 3)
        - exact("23.7") * (a - 2 * z) ** 2 / a
        + exact("11.18") * evenness / sqrt(a)
    )
    return megaelectronvolts * quantity("1 MeV")


def _heavy(isotope_):
    """The nucleus has at least 20 protons and neutrons."""
    return isotope_.mass_number >= 20


@law(when=_heavy)
def liquid_drop(isotope_):
    """A heavy nucleus is bound about as strongly as a drop of liquid would be.

    Approximate: within 2%, and within 1% above mass number 50. It misses the extra binding
    of full nuclear shells.
    """
    measured_ = binding_energy(isotope_)
    estimate = estimated_binding(isotope_.protons, isotope_.mass_number)
    return abs(measured_ - estimate) < measured_ * exact("0.02")


@theorem
def the_formula_fits_every_heavy_isotope_listed():
    heavy = [i for i in _isotopes.isotopes if liquid_drop.applies(i)]
    return len(heavy) > 10 and all(liquid_drop(i) for i in heavy)


@theorem
def the_formula_does_not_cover_helium():
    return not liquid_drop.applies(_isotopes.isotope(He, 4))


@theorem
def nickel_62_is_bound_most_tightly():
    nickel = binding_per_nucleon(_isotopes.isotope(Ni, 62))
    others = [i for i in _isotopes.isotopes if i.name not in ("Ni-62", "H-1")]
    return all(binding_per_nucleon(i) < nickel for i in others)


@theorem
def helium_is_held_by_28_3_megaelectronvolts():
    energy = binding_energy(_isotopes.isotope(He, 4))
    return abs(energy - quantity("28.296 MeV")) < quantity("0.001 MeV")


@theorem
def splitting_uranium_frees_about_173_megaelectronvolts():
    fragments = [_isotopes.isotope(Ba, 141), _isotopes.isotope(Kr, 92), *[_neutron] * 3]
    energy = energy_released([_isotopes.isotope(U, 235), _neutron], fragments)
    return abs(energy - quantity("173.3 MeV")) < quantity("0.1 MeV")


@theorem
def joining_hydrogen_frees_17_6_megaelectronvolts():
    fuel = [_isotopes.isotope(H, 2), _isotopes.isotope(H, 3)]
    energy = energy_released(fuel, [_isotopes.isotope(He, 4), _neutron])
    return abs(energy - quantity("17.59 MeV")) < quantity("0.01 MeV")
