"""Radioactive decay. Nobody can say when one nucleus will decay, only how likely it is."""

from chemlean import *

_constants = use("constants")
_dalton_energy = _constants.dalton * _constants.speed_of_light**2
_interactions = use("interactions")
_isotopes = use("isotopes")
_particles = use("particles")


def chance_to_survive(time, half_life):
    """The chance that one nucleus or particle has not decayed yet."""
    return exp(-log(2) * time / half_life)


def mean_life(half_life):
    """The average time before decay. Particle tables list this as the lifetime."""
    return half_life / log(2)


def activity(count_, half_life):
    """How many of them decay per unit of time."""
    return count_ / mean_life(half_life)


def age(remaining, half_life):
    """How long ago a sample was whole, from the fraction that is left."""
    return -log(remaining) / log(2) * half_life


@law
def exponential_decay(at_start, left, time, half_life):
    """The expected number left halves with every half-life.

    This is an average. A real sample strays from it by about the square root of the number.
    """
    return agrees(left, at_start * chance_to_survive(time, half_life))


def alpha_decay(isotope_):
    """The isotope left after a nucleus throws out a helium nucleus."""
    return _isotopes.nucleus(isotope_.protons - 2, isotope_.mass_number - 4)


def beta_decay(isotope_):
    """The isotope left after a neutron turns into a proton, an electron, and an antineutrino."""
    return _isotopes.nucleus(isotope_.protons + 1, isotope_.mass_number)


def alpha_energy(isotope_):
    """The energy that alpha decay releases. Decay needs it to be above zero."""
    helium = _isotopes.isotope(He, 4)
    return (isotope_.daltons - alpha_decay(isotope_).daltons - helium.daltons) * _dalton_energy


def beta_energy(isotope_):
    """The energy that beta decay releases, for neutral atoms.

    The new atom gains a proton and keeps an electron, so the electron is already counted.
    """
    return (isotope_.daltons - beta_decay(isotope_).daltons) * _dalton_energy


_carbon = _isotopes.isotope(C, 14)


@theorem
def two_half_lives_leave_a_quarter():
    life = _carbon.half_life
    return exponential_decay(1000, 250, 2 * life, life)


@theorem
def radium_turns_into_radon():
    radium = _isotopes.isotope(Ra, 226)
    energy = alpha_energy(radium)
    return alpha_decay(radium).name == "Rn-222" and abs(energy - quantity("4.871 MeV")) < quantity(
        "0.001 MeV"
    )


@theorem
def carbon_14_turns_into_nitrogen():
    energy = beta_energy(_carbon)
    return beta_decay(_carbon).name == "N-14" and abs(energy - quantity("156.48 keV")) < quantity(
        "0.02 keV"
    )


@theorem
def beta_decay_is_a_neutron_decaying():
    """The same process that the `interactions` program allows for a free neutron."""
    p = _particles
    after = [p.proton, p.electron, p.antiparticle(p.electron_neutrino)]
    return _interactions.can_decay(p.neutron, after)


@theorem
def wood_with_a_quarter_of_its_carbon_14_is_about_11400_years_old():
    found = age(exact("0.25"), _carbon.half_life)
    return abs(found - quantity("11400 yr")) < quantity("200 yr")


@theorem
def a_gram_of_radium_decays_about_37_billion_times_a_second():
    """This was the original definition of the curie."""
    radium = _isotopes.isotope(Ra, 226)
    rate = activity(quantity("1 g") / radium.mass, radium.half_life)
    return abs(rate - quantity("36.6 GBq")) < quantity("0.6 GBq")
