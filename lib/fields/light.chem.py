"""Light and the energy it carries."""

from chemlean import *

_constants = use("constants")


@law
def wave_speed(wavelength, frequency):
    """In a vacuum, wavelength times frequency is the speed of light."""
    return wavelength * frequency == _constants.speed_of_light


def photon_energy(wavelength):
    """The energy of one photon (Planck and Einstein)."""
    return _constants.planck * _constants.speed_of_light / wavelength


def matter_wavelength(momentum):
    """The wavelength of a moving particle (de Broglie)."""
    return _constants.planck / momentum


@theorem
def a_metre_wave():
    return wave_speed(quantity("1 m"), quantity("299792458 Hz"))


@theorem
def green_light_carries_about_2_3_electronvolts():
    return abs(photon_energy(quantity("532 nm")) - quantity("2.33 eV")) < quantity("0.01 eV")


@theorem
def light_can_break_a_chlorine_molecule():
    """The bond in Cl2 takes about 243 kJ/mol, which light of 450 nm carries."""
    per_mole = photon_energy(quantity("450 nm")) * _constants.avogadro
    return per_mole > quantity("243 kJ/mol")
