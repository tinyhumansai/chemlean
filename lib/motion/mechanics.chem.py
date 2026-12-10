"""Motion, force, and gravity, for things much slower than light."""

from chemlean import *

_constants = use("constants")


@law
def newton_second(force, mass_, acceleration):
    """Force equals mass times acceleration."""
    return force == mass_ * acceleration


@law
def newton_third(force_on_a, force_on_b):
    """When two things push on each other, the forces are equal and opposite."""
    return force_on_a == -force_on_b


def gravity(mass_a, mass_b, distance):
    """The attraction between two masses (Newton). `distance` is between their centres."""
    return _constants.gravitational * mass_a * mass_b / distance**2


def kinetic_energy(mass_, speed):
    """The energy of motion."""
    return mass_ * speed**2 / 2


def rest_energy(mass_):
    """The energy equivalent of a mass at rest (Einstein)."""
    return mass_ * _constants.speed_of_light**2


@theorem
def a_newton_moves_a_kilogram():
    return newton_second(quantity("1 N"), quantity("1 kg"), quantity("1 m s^-2"))


@theorem
def pushes_come_in_pairs():
    return newton_third(quantity("3 N"), quantity("-3 N"))


@theorem
def earth_pulls_with_about_9_8_newtons_per_kilogram():
    pull = gravity(quantity("5.972e24 kg"), quantity("1 kg"), quantity("6371 km"))
    return abs(pull - quantity("9.82 N")) < quantity("0.01 N")


@theorem
def kinetic_energy_is_an_energy():
    return kinetic_energy(quantity("2 kg"), quantity("3 m/s")) == quantity("9 J")


@theorem
def a_gram_holds_about_90_terajoules():
    return abs(rest_energy(quantity("1 g")) - quantity("89876 GJ")) < quantity("1 GJ")
