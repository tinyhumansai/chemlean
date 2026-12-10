"""Gases. These laws are approximations, best at low pressure and high temperature."""

from chemlean import *

_R = use("constants").gas_constant


@law
def ideal_gas(pressure, volume, n, temperature):
    """Pressure times volume equals moles times the gas constant times temperature.

    Approximate: it ignores the size of the molecules and the forces between them.
    """
    return pressure * volume == n * _R * temperature


@law
def boyle(p1, v1, p2, v2):
    """At a fixed temperature and amount, pressure times volume stays the same."""
    return p1 * v1 == p2 * v2


@law
def charles(v1, t1, v2, t2):
    """At a fixed pressure and amount, volume is proportional to absolute temperature."""
    return v1 * t2 == v2 * t1


@law
def dalton(total, partial_pressures):
    """The pressure of a mixture is the sum of the pressures each gas has on its own."""
    return total == sum(partial_pressures)


def ideal_gas_volume(pressure, n, temperature):
    """The volume an ideal gas takes up."""
    return n * _R * temperature / pressure


_molar_volume = ideal_gas_volume(quantity("1 bar"), quantity("1 mol"), quantity("273.15 K"))


@theorem
def a_mole_of_gas_fills_about_22_7_litres():
    return abs(_molar_volume - quantity("22.711 L")) < quantity("0.001 L")


@theorem
def the_volume_obeys_the_law():
    return ideal_gas(quantity("1 bar"), _molar_volume, quantity("1 mol"), quantity("273.15 K"))


@theorem
def halving_the_volume_doubles_the_pressure():
    return boyle(quantity("1 atm"), quantity("2 L"), quantity("2 atm"), quantity("1 L"))


@theorem
def heating_expands_a_gas():
    return charles(quantity("1 L"), quantity("300 K"), quantity("2 L"), quantity("600 K"))


@theorem
def air_pressure_is_shared():
    return dalton(quantity("100 kPa"), [quantity("79 kPa"), quantity("21 kPa")])
