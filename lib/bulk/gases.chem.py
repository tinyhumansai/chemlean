"""Gases. These laws are approximations, best at low pressure and high temperature."""

from chemlean import *

_constants = use("constants")
_R = _constants.gas_constant
_isotopes = use("isotopes")
_statistical = use("statistical_mechanics")


@law
def ideal_gas(pressure, volume, n, temperature):
    """Pressure times volume equals moles times the gas constant times temperature.

    Approximate: it ignores the size of the molecules and the forces between them.
    """
    return agrees(pressure * volume, n * _R * temperature)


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


def _van_der_waals(name, attraction, size):
    return thing(
        name,
        attraction=exact(attraction) * quantity("1 L^2 bar mol^-2"),
        size=exact(size) * quantity("1 L/mol"),
    )


# From Wikipedia, "Van der Waals constants (data page)".
nitrogen = _van_der_waals("nitrogen", "1.370", "0.0387")
carbon_dioxide = _van_der_waals("carbon dioxide", "3.6", "0.04267")
helium = _van_der_waals("helium", "0.0346", "0.0238")


def real_pressure(volume, n, temperature, gas):
    """The pressure of a gas whose molecules have a size and attract each other."""
    room = volume - n * gas.size
    if not room > 0 * room:
        raise ChemError("the molecules do not fit in this volume")
    return n * _R * temperature / room - gas.attraction * (n / volume) ** 2


@law
def van_der_waals(pressure, volume, n, temperature, gas):
    """A correction to the ideal gas law for the size and attraction of molecules.

    Approximate too: it shows why gases turn liquid, but is not precise near that point.
    """
    return agrees(pressure, real_pressure(volume, n, temperature, gas))


def critical_temperature(gas):
    """Above this temperature, no pressure turns the gas into a liquid."""
    return 8 * gas.attraction / (27 * _R * gas.size)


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


@theorem
def pressure_is_molecules_hitting_the_walls():
    """Count the push of moving molecules, with their speeds from `statistical_mechanics`."""
    warm, volume = quantity("300 K"), quantity("1 m^3")
    each = 2 * _isotopes.isotope(N, 14).mass
    number = _constants.avogadro * quantity("1 mol")
    pressure = number * each * _statistical.mean_square_speed(each, warm) / (3 * volume)
    return ideal_gas(pressure, volume, quantity("1 mol"), warm)


@theorem
def thin_gases_are_nearly_ideal_and_dense_ones_are_not():
    one, warm = quantity("1 mol"), quantity("300 K")

    def excess(volume):
        ideal = one * _R * warm / volume
        return abs(real_pressure(volume, one, warm, carbon_dioxide) / ideal - 1)

    return excess(quantity("1 m^3")) < exact("0.001") and excess(quantity("0.5 L")) > exact("0.1")


@theorem
def nitrogen_cannot_be_liquid_in_a_room():
    """Its measured critical temperature is 126.2 K."""
    critical = critical_temperature(nitrogen)
    return van_der_waals(
        real_pressure(quantity("1 L"), quantity("1 mol"), critical, nitrogen),
        quantity("1 L"),
        quantity("1 mol"),
        critical,
        nitrogen,
    ) and abs(critical - quantity("126.2 K")) < quantity("0.1 K")


@theorem
def the_critical_point_follows_from_size_and_attraction():
    """There, a mole fills three times the size of its molecules, at a pressure of a / 27 b^2."""
    size, attraction = carbon_dioxide.size, carbon_dioxide.attraction
    one = quantity("1 mol")
    pressure = real_pressure(
        3 * size * one, one, critical_temperature(carbon_dioxide), carbon_dioxide
    )
    return agrees(pressure, attraction / (27 * size**2))
