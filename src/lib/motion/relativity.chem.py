"""Energy and momentum at any speed, without gravity (Einstein)."""

from chemlean import *

_c = use("constants").speed_of_light
_mechanics = use("mechanics")
_spacetime = use("spacetime")


def energy(mass_, speed):
    """The total energy of a moving body, including its rest energy."""
    return _spacetime.gamma(speed) * mass_ * _c**2


def momentum(mass_, speed):
    """The momentum of a body at any speed below light's."""
    return _spacetime.gamma(speed) * mass_ * speed


def kinetic_energy(mass_, speed):
    """The energy of motion alone."""
    return (_spacetime.gamma(speed) - 1) * mass_ * _c**2


def momentum_from_kinetic_energy(mass_, kinetic):
    """The momentum of a body that was given this much energy of motion."""
    return sqrt(kinetic**2 + 2 * kinetic * mass_ * _c**2) / _c


@law
def energy_momentum(total_energy, momentum_, mass_):
    """Energy squared is momentum and mass, each in units of energy, squared and added.

    It also covers light, which has momentum but no mass.
    """
    return agrees(total_energy**2, (momentum_ * _c) ** 2 + (mass_ * _c**2) ** 2)


def doppler(frequency, receding_speed):
    """The frequency seen from a source moving straight away. Use a negative speed if nearing."""
    ratio = receding_speed / _c
    return frequency * sqrt((1 - ratio) / (1 + ratio))


_kilogram = quantity("1 kg")
_fast = _c * exact("3/5")


@theorem
def energy_and_momentum_fit_together():
    return energy_momentum(energy(_kilogram, _fast), momentum(_kilogram, _fast), _kilogram)


@theorem
def light_carries_momentum():
    return energy_momentum(quantity("1 J"), quantity("1 J") / _c, quantity("0 kg"))


@theorem
def at_low_speed_this_agrees_with_newton():
    """The limit in which the `mechanics` program holds: here, one kilometre per second."""
    speed = quantity("1 km/s")
    newton, einstein = _mechanics.kinetic_energy(_kilogram, speed), kinetic_energy(_kilogram, speed)
    return abs(einstein - newton) < newton * exact("1e-10")


@theorem
def at_high_speed_newton_falls_short():
    newton = _kilogram * _fast**2 / 2
    return kinetic_energy(_kilogram, _fast) > newton * exact("1.38")


@theorem
def a_source_moving_away_looks_redder():
    return doppler(quantity("100 Hz"), _fast) == quantity("50 Hz")


@theorem
def momentum_follows_from_kinetic_energy():
    return agrees(
        momentum_from_kinetic_energy(_kilogram, kinetic_energy(_kilogram, _fast)),
        momentum(_kilogram, _fast),
    )
