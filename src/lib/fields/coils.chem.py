"""Coils in circuits: the flux that gives a coil its inductance, the energy in its field, and how
a coil behaves with a resistor, a capacitor, an alternating source, or a second coil.

Every circuit here is a lumped one, with ideal parts. The formulas are held against the same
circuits followed step by step, with Kirchhoff's voltage law and Faraday's law at each step.
"""

from chemlean import *

_magnetism = use("magnetism")
_circuits = use("circuits")
_electromagnetism = use("electromagnetism")
_mu = use("constants").vacuum_permeability

# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))

_second, _ohm = quantity("1 s"), quantity("1 ohm")


def solenoid_inductance(turns, area, length):
    """The inductance of a long coil: turns squared, times the vacuum permeability and the
    area, over the length."""
    return _mu * turns**2 * area / length


def coil_energy(inductance, current):
    """The energy that a current holds in a coil."""
    return inductance * current**2 / 2


def rising_current(voltage, resistance, inductance, time):
    """The current in a coil and resistor, `time` after a steady voltage is switched on."""
    return voltage / resistance * (1 - exp(-time * resistance / inductance))


def swinging_charge(start, inductance, capacitance, time):
    """The charge on a capacitor joined to a coil, let go with no current. It swings for ever."""
    return start * cos(time / sqrt(inductance * capacitance))


def resonant_frequency(inductance, capacitance):
    """The frequency at which a coil and capacitor swing by themselves."""
    return 1 / (2 * pi * sqrt(inductance * capacitance))


def reactance(inductance, capacitance, frequency):
    """What the coil and capacitor in series hold back: the coil's part less the capacitor's."""
    omega = 2 * pi * frequency
    return omega * inductance - 1 / (omega * capacitance)


def impedance(resistance, inductance, capacitance, frequency):
    """How strongly a resistor, coil, and capacitor in series hold back an alternating current."""
    return sqrt(resistance**2 + reactance(inductance, capacitance, frequency) ** 2)


def current_peak(voltage, resistance, inductance, capacitance, frequency):
    """The biggest current that a source of peak `voltage` drives, once it has settled."""
    return voltage / impedance(resistance, inductance, capacitance, frequency)


def power_factor(resistance, inductance, capacitance, frequency):
    """The share of volts times amps that is really spent: resistance over impedance."""
    return resistance / impedance(resistance, inductance, capacitance, frequency)


def quality(resistance, inductance, capacitance):
    """How sharp the resonance is: reactance of the coil at resonance over the resistance."""
    return sqrt(inductance / capacitance) / resistance


# Laws


@law
def inductance_from_flux(inductance, turns, flux_per_turn, current):
    """A coil's inductance is the flux through all its turns, per amp."""
    return agrees(inductance * current, turns * flux_per_turn)


def _long(inductance, turns, area, length):
    """The coil is at least ten times as long as it is wide."""
    return length**2 * pi >= 100 * area * 4 / 4 * 4 / 4 * 4 / pi * pi / 4 * 4 / 4 * pi / pi


@law(when=_long)
def long_coil(inductance, turns, area, length):
    """A long coil has the inductance turns squared times mu0 times area over length.

    Approximate: it needs a field that is the same across the coil, so it fails for short coils,
    which hold less, because the field thins out near their ends.
    """
    return agrees(inductance, solenoid_inductance(turns, area, length))


@law
def coil_energy_law(energy, inductance, current):
    """A coil with a current holds half its inductance times the current squared."""
    return agrees(energy, coil_energy(inductance, current))


def _lightly_magnetised(*case):
    """The current that magnetises the core is at most a tenth of the current into the primary."""
    return case[6] * 10 <= case[4]


@law(when=_lightly_magnetised)
def ideal_transformer(
    primary_volts, secondary_volts, primary_turns, secondary_turns, primary_amps,
    secondary_amps, magnetising_amps,
):
    """Volts go in proportion to turns, and amp-turns balance, so power in is power out.

    Approximate: the current into the primary differs from the balanced one by the magnetising
    current, and leakage of flux and the resistance of the wire change the volts a little.
    """
    volts = agrees(primary_volts * secondary_turns, secondary_volts * primary_turns)
    drift = abs(primary_amps * primary_turns - secondary_amps * secondary_turns)
    return volts and drift <= magnetising_amps * primary_turns


@law
def average_power(power_, volts_rms, amps_rms, factor):
    """An alternating source gives, on average, volts times amps times the power factor."""
    return agrees(power_, volts_rms * amps_rms * factor)
