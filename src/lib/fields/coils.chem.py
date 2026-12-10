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

_TINY = Quantity.bounded(exact(1), pi.dimension, exact("1e-400"))
_second, _ohm = quantity("1 s"), quantity("1 ohm")


def solenoid_inductance(turns, area, length):
    """The inductance of a long coil: turns squared, times the vacuum permeability and the
    area, over the length."""
    return _mu * turns**2 * area / length


def energy_in_coil(inductance, current):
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
    return length**2 * pi >= 400 * area


@law(when=_long)
def long_coil(inductance, turns, area, length):
    """A long coil has the inductance turns squared times mu0 times area over length.

    Approximate: it needs a field that is the same across the coil, so it fails for short coils,
    which hold less, because the field thins out near their ends.
    """
    return agrees(inductance, solenoid_inductance(turns, area, length))


@law
def coil_energy(energy, inductance, current):
    """A coil with a current holds half its inductance times the current squared."""
    return agrees(energy, energy_in_coil(inductance, current))


def _lightly_magnetised(*case):
    """The current that magnetises the core is at most a tenth of the current into the primary."""
    return case[6] * 10 <= case[4]


@law(when=_lightly_magnetised)
def ideal_transformer(
    primary_volts,
    secondary_volts,
    primary_turns,
    secondary_turns,
    primary_amps,
    secondary_amps,
    magnetising_amps,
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


# Raw physics: follow each circuit in small steps.


def _follow_rise(voltage, resistance, inductance, time):
    """Close the switch and follow the current in 400 steps.

    At each step, Kirchhoff's voltage law gives the push on the coil, which is the source less the
    drop across the resistor, and Faraday's law says that this push is the inductance times the
    rate of change of current.
    """
    step, current = time / 400, 0 * voltage / resistance * _ROUND
    for _ in range(400):
        rate = (voltage - resistance * current) / inductance
        guess = current + rate * step
        current += ((rate + (voltage - resistance * guess) / inductance) / 2) * step
    return current


@reduction(
    of=_follow_rise,
    tried=[
        (quantity("12 V"), quantity("10 ohm"), quantity("0.2 H"), quantity("5 ms")),
        (quantity("5 V"), quantity("1 kohm"), quantity("50 mH"), quantity("0.2 ms")),
        (quantity("1 V"), quantity("0.5 ohm"), quantity("1 H"), quantity("4 s")),
    ],
    within=exact("1e-5"),
)
def current_after_switching_on(voltage, resistance, inductance, time):
    """A coil with a resistor lets the current in slowly, along an exponential."""
    return rising_current(voltage, resistance, inductance, time)


def _follow_swing(start, inductance, capacitance, time):
    """Let a charged capacitor push current through a coil, and follow it in 1000 steps.

    The capacitor's voltage is its charge over C, and Faraday's law says that voltage drives the
    coil's current. Each step moves the current half a step, then the charge, then the current.
    """
    step, charge, current = time / 1000, start * _ROUND, 0 * start / sqrt(inductance * capacitance)
    for _ in range(1000):
        current -= charge / (inductance * capacitance) * step / 2
        charge += current * step
        current -= charge / (inductance * capacitance) * step / 2
    return charge


@reduction(
    of=_follow_swing,
    tried=[
        (quantity("1 uC"), quantity("10 mH"), quantity("1 uF"), quantity("0.1 ms")),
        (quantity("3 mC"), quantity("2 H"), quantity("50 uF"), quantity("70 ms")),
        (quantity("1 nC"), quantity("1 uH"), quantity("100 pF"), quantity("2 ns")),
    ],
    within=exact("5e-5"),
)
def charge_on_swinging_capacitor(start, inductance, capacitance, time):
    """A coil and capacitor pass their charge to and fro, as a cosine."""
    return swinging_charge(start, inductance, capacitance, time)


def _follow_alternating(voltage, resistance, inductance, capacitance, frequency):
    """Switch on a source of peak `voltage` and follow the loop in steps, at least 200 per cycle,.

    Kirchhoff's voltage law gives the push on the coil: the source less the resistor's drop and
    the capacitor's voltage. Faraday's law ties that push to the rate of change of current. Once
    the start has died away (fifteen times 2L/R), the peak is read from the mean square current
    over one more whole cycle.
    """
    cut = 200
    while 1 / frequency / cut > min(sqrt(inductance * capacitance), inductance / resistance) / 20:
        cut *= 2
    step = 1 / frequency / cut

    def rates(time, charge, current):
        push = (
            voltage * cos(2 * pi * frequency * time) - resistance * current - charge / capacitance
        )
        return current, push / inductance

    time, charge = 0 * _second * _TINY, 0 * voltage / resistance * _second * _TINY
    current = 0 * voltage / resistance * _TINY
    settled, total, counted = 30 * inductance / resistance, 0 * current**2, 0
    while counted < cut:
        dq, di = rates(time, charge, current)
        dq2, di2 = rates(time + step, charge + dq * step, current + di * step)
        if time >= settled:
            total += current**2
            counted += 1
        time += step
        charge += (dq + dq2) / 2 * step
        current += (di + di2) / 2 * step
    return sqrt(2 * total / counted)


@reduction(
    of=_follow_alternating,
    tried=[
        (
            quantity("10 V"),
            quantity("50 ohm"),
            quantity("10 mH"),
            quantity("1 uF"),
            quantity("1 kHz"),
        ),
        (
            quantity("10 V"),
            quantity("50 ohm"),
            quantity("10 mH"),
            quantity("1 uF"),
            quantity("1.59 kHz"),
        ),
        (
            quantity("3 V"),
            quantity("200 ohm"),
            quantity("0.1 H"),
            quantity("2 uF"),
            quantity("300 Hz"),
        ),
        (
            quantity("5 V"),
            quantity("100 ohm"),
            quantity("1 mH"),
            quantity("100 nF"),
            quantity("20 kHz"),
        ),
    ],
    within=exact("1e-3"),
)
def settled_current(voltage, resistance, inductance, capacitance, frequency):
    """A source that alternates drives a current, in a coil, resistor, and capacitor in series,
    with peak volts over the impedance."""
    return current_peak(voltage, resistance, inductance, capacitance, frequency)
