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
def rising_current(voltage, resistance, inductance, time):
    """The current in a coil and resistor, `time` after a steady voltage is switched on.

    The coil lets the current in slowly, along an exponential.
    """
    return voltage / resistance * (1 - exp(-time * resistance / inductance))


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
def swinging_charge(start, inductance, capacitance, time):
    """The charge on a capacitor joined to a coil, let go with no current.

    A coil and capacitor pass their charge to and fro, as a cosine, and it never dies away.
    """
    return start * cos(time / sqrt(inductance * capacitance))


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
def current_peak(voltage, resistance, inductance, capacitance, frequency):
    """The biggest current that a source of peak `voltage` drives, once it has settled.

    It drives a coil, resistor, and capacitor in series with the peak volts over the impedance.
    """
    return voltage / impedance(resistance, inductance, capacitance, frequency)


# Theorems

_ampere, _metre = quantity("1 A"), quantity("1 m")
_long_coil = (1000, quantity("1 cm^2"), quantity("50 cm"))


@theorem
def a_long_coils_flux_gives_its_inductance():
    """The field is from `magnetism`, and the inductance follows from the flux it makes."""
    turns, area, length = _long_coil
    current = quantity("2 A")
    flux = _magnetism.field_in_coil(current, turns / length) * area
    inductance = turns * flux / current
    return (
        inductance_from_flux(inductance, turns, flux, current)
        and long_coil(inductance, turns, area, length)
        and quantity("0.25 mH") < inductance < quantity("0.26 mH")
    )


@theorem
def a_wrong_inductance_is_refused():
    turns, area, length = _long_coil
    right = solenoid_inductance(turns, area, length)
    flux = _magnetism.field_in_coil(_ampere, turns / length) * area
    return not (
        long_coil(2 * right, turns, area, length)
        or long_coil(right / 2, turns, area, length)
        or inductance_from_flux(right, turns, 2 * flux, _ampere)
    )


@theorem
def the_energy_of_a_coil_is_the_energy_of_its_field():
    """The field inside holds energy, from `electromagnetism`, and so does the current."""
    turns, area, length = _long_coil
    current = quantity("2 A")
    field = _magnetism.field_in_coil(current, turns / length)
    held = _electromagnetism.energy_density(quantity("0 V/m"), field) * area * length
    inductance = solenoid_inductance(turns, area, length)
    return coil_energy(held, inductance, current) and not coil_energy(2 * held, inductance, current)


@theorem
def a_coil_cannot_make_a_current_jump():
    """At the start the coil holds back all of the source, so the current is zero but rising."""
    volts, ohms, henries = quantity("12 V"), quantity("10 ohm"), quantity("0.2 H")
    start = rising_current(volts, ohms, henries, quantity("0 s"))
    slope = volts / henries
    return start == quantity("0 A") and slope == quantity("60 A/s")


@theorem
def a_rising_current_obeys_kirchhoff_and_faraday():
    """At every moment the source's volts are split between the resistor and the coil."""
    volts, ohms, henries = quantity("12 V"), quantity("10 ohm"), quantity("0.2 H")
    time = quantity("15 ms")
    current = rising_current(volts, ohms, henries, time)
    slope = volts / henries * exp(-time * ohms / henries)
    emf = -henries * slope
    size, rate = _metre, quantity("1 Hz")
    return (
        _circuits.voltages_balance(size, rate, [volts, -current * ohms, -henries * slope])
        and _electromagnetism.faraday_law(emf, henries * slope)
        and not _circuits.voltages_balance(size, rate, [volts, -current * ohms, henries * slope])
    )


@theorem
def one_time_constant_gets_two_thirds_of_the_way():
    volts, ohms, henries = quantity("12 V"), quantity("10 ohm"), quantity("0.2 H")
    current = rising_current(volts, ohms, henries, henries / ohms)
    return agrees(current, volts / ohms * (1 - 1 / exp(exact(1)))) and (
        quantity("0.75 A") < current < quantity("0.76 A")
    )


@theorem
def charge_and_current_trade_energy_in_a_swing():
    """The capacitor's energy, from `circuits`, and the coil's add up to the same at all times."""
    start, henries, farads = quantity("2 uC"), quantity("10 mH"), quantity("1 uF")
    time = quantity("0.07 ms")
    charge = swinging_charge(start, henries, farads, time)
    current = -start / sqrt(henries * farads) * sin(time / sqrt(henries * farads))
    held = _circuits.stored_energy(farads, charge / farads) + energy_in_coil(henries, current)
    return agrees(held, _circuits.stored_energy(farads, start / farads))


@theorem
def a_quarter_swing_empties_the_capacitor():
    """The period is 1 over the resonant frequency, and a quarter of it empties the capacitor."""
    start, henries, farads = quantity("2 uC"), quantity("10 mH"), quantity("1 uF")
    quarter = 1 / resonant_frequency(henries, farads) / 4
    left = swinging_charge(start, henries, farads, quarter)
    return abs(left) < start * exact("1e-9") and quantity("1.5 kHz") < resonant_frequency(
        henries, farads
    ) < quantity("1.6 kHz")


_volts, _ohms, _henries, _farads = (
    quantity("10 V"),
    quantity("50 ohm"),
    quantity("10 mH"),
    quantity("1 uF"),
)


@theorem
def resonance_lets_the_most_current_through():
    """At resonance the coil and capacitor cancel, and only the resistor holds the current back."""
    peak = resonant_frequency(_henries, _farads)
    at = lambda f: current_peak(_volts, _ohms, _henries, _farads, f)  # noqa: E731
    return (
        agrees(impedance(_ohms, _henries, _farads, peak), _ohms)
        and agrees(at(peak), _volts / _ohms)
        and at(peak * exact("0.9")) < at(peak)
        and at(peak * exact("1.1")) < at(peak)
        and reactance(_henries, _farads, peak / 2)
        < quantity("0 ohm")
        < reactance(_henries, _farads, 2 * peak)
    )


@theorem
def a_sharp_resonance_makes_big_voltages_on_the_parts():
    """The voltage on the coil is the quality factor times the source's."""
    resistance = quantity("5 ohm")
    peak = resonant_frequency(_henries, _farads)
    current = current_peak(_volts, resistance, _henries, _farads, peak)
    on_coil = current * 2 * pi * peak * _henries
    return agrees(on_coil, quality(resistance, _henries, _farads) * _volts) and (
        quality(resistance, _henries, _farads) > 19
    )


@theorem
def only_the_resistor_spends_power():
    """The source gives volts times amps times the power factor, and the resistor spends all of it."""
    peak = quantity("1.2 kHz")
    amps = current_peak(_volts, _ohms, _henries, _farads, peak)
    factor = power_factor(_ohms, _henries, _farads, peak)
    spent = amps**2 / 2 * _ohms
    given = average_power(spent, _volts / sqrt(exact(2)), amps / sqrt(exact(2)), factor)
    wrong = average_power(spent, _volts / sqrt(exact(2)), amps / sqrt(exact(2)), exact(1))
    return (
        given
        and not wrong
        and power_factor(_ohms, _henries, _farads, resonant_frequency(_henries, _farads))
        > exact("0.9999999")
    )


@theorem
def a_transformer_steps_volts_down_and_amps_up():
    """A 230 V mains supply on 1000 turns, and 50 turns on the other side, with a 4 A load."""
    case = (quantity("230 V"), quantity("11.5 V"), 1000, 50)
    balanced = (quantity("0.2 A"), quantity("4 A"), quantity("0.01 A"))
    off_by_magnetising = (quantity("0.205 A"), quantity("4 A"), quantity("0.01 A"))
    power_in, power_out = case[0] * balanced[0], case[1] * balanced[1]
    return (
        ideal_transformer(*case, *balanced)
        and ideal_transformer(*case, *off_by_magnetising)
        and power_in == quantity("46 W") == power_out
    )


@theorem
def a_transformer_with_wrong_turns_or_amps_is_refused():
    case = (quantity("230 V"), quantity("23 V"), 1000, 50)
    amps = (quantity("0.2 A"), quantity("4 A"), quantity("0.01 A"))
    short = (quantity("0.3 A"), quantity("4 A"), quantity("0.01 A"))
    return not ideal_transformer(*case, *amps) and not ideal_transformer(
        quantity("230 V"), quantity("11.5 V"), 1000, 50, *short
    )


@theorem
def a_transformer_that_barely_loads_the_core_is_not_ideal():
    """When the magnetising current is over a tenth of the input, the law is refused."""
    amps = (quantity("0.2 A"), quantity("4 A"), quantity("0.1 A"))
    return not ideal_transformer.applies(quantity("230 V"), quantity("11.5 V"), 1000, 50, *amps)


@theorem
def both_windings_see_the_same_flux():
    """Faraday's law for each winding, from `electromagnetism`, gives volts in proportion to turns."""
    flux_change = quantity("0.23 Wb/s")
    first, second = 1000 * flux_change, 50 * flux_change
    return _electromagnetism.faraday_law(-first, first) and (
        _electromagnetism.faraday_law(-second, second) and agrees(first / 1000, second / 50)
    )


def _energy_without_the_half(inductance, current):
    """A common mistake: forget the half."""
    return inductance * current**2


_LHC = "Verweij, MT-24 talk 'Training of LHC dipoles' (2015), slides 2 and 3"


@theorem
def the_lhc_dipole_circuit_holds_a_gigajoule():
    """The talk gives 99 mH for a dipole at 11.85 kA, and 1.1 GJ for the 154 dipoles of a circuit.

    The 1.1 GJ is rounded to two digits and is not our formula worked backwards, but it was
    surely worked out from the same inductance and current.
    """
    inductance = measured("99(1) mH", _LHC)
    current = measured("11.85(1) kA", _LHC)
    circuit = 154 * energy_in_coil(inductance, current)
    gap = abs(circuit - quantity("1.1 GJ"))
    wrong = abs(154 * _energy_without_the_half(inductance, current) - quantity("1.1 GJ"))
    return gap < quantity("0.1 GJ") and wrong > quantity("0.3 GJ")


_KIEL = "Durdaut, Wolframm and Hoft, arXiv:2006.08515, Table I"


@theorem
def short_fat_coils_hold_less_than_the_long_coil_formula_says():
    """Two coils 15 cm long and about 7 cm across, with 720 and 600 turns.

    The paper gives 13.1 mH and 13.7 mH from the formula, and measures 10.4 mH and 10.2 mH. They
    are only twice as long as wide, so `long_coil` refuses them, and the formula is 25% too high.
    """
    length = quantity("15 cm")
    coils = [
        (720, quantity("6.2 cm"), measured("10.4(1) mH", _KIEL)),
        (600, quantity("7.6 cm"), measured("10.2(1) mH", _KIEL)),
    ]
    refused, too_high = [], []
    for turns, width, real in coils:
        area = pi * (width / 2) ** 2
        formula = solenoid_inductance(turns, area, length)
        refused.append(not long_coil.applies(real, turns, area, length))
        too_high.append(formula > real * exact("1.2") and formula < real * exact("1.4"))
    return all(refused) and all(too_high)


_LAB = "Table 1 of 'Teaching forced damped oscillator using RLC circuit' (arXiv:1908.01891)"
_coil, _capacitor = quantity("4.83 mH"), quantity("4.7 uF")
_frequencies = [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1044, 1200, 1800]
_frequencies += [2400, 3000, 3600, 4200, 5400]
_table = {
    6: "5.32 10.38 14.85 18.66 21.72 24.1 25.77 26.91 27.6 27.82 27.84 27.61 24.29 20.54 17.43 15.04 13.18 10.49",
    20: "5.27 10.01 13.88 16.89 19.09 20.63 21.67 22.32 22.69 22.85 22.86 22.72 20.72 18.26 15.97 14.07 12.5 11.2",
    50: "5.16 9.24 12.05 13.82 14.95 15.66 16.1 16.35 16.5 16.55 16.6 16.5 15.69 14.52 13.28 12.12 11.07 10.13",
    100: "4.91 7.99 9.57 10.4 10.85 11.11 11.26 11.34 11.39 11.4 11.402 11.38 11.1 10.66 10.13 9.58 9.03 8.49",
}


def _row(resistance):
    """What the lab measured at each frequency, in milliamps, with the last digit rounded."""
    return [measured(f"{text}0(2) mA", _LAB) for text in _table[resistance].split()]


def _hertz(number):
    return number * quantity("1 Hz")


@theorem
def the_lab_current_peaks_where_the_coil_and_capacitor_swing():
    """In each of four runs the current is higher at 1044 Hz than at 800 or 1800 Hz."""
    spot = _frequencies.index(1044)
    peaks = True
    for resistance in _table:
        row = _row(resistance)
        peaks = peaks and row[spot] > row[spot - 3] and row[spot] > row[spot + 2]
    swing = resonant_frequency(_coil, _capacitor)
    return peaks and _hertz(800) < swing < _hertz(1800)


def _worst_misfit(coil):
    """Fit the source's volts, and the resistance beyond the dial (the source and the coil), to
    the first run alone, at 100 Hz and 1044 Hz. Then predict the other runs and the rest of the
    first. Give the biggest share by which a prediction misses its measured current.
    """
    first = _row(6)
    low, top = first[0], first[_frequencies.index(1044)]
    ratio = top / low
    at_low = reactance(coil, _capacitor, _hertz(100)) ** 2
    at_top = reactance(coil, _capacitor, _hertz(1044)) ** 2
    total = sqrt((at_low - ratio**2 * at_top) / (ratio**2 - 1))
    volts = top * impedance(total, coil, _capacitor, _hertz(1044))
    worst = exact(0)
    for resistance in _table:
        for number, seen in zip(_frequencies, _row(resistance), strict=True):
            ohms = resistance * _ohm + total - quantity("6 ohm")
            drive = current_peak(volts, ohms, coil, _capacitor, _hertz(number))
            worst = max(worst, abs(drive - seen).most / seen.least)
    return worst


@theorem
def the_lab_currents_follow_the_impedance():
    """Predict every current in the lab's table from the circuit, to within a tenth.

    The source's volts and the resistance beyond the dial are not given, so they are found from
    the first run alone. That fixes the other three runs, which change nothing but the dial.
    Approximate: the worst prediction is off by 8%. It is for 11.2 mA at 5400 Hz and 20 ohm,
    which is above the next row's entry and looks misprinted; the rest are within about 5%.
    """
    return _worst_misfit(_coil) < exact("0.1")


@theorem
def a_coil_with_the_wrong_inductance_does_not_fit_the_lab_currents():
    return _worst_misfit(_coil * exact("1.1")) > exact("0.1") and (
        _worst_misfit(_coil / 2) > exact("0.1")
    )
