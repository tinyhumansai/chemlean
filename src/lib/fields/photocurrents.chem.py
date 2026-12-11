"""How much current light frees from a metal (Stoletov), and what colour has to do with it.

Light on a metal frees electrons, and a plate that collects them carries a current. Stoletov
(1888) found that this saturation current is proportional to the light that falls on the metal.
The colour sets only whether electrons leave at all (the threshold of `light`) and how many
photons make a given power. Each photon frees at most one electron, so the current is e times the
yield times the photons per second. The speed of the electrons does not depend on brightness, so
the stopping voltage does not either.
"""

from chemlean import *

_constants = use("constants")
_circuits = use("circuits")
_light = use("light")
_particles = use("particles")
_simulation = use("simulation")
_h, _c, _e = _constants.planck, _constants.speed_of_light, _constants.elementary_charge

_PHOTONS = 20000
"""How many photons the raw physics throws. Chance moves a current by 1% at a yield of 0.2."""


def _check_yield(yield_):
    """Refuse a yield that is not a share: it is at most one electron for each photon."""
    if not exact(0) < yield_ <= exact(1):
        raise ChemError(
            "the quantum yield is the share of photons that free an electron: use 0 < yield <= 1"
        )


def space_charge_limit(voltage, gap, area):
    """The most current that a flat vacuum gap carries before freed electrons crowd each other out.

    This is the Child and Langmuir limit, 4/9 eps0 sqrt(2 e / m) V^(3/2) / d^2 for each area. It
    holds for electrons that start at rest.
    """
    if not (voltage > 0 * voltage and gap > 0 * gap and area > 0 * area):
        raise ChemError("the voltage, the gap, and the area must all be above zero")
    return (
        4
        * _constants.vacuum_permittivity
        / 9
        * sqrt(2 * _e * voltage / _particles.electron.mass)
        * voltage
        / gap**2
        * area
    )


def saturation_current(power, wavelength, yield_):
    """The current when every freed electron is collected: e * yield * power / (h f)."""
    _check_yield(yield_)
    return _e * yield_ * power * wavelength / (_h * _c)


def _unchoked(current, yield_, power, frequency, voltage, gap, area):
    """The current is below what the gap can carry, so no cloud of electrons forms."""
    return current < space_charge_limit(voltage, gap, area)


@law(when=_unchoked)
def stoletov(current, yield_, power, frequency, voltage, gap, area):
    """The saturation current is proportional to the light power, and falls with its frequency.

    It is e times the yield times the photons per second, power / (h f). It holds while the
    current is below the Child and Langmuir limit of the gap, and for light weak enough that
    each electron takes one photon, as in `light.photoelectric`. The limit does not say how weak
    that is, and this program does not compute it. Electrons that start with some speed are
    ignored, so the voltage must be well above the stopping voltage.
    """
    _check_yield(yield_)
    return agrees(current, _e * yield_ * power / (_h * frequency))


def photocurrent(power, wavelength, hold, yield_):
    """The saturation current of light on a metal for a work function, none below its threshold."""
    if _h * _c / wavelength < hold:
        return 0 * saturation_current(power, wavelength, yield_)
    return saturation_current(power, wavelength, yield_)


def stopping_voltage(wavelength, hold):
    """The voltage that just stops the fastest freed electrons: their energy over e."""
    return _light.freed_electron_energy(wavelength, hold) / _e


def _by_dice(power, wavelength, hold, yield_):
    """Send 20000 photons, one at a time. Each frees an electron with the chance of the yield."""
    energy = _light.photon_energy(wavelength)
    time = _PHOTONS * energy / power
    dice, freed = _simulation.Dice(7), 0
    if energy >= hold:
        for _ in range(_PHOTONS):
            if dice.happens(yield_):
                freed += 1
    return _e * freed / time


def _above_threshold(power, wavelength, hold, yield_):
    """The photons carry more than the work function, and the yield is a share of 0.2 to 1."""
    return _h * _c / wavelength > hold and exact("0.2") <= yield_ <= exact(1)


@reduction(
    of=_by_dice,
    tried=[
        (quantity("1 uW"), quantity("400 nm"), quantity("1.95 eV"), exact("0.2")),
        (quantity("1 mW"), quantity("532 nm"), quantity("2.1 eV"), exact("0.5")),
        (quantity("30 nW"), quantity("500 nm"), quantity("1.95 eV"), exact("0.9")),
    ],
    within=exact("0.03"),
    when=_above_threshold,
)
def photocurrent_by_counting(power, wavelength, hold, yield_):
    """Photons that each free at most one electron give a current in proportion to their number."""
    return photocurrent(power, wavelength, hold, yield_)


# The responsivity of a silicon trap detector (two photodiodes and a mirror), from J. H. Lehman,
# I. Vayshenker, D. J. Livigni and J. Hadler, J. Res. NIST 109, 291 (2004), Table 1, DUT1. The
# laser-optimised cryogenic radiometer (LOCR, relative uncertainty 0.05%, k = 2) measured the
# first two, in watts, with no photon counting. The spectral comparator (SR, 10 uW, 1.24%) the
# rest. Each bound below is the table's expanded uncertainty, as a spread.
_SOURCE = "Lehman et al., J. Res. NIST 109, 291 (2004), Table 1 (DUT1)"
_at_514 = measured("0.4046(2) A/W", _SOURCE + ", LOCR, 514 nm, 0.05%")
_at_633 = measured("0.5014(3) A/W", _SOURCE + ", LOCR, 632.8 nm, 0.05%")
_at_633_weak = measured("0.5013(62) A/W", _SOURCE + ", SR at 10 uW, 632.8 nm, 1.24%")
_at_672 = measured("0.5332(66) A/W", _SOURCE + ", SR, 672.4 nm, 1.24%")
# Millikan, Phys. Rev. 7, 355 (1916), sodium: "the slope of the volt-frequency line ... 4.128 x
# 10^-15", with "the maximum uncertainty in the slope at about 1 in 200 or 0.5 per cent."
_millikan_slope = measured("4.128(21)e-15 V/Hz", "Millikan, Phys. Rev. 7, 355 (1916), sodium")


def _yield_of(responsivity, wavelength):
    """The quantum yield that a measured current per watt means: R h c / (e lambda)."""
    return responsivity * _h * _c / (_e * wavelength)


_gap = (quantity("100 V"), quantity("5 mm"), quantity("1 cm^2"))
_watt, _tenth = quantity("1 uW"), exact("1/10")


@theorem
def a_calibrated_silicon_detector_follows_the_photon_count():
    """From 514 nm to 633 nm the current per watt rises by 24%, and it is the photons that do it.

    Reading the yield off 514 nm gives 0.976. It predicts the current at 633 nm to 1%, and at
    672 nm to within that reading's own 1.24%. A current in proportion to power alone would
    miss by 24%.
    """
    eta = _yield_of(_at_514, quantity("514 nm"))
    power, there = quantity("1 mW"), quantity("632.8 nm")
    predicted = saturation_current(power, there, eta)
    near = quantity("672.4 nm")
    return (
        exact("0.97") < eta < exact("0.98")
        and abs(predicted / (_at_633 * power) - 1) < exact("0.01")
        and agrees(saturation_current(power, near, eta), _at_672 * power)
        and abs(_at_633 / _at_514 - 1) > exact("0.2")
    )


def _refused_yield():
    """Whether a yield above one is refused."""
    try:
        saturation_current(_watt, quantity("500 nm"), exact("3/2"))
    except ChemError:
        return True
    return False


@theorem
def no_detector_frees_more_than_one_electron_per_photon():
    """Both radiometer values give a yield below 1, and a yield above 1 is refused."""
    return (
        _yield_of(_at_514, quantity("514 nm")) < 1
        and _yield_of(_at_633, quantity("632.8 nm")) < 1
        and _refused_yield()
    )


@theorem
def the_current_stays_in_proportion_over_two_decades_of_power():
    """At 10 uW and at 1 mW the same detector gives the same amps per watt, to the uncertainty."""
    return agrees(_at_633_weak, _at_633) and not agrees(_at_633_weak, exact("1.1") * _at_633)


@theorem
def a_hundred_times_the_light_is_a_hundred_times_the_current():
    """With the detector's yield, 10 uW and 1 mW follow the law, and ten times too much does not."""
    eta, wavelength = _yield_of(_at_633, quantity("632.8 nm")), quantity("632.8 nm")
    low, high = quantity("10 uW"), quantity("1 mW")
    frequency = _c / wavelength
    one = saturation_current(low, wavelength, eta)
    two = saturation_current(high, wavelength, eta)
    return (
        agrees(two, 100 * one)
        and stoletov(one, eta, low, frequency, *_gap)
        and stoletov(two, eta, high, frequency, *_gap)
        and not stoletov(10 * two, eta, high, frequency, *_gap)
    )


@theorem
def a_gap_that_cannot_carry_the_current_is_outside_the_law():
    """At 1 mW the current is a tenth of the limit. A fifth of a volt in 5 mm carries far less."""
    eta, wavelength = exact("98/100"), quantity("532 nm")
    current = saturation_current(quantity("1 mW"), wavelength, eta)
    low_gap = (quantity("0.2 V"), _gap[1], _gap[2])
    frequency = _c / wavelength
    return (
        stoletov.applies(current, eta, quantity("1 mW"), frequency, *_gap)
        and not stoletov.applies(current, eta, quantity("1 mW"), frequency, *low_gap)
        and space_charge_limit(*_gap) > 10 * current
    )


@theorem
def the_space_charge_limit_follows_the_three_halves_power_law():
    """Child and Langmuir (as on Wikipedia, "Space charge"): V^(3/2) / d^2, for each area.

    Twice the voltage gives 2^(3/2) times the current, twice the gap a quarter, twice the area
    twice. The prefactor is taken from that formula, and no measurement here pins it down.
    """
    volts, gap, area = _gap
    base = space_charge_limit(volts, gap, area)
    return (
        agrees(space_charge_limit(4 * volts, gap, area), 8 * base)
        and agrees(space_charge_limit(volts, 2 * gap, area), base / 4)
        and agrees(space_charge_limit(volts, gap, 2 * area), 2 * base)
        and not agrees(space_charge_limit(volts, 2 * gap, area), base / 2)
    )


@theorem
def below_the_threshold_no_brightness_frees_an_electron():
    """Caesium frees electrons below 636 nm. At 700 nm even a million times the light gives none."""
    hold, yield_ = _light.caesium_hold, exact("1/5")
    dim, bright = quantity("1 uW"), quantity("1 W")
    red, blue = quantity("700 nm"), quantity("500 nm")
    return (
        photocurrent(bright, red, hold, yield_) == quantity("0 A")
        and photocurrent(dim, blue, hold, yield_) > quantity("0 A")
        and _light.threshold(hold) < red
        and _light.threshold(hold) > blue
    )


@theorem
def brightness_changes_the_current_and_not_the_stopping_voltage():
    """Violet light on caesium: a hundred times the power is a hundred times the current.

    The stopping voltage is the energy of the fastest electron over e, from `light`, and no power
    enters it. This is Lenard's finding, which Millikan checked for sparks of a thousand times
    the arcs' brightness in the same colour.
    """
    wavelength, hold, eta = quantity("400 nm"), _light.caesium_hold, exact("1/5")
    stop = stopping_voltage(wavelength, hold)
    weak = photocurrent(quantity("1 uW"), wavelength, hold, eta)
    strong = photocurrent(quantity("100 uW"), wavelength, hold, eta)
    return (
        agrees(strong, 100 * weak)
        and _light.photoelectric(stop * _e, wavelength, hold)
        and quantity("1.1 V") < stop < quantity("1.2 V")
    )


@theorem
def the_stopping_voltage_rises_by_h_over_e_for_each_hertz_as_millikan_measured():
    """Between 404.7 nm and 312.5 nm the slope is h / e, from `light`. Millikan found it for sodium.

    The slope does not depend on the metal, so any work function gives it. He found 4.128e-15 V/Hz
    to 0.5%; h / e is 4.1357e-15, 0.2% above. A factor of 2 would be far outside.
    """
    long, short, hold = quantity("404.7 nm"), quantity("312.5 nm"), quantity("2.3 eV")
    rise = stopping_voltage(short, hold) - stopping_voltage(long, hold)
    slope = rise / (_c / short - _c / long)
    return (
        agrees(slope, _millikan_slope)
        and not agrees(2 * slope, _millikan_slope)
        and not agrees(slope / 2, _millikan_slope)
    )


@theorem
def a_current_of_half_a_milliampere_across_a_kilohm_is_half_a_volt():
    """The trap at 633 nm and 1 mW, read through 1 kohm: the circuit law of `circuits`."""
    current, load = _at_633 * quantity("1 mW"), quantity("1 kohm")
    return _circuits.ohm(current * load, current, load) and agrees(
        current * load, quantity("0.5014 V"), within=quantity("0.001 V")
    )
