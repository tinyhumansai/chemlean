"""How a metal hardens as it is bent for good, and when it fails: fits, and not laws of nature.

Hollomon, Ludwik, Swift, and Voce each draw a curve of true stress against true strain through the
plastic part of a tensile test. Considere says where the bar starts to neck. Zener and Hollomon
gather strain rate and temperature into one number for hot metal, and Basquin does the same for
the stress of a metal that is loaded again and again. Every constant is fitted to one metal, one
temperature and one strain rate, and each law says where it was tried.
"""

from itertools import pairwise as _pairwise

from chemlean import *

_constants = use("constants")
_R = _constants.gas_constant
_solids = use("solids")

_MPa = quantity("1 MPa")
_ksi = quantity("6.894757293168 MPa")  # 1000 psi, with the pound-force and inch exact


def _power(x, p):
    """x to the power p, for x above zero."""
    return exp(p * log(x))


def _positive(*numbers):
    """All of these are above zero."""
    return all(x > 0 * x for x in numbers)


# True strain and true stress, against the engineering ones that a testing machine writes down.


def true_strain(engineering_strain):
    """The true strain ln(1 + e) of a bar that has stretched by the share e of its length."""
    if not engineering_strain > -1:
        raise ChemError("a bar cannot shrink to nothing: the engineering strain must be above -1")
    return log(1 + engineering_strain)


def engineering_stress(stress, strain):
    """The load over the first area, from the true stress at a true strain, at a fixed volume."""
    return stress * exp(-strain)


def _uniform(true_stress_, stress, strain, uniform_strain):
    """The bar has not necked yet: its engineering strain is from 0 to that at the highest load."""
    return 0 <= strain <= uniform_strain


@law(when=_uniform)
def true_stress(true_stress_, stress, strain, uniform_strain):
    """True stress is engineering stress times (1 + e), as the volume stays the same.

    `strain` is the engineering strain, and `uniform_strain` the one at the highest load. After
    the neck forms, the area is not the same along the bar and this fails.
    """
    return agrees(true_stress_, stress * (1 + strain))


# The four fits.


def _plastic_hollomon(stress, strength, exponent, strain):
    """The strength, exponent, and strain are above zero, and the strain is at most n."""
    return _positive(strength, exponent, strain) and strain <= exponent


@law(when=_plastic_hollomon)
def hollomon(stress, strength, exponent, strain):
    """True stress is K times the true strain to the power n.

    A fit to a tensile test, not a law of nature: K and n belong to one metal in one state, at one
    temperature and strain rate. It holds from the start of plastic flow to the start of the neck,
    which is the strain n.
    """
    return agrees(stress, strength * _power(strain, exponent))


def _plastic_ludwik(stress, first, strength, exponent, strain):
    """The constants and strain are above zero, and the curve rises as fast as it is high."""
    if not _positive(strength, exponent, strain):
        return False
    rise = strength * exponent * _power(strain, exponent - 1)
    return rise >= first + strength * _power(strain, exponent)


@law(when=_plastic_ludwik)
def ludwik(stress, first, strength, exponent, strain):
    """True stress is a yield stress plus K times the true strain to the power n.

    A fit, and not a law of nature. `first` is the stress at which flow starts. It holds from there
    to the start of the neck, where the curve rises no faster than it is high (see `considere`).
    """
    return agrees(stress, first + strength * _power(strain, exponent))


def _plastic_swift(stress, strength, offset, exponent, strain):
    """The strength, exponent, and strain are above zero, and offset plus strain is from 0 to n."""
    return (
        _positive(strength, exponent, strain)
        and offset >= 0 * offset
        and strain + offset <= exponent
    )


@law(when=_plastic_swift)
def swift(stress, strength, offset, exponent, strain):
    """True stress is K times (e0 + the true strain) to the power n.

    A fit, and not a law of nature. `offset` is the strain that the metal had already when the
    test began. It holds until the neck, which is where the strain plus e0 is n.
    """
    return agrees(stress, strength * _power(offset + strain, exponent))


def _plastic_voce(stress, first, linear, gain, rate, strain):
    """The strain and rate are above zero and the curve rises at least as fast as it is high."""
    if not _positive(strain, rate):
        return False
    rise = linear + gain * rate * exp(-rate * strain)
    return rise >= first + linear * strain + gain * (1 - exp(-rate * strain))


@law(when=_plastic_voce)
def voce(stress, first, linear, gain, rate, strain):
    """True stress rises toward a ceiling, as a saturating exponential.

    The stress is `first + linear * strain + gain * (1 - exp(-rate * strain))`. With `linear` zero
    it settles at `first + gain`. A fit, and not a law of nature. It holds until the neck, where
    the curve rises no faster than it is high.
    """
    return agrees(stress, first + linear * strain + gain * (1 - exp(-rate * strain)))


def _positive_stress(stress, slope):
    """The true stress is above zero."""
    return _positive(stress)


@law(when=_positive_stress)
def considere(stress, slope):
    """A bar starts to neck where true stress equals its rise against true strain.

    `slope` is d(stress)/d(strain). Before that point hardening beats the loss of area, and
    after it, the highest load has passed. It assumes a bar that thins evenly, at a fixed
    temperature and strain rate.
    """
    return agrees(stress, slope)


# Raw physics for the neck: follow the load, and look for its largest value.


def peak_load(curve):
    """The true strain at which a bar carries the most load, found by searching.

    The bar has a first area of 1 and keeps its volume, so the load is the true stress
    `curve(strain)` times exp(-strain). Doubling finds a strain past the peak, and then the
    interval is cut by thirds, 40 times. It knows nothing of Considere's rule. The answer is exact.
    """
    past = exact("1/64")
    while curve(past) * exp(-past) > curve(past / 2) * exp(-past / 2):
        past = past * 2
    low, high = exact(0), past
    for _ in range(40):
        left, right = low + (high - low) / 3, high - (high - low) / 3
        if curve(left) * exp(-left) < curve(right) * exp(-right):
            low = left
        else:
            high = right
    return (low + high) / 2


def _searched_hollomon(strength, exponent):
    """Follow a bar that hardens as K strain^n, and find the strain of its largest load."""
    return peak_load(lambda strain: strength * _power(strain, exponent))


def _searched_hollomon_stress(strength, exponent):
    """The largest load of that bar, as stress on the first area."""
    strain = _searched_hollomon(strength, exponent)
    return engineering_stress(strength * _power(strain, exponent), strain)


def _searched_swift(strength, offset, exponent):
    """Follow a bar that hardens as K (e0 + strain)^n, and find the strain of its largest load."""
    return peak_load(lambda strain: strength * _power(offset + strain, exponent))


def _wide_hollomon(strength, exponent):
    """The strength is above zero, and the exponent from 1/100 to 2."""
    return _positive(strength) and exact("1/100") <= exponent <= 2


@reduction(
    of=_searched_hollomon,
    when=_wide_hollomon,
    tried=[
        (quantity("1190 MPa"), exact("0.2884")),
        (quantity("325 MPa"), exact("0.54")),
        (quantity("500 MPa"), exact("1/100")),
        (quantity("500 MPa"), exact("1/50")),
        (quantity("500 MPa"), exact("2")),
        (quantity("500 MPa"), exact("19/10")),
    ],
    within=exact("1e-7"),
)
def hollomon_neck_strain(strength, exponent):
    """A bar of K strain^n carries most load when its true strain is n (Considere)."""
    return exponent


@reduction(
    of=_searched_hollomon_stress,
    when=_wide_hollomon,
    tried=[
        (quantity("1190 MPa"), exact("0.2884")),
        (quantity("325 MPa"), exact("0.54")),
        (quantity("500 MPa"), exact("1/100")),
        (quantity("500 MPa"), exact("1/50")),
        (quantity("500 MPa"), exact("2")),
        (quantity("500 MPa"), exact("19/10")),
    ],
    within=exact("1e-12"),
)
def hollomon_tensile_strength(strength, exponent):
    """The tensile strength of a bar of K strain^n is K n^n exp(-n)."""
    return strength * _power(exponent, exponent) * exp(-exponent)


def _wide_swift(strength, offset, exponent):
    """The strength is above zero, the offset is not, and n is from 1/100 above it to 2."""
    return (
        _positive(strength)
        and offset >= 0
        and exponent - offset >= exact("1/100")
        and exponent <= 2
    )


@reduction(
    of=_searched_swift,
    when=_wide_swift,
    tried=[
        (quantity("1252 MPa"), exact("0.002"), exact("0.3156")),
        (quantity("1000 MPa"), exact("0.1"), exact("0.11")),
        (quantity("1000 MPa"), exact("0.1"), exact("0.1101")),
        (quantity("1000 MPa"), exact("1"), exact("2")),
        (quantity("1000 MPa"), exact("0"), exact("1/100")),
    ],
    within=exact("1e-7"),
)
def swift_neck_strain(strength, offset, exponent):
    """A bar of K (e0 + strain)^n carries most load when its true strain is n - e0."""
    return exponent - offset


# Hot metal: strain rate and temperature act together.


def zener_hollomon_parameter(rate, temperature, energy):
    """The Zener-Hollomon parameter Z = rate * exp(Q / (R T)), in 1/s.

    `energy` is the activation energy Q per mole. Z is the strain rate that the metal would need at
    an infinite temperature to flow as it does now.
    """
    if not (rate > 0 * rate and temperature > 0 * temperature and energy >= 0 * energy):
        raise ChemError("the rate and temperature must be above zero and the energy not below it")
    return rate * exp(energy / (_R * temperature))


def _hot(stress, rate, temperature, melting, energy, alpha, exponent, prefactor):
    """The temperature is at least half the melting point, and all the numbers are above zero."""
    return (
        _positive(stress, rate, temperature, melting, alpha, exponent, prefactor)
        and temperature * 2 >= melting
    )


@law(when=_hot)
def zener_hollomon(stress, rate, temperature, melting, energy, alpha, exponent, prefactor):
    """Hot flow stress depends on rate and temperature only through Z.

    The stress follows Z = A sinh(alpha stress)^n (Sellars and Tegart's form). A fit, and not a
    law of nature: Q, alpha, n, and A belong to one alloy in one state. Approximate: to 20% of
    the stress, which is the spread of four published stresses of 7050 aluminium alloy about
    their own fit (3% to 18%).
    The range is half the melting temperature up, where flow is by climb of dislocations. Colder
    metal hardens as Hollomon says, and its stress is no function of Z.
    """
    z = zener_hollomon_parameter(rate, temperature, energy)
    ratio = _power(z / prefactor, 1 / exponent)
    fitted = log(ratio + sqrt(ratio**2 + 1)) / alpha  # the inverse hyperbolic sine
    return abs(stress - fitted) < stress * exact("0.2")


# Metal that is loaded again and again.


def _many_cycles(amplitude, strength, exponent, reversals):
    """The life is from 4000 to 10 million reversals (2000 to 5 million cycles)."""
    return _positive(strength) and 4000 <= reversals <= 10**7


@law(when=_many_cycles)
def basquin(amplitude, strength, exponent, reversals):
    """The stress amplitude falls as a power of the life, sigma = sigma_f (2N)^b (Basquin, 1910).

    `strength` is sigma_f, `exponent` is b (below zero), and `reversals` is 2N. A fit, and not a law
    of nature. Range: 2000 to 5 million cycles, the window in which a straight line on log-log
    paper fitted the NACA data of two metals. Below it the line passes the tensile strength, and
    above it, steels have a fatigue limit and aluminium alloys bend.
    """
    return exponent < 0 and agrees(amplitude, strength * _power(reversals, exponent))


# What the laws say for every metal.


@theorem
def a_power_law_bar_necks_when_its_strain_passes_n_whatever_it_is_made_of():
    """For K w^n the rise is n times the stress over w, so it beats the stress exactly while w < n.

    Here w is the true strain, or for Swift's curve the strain plus e0.
    """
    n, s, w = (unknown(name, "", above=0) for name in ("n", "s", "w"))
    with given(n - w > 0):
        before = bool(n * s / w > s)
    with given(w - n > 0):
        after = bool(n * s / w < s)
    stretch = unknown(
        "e", "", above=0
    )  # and a stretched bar is thinner: more stress than the load says
    return before and after and s * (1 + stretch) > s


# Real metals.
#
# AISI 321 stainless steel (X6CrNiTi18-10), one test machine, one temperature and strain rate.
_METALURGIJA = "Cumin et al., Metalurgija 62 (2023) 391-393, tables 1 to 4"
_MDPI = "Maric et al., J. Mar. Sci. Eng. 10 (2022) 452, section 3.2"


# The fitted curves are the constants of the paper, in MPa. The paper prints the Swift curve with a
# plus between C and (0.002 + strain)^n (equation 11 and table 3, which I read in the paper
# itself). That is a misprint for a product. Three printed things say so: the curve would be
# 1252 MPa at every strain, but figure 3 shows the stress rising from about 290 to about 1000 MPa;
# figure 4 draws the Swift curve (number 3) between Hollomon and Voce, at about 900 MPa at a strain
# of 0.35, which the product gives (901 MPa) and the sum does not; and the printed scatter is
# 43 MPa and R^2 = 0.994. The product also fits the shape of table 3: C is called the factor.
# The same test gave all four curves.
def _hollomon_fit(strain):
    """The Hollomon curve of the steel, in true stress."""
    return quantity("1190.08 MPa") * _power(strain, exact("0.288422"))


def _ludwik_fit(strain):
    """The Ludwik curve of the steel."""
    return quantity("273.792 MPa") + quantity("1544.37 MPa") * _power(strain, exact("0.705549"))


def _swift_fit(strain):
    """The Swift curve of the steel."""
    return quantity("1252.19 MPa") * _power(exact("0.002") + strain, exact("0.315633"))


def _voce_fit(strain):
    """The Voce curve of the steel."""
    return (
        quantity("285 MPa")
        + quantity("85.059 MPa") * strain
        + quantity("824.86 MPa") * (1 - exp(-exact("4.33129") * strain))
    )


_fits = [_hollomon_fit, _swift_fit, _voce_fit, _ludwik_fit]

# Measured on the base metal cut along the rolling direction (Maric et al., section 3.2). The paper
# prints three decimals and no uncertainty, so only the last printed digit is bounded here, which
# is far less than a testing machine's real error.
_rolling_strength = measured("675.632(1)", _MDPI) * _MPa
_least_elongation = measured("41.9375(1)", _MDPI) / 100  # total at fracture


def _prediction(fit):
    """The neck strain, the tensile strength, and the stretch at the neck that a curve predicts."""
    strain = peak_load(fit)
    return strain, engineering_stress(fit(strain), strain), exp(strain) - 1


# Which specimen did the fits come from? The paper (Cumin et al.) does not say, but it cites Maric
# et al. for the steel, its figure 3 ends at a true strain of 0.35, which is ln(1 + 0.419375) = 0.3502
# for the rolling specimen (the other one, 47.8%, would end at 0.391), and the Voce curve peaks at
# 676.1 MPa against 675.632. So the rolling specimen is taken, as an inference.
# The scatter that each paper table prints for its curve, in MPa of true stress.
_scatter = {"hollomon": "11.37", "swift": "43.13", "voce": "5.33", "ludwik": "60.56"}


@theorem
def only_the_voce_curve_puts_the_highest_load_of_the_steel_within_its_own_scatter():
    """Voce's curve peaks 0.07% above the 675.6 MPa of the rolling specimen. The others are far off.

    Hollomon and Swift peak at 623 and 636 MPa, which is 8% and 6% low, and Ludwik at 742 MPa is
    10% high. A curve passes if its peak is nearer the measurement than its own printed scatter,
    which the paper gives as a standard deviation of the true stress, taken to engineering stress
    at the neck (5.3 MPa for Voce, 61 for Ludwik, 43 for Swift, 11 for Hollomon). Only Voce passes,
    so a wrong constant would not. This is not an independent prediction: the curves were fitted to
    the whole test, which includes the highest load, and Voce fits it to under 1%.
    """
    passed = {}
    for name, fit in (
        ("hollomon", _hollomon_fit),
        ("swift", _swift_fit),
        ("voce", _voce_fit),
        ("ludwik", _ludwik_fit),
    ):
        strain, stress = _prediction(fit)[:2]
        room = quantity(_scatter[name] + " MPa") * exp(-strain)
        passed[name] = abs(stress - _rolling_strength) < room
    return passed == {"hollomon": False, "swift": False, "voce": True, "ludwik": False}


@theorem
def the_ludwik_curve_of_the_steel_is_the_one_the_measurements_refuse():
    """The highest load is 742 MPa, over 9% above the stronger specimen, at a stretch of 74%.

    The bar broke at 42% (the rolling specimen). Ludwik's curve is also the worst fit of the four,
    with a scatter of 61 MPa about the data, against 5.3 MPa for Voce (Metalurgija, tables 2 and 4).
    Hollomon, Swift, and Voce put the neck at 33%, 37%, and 39%. This is a fault of the fitted
    constants, which a good fit to the full test would not have, and not of Ludwik's form.
    """
    strength, stretch = _prediction(_ludwik_fit)[1:]
    stretches = [_prediction(fit)[2] for fit in _fits[:3]]
    return (
        strength > _rolling_strength * exact("1.09")
        and stretch > _least_elongation
        and all(s < _least_elongation for s in stretches)
    )


@theorem
def the_fitted_hollomon_exponent_is_the_strain_at_the_neck():
    """The search for the highest load finds n = 0.2884 for the steel, which is the exponent."""
    strain = peak_load(_hollomon_fit)
    return abs(strain - exact("0.288422")) < exact("1e-6") and hollomon_neck_strain(
        quantity("1190.08 MPa"), exact("0.288422")
    ) == exact("0.288422")


@theorem
def considere_holds_at_the_neck_and_fails_before_it():
    """Hollomon's rise K n x^(n-1) is the stress K x^n at x = n, and it is not at 90% of n."""
    k, n = quantity("1190.08 MPa"), exact("0.288422")

    def rise(x):
        return k * n * _power(x, n - 1)

    at = n
    before = n * exact("0.9")
    return (
        considere(_hollomon_fit(at), rise(at))
        and not considere(_hollomon_fit(before), rise(before))
        and hollomon(_hollomon_fit(at), k, n, at)
        and not hollomon(_hollomon_fit(at) * exact("1.01"), k, n, at)
        and not considere.applies(-_hollomon_fit(at), rise(at))
        and not hollomon.applies(_hollomon_fit(2 * n), k, n, 2 * n)
    )


@theorem
def the_other_curves_hold_inside_their_range_and_not_outside():
    """Swift, Ludwik, and Voce give their stress before the neck, and are refused after it."""
    ludwik_fit = (quantity("273.792 MPa"), quantity("1544.37 MPa"), exact("0.705549"))
    swift_fit = (quantity("1252.19 MPa"), exact("0.002"), exact("0.315633"))
    voce_fit = (
        quantity("285 MPa"),
        quantity("85.059 MPa"),
        quantity("824.86 MPa"),
        exact("4.33129"),
    )
    early, late = exact("0.2"), exact("0.5")
    return (
        swift(_swift_fit(early), *swift_fit, early)
        and not swift(_swift_fit(early) * exact("1.01"), *swift_fit, early)
        and not swift.applies(_swift_fit(late), *swift_fit, late)
        and ludwik(_ludwik_fit(early), *ludwik_fit, early)
        and not ludwik.applies(_ludwik_fit(late + late), *ludwik_fit, late + late)
        and voce(_voce_fit(early), *voce_fit, early)
        and not voce(_voce_fit(early) * exact("0.99"), *voce_fit, early)
        and not voce.applies(_voce_fit(late * 4), *voce_fit, late * 4)
        and voce.applies(_voce_fit(exact("0.325")), *voce_fit, exact("0.325"))
        and not voce.applies(_voce_fit(exact("0.335")), *voce_fit, exact("0.335"))
    )


@theorem
def hooke_ends_before_the_steel_starts_to_flow():
    """Steel stays within Hooke's range to 200 MPa, and the 0.2% proof stress is at least 205 MPa.

    The stiffness is the 200 GPa of `solids`, and a stainless steel is a little softer. The
    proof stress is the least that EN 10088 asks for, as the paper prints it (table 1), and not
    what this bar did. The Voce curve of the bar begins at 285 MPa.
    """
    stiffness = quantity("200 GPa")
    half = quantity("102.5 MPa")
    proof = quantity("205 MPa")
    return (
        _solids.hooke(half, stiffness, half / stiffness)
        and not _solids.hooke.applies(proof, stiffness, proof / stiffness)
        and proof < quantity("285 MPa")
    )


@theorem
def true_stress_at_the_neck_is_a_third_above_what_the_machine_reads():
    """At Hollomon's neck, strain 0.2884 is a stretch of 33.4%, and true stress is 33.4% more."""
    n = exact("0.288422")
    stress = _hollomon_fit(n)
    stretch = exp(n) - 1
    uniform = exact("0.3344")  # the stretch at the neck, 33.43%, rounded up
    read = engineering_stress(stress, n)
    return (
        true_stress(stress, read, stretch, uniform)
        and not true_stress(stress, stress, stretch, uniform)
        and not true_stress.applies(stress, read, stretch * 2, uniform)
        and agrees(true_strain(stretch), n)
        and abs(stress / read - exact("1.334")) < exact("0.001")
    )


# 7050 aluminium alloy, hot compression of a cylinder at constant strain rate (Gleeble-3500).
_METALS = "Metals 16 (2026) 733, https://www.mdpi.com/2075-4701/16/7/733"
# The paper fitted Q, alpha, n, and A to the peak stresses of every temperature and rate that it
# ran, so these four stresses, which the text quotes, are among what the constants were fitted to.
_alloy = (
    quantity("179350 J/mol"),  # Q
    quantity("0.0133 MPa^-1"),  # alpha
    exact("5.33"),  # n
    quantity("2.24e13 s^-1"),  # A
)
_aluminium_melts = quantity("933.47 K")  # Wikipedia, Aluminium, infobox: pure aluminium
# The text says "about", so only rounding is bounded: 0.06 MPa, written as 0.02 three times over.
_peak_stresses = [
    # temperature, strain rate, peak stress
    (quantity("523.15 K"), quantity("0.1 s^-1"), measured("174.20(2)", _METALS) * _MPa),
    (quantity("723.15 K"), quantity("0.1 s^-1"), measured("47.50(2)", _METALS) * _MPa),
    (quantity("723.15 K"), quantity("1 s^-1"), measured("66.70(2)", _METALS) * _MPa),
    (quantity("723.15 K"), quantity("0.001 s^-1"), measured("14.60(2)", _METALS) * _MPa),
]


def _hot_flow(stress, rate, temperature):
    """The law of Zener and Hollomon for the 7050 alloy, at a case."""
    return zener_hollomon(stress, rate, temperature, _aluminium_melts, *_alloy)


@theorem
def the_four_published_peak_stresses_of_7050_follow_the_sinh_law_to_20_percent():
    """The fit puts the 250 C stress 3% low, and at 450 C it is 17%, 14%, and 18% off.

    The constants were fitted to these data and others from the same tests, so this shows how
    well one straight fit serves, and not an independent prediction. A Q that is wrong by a fifth
    puts the stress at 250 C off by half, so a wrong activation energy fails.
    """
    wrong = (_alloy[0] * exact("0.8"), *_alloy[1:])
    cold = _peak_stresses[0]
    return all(
        _hot_flow(stress, rate, t) for t, rate, stress in _peak_stresses
    ) and not zener_hollomon(cold[2], cold[1], cold[0], _aluminium_melts, *wrong)


@theorem
def the_measured_stress_rises_with_z_in_the_order_that_z_gives():
    """Z runs from 9e9 to 8e16 per second over the four tests, and the stress from 15 to 174 MPa."""
    by_z = sorted(
        _peak_stresses,
        key=lambda case: zener_hollomon_parameter(case[1], case[0], _alloy[0]),
    )
    return all(low[2] < high[2] for low, high in _pairwise(by_z)) and len(by_z) == 4


@theorem
def heating_by_200_kelvin_is_worth_nine_thousand_times_the_strain_rate():
    """At equal Z, 250 C at 0.1 per second is 450 C at 8970 per second, with the same Q."""
    cold, hot = quantity("523.15 K"), quantity("723.15 K")
    rate = quantity("0.1 s^-1") * exp(_alloy[0] / _R * (1 / cold - 1 / hot))
    return (
        agrees(
            zener_hollomon_parameter(rate, hot, _alloy[0]),
            zener_hollomon_parameter(quantity("0.1 s^-1"), cold, _alloy[0]),
        )
        and 8900 < rate * quantity("1 s") < 9000
    )


@theorem
def cold_aluminium_is_not_a_function_of_z():
    """At room temperature the law is refused, and Hollomon's curve is the one to use."""
    return not zener_hollomon.applies(
        quantity("100 MPa"), quantity("0.1 s^-1"), quantity("293.15 K"), _aluminium_melts, *_alloy
    )


# Fatigue of sheet, from the NACA tests of Illg (TN 3866, 1956), as fitted by D'Antuono.
_ARXIV = "D'Antuono, arXiv:1909.10741, tables 2 and 3 (fully reversed, plain sheet)"
# The paper fitted S = A N^a between 2000 and 5 million cycles, with S in ksi. In terms of the
# reversals 2N it is sigma_f (2N)^a, with sigma_f = A 2^-a. The tensile strengths are the averages
# of 148 and 149 tests (table 2), measured by the NACA, and not used in the fit.
_aluminium = (exact("308.34") * _ksi, exact("-0.191"), measured("72.1(1)", _ARXIV) * _ksi)
_steel = (exact("161.2") * _ksi, exact("-0.0856"), measured("116(1)", _ARXIV) * _ksi)


def _sigma_f(fit):
    """The strength sigma_f in sigma_f (2N)^b, from the line S = A N^b."""
    return fit[0] * _power(2, -fit[1])


def _cycles_at_tensile_strength(fit):
    """The life at which the straight line reaches the tensile strength."""
    return _power(fit[2] / fit[0], 1 / fit[1])


@theorem
def the_aluminium_line_reaches_the_tensile_strength_where_its_fitted_range_begins():
    """The line for 2024-T3 reaches 72.1 ksi at 2005 cycles, and the fit began at 2000.

    The authors chose 2000 cycles from the look of the data ("consistent with the trend"), and so
    the two are not independent. The bound on the tensile strength moves the life by 2%, so
    they agree within 5%.
    """
    return abs(_cycles_at_tensile_strength(_aluminium) / 2000 - 1) < exact("0.05")


@theorem
def the_steel_line_reaches_the_tensile_strength_far_below_its_fitted_range():
    """The normalized steel line meets 116 ksi at 47 cycles, and the fit began at 2000 cycles.

    The bound on the tensile strength moves that by 17 cycles. So below about 50 cycles the
    line asks more of the steel than it can bear. At 2000 cycles it is at 84 ksi, which is 72%
    of the strength, and the check is for under 80%.
    """
    cycles = _cycles_at_tensile_strength(_steel)
    at_start = _sigma_f(_steel) * _power(4000, _steel[1])
    return 20 < cycles < 100 and at_start / _steel[2] < exact("0.8")


@theorem
def basquin_holds_for_the_fitted_metals_inside_its_range_and_is_refused_outside():
    """With sigma_f = A 2^-b the line is Basquin's law in its window, and refused outside it."""
    return all(
        basquin(_sigma_f(fit) * _power(reversals, fit[1]), _sigma_f(fit), fit[1], reversals)
        and not basquin(
            _sigma_f(fit) * _power(reversals, fit[1]) * exact("1.1"),
            _sigma_f(fit),
            fit[1],
            reversals,
        )
        and not basquin.applies(fit[2], _sigma_f(fit), fit[1], 2)
        and not basquin.applies(fit[2], _sigma_f(fit), fit[1], 10**8)
        and _sigma_f(fit) > fit[2]
        for fit in (_aluminium, _steel)
        for reversals in (4000, 10**5, 10**7)
    )


@theorem
def basquin_with_a_rising_exponent_is_refused():
    """A life that grew with the stress would not be Basquin's law."""
    return not basquin(quantity("100 MPa"), quantity("500 MPa"), exact("0.1"), 10**5)


@theorem
def the_neck_formulas_stop_where_the_search_was_not_tried():
    """A bar with n = 0.001 or n = 2.5, or with e0 above n, is outside the ranges."""
    k = quantity("500 MPa")
    return (
        not hollomon_neck_strain.applies(k, exact("1/1000"))
        and not hollomon_tensile_strength.applies(k, exact("5/2"))
        and not swift_neck_strain.applies(k, exact("0.3"), exact("0.2"))
        and swift_neck_strain.applies(k, exact("0.1"), exact("0.2"))
        and hollomon_neck_strain.gap(k, exact("1/50")) < exact("1e-7")
    )
