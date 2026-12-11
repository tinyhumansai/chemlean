"""How a metal hardens as it is bent for good, and when it breaks: fits to measurements, and not laws of nature.

Hollomon, Ludwik, Swift, and Voce each draw a curve of true stress against true strain through the
plastic part of a tensile test. Considere says where the bar starts to neck. Zener and Hollomon
gather strain rate and temperature into one number for hot metal, and Basquin does the same for
the stress of a metal that is loaded again and again. Every constant is fitted to one metal, one
temperature and one strain rate, and each law says where it was tried.
"""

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
    """The load over the first area, from the true stress at a true strain, if the volume is kept."""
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
    """The strength and exponent are above zero, and the strain is above zero and not past the exponent."""
    return _positive(strength, exponent, strain) and strain <= exponent


@law(when=_plastic_hollomon)
def hollomon(stress, strength, exponent, strain):
    """True stress is K times the true strain to the power n (Hollomon, 1945).

    A fit to a tensile test, not a law of nature: K and n belong to one metal in one state, at one
    temperature and strain rate. It holds from the start of plastic flow to the start of the neck,
    which is the strain n.
    """
    return agrees(stress, strength * _power(strain, exponent))


def _slope_ludwik(first, strength, exponent, strain):
    """How fast a Ludwik curve rises: K n strain^(n - 1)."""
    return strength * exponent * _power(strain, exponent - 1)


def _plastic_ludwik(stress, first, strength, exponent, strain):
    """The strength, exponent, and strain are above zero, and the curve still rises faster than it is high."""
    return (
        _positive(strength, exponent, strain)
        and _slope_ludwik(first, strength, exponent, strain) >= stress
    )


@law(when=_plastic_ludwik)
def ludwik(stress, first, strength, exponent, strain):
    """True stress is a yield stress plus K times the true strain to the power n (Ludwik, 1909).

    A fit, and not a law of nature. `first` is the stress at which flow starts. It holds from there
    to the start of the neck, where the curve rises no faster than it is high (see `considere`).
    The given stress must be the one the curve has, so the range here is read at that stress.
    """
    return agrees(stress, first + strength * _power(strain, exponent))


def _plastic_swift(stress, strength, offset, exponent, strain):
    """The strength and exponent are above zero, and the strain is above zero and the offset plus strain not past n."""
    return (
        _positive(strength, exponent, strain)
        and offset >= 0 * offset
        and strain + offset <= exponent
    )


@law(when=_plastic_swift)
def swift(stress, strength, offset, exponent, strain):
    """True stress is K times (e0 + the true strain) to the power n (Swift, 1952).

    A fit, and not a law of nature. `offset` is the strain that the metal had already when the
    test began. It holds until the neck, which is where the strain plus e0 is n.
    """
    return agrees(stress, strength * _power(offset + strain, exponent))


def _slope_voce(first, linear, gain, rate, strain):
    """How fast a Voce curve rises: the linear term plus the saturating one."""
    return linear + gain * rate * exp(-rate * strain)


def _plastic_voce(stress, first, linear, gain, rate, strain):
    """The strain is above zero and the curve still rises at least as fast as it is high."""
    return _positive(strain, rate) and _slope_voce(first, linear, gain, rate, strain) >= stress


@law(when=_plastic_voce)
def voce(stress, first, linear, gain, rate, strain):
    """True stress rises toward a ceiling, as a saturating exponential (Voce, 1948).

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
    """A bar starts to neck where the true stress equals its rise against true strain (Considere, 1885).

    `slope` is d(stress)/d(strain). Before that point hardening beats the loss of area, and
    after it, the highest load has passed. It assumes a bar that thins evenly, at a fixed
    temperature and strain rate.
    """
    return agrees(stress, slope)


# Raw physics for the neck: follow the load, and look for its largest value.


def peak_load(curve):
    """The true strain at which a bar carries the most load, found by searching.

    The bar has a first area of 1, and keeps its volume, so the load is the true stress `curve(strain)`
    times exp(-strain). Doubling finds a strain that is past the peak, and then the interval is cut
    by thirds, 40 times. It knows nothing of Considere's rule, and returns an exact strain.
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
        (quantity("180 MPa"), exact("0.2")),
        (quantity("325 MPa"), exact("0.54")),
        (quantity("500 MPa"), exact("1/100")),
        (quantity("500 MPa"), exact("1/50")),
        (quantity("500 MPa"), exact("2")),
        (quantity("500 MPa"), exact("19/10")),
    ],
    within=exact("0.000001"),
)
def hollomon_neck_strain(strength, exponent):
    """A bar of K strain^n carries most load when its true strain is n (Considere)."""
    return exponent


@reduction(
    of=_searched_hollomon_stress,
    when=_wide_hollomon,
    tried=[
        (quantity("1190 MPa"), exact("0.2884")),
        (quantity("180 MPa"), exact("0.2")),
        (quantity("325 MPa"), exact("0.54")),
        (quantity("500 MPa"), exact("1/100")),
        (quantity("500 MPa"), exact("1/50")),
        (quantity("500 MPa"), exact("2")),
        (quantity("500 MPa"), exact("19/10")),
    ],
    within=exact("0.000001"),
)
def hollomon_tensile_strength(strength, exponent):
    """The tensile strength of a bar of K strain^n is K n^n exp(-n)."""
    return strength * _power(exponent, exponent) * exp(-exponent)


def _wide_swift(strength, offset, exponent):
    """The strength is above zero, the offset is not below zero, and n is at least 1/100 above it, up to 2."""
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
        (quantity("1000 MPa"), exact("0.05"), exact("0.3")),
        (quantity("1000 MPa"), exact("0.1"), exact("0.11")),
        (quantity("1000 MPa"), exact("0.1"), exact("0.1101")),
        (quantity("1000 MPa"), exact("1"), exact("2")),
        (quantity("1000 MPa"), exact("0"), exact("1/100")),
    ],
    within=exact("0.000001"),
)
def swift_neck_strain(strength, offset, exponent):
    """A bar of K (e0 + strain)^n carries most load when its true strain is n - e0."""
    return exponent - offset
