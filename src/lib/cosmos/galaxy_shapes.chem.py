"""The shape of a galaxy's light: how its brightness falls with distance from the middle.

Sersic's law says that the brightness at a radius R is Ie exp(-b ((R / Re)^(1/n) - 1)). Here Re is the
radius with half the light inside it, Ie the brightness there, and n a shape: n = 4 is de Vaucouleurs's
law for ellipticals, n = 1 the exponential disc, and big galaxies have n above 4. It is a fit, not a law
of nature: nothing derives it, and each galaxy fits it only to within its scatter, away from its core.
The constant b follows from the meaning of Re, and is found here by adding up the light ring by ring.
A short formula of Ciotti and Bertin is held against that, the light inside a radius and the total light
follow from the integral, and the law is tried on the published brightness profile of M 87.
"""

from functools import cache as _cache
from math import factorial as _factorial

from chemlean import *

_calculus = use("calculus")

# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))
_light = quantity("1 W m^-2")

_CIOTTI = "Ciotti and Bertin 1999, A&A 352, 447 (arXiv:astro-ph/9911078), eq. 18 and table 1"
_KORMENDY = "Kormendy et al. 2009, ApJS 182, 216 (arXiv:0810.1681)"
_FIRST, _LAST = exact(1), exact(20)


def _check_index(n):
    """Return the Sersic index as an exact number, or refuse it with what to change."""
    n = exact(n)
    if not n > 0:
        raise ChemError(f"the Sersic index n must be above zero: it is {n}")
    return n


def _index_in_range(n):
    """The index n is from 1 to 20."""
    return _FIRST <= exact(n) <= _LAST


def _power(s, p, /):
    """s to the power p, for a share s from 0 up, exact when p is a whole number."""
    if s == 0:
        return exact(0)
    return s ** int(p) if p.denominator == 1 else exp(p * log(s))


def _share_inside(n, b, rate, /):
    """The share of the light inside Re, with rings of equal width in s = (R / Re)^(1/n).

    The cusp of the profile at R = 0 makes equal steps in R poor, so each ring is the same step in
    s. Its light is its exact area, proportional to s^(2n), times the brightness in its middle. The
    sum goes out to s = 2 + 22 / b, where what is left is below 1e-9 of the total. There are
    `rate` rings per unit of 2n, rounded up, between the middle and Re. So 16 rings per unit is
    exactly twice as fine as 8, which the combination in `ring_constant` needs.
    """
    p = 2 * n
    inside = int(rate) * int(-((-p) // 1))
    step = exact(1) / inside
    outside = int(-((-(1 + 22 / b) * inside) // 1))
    fall = exp(-b * step)
    weight, before = _ROUND * exp(-b * step / 2), exact(0)
    near = far = exact(0)
    for k in range(1, inside + outside + 1):
        edge = _power(k * step, p)
        light = (edge - before) * weight
        near, far = (near + light, far) if k <= inside else (near, far + light)
        before, weight = edge, weight * fall
    return near / (near + far)


@_cache
def _bisect(n, rate, /):
    """Find the b that puts half the light inside Re, by halving a bracket 28 times."""
    low, high = 2 * n - exact("1/2"), 2 * n
    if not (_share_inside(n, low, rate) < exact("1/2") < _share_inside(n, high, rate)):
        raise ChemError(f"the half-light constant for n = {n} is not between {low} and {high}")
    for _ in range(28):
        middle_ = (low + high) / 2
        if _share_inside(n, middle_, rate) < exact("1/2"):
            low = middle_
        else:
            high = middle_
    return (low + high) / 2


def ring_constant(n):
    """The constant b of Sersic's law, found by adding up the light ring by ring and searching.

    b is the number for which half the light of the profile exp(-b (R / Re)^(1/n)) lies inside Re.
    The light is added up in rings (see `_share_inside`) with 8 and with 16 rings per unit of
    2n, and the two answers are combined as (4 * fine - coarse) / 3, which removes the part of the
    error that falls with the square of the step. The result is an inexact number whose bound
    covers only the arithmetic. The step error, seen by comparing 8 and 16 rings per unit, is
    below 1e-6 of b for n from 1 to 20. It uses no formula for b.
    """
    n = _check_index(n)
    return (4 * _bisect(n, exact(16)) - _bisect(n, exact(8))) / 3


def _closed_form_range(n):
    """The index n is from 1 to 20."""
    return _index_in_range(n)


@reduction(
    of=ring_constant,
    tried=[exact(1), exact("3/2"), exact(4), exact(10)],
    within=exact("1e-5"),
    when=_closed_form_range,
)
def half_light_constant(n):
    """The constant b of Sersic's law is 2n - 1/3 + 4/(405 n) + 46/(25515 n^2).

    These are the first four terms of an expansion for large n (Ciotti and Bertin 1999, eq. 18).
    Approximate: it is high or low by up to 4e-6 of b for n from 1 to 20 (4.0e-6 at n = 1.25, 5.5e-7 at
    n = 1, 1.2e-7 at n = 4), and worse below 1: 4.5e-5 at 3/4 and 7e-4 at 1/2.
    """
    n = _check_index(n)
    return 2 * n - exact("1/3") + exact("4/405") / n + exact("46/25515") / n**2


def profile_magnitude(n, radius, half_radius, edge_magnitude):
    """The surface brightness in magnitudes per square arcsecond (or any area), at a radius.

    Brightness in magnitudes is -2.5 log10 of the light per area, so Sersic's law becomes
    mu = mu_e + 2.5 b / ln 10 * ((R / Re)^(1/n) - 1), with the radii plain numbers in one unit, exact or with a bound.
    Fainter is a bigger number. Magnitudes per area are the same at any distance. A galaxy that
    moves away gets smaller, not fainter per square arcsecond, apart from the effects of redshift.
    """
    n = _check_index(n)
    if not (radius > 0 and half_radius > 0):
        raise ChemError(f"both radii must be above zero: they are {radius} and {half_radius}")
    steep = exact("5/2") * half_light_constant(n) / log(10)
    return edge_magnitude + steep * (exp(log(radius / half_radius) / n) - 1)


def profile_light(n, radius, half_radius, edge_light):
    """The light per area at a radius, in the unit of `edge_light`: Sersic's law as written."""
    n = _check_index(n)
    if not (radius > 0 and half_radius > 0):
        raise ChemError(f"both radii must be above zero: they are {radius} and {half_radius}")
    return edge_light * exp(-half_light_constant(n) * (exp(log(radius / half_radius) / n) - 1))


def brightness_ratio(fainter, brighter):
    """How many times more light per area `brighter` has than `fainter`: 10^(0.4 * the difference).

    The two are magnitudes of the same kind, so the ratio is a pure number, 100 for 5 magnitudes.
    """
    return exp(exact("2/5") * (fainter - brighter) * log(10))


def _fit_range(n, radius, half_radius, edge_magnitude, magnitude):
    """The index n is from 1 to 20, and both radii are above zero."""
    return _index_in_range(n) and radius > 0 and half_radius > 0


@law(when=_fit_range)
def sersic_law(n, radius, half_radius, edge_magnitude, magnitude):
    """A measured surface brightness agrees with Sersic's law, as far as its bound reaches.

    Approximate, and a fit: the law holds if the measured brightness, with its bound, reaches the
    brightness that the law gives from n, the half-light radius, and the brightness there. No
    tolerance is added, so the bound of the measurement is the tolerance. A real galaxy departs
    from it: a core or extra light in the middle, and bumps in the outskirts, which are for
    M 87 up to about 0.09 magnitudes outside the core. The law is for the main body of a galaxy.
    """
    return agrees(profile_magnitude(n, radius, half_radius, edge_magnitude), magnitude)


def _twice_whole(n):
    """The index n is from 1 to 20, and 2n is a whole number."""
    return _index_in_range(n) and exact(2 * n).denominator == 1


def light_inside(n, radius):
    """The share of the total light inside a radius, in half-light radii, when 2n is whole.

    With y = b (R / Re)^(1/n), the light inside is the gamma function of 2n up to y over its whole
    area, which for a whole 2n is 1 - exp(-y) times the sum of y^k / k! for k below 2n.
    """
    n = _check_index(n)
    if exact(2 * n).denominator != 1:
        raise ChemError(f"the closed form needs 2n to be a whole number: n = {n}")
    if not radius > 0:
        raise ChemError(f"the radius must be above zero: it is {radius}")
    y = half_light_constant(n) * exp(log(exact(radius)) / n)
    return 1 - exp(-y) * sum(y**k / _factorial(k) for k in range(int(2 * n)))


@law(when=_twice_whole)
def half_the_light_is_inside_the_half_light_radius(n):
    """Half the light lies inside Re, to 1e-5 of the total, which is what the constant b is for.

    Approximate: b is from the short formula, so the share is off by its error times the density
    of the light there, at most 2e-6 for n from 1 to 20 (2n whole). The share is the closed
    form of the gamma function, and it does not use the rings.
    """
    return abs(light_inside(n, exact(1)) - exact("1/2")) < exact("1e-5")


def total_light(n, edge_light, half_radius):
    """The light of the whole profile, 2 pi n e^b b^(-2n) (2n - 1)! Ie Re^2, when 2n is whole.

    `edge_light` is in W m^-2 and `half_radius` a length. The tail beyond any radius is counted, so
    this is the light of the fit out to endless distance, which is more than a galaxy has.
    """
    n = _check_index(n)
    if exact(2 * n).denominator != 1:
        raise ChemError(f"the closed form needs 2n to be a whole number: n = {n}")
    if not (edge_light > 0 * _light and half_radius > 0 * quantity("1 m")):
        raise ChemError("the light per area and the half-light radius must be above zero")
    b = half_light_constant(n)
    return (
        2
        * pi
        * n
        * exp(b)
        * edge_light
        * half_radius**2
        * _factorial(int(2 * n) - 1)
        / b ** int(2 * n)
    )


# M 87 (NGC 4486), V band, major axis: Kormendy et al. 2009, table 3 (composite profile) gives the
# radii in arcseconds and mu_V in mag arcsec^-2 below, and table 1 the fit n = 11.84 (+1.79 -1.19),
# mu_e = 25.71 (+0.54 -0.32), Re = 703.91 arcsec. Section 6 says that the profiles are accurate to
# <~ 0.1 mag arcsec^-2 at large radii, so each point is a spread of 0.033 (the bound is three times
# it, 0.099). This is not independent: the fit was made to these very points, and its parameters
# are taken here at their middles, as exact numbers, because they are the hypothesis to try.
_M87_FIT = (exact("11.84"), exact("703.91"), exact("25.71"))
_M87_TABLE = """
    19.971 19.143  21.945 19.284  23.961 19.415  26.318 19.560
    29.040 19.716  31.750 19.860  35.015 20.016  38.371 20.161
    42.073 20.318  45.779 20.455  50.855 20.631  56.040 20.794
    61.094 20.936  67.531 21.097  72.277 21.217  77.179 21.331
    84.918 21.499  93.972 21.693  104.954 21.912  116.011 22.116
    127.938 22.317  139.798 22.515  154.170 22.714  166.341 22.870
    180.926 23.019  200.909 23.220  222.587 23.420  242.103 23.573
    265.053 23.742  293.990 23.934  321.366 24.096  346.737 24.257
    381.651 24.441  419.276 24.658  462.914 24.820  502.343 25.011
    541.377 25.090  593.608 25.288  653.131 25.486  719.449 25.697
    794.328 25.917  878.348 26.100  946.237 26.328  1046.325 26.620
    1145.513 26.848  1230.269 26.995  1336.595 27.180  1479.109 27.305
    1621.810 27.535  1778.279 27.715
"""
_M87_OUTSIDE = """
    2.196 17.346  5.413 17.715  10.304 18.277  1995.262 27.755  2443.700 28.045
"""


def _m87_points(text):
    """Read (radius, magnitude) pairs from text, as digits kept for `exact` and `measured`."""
    words = text.split()
    return list(zip(words[::2], words[1::2]))


def _m87_agrees(radius, magnitude, fit=_M87_FIT):
    """Whether Sersic's law with these parameters reaches the measured point of M 87."""
    n, half, edge = fit
    point = measured(f"{magnitude}(33)", _KORMENDY + ", table 3")
    return sersic_law(n, exact(radius), half, edge, point)


def _gamma_area(n, y):
    """The area under t^(2n-1) exp(-t) from 0 to y, from `calculus`, with its own bound (16 pieces)."""
    return _calculus.integral_from_zero(lambda t: _calculus.exponential(-t), 2 * n, y, pieces=16)


def _refused(call, *words):
    """Whether the call raises a ChemError that says all of the words."""
    try:
        call()
    except ChemError as error:
        return all(word in str(error) for word in words)
    return False


@theorem
def adding_up_rings_gives_the_published_constants():
    """The constant b from rings is 1.67834699 for n = 1 and 7.66924944 for n = 4, and ln 2 for n = 1/2.

    The first two are from the table of Ciotti and Bertin (1999), who solved for b to 20 digits with
    the gamma function. For n = 1/2 the profile is a Gaussian, and the light inside R is
    1 - exp(-b (R / Re)^2), so b = ln 2. A wrong shape of the sum, or of its definition, would
    miss these by far more than 2e-6.
    """
    return (
        abs(ring_constant(1) - exact("1.67834699")) < exact("2e-6")
        and abs(ring_constant(4) - exact("7.66924944")) < exact("2e-6")
        and abs(ring_constant(exact("1/2")) - log(2)) < exact("1e-8")
        and abs(2 * 4 - exact("1/3") - ring_constant(4)) > exact("1e-3")
    )


@theorem
def the_short_formula_for_b_holds_in_its_range_and_not_outside_it():
    """The four-term formula gives b to 1e-5 for n from 1 to 20, and is refused for 1/2 and 21.

    Below 1 it is off by 4.5e-5 at 3/4 and 7e-4 at 1/2 (checked with `.gap`), which is why the range
    starts at 1. Cases on both sides of the edges are tried, and an index of zero or less is refused.
    """
    return (
        half_light_constant.applies(exact(1))
        and half_light_constant.applies(exact(20))
        and not half_light_constant.applies(exact("1/2"))
        and not half_light_constant.applies(exact("3/4"))
        and not half_light_constant.applies(exact(21))
        and not half_light_constant.applies(exact(0))
        and not half_light_constant.applies(exact(-4))
        and half_light_constant.gap(exact("1/2")) > exact("1e-4")
        and _refused(lambda: half_light_constant(exact(0)), "does not cover")
    )


@theorem
def half_the_light_is_inside_the_half_light_radius_for_whole_twice_n():
    """The law of half the light holds for n = 1, 3/2, 2, 4 and 10, and not below 1 or past 20.

    The share inside Re comes from the closed form of the gamma function. It is also tried at half
    of Re, where the share is far from a half (n = 4: under a third), and with 2n not whole, which
    the closed form refuses.
    """
    return (
        all(
            half_the_light_is_inside_the_half_light_radius(exact(n))
            for n in ("1", "3/2", "2", "4", "10")
        )
        and not half_the_light_is_inside_the_half_light_radius.applies(exact("1/2"))
        and not half_the_light_is_inside_the_half_light_radius.applies(exact(21))
        and not half_the_light_is_inside_the_half_light_radius.applies(exact("7/5"))
        and light_inside(4, exact("1/2")) < exact("1/3")
        and light_inside(4, exact(2)) > exact("2/3")
        and _refused(lambda: light_inside(exact("7/5"), 1), "2n to be a whole number")
    )


@theorem
def the_gamma_form_agrees_with_the_integral_of_the_light():
    """Light inside a radius, from the sum of terms, agrees with the integral that it stands for.

    For n = 4 and radius Re (so y = b), and for n = 1 and 3 Re, the share is the integral of
    t^(2n-1) exp(-t) from 0 to y over (2n - 1)!. The integral is done by `calculus`, with a bound
    that it guarantees, on the series of the exponential and not on the sum of terms.
    """

    def share(n, ratio):
        y = half_light_constant(n) * exp(log(ratio) / n)
        return _gamma_area(n, y) / _factorial(int(2 * n) - 1)

    return agrees(share(4, exact(1)), light_inside(4, exact(1))) and agrees(
        share(1, exact(3)), light_inside(1, exact(3))
    )


@theorem
def the_total_light_is_twice_the_light_inside_the_half_light_radius():
    """The total light of the fit is twice the light inside Re, for n = 2 and 4.

    The total is the closed form with (2n - 1)!. The light inside Re is the same factors times the
    integral of t^(2n-1) exp(-t) from 0 to b, done by `calculus`, which has a bound of its own and
    uses no factorial. The two agree as far as the bound of that integral reaches, about 1e-4. The total is
    refused for a zero light or radius, or for a 2n that is not whole.
    """
    edge, half = quantity("3 W m^-2"), quantity("5 m")
    results = []
    for n in (2, 4):
        b = half_light_constant(exact(n))
        inside = 2 * pi * n * exp(b) * edge * half**2 * _gamma_area(n, b) / b ** (2 * n)
        results.append(agrees(2 * inside, total_light(exact(n), edge, half)))
    return (
        all(results)
        and _refused(lambda: total_light(exact("7/5"), edge, half), "2n to be a whole number")
        and _refused(lambda: total_light(exact(4), 0 * edge, half), "above zero")
        and _refused(lambda: total_light(exact(4), edge, -half), "above zero")
    )


@theorem
def n_equal_one_is_an_exponential_disc():
    """With n = 1 the law is a disc: light I0 exp(-R / h), with I0 = Ie e^b and h = Re / b.

    The total light is then 2 pi I0 h^2. The model is the same algebra written two ways, so this
    checks the closed form of the total and the profile, and not nature. A disc of 4 W m^-2 at
    Re = 2 m, seen at 5 m.
    """
    edge, half = quantity("4 W m^-2"), quantity("2 m")
    b = half_light_constant(exact(1))
    centre, scale = edge * exp(b), half / b
    at_five = centre * exp(-quantity("5 m") / scale)
    return agrees(profile_light(exact(1), exact(5), exact(2), edge), at_five) and agrees(
        total_light(exact(1), edge, half), 2 * pi * centre * scale**2
    )


@theorem
def magnitudes_per_area_follow_the_light_and_add_like_logarithms():
    """Five magnitudes are a factor of 100, and the two forms of Sersic's law give one brightness.

    Brightness in magnitudes is a logarithm, so a second equal source takes 0.7526 off (2.5 log10 2)
    and not half. For n = 4 at 3 Re, the magnitude from `profile_magnitude` and the light from
    `profile_light` agree through `brightness_ratio`: the edge has that many times the light of the outer point. A magnitude per area does not depend on the
    distance, so no distance enters.
    """
    ratio = brightness_ratio(exact("20.5"), exact("20.5") - exact("2.5") * log(2) / log(10))
    faint = profile_magnitude(exact(4), exact(3), exact(1), exact("22"))
    bright = profile_light(exact(4), exact(3), exact(1), exact(1))
    return (
        agrees(brightness_ratio(exact(20), exact(15)), 100)
        and agrees(ratio, 2)
        and agrees(brightness_ratio(faint, exact("22")) * bright, 1)
        and faint > exact("22")
        and abs(exact("2.5") * log(2) / log(10) - exact("0.7526")) < exact("1e-4")
    )


@theorem
def sersic_law_follows_the_brightness_of_m87_from_20_to_1800_arcseconds():
    """M 87 keeps to the fit at each of 50 measured points from 20 to 1800 arcseconds, to 0.099 mag.

    The bound of each point is three times 0.033 mag, so the fit must be as close as the profile is
    accurate. The largest gap of the 50 is 0.09 mag, in a range of 8.6 magnitudes. These points
    made the fit (see above), so this tests that one Sersic curve, with n near 12, runs through
    the whole profile, and not that nature obeys it. The range is mine: from 13 arcseconds out the
    fit is inside the bound, and the paper gives no break radius. Where the paper gives a reason, the
    fit fails: in the core, and the last two points past 1800 (sky subtraction is doubtful there).
    """
    inside = _m87_points(_M87_TABLE)
    outside = _m87_points(_M87_OUTSIDE)
    return (
        len(inside) == 50
        and all(_m87_agrees(radius, magnitude) for radius, magnitude in inside)
        and not any(_m87_agrees(radius, magnitude) for radius, magnitude in outside)
    )


@theorem
def a_de_vaucouleurs_curve_through_both_ends_misses_m87_by_half_a_magnitude():
    """With n = 4, even a curve through the points at 20 and 878 arcseconds misses those between.

    Re and mu_e are solved so that the curve runs through the table points at 19.971 and 878.348
    arcseconds, written exactly because they define the curve. It then misses the measured points
    at 105 and 223 arcseconds, by about half a magnitude each way, far above the bound of 0.099. This is
    the finding of Kormendy et al. that n for a giant elliptical is above 4. The same curve is
    inside the bound at the two points that made it.
    """
    n = exact(4)
    steep = exact("5/2") * half_light_constant(n) / log(10)
    r1, m1, r2, m2 = exact("19.971"), exact("19.143"), exact("878.348"), exact("26.100")
    root1, root2 = exp(log(r1) / n), exp(log(r2) / n)
    slope = (m2 - m1) / (root2 - root1)
    half = (steep / slope) ** 4
    edge = m1 - slope * root1 + steep
    fit = (n, half, edge)
    return (
        _m87_agrees("19.971", "19.143", fit)
        and _m87_agrees("878.348", "26.100", fit)
        and not _m87_agrees("104.954", "21.912", fit)
        and not _m87_agrees("222.587", "23.420", fit)
    )


@theorem
def sersic_law_is_tried_on_both_sides_of_its_range_and_refuses_wrong_shapes():
    """The law is refused outside its range, and a wrong shape or size is false.

    Not covered are an index of 1/2 or 21, a radius of zero or less, and a half-light radius of zero
    or less. For M 87 at 321.366 arcseconds (24.096 mag), a half-light radius twice too big, an index
    of 4 with the same Re, and a steepness a half too small are false.
    """
    n, half, edge = _M87_FIT
    point = measured("24.096(33)", _KORMENDY + ", table 3")
    r = exact("321.366")
    return (
        sersic_law(n, r, half, edge, point)
        and not sersic_law(n, r, 2 * half, edge, point)
        and not sersic_law(exact(4), r, half, edge, point)
        and not sersic_law(n, r, half, edge + 1, point)
        and not sersic_law.applies(exact("1/2"), r, half, edge, point)
        and not sersic_law.applies(exact(21), r, half, edge, point)
        and not sersic_law.applies(n, exact(0), half, edge, point)
        and not sersic_law.applies(n, -r, half, edge, point)
        and not sersic_law.applies(n, r, exact(0), edge, point)
        and _refused(lambda: profile_magnitude(n, exact(0), half, edge), "above zero")
        and _refused(lambda: profile_light(0, r, half, 1), "above zero")
    )
