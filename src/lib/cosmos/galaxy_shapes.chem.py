"""The shape of a galaxy's light: how its brightness falls with distance from the middle.

Sersic's law gives the light per area at a radius R as Ie exp(-b ((R / Re)^(1/n) - 1)). Re is the
radius with half the light inside it, and n a shape: n = 4 is de Vaucouleurs's law for ellipticals,
n = 1 an exponential disc. It is a fit and not a law of nature: nothing derives it, and each galaxy
departs from it, most in its core. The constant b follows from the meaning of Re, and is found by
adding up the light ring by ring. A short formula for it, the light inside a radius, and the total
light are held against that and the integral, and the law is tried on the profile of M 87.
"""

from functools import cache as _cache
from math import factorial as _factorial

from chemlean import *

_calculus = use("calculus")

# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))
_KORMENDY = "Kormendy et al. 2009, ApJS 182, 216 (arXiv:0810.1681)"
_half = exact("1/2")


def _check_index(n):
    """Return the Sersic index as an exact number, or refuse it with what to change."""
    n = exact(n)
    if not n > 0:
        raise ChemError(f"the Sersic index n must be above zero: it is {n}")
    return n


def _check_radii(radius, half_radius):
    """Refuse a radius or a half-light radius that is zero or less."""
    if not (radius > 0 and half_radius > 0):
        raise ChemError(f"both radii must be above zero: they are {radius} and {half_radius}")


def _index_in_range(n):
    """The index n is from 1 to 20."""
    return 1 <= exact(n) <= 20


def _power(s, p, /):
    """s to the power p, for s from 0 up, exact when p is a whole number."""
    if s == 0:
        return exact(0)
    return s ** int(p) if p.denominator == 1 else exp(p * log(s))


def _share_inside(n, b, rate, /):
    """The share of the light inside Re, with rings of equal width in s = (R / Re)^(1/n).

    The profile has a cusp at R = 0, so equal steps in R are poor. Each ring is one step in s. Its
    light is its exact area, proportional to s^(2n), times the brightness in its middle. The sum
    goes out to s = 2 + 22 / b, where less than 1e-9 of the light is left. There are `rate` rings
    per unit of 2n, rounded up, inside Re, so 16 is exactly twice as fine as 8.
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
    low, high = 2 * n - _half, 2 * n
    if not (_share_inside(n, low, rate) < _half < _share_inside(n, high, rate)):
        raise ChemError(f"the half-light constant for n = {n} is not between {low} and {high}")
    for _ in range(28):
        middle_ = (low + high) / 2
        if _share_inside(n, middle_, rate) < _half:
            low = middle_
        else:
            high = middle_
    return (low + high) / 2


def ring_constant(n):
    """The constant b of Sersic's law, found by adding up the light ring by ring and searching.

    b is the number for which half the light of exp(-b (R / Re)^(1/n)) lies inside Re. The rings of
    `_share_inside` are used with 8 and with 16 per unit of 2n, and the answers are combined as
    (4 * fine - coarse) / 3, which cancels the error that falls with the square of the step. The
    answer is a plain fraction with no bound: comparing it with 16 and 32 rings, and with 32 and
    64, it moves by 3e-7 of b at most (n = 1, 5/4, 3, 20) and the second move is a sixteenth of the
    first. The search adds 2e-9. It uses no formula for b.
    """
    n = _check_index(n)
    return (4 * _bisect(n, exact(16)) - _bisect(n, exact(8))) / 3


@reduction(
    of=ring_constant,
    tried=[exact(1), exact("3/2"), exact(4), exact(10)],
    within=exact("1e-5"),
    when=_index_in_range,
)
def half_light_constant(n):
    """The constant b of Sersic's law is 2n - 1/3 + 4/(405 n) + 46/(25515 n^2).

    These are the first four terms of an expansion for large n (Ciotti and Bertin 1999, eq. 18).
    Approximate: it is off by 4e-6 of b at most for n from 1 to 20 (3.9e-6 at n = 5/4, 5.5e-7 at
    n = 1, 1.3e-7 at n = 4), and worse below 1: 4.5e-5 at 3/4 and 7e-4 at 1/2.
    """
    n = _check_index(n)
    return 2 * n - exact("1/3") + exact("4/405") / n + exact("46/25515") / n**2


def profile_magnitude(n, radius, half_radius, edge_magnitude):
    """The surface brightness in magnitudes per area at a radius, from Sersic's law.

    Brightness in magnitudes is -2.5 log10 of the light per area, so the law becomes
    mu = mu_e + 2.5 b / ln 10 * ((R / Re)^(1/n) - 1). Fainter is a bigger number. The radii are plain
    numbers in one unit, exact or with a bound. A magnitude per area does not depend on distance:
    moving a galaxy away shrinks it, but leaves each square arcsecond of it as bright (redshift apart).
    """
    n = _check_index(n)
    _check_radii(radius, half_radius)
    steep = exact("5/2") * half_light_constant(n) / log(10)
    return edge_magnitude + steep * (exp(log(radius / half_radius) / n) - 1)


def profile_light(n, radius, half_radius, edge_light):
    """The light per area at a radius, in the unit of `edge_light`: Sersic's law as written."""
    n = _check_index(n)
    _check_radii(radius, half_radius)
    return edge_light * exp(-half_light_constant(n) * (exp(log(radius / half_radius) / n) - 1))


def brightness_ratio(fainter, brighter):
    """How many times more light per area `brighter` has than `fainter`: 10^(0.4 * the difference).

    Two magnitudes of one kind give a pure number: 5 magnitudes are a factor of 100.
    """
    return exp(exact("2/5") * (fainter - brighter) * log(10))


def _fit_range(n, radius, half_radius, edge_magnitude, magnitude):
    """The index n is from 1 to 20, and both radii are above zero."""
    return _index_in_range(n) and radius > 0 and half_radius > 0


@law(when=_fit_range)
def sersic_law(n, radius, half_radius, edge_magnitude, magnitude):
    """A measured surface brightness agrees with Sersic's law, as far as its bound reaches.

    Approximate, and a fit: the bound of the measured magnitude must reach the one that the law
    gives from n, Re, and the brightness at Re. No tolerance is added, so the bound is the
    tolerance. Real galaxies depart from it: a core or extra light in the middle, and bumps and
    sky errors outside. For M 87 the gap is up to 0.09 mag from 13 arcseconds out to 1800, and
    over a magnitude in the core.
    """
    return agrees(profile_magnitude(n, radius, half_radius, edge_magnitude), magnitude)


def _twice_whole(n):
    """The index n is from 1 to 20, and 2n is a whole number."""
    return _index_in_range(n) and exact(2 * n).denominator == 1


def _check_half_whole(n):
    """Return n, or refuse it unless the closed form of the gamma function applies: 2n whole."""
    n = _check_index(n)
    if exact(2 * n).denominator != 1:
        raise ChemError(f"the closed form needs 2n to be a whole number: n = {n}")
    return n


def light_inside(n, radius):
    """The share of the total light inside a radius, in half-light radii, when 2n is whole.

    With y = b (R / Re)^(1/n), it is the gamma function of 2n up to y over its whole area, which
    for a whole 2n is 1 - exp(-y) times the sum of y^k / k! for k below 2n.
    """
    n = _check_half_whole(n)
    if not radius > 0:
        raise ChemError(f"the radius must be above zero: it is {radius}")
    y = half_light_constant(n) * exp(log(radius) / n)
    return 1 - exp(-y) * sum(y**k / _factorial(k) for k in range(int(2 * n)))


@law(when=_twice_whole)
def half_the_light_is_inside_the_half_light_radius(n):
    """Half the light lies inside Re, to 1e-5 of the total, as the constant b is meant to give.

    Approximate: b is from the short formula, so the share is off by its error times the density
    of the light there, which is under 4e-6 for n from 1 to 20 (2n whole). The share is the closed
    form of the gamma function and does not use the rings.
    """
    return abs(light_inside(n, exact(1)) - _half) < exact("1e-5")


def total_light(n, edge_light, half_radius):
    """The light of the whole profile, 2 pi n e^b b^(-2n) (2n - 1)! Ie Re^2, when 2n is whole.

    `edge_light` is in W m^-2 and `half_radius` a length. It counts the tail out to endless
    distance, which a galaxy does not have.
    """
    n = _check_half_whole(n)
    if not (edge_light > 0 * quantity("1 W m^-2") and half_radius > 0 * quantity("1 m")):
        raise ChemError("the light per area and the half-light radius must be above zero")
    b = half_light_constant(n)
    whole = int(2 * n)
    return 2 * pi * n * exp(b) * edge_light * half_radius**2 * _factorial(whole - 1) / b**whole


# M 87 (NGC 4486), V band, major axis: Kormendy et al. 2009, table 3 (composite profile) gives the
# radii in arcseconds and mu_V in mag arcsec^-2 below, and table 1 the fit n = 11.84 (+1.79 -1.19),
# mu_e = 25.71 (+0.54 -0.32), Re = 703.91 arcsec. Section 6 says that the profiles are accurate to
# <~ 0.1 mag arcsec^-2 at large radii, so each point is a spread of 0.033, with a bound of three times
# that, 0.099. This is not independent: the fit was made to these very points, and its parameters
# are taken at their middles, as exact numbers, because they are the hypothesis to try.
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


def _m87_agrees(radius, magnitude, fit=_M87_FIT):
    """Whether Sersic's law with these parameters reaches the measured point of M 87."""
    n, half, edge = fit
    point = measured(f"{magnitude}(33)", _KORMENDY + ", table 3")
    return sersic_law(n, exact(radius), half, edge, point)


def _m87_points(text):
    """Read (radius, magnitude) pairs from text, as digits kept for `exact` and `measured`."""
    words = text.split()
    return list(zip(words[::2], words[1::2], strict=True))


def _gamma_area(n, y):
    """The area under t^(2n-1) exp(-t) from 0 to y, from `calculus`, with its own bound."""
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
    """The constant b from rings is 1.67834699 for n = 1, 7.66924944 for n = 4, and ln 2 for n = 1/2.

    The first two are in the table of Ciotti and Bertin (1999), who solved for b to 20 digits with
    the gamma function. For n = 1/2 the profile is a Gaussian, the light inside R is
    1 - exp(-b (R / Re)^2), and so b = ln 2. The leading terms 2n - 1/3 alone miss by far more.
    """
    return (
        abs(ring_constant(1) - exact("1.67834699")) < exact("2e-6")
        and abs(ring_constant(4) - exact("7.66924944")) < exact("2e-6")
        and abs(ring_constant(_half) - log(2)) < exact("1e-8")
        and abs(2 * 4 - exact("1/3") - ring_constant(4)) > exact("1e-3")
    )


@theorem
def the_short_formula_for_b_is_refused_outside_its_range():
    """The four-term formula is used for n from 1 to 20, and refused for 1/2, 3/4, 21, zero and below.

    Below 1 it is off by 7e-4 of b at n = 1/2 (seen with `.gap`), well over what it is held to.
    """
    return (
        half_light_constant.applies(exact(1))
        and half_light_constant.applies(exact(20))
        and not half_light_constant.applies(_half)
        and not half_light_constant.applies(exact("3/4"))
        and not half_light_constant.applies(exact(21))
        and not half_light_constant.applies(exact(0))
        and not half_light_constant.applies(exact(-4))
        and half_light_constant.gap(_half) > exact("1e-4")
        and _refused(lambda: half_light_constant(exact(0)), "does not cover")
    )


@theorem
def half_the_light_is_inside_re_and_a_third_inside_half_of_it_for_n_four():
    """The law of half the light holds for n = 1, 3/2, 2, 4 and 10, and is refused below 1, past 20, or for a 2n that is not whole.

    For n = 4 less than a third of the light is inside half of Re, and over two thirds inside twice it.
    """
    return (
        all(
            half_the_light_is_inside_the_half_light_radius(exact(n))
            for n in ("1", "3/2", "2", "4", "10")
        )
        and not half_the_light_is_inside_the_half_light_radius.applies(_half)
        and not half_the_light_is_inside_the_half_light_radius.applies(exact(21))
        and not half_the_light_is_inside_the_half_light_radius.applies(exact("7/5"))
        and light_inside(4, _half) < exact("1/3")
        and light_inside(4, exact(2)) > exact("2/3")
        and _refused(lambda: light_inside(exact("7/5"), 1), "2n to be a whole number")
    )


@theorem
def the_gamma_form_agrees_with_the_integral_of_the_light():
    """The share of light inside a radius agrees with the integral that it stands for, from `calculus`.

    For n = 4 at Re (y = b) and n = 1 at 3 Re, the share is the integral of t^(2n-1) exp(-t) from
    0 to y over (2n - 1)!. `calculus` does it on the series of the exponential, with a bound of its
    own, and not with the sum of terms.
    """

    def share(n, ratio):
        y = half_light_constant(n) * exp(log(ratio) / n)
        return _gamma_area(n, y) / _factorial(int(2 * n) - 1)

    return agrees(share(4, exact(1)), light_inside(4, exact(1))) and agrees(
        share(1, exact(3)), light_inside(1, exact(3))
    )


@theorem
def the_total_light_is_twice_the_light_inside_the_half_light_radius():
    """The closed form of the total agrees with twice the integral inside Re, for n = 2 and 4.

    The total has (2n - 1)!. The light inside Re has the same factors times the integral of
    t^(2n-1) exp(-t) from 0 to b, done by `calculus`, with no factorial: they agree as far as its
    bound reaches, about 1e-4. The total is refused for a zero light or radius, or a 2n not whole.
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
    """With n = 1 the law is a disc, I0 exp(-R / h) with I0 = Ie e^b and h = Re / b, of total 2 pi I0 h^2.

    The same algebra written two ways, so this checks the closed forms and not nature.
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

    A second equal source takes 2.5 log10 2 = 0.7526 off a magnitude, and does not halve it. For n = 4
    at 3 Re, the edge has as many times the light of that point as `brightness_ratio` says.
    """
    both = exact("20.5") - exact("5/2") * log(2) / log(10)
    faint = profile_magnitude(exact(4), exact(3), exact(1), exact(22))
    bright = profile_light(exact(4), exact(3), exact(1), exact(1))
    return (
        agrees(brightness_ratio(exact(20), exact(15)), 100)
        and agrees(brightness_ratio(exact("20.5"), both), 2)
        and agrees(brightness_ratio(faint, exact(22)) * bright, 1)
        and faint > 22
        and abs(exact("5/2") * log(2) / log(10) - exact("0.7526")) < exact("1e-4")
    )


@theorem
def sersic_law_follows_the_brightness_of_m87_from_20_to_1800_arcseconds():
    """M 87 keeps to the fit at each of 50 measured points from 20 to 1800 arcseconds, to 0.099 mag.

    The largest gap of the 50 is 0.09 mag, over 8.6 magnitudes, and the rms is 0.045 (Kormendy
    et al. give 0.0448). These points made the fit, so this shows that one Sersic curve with n
    near 12 runs through the profile, and not that nature obeys it. The lower edge is mine: the fit is inside
    the bound from 13 arcseconds out, and the paper gives no break radius. Where it gives a
    reason the fit fails: the core, and the last two points (sky subtraction is doubtful there).
    """
    inside, outside = _m87_points(_M87_TABLE), _m87_points(_M87_OUTSIDE)
    return (
        len(inside) == 50
        and all(_m87_agrees(radius, magnitude) for radius, magnitude in inside)
        and not any(_m87_agrees(radius, magnitude) for radius, magnitude in outside)
    )


@theorem
def a_de_vaucouleurs_curve_through_both_ends_misses_m87_by_half_a_magnitude():
    """With n = 4, a curve through the points at 20 and 878 arcseconds misses those between.

    Re and mu_e are solved to run through the table points at 19.971 and 878.348 arcseconds,
    written exactly because they define the curve. It misses the measured points at 105 and 223
    arcseconds by half a magnitude each way, over the bound of 0.099. Kormendy et al. find n above
    4 for giant ellipticals. The same curve is inside the bound at the two points that made it.
    """
    n = exact(4)
    steep = exact("5/2") * half_light_constant(n) / log(10)
    r1, m1, r2, m2 = exact("19.971"), exact("19.143"), exact("878.348"), exact("26.100")
    root1, root2 = exp(log(r1) / n), exp(log(r2) / n)
    slope = (m2 - m1) / (root2 - root1)
    fit = (n, (steep / slope) ** 4, m1 - slope * root1 + steep)
    return (
        _m87_agrees("19.971", "19.143", fit)
        and _m87_agrees("878.348", "26.100", fit)
        and not _m87_agrees("104.954", "21.912", fit)
        and not _m87_agrees("222.587", "23.420", fit)
    )


@theorem
def sersic_law_is_refused_outside_its_range_and_false_for_wrong_shapes():
    """The law is refused for n of 1/2 or 21, and for a radius or half-light radius of zero or less.

    For M 87 at 321.366 arcseconds (24.096 mag) it is true, and false for a half-light radius twice
    too big, an index of 4, or a brightness at Re one magnitude off.
    """
    n, half, edge = _M87_FIT
    point = measured("24.096(33)", _KORMENDY + ", table 3")
    r = exact("321.366")
    return (
        sersic_law(n, r, half, edge, point)
        and not sersic_law(n, r, 2 * half, edge, point)
        and not sersic_law(exact(4), r, half, edge, point)
        and not sersic_law(n, r, half, edge + 1, point)
        and not sersic_law.applies(_half, r, half, edge, point)
        and not sersic_law.applies(exact(21), r, half, edge, point)
        and not sersic_law.applies(n, exact(0), half, edge, point)
        and not sersic_law.applies(n, -r, half, edge, point)
        and not sersic_law.applies(n, r, exact(0), edge, point)
        and _refused(lambda: profile_magnitude(n, exact(0), half, edge), "above zero")
        and _refused(lambda: profile_light(0, r, half, 1), "above zero")
    )
