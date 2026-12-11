"""The shape of a galaxy's light: how its brightness falls with distance from the middle.

Sersic's law gives the light per area at a radius R as Ie exp(-b ((R / Re)^(1/n) - 1)). Re is the
radius with half the light inside it, and n a shape: n = 4 is de Vaucouleurs's law for ellipticals,
n = 1 an exponential disc. It is a fit and not a law of nature: nothing derives it, and each galaxy
departs from it, most in its core. The constant b follows from the meaning of Re, and is found by
adding up the light ring by ring. A short formula for it, the light inside a radius, and the total
light are held against that and the integral. The law is tried on the profile of M 87 with the
fit of its paper, which was made to the same points and so is no test, and then on points that did
not make the curve: three points fix n, Re and the brightness at Re, and the rest of the profile
of M 87, and of NGC 4478, which has another n, is compared with that curve.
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


def _number(value, what, /):
    """Return the value, or refuse it if it is text, None or True, which are not numbers here."""
    if value is None or isinstance(value, (str, bool)):
        raise ChemError(f"{what} must be a number or a quantity: it is {value!r}")
    return value


def _is_number(value, /):
    """Whether the value is something that can be compared with zero: not text, None or True."""
    return not (value is None or isinstance(value, (str, bool)))


def _above_zero(value, /):
    """Whether the value is a number above zero. Text, None, True and a length are not."""
    if not _is_number(value):
        return False
    try:
        return bool(value > 0)
    except ChemError:
        return False


def _check_radii(radius, half_radius):
    """Refuse a radius or a half-light radius that is zero or less."""
    _number(radius, "the radius")
    _number(half_radius, "the half-light radius")
    if not (radius > 0 and half_radius > 0):
        raise ChemError(f"both radii must be above zero: they are {radius} and {half_radius}")


def _index_in_range(n):
    """The index n is from 1 to 20."""
    if not _is_number(n):
        return False
    try:
        return 1 <= exact(n) <= 20
    except ChemError:
        return False


def _power(s, p, /):
    """s to the power p, for s from 0 up, exact when p is a whole number."""
    if s == 0:
        return exact(0)
    return s ** int(p) if p.denominator == 1 else exp(p * log(s))


def _share_inside(n, b, rate, /):
    """The share of the light inside Re, in rings of equal width in s = (R / Re)^(1/n).

    The cusp at R = 0 makes equal steps in R poor. A ring has its exact area, proportional to
    s^(2n), times the brightness in its middle. The sum ends at s = 2 + 22 / b, with under 1e-9 of
    the light left. `rate` rings per unit of 2n lie inside Re, so 16 is twice as fine as 8.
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
    n = 1, 1.3e-7 at n = 4), and worse below 1: 4.5e-5 at 3/4 and 7e-4 at 1/2. It is held against
    the rings, which have a step error of 3e-7 of b at most (`ring_constant`), a thirtieth of the
    1e-5 that is allowed, so the gaps here are those of the formula.
    """
    n = _check_index(n)
    return 2 * n - exact("1/3") + exact("4/405") / n + exact("46/25515") / n**2


def profile_magnitude(n, radius, half_radius, edge_magnitude):
    """The surface brightness in magnitudes per area at a radius, from Sersic's law.

    Magnitude is -2.5 log10 of the light per area, so the law becomes mu = mu_e + 2.5 b / ln 10
    * ((R / Re)^(1/n) - 1), and fainter is a bigger number. The radii are plain numbers in one
    unit. A magnitude per area does not depend on distance: a farther galaxy is smaller, and each
    square arcsecond of it is as bright (redshift apart).
    """
    n = _check_index(n)
    _check_radii(radius, half_radius)
    _number(edge_magnitude, "the brightness at Re")
    steep = exact("5/2") * half_light_constant(n) / log(10)
    return edge_magnitude + steep * (exp(log(radius / half_radius) / n) - 1)


def profile_light(n, radius, half_radius, edge_light):
    """The light per area at a radius, in the unit of `edge_light`: Sersic's law as written."""
    n = _check_index(n)
    _check_radii(radius, half_radius)
    _number(edge_light, "the light per area at Re")
    return edge_light * exp(-half_light_constant(n) * (exp(log(radius / half_radius) / n) - 1))


def brightness_ratio(fainter, brighter):
    """How many times more light per area `brighter` has than `fainter`: 10^(0.4 * the difference).

    Two magnitudes of one kind give a pure number: 5 magnitudes are a factor of 100.
    """
    _number(fainter, "the magnitude")
    _number(brighter, "the magnitude")
    return exp(exact("2/5") * (fainter - brighter) * log(10))


def _fit_range(n, radius, half_radius, edge_magnitude, magnitude):
    """The index n is from 1 to 20, and both radii are above zero."""
    return _index_in_range(n) and _above_zero(radius) and _above_zero(half_radius)


@law(when=_fit_range)
def sersic_law(n, radius, half_radius, edge_magnitude, magnitude):
    """A measured surface brightness agrees with Sersic's law, as far as its bound reaches.

    Approximate, and a fit: the bound of the measured magnitude must reach the one that the law
    gives from n, Re, and the brightness at Re. No tolerance is added. Real galaxies depart from
    it, with a core or extra light in the middle and sky errors outside. For M 87 the gap is up
    to 0.09 mag from 13 to 1800 arcseconds, and over a magnitude in the core.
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
    if not _number(radius, "the radius") > 0:
        raise ChemError(f"the radius must be above zero: it is {radius}")
    y = half_light_constant(n) * exp(log(radius) / n)
    return 1 - exp(-y) * sum(y**k / _factorial(k) for k in range(int(2 * n)))


@law(when=_twice_whole)
def half_the_light_is_inside_the_half_light_radius(n):
    """Half the light lies inside Re, to 1e-5 of the total, as the constant b is meant to give.

    Approximate: b is from the short formula, so the share is off by its error times the density
    of the light there, which is under 2e-6 for n from 1 to 20 (2n whole). The share is the closed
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


# M 87 (NGC 4486), V band, major axis: Kormendy et al. 2009 table 3 (composite profile) gives the
# radii in arcseconds and mu_V in mag arcsec^-2 below, and table 1 the fit n = 11.84 (+1.79 -1.19),
# mu_e = 25.71 (+0.54 -0.32), Re = 703.91 arcsec. Every number below was checked against the
# printed table 3 and against the VizieR copy of it (J/ApJS/182/216). The paper gives no
# uncertainty for a point. Section 6 says only that the profiles "are accurate to <~ 0.1 mag
# arcsec^-2 at large radii" (and, at small radii, to a few percent). I take 0.1 as the bound of
# every point, small radii too, and write it as 3 x 0.033 = 0.099, as `measured` reads the digits
# in brackets. It is an assumption, no standard error: the paper chose where its fits end so that
# the deviations stay under 0.1. Not independent: the fit was made to these points, and its
# parameters are taken at their middles, as exact numbers, because they are the hypothesis to try.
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


# NGC 4478 (an elliptical with extra light, no core), V band, major axis: Kormendy et al. 2009,
# table 3 of the electronic edition (VizieR J/ApJS/182/216/table3; the paper prints only M 87), from
# 2 to 110 arcseconds. The fit of table 1 is n = 2.07 (+0.08 -0.07), mu_e = 19.95 (0.05), Re = 13.43
# (0.28) arcsec. Inside 2 arcseconds the profile has extra light: with the fit of table 1 the
# largest gap is 0.57 mag from 0.5 arcseconds out and 0.28 from 1. The lower edge is mine, and the
# paper does not give its fit range. The bound of a point is read as for M 87: 0.099.
_N4478_FIT = (exact("2.07"), exact("13.43"), exact("19.95"))
_N4478_TABLE = """
    2.191 17.561  2.373 17.634  2.600 17.728  2.897 17.824
    3.220 17.931  3.528 18.017  3.773 18.085  4.034 18.154
    4.544 18.284  4.970 18.385  5.460 18.491  6.010 18.604
    6.550 18.708  7.209 18.833  7.920 18.957  8.642 19.089
    9.550 19.246  10.423 19.388  11.460 19.561  12.618 19.744
    13.756 19.920  15.136 20.122  16.609 20.336  18.358 20.590
    20.100 20.831  21.903 21.056  24.081 21.320  26.455 21.596
    28.796 21.846  31.647 22.122  34.594 22.406  38.004 22.718
    42.658 23.102  45.583 23.333  49.431 23.666  54.075 23.996
    59.156 24.329  67.764 24.792  70.795 25.042  80.631 25.600
    87.297 25.955  94.842 26.439  105.682 26.938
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


def _curve_through(points):
    """The (n, Re, mu_e) of Sersic's law through three (radius, magnitude) points, by halving.

    Seen as mu = A + C x with x = R^(1/n), two points give A and C for each n, and the third says
    whether n is too small or too big. n is searched from 1 to 60 by halving 30 times, and is an
    exact fraction. Re and mu_e then follow from C = c / Re^(1/n) and mu_e = A + c, with c the slope
    of `profile_magnitude`. The curve itself does not depend on the constant b, only how it is
    written in Re and mu_e does.
    """
    (r1, m1), (r2, m2), (r3, m3) = points
    if not 0 < r1 < r2 < r3:
        raise ChemError(f"the three radii must be above zero and grow: they are {r1}, {r2}, {r3}")

    def root(n, r, /):
        return exp(log(r) / n)

    def miss(n, /):
        return m1 + (m2 - m1) / (root(n, r2) - root(n, r1)) * (root(n, r3) - root(n, r1)) - m3

    low, high = exact(1), exact(60)
    rising = miss(low) > 0
    if rising == (miss(high) > 0):
        raise ChemError("the three points fit no Sersic index from 1 to 60: move or change them")
    for _ in range(30):
        middle_ = (low + high) / 2
        low, high = (middle_, high) if (miss(middle_) > 0) == rising else (low, middle_)
    n = (low + high) / 2
    slope = (m2 - m1) / (root(n, r2) - root(n, r1))
    steep = exact("5/2") * half_light_constant(n) / log(10)
    return n, exp(n * log(steep / slope)), m1 - slope * root(n, r1) + steep


def _fixed_index_curve(n, first, second, /):
    """The (n, Re, mu_e) of Sersic's law with this n through two (radius, magnitude) texts."""
    steep = exact("5/2") * half_light_constant(n) / log(10)
    (r1, m1), (r2, m2) = ((exact(r), exact(m)) for r, m in (first, second))
    root1, root2 = exp(log(r1) / n), exp(log(r2) / n)
    slope = (m2 - m1) / (root2 - root1)
    return n, exp(n * log(steep / slope)), m1 - slope * root1 + steep


def _gap(curve, point, /):
    """The distance in magnitudes from a curve to one measured (radius, magnitude) point."""
    n, half, edge = curve
    radius, magnitude = point
    return abs(
        profile_magnitude(n, exact(radius), half, edge) - measured(f"{magnitude}(33)", _KORMENDY)
    )


def _gaps_to_the_rest(table, fixed, curve, /):
    """The gaps from a curve to the measured points of `table`, except those at `fixed`."""
    return [_gap(curve, point) for point in _m87_points(table) if point not in fixed]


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
    """The constant b from rings is 1.67834699 for n = 1, 7.66924944 for n = 4, ln 2 for n = 1/2.

    The first two are in the table of Ciotti and Bertin (1999), who solved for b to 20 digits and
    print 8 decimals. For n = 1/2 the profile is a Gaussian with 1 - exp(-b (R / Re)^2) inside R,
    so b = ln 2. The rings carry no bound, so the claim says their step error: 3e-7 of b at most
    (`ring_constant`), plus 5e-9 for the rounding of the table. That error is 4.6e-7 for n = 1 and
    1.5e-7 for n = 4 here, and 1e-8 is asked of n = 1/2, where the integrand is smoother.
    """
    return (
        abs(ring_constant(1) - exact("1.67834699"))
        < exact("3e-7") * ring_constant(1) + exact("5e-9")
        and abs(ring_constant(4) - exact("7.66924944"))
        < exact("3e-7") * ring_constant(4) + exact("5e-9")
        and abs(ring_constant(_half) - log(2)) < exact("1e-8")
        and abs(2 * 4 - exact("1/3") - ring_constant(4)) > exact("1e-3")
    )


@theorem
def the_short_formula_for_b_is_refused_outside_its_range():
    """The formula is used for n from 1 to 20, and refused for 1/2, 3/4, 21, zero and below.

    At n = 1/2 it is off by 7e-4 of b (seen with `.gap`), far over what it is held to.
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
def half_the_light_is_inside_re_when_twice_n_is_whole():
    """Half the light is inside Re for n = 1, 3/2, 2, 4 and 10.

    For n = 4 under a third of it is inside Re / 2, and over two thirds inside 2 Re.
    The law is refused for n of 1/2 and 21, and for a 2n that is not whole.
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
def the_light_inside_and_the_total_agree_with_the_integral_from_calculus():
    """The gamma form of the light agrees with the integral it stands for, for n = 2 and 4.

    The share inside Re (y = b) and the total light have (2n - 1)! and a sum of terms. The integral
    of t^(2n-1) exp(-t) from 0 to y, done by `calculus` on the series of the exponential, has
    neither, and a bound of about 1e-4. The total is twice the light inside Re. It is refused for
    a zero light or radius, and for a 2n that is not whole.
    """
    edge, half = quantity("3 W m^-2"), quantity("5 m")
    results = []
    for n in (2, 4):
        b = half_light_constant(exact(n))
        area = _gamma_area(n, b)
        inside = 2 * pi * n * exp(b) * edge * half**2 * area / b ** (2 * n)
        results.append(agrees(area / _factorial(2 * n - 1), light_inside(n, exact(1))))
        results.append(agrees(2 * inside, total_light(exact(n), edge, half)))
    return (
        all(results)
        and _refused(lambda: total_light(exact("7/5"), edge, half), "2n to be a whole number")
        and _refused(lambda: total_light(exact(4), 0 * edge, half), "above zero")
        and _refused(lambda: total_light(exact(4), edge, -half), "above zero")
    )


@theorem
def magnitudes_per_area_follow_the_light_and_add_like_logarithms():
    """Five magnitudes are a factor of 100, and the two forms of Sersic's law give one brightness.

    A second equal source takes 2.5 log10 2 = 0.7526 off a magnitude, not half. For n = 4 at 3 Re,
    the edge has as many times the light of that point as `brightness_ratio` says.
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

    The largest gap is 0.09 mag, over 8.6 magnitudes, and the rms is 0.045 (Kormendy et al. give
    0.0448). The points made the fit, so this shows that one curve with n near 12 runs through the
    profile, not that nature obeys it. The lower edge is mine: the fit is inside the bound from 13
    arcseconds out, and the paper gives no break radius. It fails in the core, and at the last
    two points, past 1800, where sky subtraction is doubtful.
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
    written exactly because they define the curve. It is inside the bound there, and misses the
    measured points at 105 and 223 arcseconds by 0.5 and 0.6 magnitudes. Kormendy et al. find
    n above 4 for giant ellipticals.
    """
    fit = _fixed_index_curve(exact(4), ("19.971", "19.143"), ("878.348", "26.100"))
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
    too big, an index of 4, or a brightness at Re one magnitude off. Text, None and True are
    refused with a message, and the range answers False for them.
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
        and _refused(lambda: profile_magnitude(n, "text", half, edge), "must be a number")
        and _refused(lambda: profile_light(n, r, None, 1), "must be a number")
        and _refused(lambda: profile_light(n, r, half, True), "must be a number")
        and _refused(lambda: brightness_ratio("20", exact(15)), "must be a number")
        and not sersic_law.applies(n, "text", half, edge, point)
        and not sersic_law.applies(True, r, half, edge, point)
    )


@theorem
def three_points_of_m87_fix_a_curve_that_runs_through_the_other_47():
    """Three points of M 87 (the first, middle and last of the table) fix n, Re and mu_e, and the
    other 47 points from 20 to 1800 arcseconds are no more than a third of a mag from that curve.

    This is a test the fit of the paper is not: these points did not make the curve. n is 14.5,
    Re 1090 arcseconds and mu_e 26.6, and the paper has 11.84, 703.91 and 25.71: the three
    numbers are coupled, and the points do not fix them closer than that. The curve is the thing
    they fix: the worst of the 47 is 0.12 mag from it at its middle (0.22 with the bound of the
    point). The law with its bound of 0.099 holds at 44 of the 50 points, so the gaps are a little
    over what the paper says of its points. The three fixed points are taken as exact, so their
    own 0.1 is not carried over. The limit of a third of a magnitude is about three times that 0.1.
    I set it after seeing the gaps, so it says that three points hold the curve to about a third
    of a magnitude, and not to the 0.1 of the points. The curve is no good beyond its three points:
    three points of the inner half (to 190 arcseconds) miss 1778 arcseconds by 1.1 mag. The
    theorem about n = 4, below, shows that a wrong shape fails by more.
    """
    table = _M87_TABLE
    points = _m87_points(table)
    chosen = [points[0], points[25], points[49]]
    curve = _curve_through([(exact(r), exact(m)) for r, m in chosen])
    inner = [points[0], points[12], points[24]]
    outer = _curve_through([(exact(r), exact(m)) for r, m in inner])
    last = _gap(outer, ("1778.279", "27.715"))
    return (
        all(gap < exact("1/3") for gap in _gaps_to_the_rest(table, chosen, curve))
        and 14 < curve[0] < 15
        and last > exact("1/3")
        and _refused(lambda: _curve_through([(exact(2), exact(1))] * 3), "grow")
    )


@theorem
def three_points_of_ngc_4478_fix_a_curve_with_the_index_of_its_paper():
    """Three points of NGC 4478, an elliptical with extra light and n near 2, fix its curve.

    The first, middle and last of the 43 points from 2 to 106 arcseconds give n = 1.99, Re = 14.0
    arcseconds and mu_e = 19.97. The paper has n = 2.07 (+0.08 -0.07), Re = 13.43 (0.28) and
    mu_e = 19.95 (0.05), and the three are within three of its errors of them (0.24 for n). Here
    the numbers are recovered, unlike M 87. The other 40 points are no more than a third of a
    magnitude from the curve (the worst is 0.20 at its middle, at 49 arcseconds, and 0.30 with the
    bound of the point), as in the test for M 87, with the same reading of the limit. The law with
    its bound of 0.099 holds at 32 of the 43 points. It shows that a smooth curve of three numbers
    follows a galaxy with n near 2 as well as one with n near 12, and not that nature obeys
    it. n = 4 through the ends misses by 1.0 mag at 14 arcseconds. The bound of a point is
    assumed, 0.099 as for M 87.
    """
    points = _m87_points(_N4478_TABLE)
    chosen = [points[0], points[21], points[42]]
    n, half, edge = _curve_through([(exact(r), exact(m)) for r, m in chosen])
    fit_n, fit_half, fit_edge = _N4478_FIT
    deep = _fixed_index_curve(exact(4), points[0], points[42])
    return (
        len(points) == 43
        and abs(n - fit_n) < exact("0.24")
        and abs(half - fit_half) < exact("3") * exact("0.28")
        and abs(edge - fit_edge) < exact("3") * exact("0.05")
        and all(
            gap < exact("1/3") for gap in _gaps_to_the_rest(_N4478_TABLE, chosen, (n, half, edge))
        )
        and _gap(deep, points[20]) > exact("1/3")
    )
