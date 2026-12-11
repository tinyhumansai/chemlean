"""Rough surfaces: why a matte wall looks equally bright from every side, and why dark ground polarizes.

A rough surface sends light out in all directions. A matte one sends out as much light along a slant as
its tilt allows: a patch seen at an angle from its normal looks smaller by the cosine, and so sends the
cosine of the light (Lambert), yet its brightness per area of what you see is the same from every side.
Dark rough ground polarizes the light it reflects more than bright ground does, in inverse proportion
to its albedo (Umov): the light that bounces once off a grain keeps its polarization, and the light that
wanders between grains first loses it. The Moon, and asteroids, are tested against both.
"""

from fractions import Fraction as _F
from functools import cache as _cache
from math import ceil as _ceil

from chemlean import *
from chemlean.units import middle

_optics = use("optics")
_polarization = use("polarization")
_heat_flow = use("heat_flow")
_errors = use("errors")
_calculus = use("calculus")

# ----- Lambert: light out of a hole in a box -----

_HOLE = _F(5, 2)  # how wide the hole is, in units of the gaps between photons
_REACH = 300  # photons that can arrive within this many gaps of travel are counted
_STAGGER = _F(233, 377)  # shifts each row of photons by a golden share, so no row lines up


def _in_front(angle):
    """The angle is less than a quarter turn from the normal, so the patch can be seen at all."""
    return abs(angle) < pi / 2


def _arriving(slope):
    """Count photons that reach a hole in the floor within a set path, all moving the same way.

    The floor is the line z = 0. The hole is `_HOLE` wide, from x = 0. Photons sit in rows one gap
    apart, and each row's photons are one gap apart, shifted by a golden share per row so that no
    row lines up with the hole. All move down and sideways, the sideways travel being `slope` times
    the downward travel. Only photons whose straight path to the floor is at most `_REACH` are kept.
    """
    found, row = 0, 0
    while True:
        height = row + _F(1, 2)
        if height**2 * (1 + slope**2) > _REACH**2:
            return found
        shift = (row * _STAGGER) % 1
        found += _ceil(_HOLE - slope * height - shift) - _ceil(-slope * height - shift)
        row += 1


def _hole_by_counting(slope):
    """Photons leave a hole in a box that is full of light going every way, equally.

    So the photons that go one way at a time are all alike: only their number reaching the hole
    differs. This counts those going down and sideways by `slope` per unit down, and divides by
    those going straight out. It uses no sine or cosine: the direction is the slope itself.
    """
    return _arriving(exact(slope).value) / _arriving(0)


def _countable(slope):
    """The sideways travel is at most 6 times the downward one, which is within 80.6 degrees.

    Nearer the edge than that, fewer than a hundred photons arrive, and counting them is coarse.
    """
    return abs(slope) <= 6


@reduction(
    of=_hole_by_counting,
    when=_countable,
    tried=[exact("1/4"), exact(1), exact(3)],
    within=exact("0.01"),
)
def share_sent_along(slope):
    """A patch sends light along a slant in proportion to the cosine of the angle from its normal.

    The slant is given by its slope, the sideways run over the downward run, so its angle is
    the arctangent of it.

    Approximate: the count of photons is whole, so it is off by up to 0.4% of the answer in the
    cases tried and at the edge of the range.
    """
    return cos(_calculus.arctangent(slope))


def _seen_at(share, angle):
    """The angle is less than a quarter turn from the normal, so the patch can be seen at all."""
    return _in_front(angle)


@law(when=_seen_at)
def lambert_cosine(share, angle):
    """The light that a matte patch sends along a slant is the cosine of its angle from the normal (Lambert).

    Approximate: it holds to 1% of the cosine. That is the size of the steps of the count of
    photons that tests it, which has 300 rows of them. It is exact for the opening of a box of
    light, and it only holds roughly for a real matte wall.
    """
    return abs(share - cos(angle)) <= cos(angle) / 100


def _rings_by_counting(rings):
    """Add up what leaves a hole in a box over rings of equal solid angle, from straight out to flat.

    Ring k holds the directions whose cosine lies in a band of width 1 / rings, and its solid angle
    is 2 pi / rings. Each ring is counted at the middle of its band. The answer is all the photons
    that leave, in units of the photons per solid angle going straight out.
    """
    total = _F(0)
    for k in range(rings):
        cosine = _F(2 * k + 1, 2 * rings)
        slope = middle(sqrt(1 - exact(cosine) ** 2) / exact(cosine)).value
        total += _arriving(slope) / _arriving(0)
    return 2 * pi * total / rings


def _a_few_rings(rings):
    """There are at least 4 rings, a whole number of them."""
    return rings >= 4 and rings == int(rings)


@reduction(of=_rings_by_counting, when=_a_few_rings, tried=[8, 12, 20], within=exact("0.01"))
def exitance_over_straight_on(rings):
    """Everything that leaves is pi times what leaves per solid angle straight out."""
    return pi


@law
def lambert_total(exitance, radiance):
    """All the light that leaves a matte patch, per area, is pi times its radiance (Lambert).

    Approximate: to 1%, which is how well adding over rings of directions can be done by counting.
    """
    return abs(exitance - pi * radiance) <= pi * radiance / 100


def ball_phase(angle):
    """How bright a ball of matte ground looks, against full, when the Sun is `angle` behind it.

    Zero is full, and a quarter turn is half lit. A matte ball gives
    (sin angle + (pi - angle) cos angle) / pi.
    """
    return (sin(angle) + (pi - angle) * cos(angle)) / pi


@law
def lambert_ball(geometric, bond):
    """A matte ball's geometric albedo is 2/3 of its Bond albedo.

    The geometric albedo is the brightness at full against a flat matte disc; the Bond albedo is the
    share of all sunlight that the ball sends away.
    """
    return agrees(geometric, 2 * bond / 3)


# ----- Umov: grains and polarization -----

# NASA Moon Fact Sheet, https://nssdc.gsfc.nasa.gov/planetary/factsheet/moonfact.html, rows "Bond
# albedo" 0.11 and "Geometric albedo" 0.12. They are given to two digits, so each carries one unit
# in the third.
_NASA = "NASA Moon Fact Sheet (nssdc.gsfc.nasa.gov/planetary/factsheet/moonfact.html)"
moon_bond = measured("0.110(2)", _NASA)
moon_geometric = measured("0.120(2)", _NASA)
# Russell, Astrophysical Journal 43, 103 (1916), "The Stellar Magnitudes of the Sun, Moon, and
# Planets": "the full moon is 8.7 times as bright as the half moon at the first quarter". His
# light curve is good to 0.05 magnitude, about 5%, so with the other end 3 in the last digit.
moon_full_over_quarter = measured("8.7(3)", "Russell 1916, ApJ 43, 103, section on the moon")


def _sunk_in(first, absorb, leave):
    """Every chance is above 0 and below 1, and the grains do not hold light for long.

    Light is caught or leaves at each bounce with chance at least 1/4, so that photons that go in
    leave or die within a few bounces, and the count of those that leave is large enough.
    """
    return (
        all(0 < x < 1 for x in (first, absorb, leave))
        and absorb + (1 - absorb) * leave >= exact("1/4")
        and first >= exact("1/30")
    )


def _bouncing(first, absorb, leave, p1):
    """The grains are as above, and the first touch is polarized by a share above 0 and up to 1."""
    return _sunk_in(first, absorb, leave) and 0 < p1 <= 1


_PHOTONS = 40000  # the least first touch, 1/30, then still gives 1300 that bounce once


def _stream(chances, seed):
    """Dice rolls, without end: each batch has its own seed."""
    while True:
        yield from sample(chances, 4096, seed)
        seed += 1


@_cache
def _photons_in_grains(first, absorb, leave, /):
    """Throw photons at ground of grains, and count those that come out, and how.

    Each photon meets a grain. With chance `first` it bounces off the surface and goes. Else it goes
    in, and at each bounce inside it is absorbed with chance `absorb`, leaves with chance `leave`
    if not absorbed, and otherwise bounces again. Returns the photons thrown, the photons that left,
    and those of them that left at first touch.
    """
    touches = sample({"off": first, "in": 1 - first}, _PHOTONS, 1)
    bounces = _stream(
        {
            "absorbed": absorb,
            "leaves": (1 - absorb) * leave,
            "again": (1 - absorb) * (1 - leave),
        },
        2,
    )
    left, off_the_top = 0, 0
    for touch in touches:
        if touch == "off":
            left, off_the_top = left + 1, off_the_top + 1
            continue
        for bounce in bounces:
            if bounce == "absorbed":
                break
            if bounce == "leaves":
                left += 1
                break
    return _PHOTONS, left, off_the_top


def _polarized_by_dice(first, absorb, leave, p1):
    """The share of the light that comes out polarized, found by throwing photons at grains.

    The Stokes numbers of light that does not interfere add up photon by photon. A photon that left at
    first touch carries a polarization `p1`. One that went in and out between grains has had its
    scattering plane turned at every bounce, so it carries 0 on average. The share polarized is
    their sum over the number that left. Dice make this exact only to about 1 in the square root of
    the number that left at first touch.
    """
    _, left, off_the_top = _photons_in_grains(first, absorb, leave)
    return p1 * off_the_top / left


def _albedo_by_dice(first, absorb, leave):
    """The share of the photons that come out, found by throwing them."""
    thrown, left, _ = _photons_in_grains(first, absorb, leave)
    return left / thrown


def albedo(first, absorb, leave):
    """The share of light that comes back out of ground of grains.

    A share `first` is thrown back at first touch. The rest goes in, and at each bounce between grains it is
    absorbed with chance `absorb`, or else leaves with chance `leave`. Their geometric sum is
    absorbed + (1 - absorb) leave per bounce.
    """
    diffuse = (1 - first) * (1 - absorb) * leave / (absorb + (1 - absorb) * leave)
    return first + diffuse


@reduction(
    of=_polarized_by_dice,
    when=_bouncing,
    tried=[
        (exact("49/1250"), exact("1/4"), exact("1/3"), exact(1)),
        (exact("49/1250"), exact("3/4"), exact("1/3"), exact("1/2")),
        (exact("1/10"), exact("1/10"), exact("1/2"), exact("4/5")),
    ],
    within=exact("0.05"),
)
def polarized_share(first, absorb, leave, p1):
    """Light that comes out of grains is polarized by p1 times the share that bounced once (Umov).

    Approximate: the dice give it to about 1 in the square root of the photons that bounced once,
    which is 3% or less with 1300 or more of them, and it was within 2% at the edges tried. Real grains also scatter at the first touch with a polarization that changes
    with the angle, and `p1` is that for one angle.
    """
    return p1 * first / albedo(first, absorb, leave)


def _same_ground(polarization_a, albedo_a, polarization_b, albedo_b):
    """Both albedos are above 0 and at most 1, and both polarizations are above 0 and at most 1."""
    return all(0 < x <= 1 for x in (polarization_a, albedo_a, polarization_b, albedo_b))


@law(when=_same_ground)
def umov(polarization_a, albedo_a, polarization_b, albedo_b):
    """On ground of one kind, the polarization times the albedo is the same everywhere (Umov).

    Approximate, and only for grains that differ in colour alone, so that the first touch is
    the same on both. It is exact in the model of grains and dice to the dice's 5%; the Moon
    follows an exponent of 1.36 and not 1, and asteroids lie 60% to 140% of the line, as the
    theorems below say. Here two products agree if they differ by at most a fifth of their mean.
    """
    one, other = polarization_a * albedo_a, polarization_b * albedo_b
    return abs(one - other) <= (one + other) / 10


# Cellino et al., MNRAS 451, 3473 (2015), Table 1, first row: log(pV) = C1 log(h) + C2 for all 15
# calibration asteroids, with h in per cent per degree. Table 4 lists h, and Table 3 the albedos
# of Shevchenko and Tedesco (2006) that they were fitted to. Their own errors, 0.031 and 0.025, are
# smaller than the scatter of the fit, which is carried by the law's width and not by these.
_C1, _C2 = exact("-1.111"), exact("-1.781")
_CELLINO = "Cellino et al. 2015, MNRAS 451, 3473, Table 4 (h), Table 3 (albedo)"


def _calibrated(albedo, slope):
    """The slope is from 0.04 to 0.31 per cent per degree, as for the asteroids that it was fitted to.

    Its middle value is used, as the range is about where the line was fitted.
    """
    return albedo > 0 * albedo and exact("0.04") <= middle(slope) <= exact("0.31")


@law(when=_calibrated)
def slope_albedo(albedo, slope):
    """An asteroid's geometric albedo is 10^C2 times its polarimetric slope to the power C1.

    The slope h is that of the polarization against the phase angle, at the angle where it
    changes sign, in per cent per degree. C1 = -1.111, C2 = -1.781 (Cellino 2015). This is the
    asteroid form of Umov's law. Approximate: of the 15 asteroids that it was fitted to, the
    albedos that it gives are from 0.61 to 1.40 times the published ones, and (2) Pallas is the
    outlier at 0.61. Here the line is taken to be good to a half of its value (the bound is
    three spreads of a sixth), and the albedo must lie within that.
    """
    predicted = exp(_C2 * log(10) + _C1 * log(slope))
    line = _errors.bound(predicted, predicted / 6)
    return agrees(line, albedo, within=exact(1))


# ----- Theorems -----


@theorem
def a_hole_in_a_box_shines_as_the_cosine():
    """Photons counted at a slant leave a hole as its cosine: 1/5, 1, 5/4 radian, within 2%.

    A wrong law fails: the cosine squared, and no cosine at all, do not agree with the count. So
    does an angle past a quarter turn, which the range refuses.
    """
    slopes = [exact("1/4"), exact(1), exact(3)]
    angles = [_calculus.arctangent(t) for t in slopes]
    counted = [_hole_by_counting(t) for t in slopes]
    return (
        all(lambert_cosine(c, a) for c, a in zip(counted, angles, strict=True))
        and not any(lambert_cosine(c**2, a) for c, a in zip(counted, angles, strict=True))
        and not lambert_cosine(exact(1), exact(1))
        and not lambert_cosine.applies(exact("0.5"), exact(2))
        and share_sent_along.gap(exact("1/2")) < exact("0.02")
    )


@theorem
def seen_along_a_slant_the_patch_is_as_bright_as_ever():
    """The count divided by the cosine, which is the patch's apparent size, is the same at every angle.

    So the radiance, the light per apparent area, is equal from every side, to 2% from 0.2 to
    1.25 radian (71 degrees).
    """
    slopes = [exact("1/4"), exact("1/2"), exact(1), exact(3)]
    return all(
        abs(_hole_by_counting(t) / cos(_calculus.arctangent(t)) - 1) < exact("0.01")
        for t in slopes
    )


@theorem
def everything_out_of_the_hole_is_pi_times_what_goes_straight_out():
    """Adding over 12 rings of directions gives pi to within 1%, and not 2 pi or pi / 2."""
    ratio = _rings_by_counting(12)
    radiance = quantity("1 W m^-2")
    return (
        lambert_total(ratio * radiance, radiance)
        and not lambert_total(2 * ratio * radiance, radiance)
        and not lambert_total(ratio * radiance / 2, radiance)
        and exitance_over_straight_on.gap(12) < exact("0.01")
    )


@theorem
def a_matte_ball_at_quarter_is_a_third_as_bright_as_full():
    """For a ball of matte ground, half lit is 1/pi of full, from the formula that is exact for it."""
    return agrees(ball_phase(exact(0)), 1) and agrees(ball_phase(pi / 2), 1 / pi)


@theorem
def the_moon_is_not_matte_at_the_quarter():
    """Russell found full 8.7(3) times first quarter. A matte ball gives pi, far from it."""
    matte = 1 / ball_phase(pi / 2)
    return agrees(matte, pi) and not agrees(moon_full_over_quarter, matte)


@theorem
def the_moon_is_not_matte_in_its_albedos():
    """Its geometric albedo is 0.12 and its Bond albedo 0.11. A matte ball has 2/3 as much."""
    return not lambert_ball(moon_geometric, moon_bond) and lambert_ball(
        exact("0.08"), exact("0.12")
    )


@theorem
def a_matte_surface_that_sends_back_all_it_does_not_absorb_glows_as_it_absorbs():
    """Kirchhoff: the Moon's Bond albedo of 0.11, taken as exact here, leaves 0.89 to absorb and to glow.

    Both are for one colour, 10 um, and so the heat_flow law applies.
    """
    colour = quantity("10 um")
    absorbed = 1 - exact("0.11")
    return _heat_flow.kirchhoff(absorbed, colour, absorbed, colour) and not _heat_flow.kirchhoff(
        exact("0.8"), colour, absorbed, colour
    )


@theorem
def glass_grains_at_brewster_throw_back_4_percent_fully_polarized():
    """At the angle where tan = 4/3, water throws back (49/625 + 0) / 2 = 49/1250, all of one kind.

    That is the `first` and `p1` of the grains below. At right angles to the surface it is 1/49.
    """
    across, within = _polarization.reflected(exact(1), exact("4/3"), exact("3/5"), exact("4/5"))
    return (
        (across + within) / 2 == exact("49/1250")
        and (across - within) / (across + within) == 1
        and _optics.reflected_share(exact(1), exact("4/3")) == exact("1/49")
    )


@theorem
def dark_grains_polarize_more_and_the_product_stays_put():
    """Throw 12000 photons at grains with a bounce-once share of 49/1250.

    Grains that absorb 3/4 of what they meet send back a quarter of the light; those that absorb 1/4,
    more than twice that. The polarization times the albedo is the same to 20%, and the dark ones
    polarize at least twice as much. Making the dark ones as bright, a first touch that is 8 times
    stronger, does not leave the product the same: the law refuses.
    """
    first, leave = exact("49/1250"), exact("1/3")
    dark = (
        _albedo_by_dice(first, exact("3/4"), leave),
        _polarized_by_dice(first, exact("3/4"), leave, exact(1)),
    )
    pale = (
        _albedo_by_dice(first, exact("1/4"), leave),
        _polarized_by_dice(first, exact("1/4"), leave, exact(1)),
    )
    stronger = (
        _albedo_by_dice(8 * first, exact("3/4"), leave),
        _polarized_by_dice(8 * first, exact("3/4"), leave, exact(1)),
    )
    return (
        dark[0] < pale[0] / 2
        and dark[1] > 2 * pale[1]
        and umov(dark[1], dark[0], pale[1], pale[0])
        and not umov(dark[1], dark[0], stronger[1], stronger[0])
    )


@theorem
def polarization_is_the_first_touch_share_over_the_albedo_for_every_ground():
    """For any first-touch share s and diffuse share d, with P = p1 s / (s + d): the product P (s + d) is p1 s.

    So with the same s, brighter ground (a larger d) polarizes less, and the dark ones more. This
    is proved for every s, d, and p1 above zero, not tried.
    """
    s, d1, d2 = (unknown(name, "", above=0) for name in ("s", "d1", "d2"))
    p1 = unknown("p1", "", above=0)
    with given(d1 < d2):
        return show(p1 * s / (s + d1) > p1 * s / (s + d2)) and show(
            p1 * s / (s + d1) * (s + d1) == p1 * s
        )


@theorem
def the_moon_follows_an_exponent_of_1_36_and_not_1():
    """Dollfus (1998) as quoted by Bhatt et al. (A&A 674, A82, 2023): Pmax = C1 A^-C2, with C2 = 1.36.

    Umov's own law has 1. Two lunar sites with an albedo 2 apart would then differ in polarization by
    2^1.36, and the law of the product refuses them, as 2^0.36 is 1.28 and the law allows 1.2.
    Over a smaller step, of 10%, the product moves by 3.5%, which the law allows: so the law is
    good over a few per cent, and not over a factor of 2.
    """
    c2 = exact("1.36")
    a, b = exact("1/10"), exact("1/5")
    p_a = exact("3/10")
    p_b = p_a * exp(-c2 * log(b / a))
    near = exact("11/100")
    p_near = p_a * exp(-c2 * log(near / a))
    return not umov(p_a, a, p_b, b) and umov(p_a, a, p_near, near)


def _measured_asteroids():
    """(number, h, albedo) from Cellino 2015: Table 4 for h, Table 3 (S&T 2006) for the albedo.

    Number 4, Vesta, has the albedo 0.35(2) that Cellino et al. use from the Dawn size. Number 2,
    Pallas, is the one that they call discrepant.
    """
    return {
        1: (measured("0.2549(41)", _CELLINO), measured("0.094(6)", _CELLINO)),
        2: (measured("0.2223(15)", _CELLINO), measured("0.145(9)", _CELLINO)),
        3: (measured("0.1029(39)", _CELLINO), measured("0.187(6)", _CELLINO)),
        4: (measured("0.0691(12)", _CELLINO), measured("0.35(2)", _CELLINO)),
        8: (measured("0.1067(16)", _CELLINO), measured("0.197(12)", _CELLINO)),
        51: (measured("0.2713(40)", _CELLINO), measured("0.097(6)", _CELLINO)),
        85: (measured("0.2648(71)", _CELLINO), measured("0.054(3)", _CELLINO)),
        324: (measured("0.2890(46)", _CELLINO), measured("0.051(3)", _CELLINO)),
        704: (measured("0.3074(54)", _CELLINO), measured("0.057(2)", _CELLINO)),
    }


@theorem
def the_slope_albedo_line_holds_for_nine_measured_asteroids_with_pallas_at_its_edge():
    """Nine asteroids, from 0.05 to 0.35 in albedo, lie within a half of the line of Cellino 2015.

    Pallas is the one they call discrepant: for it the line alone, without the half, does not
    agree. These nine are among the 15 that the line was fitted to, so this is not independent,
    except for Vesta, whose albedo of 0.35 comes from the size that the Dawn probe measured.
    The line fails for a Vesta twice as bright, and it is not used outside its slopes.
    """
    rocks = _measured_asteroids()
    pallas_h, pallas_albedo = rocks[2]
    line = exp(_C2 * log(10) + _C1 * log(pallas_h))
    return (
        all(slope_albedo(albedo, h) for h, albedo in rocks.values())
        and not agrees(line, pallas_albedo)
        and not slope_albedo(rocks[4][1] * 2, rocks[4][0])
        and not slope_albedo.applies(exact("0.3"), exact("0.01"))
        and not slope_albedo.applies(exact("0.3"), exact("0.9"))
    )
