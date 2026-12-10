"""How far away things are: from a triangle, to stars that pulse and blow up, to a growing universe.

Nobody can stretch a tape to a star. So each step rests on the one before. The yearly sway of near
stars gives their distance. That tells how bright pulsing stars really are, and they can be seen in
other galaxies. Exploding stars reach halfway across the universe, and showed in 1998 that it grows
faster and faster.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_c = _constants.speed_of_light
_curved = use("curved_spacetime")
_expansion = use("expansion")
_light = use("starlight")

parsec = _expansion.parsec
light_year = _c * quantity("365.25 day")


def distance_from_parallax(angle):
    """How far a star is that sways by this angle, as the Earth moves by its distance to the Sun.

    The angle is so small that it equals its tangent. At one arcsecond the star is one parsec away.
    """
    if not angle > 0:
        raise ChemError("the angle must be above zero, or the star is too far away to tell")
    return quantity("1 au") / angle


def distance_from_magnitudes(seen, real):
    """How far a lamp is that is seen with one magnitude and would have another from 10 parsecs."""
    return 10 * parsec * exp((seen - real) * log(exact(10)) / 5)


def _line(points):
    """The straight line closest to points with errors, as its height in the middle and its slope.

    Each point is x, y, and one standard error of y. Also gives the middle, and how sure the height
    is.
    """
    weights = [1 / error**2 for _, _, error in points]
    total = sum(weights)
    centre = sum(w * x for w, (x, _, _) in zip(weights, points, strict=True)) / total
    height = sum(w * y for w, (_, y, _) in zip(weights, points, strict=True)) / total
    spread = sum(w * (x - centre) ** 2 for w, (x, _, _) in zip(weights, points, strict=True))
    slope = sum(w * (x - centre) * y for w, (x, y, _) in zip(weights, points, strict=True)) / spread
    return height, slope, centre, middle(sqrt(1 / total))


# Benedict and others, AJ 133, 1810 (2007), tables 2 and 11: the period in days, the magnitudes in
# yellow and in near infrared light, and the yearly sway in thousandths of an arcsecond with its
# error.
_PULSING = """
    l Car   35.551341 3.732 2.557 2.01 0.20
    zeta_Gem 10.15073 3.911 3.085 2.78 0.18
    beta_Dor 9.842425 3.751 2.943 3.14 0.16
    W_Sgr    7.594904 4.667 3.862 2.28 0.20
    X_Sgr    7.012877 4.556 3.661 3.00 0.18
    Y_Sgr    5.77338  5.743 4.814 2.13 0.29
    delta_Cep 5.36627 3.960 3.204 3.66 0.15
    FF_Aql   4.470916 5.372 4.510 2.81 0.18
    T_Vul    4.435462 5.752 5.052 1.90 0.23
    RT_Aur   3.72819  5.464 4.778 2.40 0.19
""".replace("l Car", "l_Car")


def without_dust(yellow, infrared):
    """A magnitude that dust does not change. It dims yellow light more than infrared light."""
    return yellow - exact("2.45") * (yellow - infrared)


def pulsing_stars():
    """Ten near Cepheids, as the logarithm of their period, real magnitude, and its error."""
    stars = []
    for row in _PULSING.split("\n"):
        if row.strip():
            days, yellow, infrared, sway, error = (exact(x) for x in row.split()[1:])
            away = 5 * log(sway / 100) / log(exact(10))  # 10 parsecs sway by 100 of the units.
            real = middle(without_dust(yellow, infrared) + away)
            stars.append(
                (
                    middle(log(days) / log(exact(10))),
                    real,
                    middle(error / sway * 5 / log(exact(10))),
                )
            )
    return stars


_MATTER = exact("0.315")
"""The share of matter that Planck found, without its error (see `expansion`)."""


def way_of_light(redshift, matter=_MATTER, steps=32):
    """How far light has come that is stretched by this much, as that distance is today.

    The unit is the speed of light over the rate of expansion today, 14.5 billion light years. The
    light is followed home in steps. What it crossed early has grown since, so that counts for more.
    What the steps leave out is not in the bounds. With 32 it is under a part in 10,000 up to a
    redshift of 2, and a part in 800 at 20, which is as far as this goes. Light and other fast
    particles weigh less than a hundredth of matter until then, and are left out.
    """
    if not redshift >= 0:
        raise ChemError("light that is squeezed does not tell a distance")
    if redshift > 20:
        raise ChemError("this leaves out light, and by then light itself weighed too much")
    if not 0 <= matter <= 1:
        raise ChemError(f"space is flat here, with a share of matter from 0 to 1, not {matter}")
    if steps < 1:
        raise ChemError("it takes at least one step")
    size = 1 / (1 + redshift)
    step = (1 - size) / steps
    way = 0
    for i in range(steps):
        now = size + step * (i + exact("1/2"))
        way += step / (now**2 * middle(_expansion.expansion_rate(now, 1, matter)))
    return middle(way)


def _close(redshift, matter):
    """The light is stretched by at most a tenth, and the share of matter is from 0 to 1."""
    return 0 < redshift <= exact("1/10") and 0 <= matter <= 1


def _follow_the_light_home(redshift, matter):
    """Let light cross a universe that grows, step by step, and stretch what lies behind it."""
    return way_of_light(redshift, matter)


@reduction(
    of=_follow_the_light_home,
    tried=[(exact(z), exact(m)) for z, m in (("0.01", "0.315"), ("0.1", "0.315"), ("0.1", "1"))],
    within=exact("0.01"),
    when=_close,
)
def way_nearby(redshift, matter):
    """Close by, distance grows in step with redshift, but for a small share that tells of matter.

    Matter slows the growth, so the universe was growing faster, and the light had less time.
    What is left out is the next power of the redshift. It is largest for matter alone, where it is
    5/8 of the redshift squared, so 0.6% at a tenth.
    """
    return redshift * (1 - exact("3/4") * matter * redshift)


def distance_in_space(redshift):
    """How far away a galaxy is today, from how much its light is stretched."""
    return way_of_light(redshift) * _c / _expansion.hubble_constant


def distance_by_brightness(redshift):
    """How far a lamp seems if judged by its light, which is weaker and comes less often."""
    return (1 + redshift) * distance_in_space(redshift)


def distance_by_size(redshift):
    """How far a thing seems from how small it looks. It was closer when the light left."""
    return distance_in_space(redshift) / (1 + redshift)


# 1048 exploding stars of type Ia in 40 groups (Pantheon: Scolnic and others, ApJ 859, 101, 2018;
# file lcparam_DS17f.txt): the redshift, the magnitude at its brightest, and its error by chance.
_EXPLODING = """
    0.0140 14.570 0.0311
    0.0194 15.228 0.0265
    0.0264 15.934 0.0231
    0.0329 16.422 0.0235
    0.0396 16.836 0.0284
    0.0475 17.235 0.0334
    0.0560 17.576 0.0321
    0.0640 17.910 0.0439
    0.0721 18.178 0.0386
    0.0811 18.554 0.0423
    0.0889 18.701 0.0364
    0.1001 19.039 0.0352
    0.1071 19.172 0.0336
    0.1195 19.371 0.0260
    0.1278 19.556 0.0263
    0.1396 19.819 0.0233
    0.1519 19.945 0.0237
    0.1635 20.064 0.0259
    0.1778 20.339 0.0197
    0.1906 20.505 0.0221
    0.2067 20.685 0.0214
    0.2216 20.861 0.0233
    0.2405 21.052 0.0222
    0.2558 21.204 0.0203
    0.2762 21.364 0.0221
    0.2972 21.579 0.0216
    0.3215 21.813 0.0214
    0.3453 21.967 0.0234
    0.3708 22.143 0.0215
    0.4049 22.380 0.0323
    0.4355 22.558 0.0254
    0.4738 22.797 0.0294
    0.5174 23.001 0.0268
    0.5742 23.300 0.0245
    0.6299 23.504 0.0310
    0.7240 23.867 0.0270
    0.8210 24.245 0.0248
    0.9511 24.641 0.0276
    1.2336 25.304 0.0563
    1.6123 25.926 0.0735
"""


def exploding_stars():
    """Exploding stars, as redshift, magnitude, and one standard error of it."""
    rows = [row.split() for row in _EXPLODING.split("\n") if row.strip()]
    return [tuple(exact(x) for x in row) for row in rows]


def misfit(matter):
    """How badly a universe with this share of matter fits the exploding stars (chi squared).

    About 39 is a good fit. All that is assumed about the stars is that they are equally bright, and
    not how bright. What is not matter is dark energy, so that space is flat.
    """
    off = []
    for redshift, seen, error in exploding_stars():
        far = (1 + redshift) * way_of_light(redshift, matter, 16)
        off.append((seen - middle(5 * log(far) / log(exact(10))), 1 / error**2))
    usual = sum(x * w for x, w in off) / sum(w for _, w in off)
    return middle(sum(w * (x - usual) ** 2 for x, w in off))


@theorem
def bessel_found_how_far_a_star_is():
    """In 1838 they saw 61 Cygni sway by 0.314 arcseconds, the first distance to another star.

    Gaia measures 0.28599495(6), and 11.4 light years. Bessel was a tenth too close.
    """
    first = distance_from_parallax(exact("0.314") * _curved.arcsecond)
    now = distance_from_parallax(
        measured("0.28599495(6)", "Gaia DR3 1872046609345556480") * _curved.arcsecond
    )
    return quantity("11.40") < now / light_year < quantity("11.41") and (
        exact("0.90") < first / now < exact("0.92")
    )


@theorem
def the_nearest_star_is_4_and_a_quarter_light_years_away():
    """Proxima Centauri. A parsec is 3.26 light years."""
    sway = measured("0.76806654(5)", "Gaia DR3 5853498713190525696") * _curved.arcsecond
    away = distance_from_parallax(sway) / light_year
    return exact("4.24") < away < exact("4.25") and abs(parsec / light_year - exact("3.2616")) < (
        exact("0.0001")
    )


@theorem
def stars_that_pulse_more_slowly_are_brighter():
    """Henrietta Leavitt found this in 1912. Ten times the period is 3 magnitudes or so more."""
    _, slope, _, _ = _line(pulsing_stars())
    return exact("-3.6") < slope < exact("-3.0")


@theorem
def pulsing_stars_and_eclipses_agree_on_the_next_galaxy():
    """The Large Magellanic Cloud: 49.6(6) kiloparsecs from pairs of stars that hide each other.

    Its pulsing stars have a dustless magnitude of 12.65 at a period of ten days (OGLE, in Benedict
    and others, table 15). Ten stars near us give how bright those are, and so how far. The pairs
    need no pulsing star at all (Pietrzynski and others, Nature 567, 200, 2019).
    """
    height, slope, centre, error = _line(pulsing_stars())
    real = middle(height + slope * (1 - centre))
    away = distance_from_magnitudes(exact("12.65"), real) / (1000 * parsec)
    pairs = measured("49.59(55)", "Pietrzynski and others (2019)")
    return abs(middle(away) - middle(pairs)) < exact("1.5") and error < exact("0.05")


@theorem
def the_universe_grows_faster_and_faster():
    """If it were full of matter alone, far exploding stars would look brighter than they do.

    The best share of matter for these stars is 0.284(12), which Scolnic and others found from the
    same ones. Only errors by chance are counted here, as in that number.
    """
    shares = [exact(n) / 100 for n in range(24, 34)]
    found = {share: misfit(share) for share in shares}
    best = min(shares, key=found.__getitem__)
    return (
        exact("0.27") <= best <= exact("0.30")
        and found[best] < 60
        and (misfit(exact(1)) > found[best] + 500)
    )


@theorem
def it_began_to_speed_up_six_billion_years_ago():
    """Matter thins out and dark energy does not. Once it has half the weight of matter, it wins."""
    matter = exact("0.315")
    turned = exp(log(matter / (2 * (1 - matter))) / 3)

    def pace(size):
        return size * _expansion.expansion_rate(size, 1, matter)

    ago = _expansion.age(1, matter=matter) - _expansion.age(middle(turned), matter=matter)
    least = middle(turned)
    return pace(least * exact("0.9")) > pace(least) < pace(least * exact("1.1")) and quantity(
        "5.5e9 yr"
    ) < middle(ago) < quantity("6.7e9 yr")


@theorem
def very_far_galaxies_look_larger_again():
    """Beyond a redshift of about 1.6, things were so close when light left that they look big."""
    looks = [way_of_light(exact(z)) / (1 + exact(z)) for z in ("1", "1.6", "3")]
    return looks[0] < looks[1] > looks[2]


@theorem
def with_matter_alone_the_way_of_light_is_known_exactly():
    """It is then 2 - 2 / sqrt(1 + z), which is 1 at a redshift of 3 (Einstein and de Sitter)."""
    return abs(way_of_light(exact(3), exact(1)) - 1) < exact("0.0005")


@theorem
def far_away_the_simple_rule_fails():
    """With matter alone it says less than half of the true distance at a redshift of 1.

    With the matter that there is, it happens to come out right there, and is a tenth off at 2.
    """
    far, alone, real = exact(1), exact(1), _MATTER
    half = far * (1 - exact("3/4") * alone * far) / way_of_light(far, alone)
    tenth = 2 * (1 - exact("3/4") * real * 2) / way_of_light(exact(2), real)
    return (
        not way_nearby.applies(far, real)
        and half < exact("0.5")
        and (exact("0.85") < tenth < exact("0.95"))
    )
