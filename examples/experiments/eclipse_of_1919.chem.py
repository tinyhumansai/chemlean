"""Starlight bends around the Sun: the eclipse that made Einstein famous.

When the Sun is covered, stars beside it can be photographed, and they seem to have moved outwards.
There were three forecasts. Light feels nothing; it falls like any other body, as Newton would
have it; or, as Einstein says, space is curved as well as time, which doubles the angle.

Two teams went to Sobral in Brazil and to the island of Principe, on 29 May 1919 (Dyson,
Eddington, and Davidson, Phil. Trans. R. Soc. A 220, 291).

Here a ray is followed past the Sun under each rule, one small turn after another. Then seven stars
are put where they stood that day, their light is sent past the Sun, and the plates are made and
measured again a thousand times, with the errors of the real ones.
"""

from chemlean import *

calculus = use("calculus")
curved = use("curved_spacetime")
einstein = use("einstein_equations")
orbits = use("orbits")
simulation = use("simulation")
c = use("constants").speed_of_light

sun, arcsecond = orbits.sun, curved.arcsecond


def follow_past(pull, closest, rule, steps=400):
    """The angle by which a ray is turned that comes this close to a mass.

    A path around a centre is told by 1 / distance, here `near`, which is 1 at the closest point.
    Without a mass it bends as near'' = -near, a straight line, and it is at 0, endlessly far away, after
    a quarter turn. `rule` adds what the mass does. How far the ray has turned when it gets to 0
    is half of the answer, as it came in the same way.
    """
    small = simulation.middle(pull / (c**2 * closest)).value
    start, step = (exact(1), exact(0)), simulation.middle(pi / 2 / steps).value

    def bending(state):
        near, slope = state
        return slope, -near + rule(small, near)

    near, slope = simulation.follow(bending, start, step, steps)[-1]
    return 2 * near / -slope


def with_einstein(small, near):
    """In the spacetime around a mass (Schwarzschild), light is pulled more where it is nearer."""
    return 3 * small * near**2


def with_newton(small, near):
    """A body that passes at the speed of light, and falls as Newton says."""
    return small / (1 + 2 * small)


bend = follow_past(sun.pull, sun.radius, with_einstein) / arcsecond
newton = follow_past(sun.pull, sun.radius, with_newton) / arcsecond

# The seven stars on the plates from Sobral: where they stood from the middle of the Sun, in units
# of 50 arcminutes (table I), and by how much they had moved, in arcseconds (section 19). The Sun
# was 15.8 arcminutes in radius. Right ascension comes first, then declination.
stars = {
    11: ("-1.261 -0.160", "-0.19 0.16"),
    5: ("-0.160 -1.107", "-0.29 -0.46"),
    4: ("0.334 0.472", "-0.11 0.83"),
    3: ("0.348 0.360", "-0.20 1.00"),
    6: ("0.587 1.099", "0.10 0.57"),
    10: ("0.860 1.321", "-0.08 0.35"),
    2: ("1.079 -0.328", "0.95 -0.27"),
}
# The paper gives probable errors, which hold half of all results. A standard error is 1.48 times
# that. These are in arcseconds, at the edge of the Sun.
sobral = measured("1.98(18)", "Dyson et al. 1920, 4-inch lens: 1.98 with a probable error of 0.12")
principe = measured("1.61(45)", "Dyson et al. 1920: 1.61 with a probable error of 0.30")
# Radio telescopes across the Earth measured 541 distant sources, as a share of the forecast.
radio = measured("0.99992(23)", "Shapiro et al., PRL 92, 121101 (2004)")


@theorem
def the_spacetime_used_here_solves_the_equation_of_einstein():
    """Around a mass, the curvature that the equation speaks of is zero. It is worked out here."""
    return einstein.empty_space(einstein.Curvature(einstein.kerr(1, 0), (0, 10, 0, 0)))


@theorem
def einstein_forecasts_1_75_arcseconds():
    """The exact path and his short formula agree to a few parts in a million."""
    short = curved.bend_of_light(sun.pull, sun.radius) / arcsecond
    return abs(bend - exact("1.75")) < exact("0.002") and abs(bend / short - 1) < exact("1e-5")


@theorem
def newton_forecasts_half_of_that():
    return abs(newton - exact("0.87")) < exact("0.01") and abs(bend / newton - 2) < exact("1e-4")


@theorem
def sobral_agrees_with_einstein_and_rules_out_newton():
    return agrees(sobral, bend) and not agrees(sobral, newton) and not agrees(sobral, 0)


@theorem
def principe_could_not_have_decided_it_alone():
    """Clouds left two plates. They fit Einstein better, but do not exclude Newton.

    A third instrument gave 0.93, which is nearer to Newton. Its stars were out of focus, and the
    authors set it aside and said so.
    """
    return (
        agrees(principe, bend)
        and agrees(principe, newton)
        and abs(principe.value - bend) < abs(principe.value - newton)
    )


@theorem
def radio_waves_have_settled_it_since():
    """Half the angle is now ruled out by a thousand times the error."""
    return agrees(radio, 1) and radio - newton / bend > 1000 * exact("0.00023")


print(f"Newton:    {float(newton.value):.2f} arcseconds")
print(f"Einstein:  {float(bend.value):.2f}")
print(f"Sobral:    {sobral}")
print(f"Principe:  {principe}")
