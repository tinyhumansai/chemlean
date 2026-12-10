"""Starlight bends around the Sun: the eclipse that made Einstein famous.

When the Sun is covered, stars beside it can be photographed, and they seem to have moved outwards.
There were three forecasts. Light feels nothing; it falls like any other body, as Newton would
have it; or, as Einstein says, space is curved as well as time, which doubles the angle.

Two teams went to Sobral in Brazil and to the island of Principe, on 29 May 1919 (Dyson,
Eddington, and Davidson, Phil. Trans. R. Soc. A 220, 291).
"""

from chemlean import *

calculus = use("calculus")
curved = use("curved_spacetime")
einstein = use("einstein_equations")
orbits = use("orbits")
c = use("constants").speed_of_light

sun, arcsecond = orbits.sun, curved.arcsecond

# The path of light in the spacetime around the Sun, followed exactly past its edge.
bend = curved.bend_from_path(sun.pull, sun.radius) / arcsecond


def fall_like_a_body(pull, closest):
    """The turn of a body that passes at the speed of light, if it obeyed Newton.

    Its path is a hyperbola, and the sine of half the turn is one over its eccentricity.
    """
    sine = 1 / (1 + closest * c**2 / pull)
    return 2 * calculus.arctangent(sine / sqrt(1 - sine**2))


newton = fall_like_a_body(sun.pull, sun.radius) / arcsecond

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
