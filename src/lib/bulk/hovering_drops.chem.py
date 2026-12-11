"""Hovering drops: the Leidenfrost effect, for a puddle of water on a plate far above its boiling point.

A plate much hotter than the boiling point turns the bottom of a drop to vapour at once. The vapour
cannot get out fast, so its pressure holds the drop up, and the thin layer between plate and drop
slows the heat that reaches the liquid. The drop then lasts for minutes, and lasts longer on a plate at
200 C than on one at 150 C (Leidenfrost, 1756). A puddle wider than the capillary length is held up
by the balance of its weight, the flow of vapour in the gap (lubrication), and the heat conducted
through it, which gives the thickness of the gap and the time that the puddle lasts (Biance, Clanet,
and Quere, Phys. Fluids 15, 1632, 2003). Their gap is flat. The real one is a bubble with a thin
neck, so the numbers here are of the right size and are not exact.
"""

from chemlean import *

_fluids = use("fluids")
_heat_flow = use("heat_flow")
_phases = use("phases")
_surfaces = use("surfaces")

_g = use("constants").standard_gravity

# Water at its boiling point, one atmosphere: the saturation line of the NIST Chemistry WebBook,
# fluid properties of water (https://webbook.nist.gov/chemistry/fluid/, ID C7732185), read between
# 372.88 K and 373.50 K to 101.325 kPa. It gives 958.4 kg/m^3, 58.92 mN/m and 2256.4 kJ/kg.
# Burton et al. (arXiv:1202.2157) use 958 kg/m^3 and 59 mN/m for water near boiling.
# The point is the Leidenfrost point of water on polished aluminium, 170 C, from Bernardin and
# Mudawar, J. Heat Transfer 121, 894, 1999, Table 5 and text: 170 C, degassed 178 C, "a +-15 C
# band". The band is taken as the bound, so the standard uncertainty is 5 K. Copper and rough
# surfaces are higher, so this is the point for a smooth plate of aluminium, nickel, or silver.
_POINT = measured("443.15(500) K", "Bernardin and Mudawar 1999, Table 5: 170 C, a band of 15 C")
water = thing(
    "water at its boiling point on a smooth plate",
    boils=quantity("373.15 K"),
    density=quantity("958.4 kg/m^3"),
    tension=quantity("58.92 mN/m"),
    heat=quantity("2256.4 kJ/kg"),
    point=_POINT,
)


def _steam(mean, density, heat_capacity, viscosity, conductivity):
    return thing(
        "steam at one atmosphere",
        mean=quantity(mean),
        density=quantity(density),
        heat_capacity=quantity(heat_capacity),
        viscosity=quantity(viscosity),
        conductivity=quantity(conductivity),
    )


# Steam at one atmosphere, the isobar of the same NIST source: temperature, density, specific heat
# at constant pressure, viscosity, and thermal conductivity.
_STEAM = (
    _steam("423.15 K", "0.52326 kg/m^3", "1.9856 kJ/kg/K", "14.192 uPa s", "0.028848 W/m/K"),
    _steam("473.15 K", "0.46645 kg/m^3", "1.9759 kJ/kg/K", "16.204 uPa s", "0.033439 W/m/K"),
    _steam("523.15 K", "0.42113 kg/m^3", "1.9896 kJ/kg/K", "18.249 uPa s", "0.038343 W/m/K"),
)


def steam_in_the_gap(plate, liquid):
    """The steam in the gap, at the mean of the plate and the boiling point of the liquid.

    The table holds 423.15, 473.15, and 523.15 K, so the plate must be at 473.15, 573.15, or
    673.15 K for water. Another plate is refused, and not read between the rows.
    """
    mean = (plate + liquid.boils) / 2
    for steam in _STEAM:
        if abs(mean - steam.mean) < quantity("0.01 K"):
            return steam
    raise ChemError(
        f"steam is listed for a mean of 423.15, 473.15, and 523.15 K, not {mean}: "
        "put the plate at 473.15, 573.15, or 673.15 K"
    )


def _above_zero(name, value):
    """Refuse a number that is not above zero, and say which one it was."""
    if not value > 0 * value:
        raise ChemError(f"the {name} must be above zero: it is {value}")


def _checked(radius, plate, liquid, steam):
    _above_zero("puddle radius", radius)
    if not plate > liquid.boils:
        raise ChemError(f"the plate at {plate} is not above the boiling point {liquid.boils}")
    for name, value in (("steam viscosity", steam.viscosity), ("steam density", steam.density)):
        _above_zero(name, value)


def puddle_thickness(liquid):
    """The thickness of a puddle that does not wet the plate, 2 capillary lengths, and the
    pressure of its weight on the vapour, density g thickness."""
    return 2 * _surfaces.capillary_length(liquid.tension, liquid.density)


def _heat_per_mass(plate, liquid, steam):
    """The heat that turns a mass of liquid at the boiling point to steam at the film's
    mean temperature: the latent heat, and half the warming of the steam above the boiling point."""
    return liquid.heat + steam.heat_capacity * (plate - liquid.boils) / 2


def _vapour_pressure_drop(gap, radius, plate, liquid, steam, rings):
    """The pressure that pushes steam out of a flat gap, added up in rings from the middle.

    Each ring boils off the liquid over its own area: the heat conducted through the gap, over the
    heat per mass. The steam that leaves a radius is what boiled inside it, and it flows out
    through a gap of that thickness with the speed of viscous flow between plates (lubrication):
    pressure gradient = 12 viscosity flow per width / gap^3. The sum is over the middle of each ring.
    """
    flux = steam.conductivity * (plate - liquid.boils) / gap / _heat_per_mass(plate, liquid, steam)
    width = radius / rings
    drop = 0 * steam.viscosity * flux * radius * width / (steam.density * gap**3)
    for ring in range(rings):
        middle = (ring + exact("1/2")) * width
        flow = flux * middle / (2 * steam.density)
        drop += 12 * steam.viscosity * flow / gap**3 * width
    return drop


def _solve_the_gap(radius, plate, liquid, steam):
    """Find the gap at which the steam's pressure holds the puddle up, by halving.

    The pressure of the weight is density g thickness. The gap is searched between nothing and the
    radius, where a thicker gap pushes the steam out with less pressure.
    """
    _checked(radius, plate, liquid, steam)
    weight_pressure = liquid.density * _g * puddle_thickness(liquid)
    low, high = 0 * radius, radius
    for _ in range(45):
        middle = (low + high) / 2
        if _vapour_pressure_drop(middle, radius, plate, liquid, steam, 6) > weight_pressure:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def _gap_by_formula(radius, plate, liquid, steam):
    """The closed form of `film_gap`, for the range to look at, which cannot call `film_gap`."""
    weight_pressure = liquid.density * _g * puddle_thickness(liquid)
    stiffness = steam.viscosity * steam.conductivity * (plate - liquid.boils)
    pull = steam.density * _heat_per_mass(plate, liquid, steam) * weight_pressure
    return sqrt(sqrt(3 * stiffness * radius**2 / pull))


def _hovering_puddle(radius, plate, liquid, steam):
    """The plate is above the Leidenfrost point, the puddle is between one and 3.95 capillary
    lengths wide, and the gap is under a tenth of the puddle's thickness.

    The Leidenfrost point is the highest that the measurement allows. The largest puddle is that of
    Snoeijer, Brunet, and Eggers (Phys. Rev. E 79, 036307, 2009), as given by Burton et al.
    (arXiv:1202.2157): the vapour then breaks through the puddle. Burton et al. measured the
    largest water drops to within 4% of it.
    """
    reach = _surfaces.capillary_length(liquid.tension, liquid.density)
    if not (radius > 0 * radius and plate > liquid.boils and steam.viscosity > 0 * steam.viscosity):
        return False
    return (
        (plate - liquid.point).least > 0
        and radius >= reach
        and radius * 100 <= 395 * reach
        and _gap_by_formula(radius, plate, liquid, steam) * 10 < puddle_thickness(liquid)
    )


@reduction(
    of=_solve_the_gap,
    when=_hovering_puddle,
    tried=[
        (quantity("3 mm"), quantity("473.15 K"), water, _STEAM[0]),
        (quantity("5 mm"), quantity("573.15 K"), water, _STEAM[1]),
        (quantity("9.8 mm"), quantity("673.15 K"), water, _STEAM[2]),
    ],
    within=exact("1/1000"),
)
def film_gap(radius, plate, liquid, steam):
    """The gap under a puddle: (3 viscosity conductivity (T - boiling) R^2 / (steam density
    heat per mass density g thickness))^(1/4), with the thickness 2 capillary lengths.

    Approximate: the formula and the raw sum have the same flat gap, so they differ by less than a
    thousandth for each case tried, which is the 6 rings and 45 halvings of the raw sum. Against
    nature it is of the right size only: the real gap is a bubble, with a thin neck at its edge
    that Burton et al. measured (see the theorems), and the gap grows only as the puddle's radius
    to the 1/2. It holds for puddles from one capillary length to 3.95 of them, and for a plate above
    the highest Leidenfrost point of the measurement. Outside that, it is refused.
    """
    return _gap_by_formula(radius, plate, liquid, steam)


def _let_the_puddle_shrink(first, last, plate, liquid, steam):
    """Boil a puddle away from radius `first` to `last` in 80 steps of radius.

    In each step the gap is found by `_solve_the_gap`, the heat through it boils off liquid, and
    the time is the mass of liquid in the step over the rate of boiling, at the middle of the step.
    A puddle of radius R and thickness h holds pi R^2 h of liquid.
    """
    thickness = puddle_thickness(liquid)
    step = (first - last) / 80
    time = 0 * quantity("1 s")
    for count in range(80):
        middle = first - (count + exact("1/2")) * step
        gap = _solve_the_gap(middle, plate, liquid, steam)
        rate = (
            pi
            * middle**2
            * steam.conductivity
            * (plate - liquid.boils)
            / gap
            / _heat_per_mass(plate, liquid, steam)
        )
        liquid_in_step = liquid.density * pi * thickness * 2 * middle * step
        time += liquid_in_step / rate
    return time


def _shrinking_puddle(first, last, plate, liquid, steam):
    """Both radii are those of a hovering puddle, and the last is the smaller."""
    return (
        last < first
        and _hovering_puddle(first, plate, liquid, steam)
        and _hovering_puddle(last, plate, liquid, steam)
    )


@reduction(
    of=_let_the_puddle_shrink,
    when=_shrinking_puddle,
    tried=[
        (quantity("5 mm"), quantity("3 mm"), quantity("573.15 K"), water, _STEAM[1]),
        (quantity("9.8 mm"), quantity("3 mm"), quantity("473.15 K"), water, _STEAM[0]),
        (quantity("4 mm"), quantity("3 mm"), quantity("673.15 K"), water, _STEAM[2]),
    ],
    within=exact("1/200"),
)
def shrinking_time(first, last, plate, liquid, steam):
    """The time for a hovering puddle to shrink from one radius to a smaller one.

    It is 4 density heat per mass thickness gap (1 - sqrt(last / first)) / (conductivity (T - boiling)),
    with the gap of the first radius. The gap is c sqrt(R), so the square root of the radius falls
    in a straight line. The same range as `film_gap`. Approximate: the raw sum takes
    80 steps of radius, and the gap to it is 1.2e-5 at the widest range tried.
    """
    gap = film_gap(first, plate, liquid, steam)
    heat = _heat_per_mass(plate, liquid, steam)
    drive = steam.conductivity * (plate - liquid.boils)
    return 4 * liquid.density * heat * puddle_thickness(liquid) * gap * (1 - sqrt(last / first)) / drive


def _gap_of_a_hovering_puddle(gap, radius, plate, liquid, steam):
    """The plate is above the Leidenfrost point, and the puddle is between one and 3.95 capillary
    lengths wide, with a gap under a tenth of its thickness, as for `film_gap`."""
    return _hovering_puddle(radius, plate, liquid, steam)


def _time_of_a_shrinking_puddle(time, first, last, plate, liquid, steam):
    """The puddle floats, as for `film_gap`, at both radii, and the last is the smaller."""
    return _shrinking_puddle(first, last, plate, liquid, steam)


@law(when=_gap_of_a_hovering_puddle)
def leidenfrost_gap(gap, radius, plate, liquid, steam):
    """Weight, flow of steam in the gap, and conduction through it fix the gap of a puddle.

    The pressure of the weight pushes steam out of a gap whose thickness is such that the heat
    that crosses it makes just as much steam. The gap is that of `film_gap`, with its range.
    """
    return agrees(gap, film_gap(radius, plate, liquid, steam))


@law(when=_time_of_a_shrinking_puddle)
def leidenfrost_lifetime(time, first, last, plate, liquid, steam):
    """A puddle that floats on its steam shrinks in the time of `shrinking_time`, and lasts longer
    on a plate that is no hotter, as the steam is a poor conductor.

    A hotter plate boils the liquid faster but also thickens the gap, as its fourth root, so the
    time falls as the temperature above boiling to the power of -3/4, and slowly, which is why
    a drop at 200 C lasts for minutes and one at 300 C only a little less.
    """
    return agrees(time, shrinking_time(first, last, plate, liquid, steam))


@law
def leidenfrost_effect(floats, plate, liquid):
    """A drop floats on its own steam if the plate is above its Leidenfrost point, and spreads and
    boils away at once if not.

    Approximate: the point is the one measured for water on a smooth plate of aluminium, nickel, or
    silver, 170 C, with a band of 15 C. Between 155 C and 185 C nothing is claimed.
    """
    return floats == (plate > liquid.point)


@theorem
def a_puddle_on_a_plate_at_200_c_floats_on_a_gap_the_width_of_a_hair():
    """A puddle of 5 mm radius at 573.15 K floats on about 73 micrometres of steam, thinner than a
    hair, and within the 5 to 100 micrometres that Burton et al. measured under water drops."""
    radius, plate = quantity("5 mm"), quantity("573.15 K")
    gap = film_gap(radius, plate, water, _STEAM[1])
    return (
        leidenfrost_gap(gap, radius, plate, water, _STEAM[1])
        and quantity("60 um") < gap < quantity("85 um")
    )
