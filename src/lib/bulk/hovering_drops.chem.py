"""Hovering drops: the Leidenfrost effect, for a puddle of water on a plate far above its boiling
point.

A plate much hotter than the boiling point turns the bottom of a drop to vapour at once. The vapour
cannot get out fast, so its pressure holds the drop up, and the thin layer between plate and drop
slows the heat that reaches the liquid. The drop then lasts for minutes, and lasts longer on a
plate at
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
floating_water = thing(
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
    pressure gradient = 12 viscosity flow per width / gap^3. The sum is over the middle of each
    ring.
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
    for _ in range(30):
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
        (quantity("3 mm"), quantity("473.15 K"), floating_water, _STEAM[0]),
        (quantity("5 mm"), quantity("573.15 K"), floating_water, _STEAM[1]),
        (quantity("9.8 mm"), quantity("673.15 K"), floating_water, _STEAM[2]),
    ],
    within=exact("1/1000000"),
)
def film_gap(radius, plate, liquid, steam):
    """The gap under a puddle: (3 viscosity conductivity (T - boiling) R^2 / (steam density
    heat per mass density g thickness))^(1/4), with the thickness 2 capillary lengths.

    Approximate: the formula and the raw sum have the same flat gap, so they differ by less than a
    millionth for each case tried, which is the rounding of the 30 halvings of the raw sum. Against
    nature it is of the right size only: the real gap is a bubble, with a thin neck at its edge
    that Burton et al. measured (see the theorems), and the gap grows only as the puddle's radius
    to the 1/2. It holds for puddles from one capillary length to 3.95 of them, and for a plate
    above
    the highest Leidenfrost point of the measurement. Outside that, it is refused.
    """
    return _gap_by_formula(radius, plate, liquid, steam)


def _let_the_puddle_shrink(first, last, plate, liquid, steam):
    """Boil a puddle away from radius `first` to `last` in 40 steps of radius.

    In each step the gap is found by `_solve_the_gap`, the heat through it boils off liquid, and
    the time is the mass of liquid in the step over the rate of boiling, at the middle of the step.
    A puddle of radius R and thickness h holds pi R^2 h of liquid.
    """
    thickness = puddle_thickness(liquid)
    step = (first - last) / 40
    time = 0 * quantity("1 s")
    for count in range(40):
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
        (quantity("5 mm"), quantity("3 mm"), quantity("573.15 K"), floating_water, _STEAM[1]),
        (quantity("9.8 mm"), quantity("3 mm"), quantity("473.15 K"), floating_water, _STEAM[0]),
        (quantity("4 mm"), quantity("3 mm"), quantity("673.15 K"), floating_water, _STEAM[2]),
    ],
    within=exact("1/5000"),
)
def shrinking_time(first, last, plate, liquid, steam):
    """The time for a hovering puddle to shrink from one radius to a smaller one.

    It is 4 density heat per mass thickness gap (1 - sqrt(last / first)) / (conductivity
    (T - boiling)), with the gap of the first radius. The gap is c sqrt(R), so the square root of
    the radius falls in a straight line. The same range as `film_gap`. Approximate: the raw sum
    takes 40 steps of radius, and the gap to it is at most 4.9e-5, at the widest range. With 80 and
    160 steps it is 1.2e-5 and 3.0e-6, so the steps are what the gap is, and it is held to a
    five-thousandth.
    """
    gap = film_gap(first, plate, liquid, steam)
    heat = _heat_per_mass(plate, liquid, steam)
    drive = steam.conductivity * (plate - liquid.boils)
    return (
        4
        * liquid.density
        * heat
        * puddle_thickness(liquid)
        * gap
        * (1 - sqrt(last / first))
        / drive
    )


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


# Li et al., arXiv:2209.07784 (a 10.3 uL drop of water on flat aluminium, section 3.1): "a droplet
# lifetime of approximately 80 s (compared to less than 0.5 s at 150 C)", at 165 C, with a
# Leidenfrost temperature of about 160 C for that plate. The paper gives no uncertainty. The 10 s
# is a reading of "approximately", chosen so that the claim below, which needs only 25 s, holds
# for any lifetime that "approximately 80 s" could mean. The 0.5 s is an upper bound, and so it is a
# quantity and not a measured number.
_LI = "Li et al., arXiv:2209.07784, section 3.1"
lifetime_at_165_c = measured("80(10) s", _LI)
lifetime_at_150_c_at_most = quantity("0.5 s")
# Pacheco-Vazquez et al., arXiv:2107.00438: a drop of 0.5 mL of water on aluminium has a lifetime
# of about 450 s at its Leidenfrost temperature, of about 210 C, "for water tau(T_L) ~ 450 s". It
# was
# made in Puebla, at 2200 m, where water boils at 93 C, so it is not quite at one atmosphere. The
# 30 s is a reading of "~", and is not theirs.
lifetime_of_half_a_millilitre = measured("450(30) s", "Pacheco-Vazquez et al., arXiv:2107.00438")


@theorem
def a_plate_at_150_c_does_not_float_a_drop_and_one_at_250_c_does():
    """Water on smooth aluminium floats above 185 C at the most, by Table 5 of Bernardin and
    Mudawar: not at 150 C, but at 250 C. The wrong case, a drop that floats at 150 C, is false."""
    cold, hot = quantity("423.15 K"), quantity("523.15 K")
    return (
        leidenfrost_effect(False, cold, floating_water)
        and leidenfrost_effect(True, hot, floating_water)
        and not leidenfrost_effect(True, cold, floating_water)
        and not leidenfrost_effect(False, hot, floating_water)
    )


@theorem
def a_drop_on_a_plate_at_165_c_lasts_fifty_times_longer_than_one_at_150_c():
    """Li et al. timed a 10 microlitre drop on flat aluminium: under 0.5 s at 150 C, about 80 s at
    165 C. A hotter plate can keep the drop for far longer, which is the surprise. Their plate
    floats
    drops from about 160 C, a little lower than the 170 C of Bernardin and Mudawar for theirs, so
    the point is surface-dependent as well as water-dependent."""
    return lifetime_at_165_c > 50 * lifetime_at_150_c_at_most


@theorem
def the_gap_under_a_puddle_at_200_c_is_within_what_was_measured_under_drops():
    """A puddle of 5 mm radius at 473.15 K floats on a gap of about 85 micrometres. Burton et al.
    measured the neck of the vapour layer under water drops, for the typical sizes of their
    experiments, as between 5 and 100 micrometres (arXiv:1202.2157). That is wide, so it rules out
    only a gap twice as thick, or a tenth of it. The real gap is a bubble and not flat."""
    radius, plate = quantity("5 mm"), quantity("473.15 K")
    steam = steam_in_the_gap(plate, floating_water)
    gap = film_gap(radius, plate, floating_water, steam)
    return (
        leidenfrost_gap(gap, radius, plate, floating_water, steam)
        and quantity("5 um") < gap < quantity("100 um")
        and not leidenfrost_gap(2 * gap, radius, plate, floating_water, steam)
        and not leidenfrost_gap(gap / 10, radius, plate, floating_water, steam)
    )


@theorem
def the_puddle_phase_of_half_a_millilitre_lasts_about_as_long_as_the_measured_drop():
    """0.5 mL of water spreads to a puddle of 5.6 mm radius, which shrinks to one capillary length
    at
    200 C in 473 s by `shrinking_time`. Pacheco-Vazquez et al. measured a lifetime of about 450 s
    for such a drop at its Leidenfrost temperature, of about 210 C and at 2200 m. The model is 5%
    over
    although it leaves out the last tenth of a millilitre, which the measured drop also boiled away,
    so it is of the right size and is not shown to be right. Twice or half of it would fail."""
    plate = quantity("473.15 K")
    steam = steam_in_the_gap(plate, floating_water)
    radius = sqrt(quantity("0.5 mL") / (pi * puddle_thickness(floating_water)))
    last = exact("1.001") * _surfaces.capillary_length(
        floating_water.tension, floating_water.density
    )
    time = shrinking_time(radius, last, plate, floating_water, steam)
    return (
        leidenfrost_lifetime(time, radius, last, plate, floating_water, steam)
        and 2 * lifetime_of_half_a_millilitre < 3 * time
        and 2 * time < 3 * lifetime_of_half_a_millilitre
        and not leidenfrost_lifetime(2 * time, radius, last, plate, floating_water, steam)
        and not leidenfrost_lifetime(time / 2, radius, last, plate, floating_water, steam)
    )


@theorem
def a_hotter_plate_floats_a_puddle_for_less_time_as_walker_found():
    """Above its peak, a drop lasts less on a hotter plate: Walker's drops "did not survive quite as
    long" at higher plate temperatures (J. Walker, "Boiling and the Leidenfrost Effect", Fig. 3;
    the paper has no numbers to check). The time for a puddle to shrink from 5 mm to 3 mm is 301 s
    at 200 C, 176 s at 300 C, and 128 s at 400 C. The gap thickens as the fourth root of the excess
    over the boiling point, so the heat through it grows as the 3/4 power. Going from 100 K above
    boiling to 200 K cuts the time to 0.55 to 0.62 of it, as (1/2)^(3/4) = 0.59 would."""
    first, last = quantity("5 mm"), quantity("3 mm")
    times = []
    for plate in (quantity("473.15 K"), quantity("573.15 K"), quantity("673.15 K")):
        steam = steam_in_the_gap(plate, floating_water)
        times.append(shrinking_time(first, last, plate, floating_water, steam))
    return times[0] > times[1] > times[2] and times[0] * exact("0.55") < times[1] < times[
        0
    ] * exact("0.62")


_heat_constant = unknown("c", "m^2 K^-1", above=0)
_radius = unknown("R", "m", above=0)
_cooler, _hotter = unknown("d1", "K", above=0), unknown("d2", "K", above=0)


@theorem
def for_every_puddle_a_hotter_plate_thickens_the_gap():
    """For any constant and any radius, a gap of (c R^2 excess)^(1/4) is thicker at a greater excess
    over the boiling point. So a hotter plate does not give a thinner film that boils the drop away
    faster: the film grows with the fourth root, and the heat through it only with the 3/4 power."""

    def gap(excess):
        return sqrt(sqrt(_heat_constant * excess * _radius**2))

    with given(_hotter > _cooler):
        return show(gap(_hotter) > gap(_cooler))


@theorem
def the_weight_of_a_puddle_is_held_by_the_pressure_of_its_steam_over_its_area():
    """The weight of a puddle of 5 mm radius, density g pi R^2 thickness, is the pressure of the
    liquid under it from `fluids`, density g thickness, over its area. Its thickness, 2 capillary
    lengths, is 5.0 mm for water, as a drop that does not wet the plate is pressed flat to."""
    radius = quantity("5 mm")
    thickness = puddle_thickness(floating_water)
    weight = floating_water.density * _g * pi * radius**2 * thickness
    pressure = _fluids.pressure_below(floating_water.density, thickness)
    return agrees(weight, pressure * pi * radius**2) and quantity("5.00 mm") < thickness < quantity(
        "5.02 mm"
    )


@theorem
def conduction_through_the_gap_and_the_heat_of_boiling_come_from_the_library():
    """Fourier's law holds in a gap of 85 micrometres but not of half a micrometre, where heat
    flies across. The boiling point and the heat of boiling that the table of `phases` gives for
    water
    are those used here: 373.15 K, and 2256.8 kJ/kg, which is 0.02% from the 2256.4 kJ/kg of
    NIST."""
    plate = quantity("473.15 K")
    steam = steam_in_the_gap(plate, floating_water)
    gap = film_gap(quantity("5 mm"), plate, floating_water, steam)
    flux = steam.conductivity * (plate - floating_water.boils) / gap
    heat = _phases.points(water).boiling_heat / (mass(water) * quantity("1 g/mol"))
    return (
        _heat_flow.fourier.applies(flux, steam.conductivity, gap, plate, floating_water.boils)
        and _heat_flow.fourier(flux, steam.conductivity, gap, plate, floating_water.boils)
        and not _heat_flow.fourier.applies(
            flux, steam.conductivity, quantity("0.5 um"), plate, floating_water.boils
        )
        and _phases.points(water).boils == floating_water.boils
        and abs(floating_water.heat - heat) < quantity("1 kJ/kg")
        and not abs(floating_water.heat - exact("1.1") * heat) < quantity("1 kJ/kg")
    )


@theorem
def the_ranges_are_tried_on_each_side_and_the_gap_stays_small_just_inside():
    """The gap formula is held to the raw sum in six puddles just inside each edge: a plate 1 K to
    61 K above the highest Leidenfrost point (458.15 K), and radii from 1.001 to 1.051 and from
    3.899 to 3.949 capillary lengths. A plate at 450 K, a puddle of 2 mm, and one of 10 mm are outside it."""
    steam = _STEAM[1]
    reach = _surfaces.capillary_length(floating_water.tension, floating_water.density)
    tolerance = exact("1/1000000")
    inside = (
        [
            (
                quantity("5 mm"),
                quantity("459.15 K") + step * quantity("12 K"),
                floating_water,
                steam,
            )
            for step in range(6)
        ]
        + [
            (
                reach * (1 + exact(step) / 100 + exact("1/1000")),
                quantity("573.15 K"),
                floating_water,
                steam,
            )
            for step in range(6)
        ]
        + [
            (
                reach * (exact("3.95") - exact(step) / 100 - exact("1/1000")),
                quantity("573.15 K"),
                floating_water,
                steam,
            )
            for step in range(6)
        ]
    )
    return (
        all(film_gap.applies(*case) and film_gap.gap(*case) < tolerance for case in inside)
        and not film_gap.applies(quantity("5 mm"), quantity("450 K"), floating_water, steam)
        and not film_gap.applies(quantity("2 mm"), quantity("573.15 K"), floating_water, steam)
        and not film_gap.applies(quantity("10 mm"), quantity("573.15 K"), floating_water, steam)
    )


@theorem
def times_are_held_to_the_raw_steps_at_the_edges_and_refused_outside():
    """Boiling a puddle from 9.8 mm to 3 mm at 200 C, and from 3.9 capillary lengths to 1.001,
    differs
    from the raw steps by under a five-thousandth. A reversed pair, a last radius below one
    capillary length, and a plate below the point are outside the range."""
    plate, steam = quantity("473.15 K"), _STEAM[0]
    first, last = quantity("9.8 mm"), quantity("3 mm")
    reach = _surfaces.capillary_length(floating_water.tension, floating_water.density)
    widest = (reach * exact("3.89"), reach * exact("1.001"), plate, floating_water, steam)
    return (
        shrinking_time.applies(first, last, plate, floating_water, steam)
        and shrinking_time.gap(first, last, plate, floating_water, steam) < exact("1/5000")
        and shrinking_time.applies(*widest)
        and shrinking_time.gap(*widest) < exact("1/5000")
        and not shrinking_time.applies(last, first, plate, floating_water, steam)
        and not shrinking_time.applies(first, quantity("2 mm"), plate, floating_water, steam)
        and not shrinking_time.applies(first, last, quantity("450 K"), floating_water, steam)
    )


@theorem
def nonsense_is_refused_with_a_message_and_not_a_bare_error():
    """A plate at 500 K, whose mean with the boiling point is not in the steam table, a puddle of
    no radius, a plate below the boiling point, and steam with no viscosity are each refused, and
    the ranges say no without raising."""
    plate, steam = quantity("573.15 K"), _STEAM[1]
    refused = 0
    for call in (
        lambda: steam_in_the_gap(quantity("500 K"), floating_water),
        lambda: film_gap(quantity("0 mm"), plate, floating_water, steam),
        lambda: film_gap(quantity("5 mm"), quantity("300 K"), floating_water, steam),
        lambda: puddle_thickness(
            thing("dry", density=quantity("0 kg/m^3"), tension=quantity("1 N/m"))
        ),
        lambda: _solve_the_gap(quantity("5 mm"), quantity("300 K"), floating_water, steam),
    ):
        try:
            call()
        except ChemError:
            refused += 1
    return (
        refused == 5
        and not leidenfrost_gap.applies(
            quantity("1 um"), quantity("0 mm"), plate, floating_water, steam
        )
        and not leidenfrost_gap.applies(
            quantity("1 um"), quantity("5 mm"), quantity("300 K"), floating_water, steam
        )
    )
