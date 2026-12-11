"""Hovering drops: the Leidenfrost effect, for a puddle of water on a plate far above its boiling point.

A plate much hotter than the boiling point turns the bottom of a drop to steam at once. The steam
cannot leave fast, so its pressure holds the drop up, and the thin layer between plate and drop
slows the heat that reaches the liquid. The drop lasts for minutes, and longer than on a plate at
150 C (Leidenfrost, 1756). A puddle wider than the capillary length is held up by the balance of its
weight, the flow of steam in the gap (lubrication), and the heat conducted through it. That gives
the gap and the time that the puddle lasts (Biance, Clanet, and Quere, Phys. Fluids 15, 1632, 2003).
Their gap is flat. The real one is a bubble with a thin neck, so the numbers are of the right size.
"""

from chemlean import *

_fluids = use("fluids")
_heat_flow = use("heat_flow")
_phases = use("phases")
_surfaces = use("surfaces")
_g = use("constants").standard_gravity

# Water at its boiling point and one atmosphere: the saturation line of the NIST Chemistry WebBook,
# fluid properties of water (https://webbook.nist.gov/chemistry/fluid/, ID C7732185), read between
# 372.88 K and 373.50 K to 101.325 kPa: 958.4 kg/m^3, 58.92 mN/m, 2256.4 kJ/kg. Burton et al.
# (arXiv:1202.2157) use 958 kg/m^3 and 59 mN/m. The Leidenfrost point is that of water on polished
# aluminium, nickel, or silver, 170 C (degassed 178 C), "within a +-15 C band", in Bernardin and
# Mudawar, J. Heat Transfer 121, 894 (1999), Table 5 and text. The band is taken as the bound, so the
# standard uncertainty is 5 K. Copper and rough plates have higher points.
_POINT = measured("443.15(500) K", "Bernardin and Mudawar 1999, Table 5: 170 C, a band of 15 C")
boiling_water = thing(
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


# Steam at one atmosphere, the isobar of the same NIST source: temperature, density, specific heat,
# viscosity, and thermal conductivity.
_STEAM = (
    _steam("423.15 K", "0.52326 kg/m^3", "1.9856 kJ/kg/K", "14.192 uPa s", "0.028848 W/m/K"),
    _steam("473.15 K", "0.46645 kg/m^3", "1.9759 kJ/kg/K", "16.204 uPa s", "0.033439 W/m/K"),
    _steam("523.15 K", "0.42113 kg/m^3", "1.9896 kJ/kg/K", "18.249 uPa s", "0.038343 W/m/K"),
)


def steam_in_the_gap(plate, liquid):
    """The steam in the gap, at the mean of the plate and the boiling point of the liquid.

    The table holds means of 423.15, 473.15, and 523.15 K, so for water the plate must be at
    473.15, 573.15, or 673.15 K. Another plate is refused, and not read between the rows.
    """
    mean = (plate + liquid.boils) / 2
    for steam in _STEAM:
        if abs(mean - steam.mean) < quantity("0.01 K"):
            return steam
    raise ChemError(
        f"steam is listed for a mean of 423.15, 473.15, and 523.15 K, not {mean}: "
        "put the plate at 473.15, 573.15, or 673.15 K"
    )


def puddle_thickness(liquid):
    """The thickness of a puddle that does not wet the plate: 2 capillary lengths."""
    return 2 * _surfaces.capillary_length(liquid.tension, liquid.density)


def _heat_per_mass(plate, liquid, steam):
    """The heat to turn liquid at the boiling point to steam at the mean of the film: the latent
    heat, and half the warming of the steam above the boiling point."""
    return liquid.heat + steam.heat_capacity * (plate - liquid.boils) / 2


def _pressure_to_push_out(gap, radius, plate, liquid, steam):
    """The pressure that pushes steam out of a flat gap, added up in six rings from the middle.

    Each ring boils off liquid with the heat conducted through the gap. The steam that leaves a
    radius is what boiled inside it, and it flows out between plates with the speed of viscous
    flow (lubrication): pressure gradient = 12 viscosity flow per width / gap^3.
    """
    flux = steam.conductivity * (plate - liquid.boils) / gap / _heat_per_mass(plate, liquid, steam)
    width = radius / 6
    drop = 0 * steam.viscosity * flux * radius * width / (steam.density * gap**3)
    for ring in range(6):
        flow = flux * (ring + exact("1/2")) * width / (2 * steam.density)
        drop += 12 * steam.viscosity * flow / gap**3 * width
    return drop


def _solve_the_gap(radius, plate, liquid, steam):
    """Find the gap at which the pressure of the steam holds the puddle up, by halving 30 times.

    The pressure of the weight is density g thickness. It is searched between nothing and the
    radius, where a thicker gap lets the steam out with less pressure.
    """
    if not (radius > 0 * radius and plate > liquid.boils):
        raise ChemError(f"a puddle of radius {radius} on a plate at {plate} above {liquid.boils}?")
    weight_pressure = liquid.density * _g * puddle_thickness(liquid)
    low, high = 0 * radius, radius
    for _ in range(30):
        middle = (low + high) / 2
        if _pressure_to_push_out(middle, radius, plate, liquid, steam) > weight_pressure:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def _gap_by_formula(radius, plate, liquid, steam):
    """The closed form of `film_gap`, which its range looks at, as the range cannot call it."""
    weight_pressure = liquid.density * _g * puddle_thickness(liquid)
    stiffness = steam.viscosity * steam.conductivity * (plate - liquid.boils)
    pull = steam.density * _heat_per_mass(plate, liquid, steam) * weight_pressure
    return sqrt(sqrt(3 * stiffness * radius**2 / pull))


def _hovering_puddle(radius, plate, liquid, steam):
    """The plate is above the Leidenfrost point, the puddle is between 1 and 3.95 capillary lengths
    wide, and the gap is under a tenth of its thickness.

    The point is the highest that the measurement allows. 3.95 is the largest puddle, by Snoeijer,
    Brunet, and Eggers (Phys. Rev. E 79, 036307, 2009), where the steam breaks through; Burton et
    al. (arXiv:1202.2157) measured the largest water drops to within 4% of it.
    """
    if not (radius > 0 * radius and plate > liquid.boils and steam.viscosity > 0 * steam.viscosity):
        return False
    reach = _surfaces.capillary_length(liquid.tension, liquid.density)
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
        (quantity("3 mm"), quantity("473.15 K"), boiling_water, _STEAM[0]),
        (quantity("5 mm"), quantity("573.15 K"), boiling_water, _STEAM[1]),
        (quantity("9.8 mm"), quantity("673.15 K"), boiling_water, _STEAM[2]),
    ],
    within=exact("1/1000000"),
)
def film_gap(radius, plate, liquid, steam):
    """The gap under a puddle: (3 viscosity conductivity (T - boiling) R^2 / (steam density heat per
    mass density g thickness))^(1/4), with the thickness 2 capillary lengths.

    Approximate: the raw sum has the same flat gap, so the two differ by 1.4e-8 at worst, the
    rounding of its 30 halvings. Against nature it is of the right size only: the real gap is a
    bubble with a thin neck, which Burton et al. measured (see the theorems), and this one grows
    as the square root of the radius. It holds from one capillary length to 3.95 of them, for a plate
    above the highest Leidenfrost point of the measurement, and is refused elsewhere.
    """
    return _gap_by_formula(radius, plate, liquid, steam)


def _let_the_puddle_shrink(first, last, plate, liquid, steam):
    """Boil a puddle from radius `first` to `last` in 40 steps of radius.

    In each step the gap comes from `_solve_the_gap`, the heat through it boils off liquid, and the
    time is the liquid in the step, pi h (R + dR)^2 less pi h R^2, over the rate of boiling at the
    middle of the step.
    """
    thickness = puddle_thickness(liquid)
    step = (first - last) / 40
    time = 0 * quantity("1 s")
    for count in range(40):
        middle = first - (count + exact("1/2")) * step
        gap = _solve_the_gap(middle, plate, liquid, steam)
        power = pi * middle**2 * steam.conductivity * (plate - liquid.boils) / gap
        rate = power / _heat_per_mass(plate, liquid, steam)
        time += liquid.density * pi * thickness * 2 * middle * step / rate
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
        (quantity("5 mm"), quantity("3 mm"), quantity("573.15 K"), boiling_water, _STEAM[1]),
        (quantity("9.8 mm"), quantity("3 mm"), quantity("473.15 K"), boiling_water, _STEAM[0]),
        (quantity("4 mm"), quantity("3 mm"), quantity("673.15 K"), boiling_water, _STEAM[2]),
    ],
    within=exact("1/5000"),
)
def shrinking_time(first, last, plate, liquid, steam):
    """The time for a hovering puddle to shrink from one radius to a smaller one.

    It is 4 density heat per mass thickness gap (1 - sqrt(last / first)) / (conductivity (T -
    boiling)), with the gap of the first radius: the gap is c sqrt(R), so the square root of the
    radius falls in a straight line. The range is that of `film_gap`, at both radii. Approximate:
    the raw sum takes 40 steps of radius, and the gap to it is at most 4.9e-5, at the widest range.
    With 80 and 160 steps it is 1.2e-5 and 3.0e-6, so the steps make the gap.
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


def _a_hovering_gap(gap, radius, plate, liquid, steam):
    """The plate is above the Leidenfrost point, and the puddle is between 1 and 3.95 capillary
    lengths wide, with a gap under a tenth of its thickness, as for `film_gap`."""
    return _hovering_puddle(radius, plate, liquid, steam)


def _a_hovering_time(time, first, last, plate, liquid, steam):
    """The puddle floats at both radii, as for `film_gap`, and the last radius is the smaller."""
    return _shrinking_puddle(first, last, plate, liquid, steam)


@law(when=_a_hovering_gap)
def leidenfrost_gap(gap, radius, plate, liquid, steam):
    """Weight, flow of steam in the gap, and conduction through it fix the gap of a puddle.

    The pressure of the weight pushes steam out of a gap just thick enough that the heat across it
    makes as much steam as leaves. The gap is that of `film_gap`, with its range.
    """
    return agrees(gap, film_gap(radius, plate, liquid, steam))


@law(when=_a_hovering_time)
def leidenfrost_lifetime(time, first, last, plate, liquid, steam):
    """A puddle on its own steam shrinks from one radius to another in the time of `shrinking_time`.

    A hotter plate boils the liquid faster but also thickens the gap, as the fourth root of the
    excess over boiling, so the time falls only as that excess to the power of -3/4.
    """
    return agrees(time, shrinking_time(first, last, plate, liquid, steam))


@law
def leidenfrost_effect(floats, plate, liquid):
    """A drop floats on its own steam if the plate is above the Leidenfrost point of the liquid,
    and spreads and boils away at once if not.

    Approximate: the point is that measured for water on a smooth plate of aluminium, nickel, or
    silver, 170 C within a band of 15 C. Between 155 C and 185 C nothing is claimed.
    """
    return floats == (plate > liquid.point)


# Li et al., arXiv:2209.07784, section 3.1 (a 10.3 uL drop of water on flat aluminium): "a droplet
# lifetime of approximately 80 s (compared to less than 0.5 s at 150 C)" for 165 C. The paper gives
# no uncertainty: the 10 s is a reading of "approximately", and the claim below needs only 25 s.
# The 0.5 s is an upper bound, so it is a quantity and not a measured number.
_LI = "Li et al., arXiv:2209.07784, section 3.1: approximately 80 s at 165 C"
lifetime_at_165_c = measured("80(10) s", _LI)
lifetime_at_150_c_at_most = quantity("0.5 s")
# Pacheco-Vazquez et al., arXiv:2107.00438: "for water tau(T_L) ~ 450 s", for 0.5 mL on aluminium
# at its Leidenfrost temperature, about 210 C. Made at 2200 m, where water boils at 93 C, so not
# at one atmosphere. The 30 s is a reading of "~", and is not theirs.
_PACHECO = "Pacheco-Vazquez et al., arXiv:2107.00438: tau(T_L) ~ 450 s"
lifetime_of_half_a_millilitre = measured("450(30) s", _PACHECO)


@theorem
def a_plate_at_150_c_does_not_float_a_drop_and_one_at_250_c_does():
    """Water floats on smooth aluminium above 185 C at most (Bernardin and Mudawar, Table 5): not at
    150 C, but at 250 C. A drop that floats at 150 C, or sinks at 250 C, is false."""
    cold, hot = quantity("423.15 K"), quantity("523.15 K")
    return (
        leidenfrost_effect(False, cold, boiling_water)
        and leidenfrost_effect(True, hot, boiling_water)
        and not leidenfrost_effect(True, cold, boiling_water)
        and not leidenfrost_effect(False, hot, boiling_water)
    )


@theorem
def a_drop_at_165_c_lasts_fifty_times_longer_than_one_at_150_c():
    """Li et al. timed a 10 microlitre drop on flat aluminium: under 0.5 s at 150 C, about 80 s at
    165 C. A hotter plate keeps the drop far longer, which is the surprise. Their plate floats
    drops from about 160 C and not 170 C, so the point depends on the plate as well as the liquid."""
    return lifetime_at_165_c > 50 * lifetime_at_150_c_at_most


@theorem
def the_gap_under_a_puddle_at_200_c_is_within_what_was_measured_under_drops():
    """A puddle of 5 mm radius on a plate at 473.15 K floats on about 85 micrometres of steam. Burton
    et al. (arXiv:1202.2157) measured 5 to 100 micrometres under water drops, for the typical sizes
    of their experiments. That is wide: it rules out only a gap twice as thick or a tenth of it."""
    radius, plate = quantity("5 mm"), quantity("473.15 K")
    steam = steam_in_the_gap(plate, boiling_water)
    gap = film_gap(radius, plate, boiling_water, steam)
    return (
        leidenfrost_gap(gap, radius, plate, boiling_water, steam)
        and quantity("5 um") < gap < quantity("100 um")
        and not leidenfrost_gap(2 * gap, radius, plate, boiling_water, steam)
        and not leidenfrost_gap(gap / 10, radius, plate, boiling_water, steam)
    )


@theorem
def the_puddle_phase_of_half_a_millilitre_is_of_the_size_of_the_measured_lifetime():
    """0.5 mL of water makes a puddle of 5.6 mm radius, which shrinks to one capillary length at 200
    C in 473 s. Pacheco-Vazquez et al. measured about 450 s in all, at 210 C and 2200 m. The model is
    5% over though it leaves out the last 0.1 mL, which also boiled away, so it is of the right size
    and not shown right. A time of twice or half of it fails."""
    plate = quantity("473.15 K")
    steam = steam_in_the_gap(plate, boiling_water)
    radius = sqrt(quantity("0.5 mL") / (pi * puddle_thickness(boiling_water)))
    last = exact("1.001") * _surfaces.capillary_length(boiling_water.tension, boiling_water.density)
    time = shrinking_time(radius, last, plate, boiling_water, steam)
    measured_time = lifetime_of_half_a_millilitre
    return (
        leidenfrost_lifetime(time, radius, last, plate, boiling_water, steam)
        and 2 * measured_time < 3 * time
        and 2 * time < 3 * measured_time
        and not leidenfrost_lifetime(2 * time, radius, last, plate, boiling_water, steam)
        and not leidenfrost_lifetime(time / 2, radius, last, plate, boiling_water, steam)
    )


@theorem
def a_hotter_plate_floats_a_puddle_for_less_time_as_walker_found():
    """Above the peak, a drop lasts less on a hotter plate: Walker's drops "did not survive quite as
    long" (J. Walker, "Boiling and the Leidenfrost Effect", Fig. 3, which has no numbers to check).
    A puddle shrinks from 5 mm to 3 mm in 301 s at 200 C, 176 s at 300 C, and 128 s at 400 C. From 100
    K above boiling to 200 K the time falls to 0.55 to 0.62 of itself; (1/2)^(3/4) is 0.59."""
    first, last = quantity("5 mm"), quantity("3 mm")
    times = [
        shrinking_time(first, last, plate, boiling_water, steam_in_the_gap(plate, boiling_water))
        for plate in (quantity("473.15 K"), quantity("573.15 K"), quantity("673.15 K"))
    ]
    return (
        times[0] > times[1] > times[2]
        and times[0] * exact("0.55") < times[1]
        and times[1] < times[0] * exact("0.62")
    )


_constant = unknown("c", "m^2 K^-1", above=0)
_radius = unknown("R", "m", above=0)
_cooler, _hotter = unknown("d1", "K", above=0), unknown("d2", "K", above=0)


@theorem
def for_every_puddle_a_hotter_plate_thickens_the_gap():
    """For any constant and radius, a gap of (c R^2 excess)^(1/4) is thicker at a greater excess over
    the boiling point. So a hotter plate does not thin the film: it grows as the fourth root."""

    def gap(excess):
        return sqrt(sqrt(_constant * excess * _radius**2))

    with given(_hotter > _cooler):
        return show(gap(_hotter) > gap(_cooler))


@theorem
def the_weight_the_heat_and_the_boiling_point_come_from_the_library():
    """A puddle of 5 mm radius weighs the pressure of its liquid, `fluids`, over its area. Fourier's
    law holds in the gap of 85 micrometres and not in half a micrometre, where heat flies across.
    The table of `phases` gives water the boiling point 373.15 K used here and a heat of boiling of
    2256.8 kJ/kg, 0.02% from the 2256.4 kJ/kg of NIST."""
    radius, plate = quantity("5 mm"), quantity("473.15 K")
    liquid, thickness = boiling_water, puddle_thickness(boiling_water)
    steam = steam_in_the_gap(plate, liquid)
    gap = film_gap(radius, plate, liquid, steam)
    flux = steam.conductivity * (plate - liquid.boils) / gap
    weight = liquid.density * _g * pi * radius**2 * thickness
    pressure = _fluids.pressure_below(liquid.density, thickness)
    heat = _phases.points(water).boiling_heat / (mass(water) * quantity("1 g/mol"))
    fourier = _heat_flow.fourier
    return (
        agrees(weight, pressure * pi * radius**2)
        and fourier.applies(flux, steam.conductivity, gap, plate, liquid.boils)
        and fourier(flux, steam.conductivity, gap, plate, liquid.boils)
        and not fourier.applies(flux, steam.conductivity, quantity("0.5 um"), plate, liquid.boils)
        and _phases.points(water).boils == liquid.boils
        and abs(liquid.heat - heat) < quantity("1 kJ/kg")
        and not abs(liquid.heat - exact("1.1") * heat) < quantity("1 kJ/kg")
    )


@theorem
def the_ranges_are_tried_on_each_side_and_the_gap_stays_small_just_inside():
    """The formula is held to the raw sum in 18 puddles just inside the edges: plates 1 K to 61 K above
    458.15 K, and radii from 1.001 to 1.051 and from 3.899 to 3.949 capillary lengths. A plate at
    450 K, a puddle of 2 mm, and one of 10 mm are outside."""
    steam, liquid = _STEAM[1], boiling_water
    reach = _surfaces.capillary_length(liquid.tension, liquid.density)
    hot = quantity("573.15 K")
    inside = [
        (quantity("5 mm"), quantity("459.15 K") + 12 * k * quantity("1 K"), liquid, steam)
        for k in range(6)
    ]
    for k in range(6):
        near = exact(k) / 100 + exact("1/1000")
        inside.append((reach * (1 + near), hot, liquid, steam))
        inside.append((reach * (exact("3.95") - near), hot, liquid, steam))
    return (
        all(film_gap.applies(*case) and film_gap.gap(*case) < exact("1/1000000") for case in inside)
        and not film_gap.applies(quantity("5 mm"), quantity("450 K"), liquid, steam)
        and not film_gap.applies(quantity("2 mm"), hot, liquid, steam)
        and not film_gap.applies(quantity("10 mm"), hot, liquid, steam)
    )


@theorem
def times_are_held_to_the_raw_steps_at_the_edges_and_refused_outside():
    """Boiling from 9.8 mm to 3 mm, and from 3.89 capillary lengths to 1.001, differs from the raw
    steps by under a five-thousandth. A reversed pair, a last radius below one capillary length,
    and a plate below the point are outside the range."""
    plate, steam, liquid = quantity("473.15 K"), _STEAM[0], boiling_water
    first, last = quantity("9.8 mm"), quantity("3 mm")
    reach = _surfaces.capillary_length(liquid.tension, liquid.density)
    widest = (reach * exact("3.89"), reach * exact("1.001"), plate, liquid, steam)
    return (
        shrinking_time.applies(first, last, plate, liquid, steam)
        and shrinking_time.applies(*widest)
        and shrinking_time.gap(*widest) < exact("1/5000")
        and not shrinking_time.applies(last, first, plate, liquid, steam)
        and not shrinking_time.applies(first, quantity("2 mm"), plate, liquid, steam)
        and not shrinking_time.applies(first, last, quantity("450 K"), liquid, steam)
    )


@theorem
def nonsense_is_refused_with_a_message_and_not_a_bare_error():
    """A plate whose mean with the boiling point is not in the table, a puddle of no radius, a plate
    below the boiling point, and a gap of no size are refused, or out of range without an error."""
    plate, steam, liquid = quantity("573.15 K"), _STEAM[1], boiling_water
    refused = 0
    for call in (
        lambda: steam_in_the_gap(quantity("500 K"), liquid),
        lambda: film_gap(quantity("0 mm"), plate, liquid, steam),
        lambda: film_gap(quantity("5 mm"), quantity("300 K"), liquid, steam),
        lambda: _solve_the_gap(quantity("5 mm"), quantity("300 K"), liquid, steam),
        lambda: _solve_the_gap(quantity("-5 mm"), plate, liquid, steam),
    ):
        try:
            call()
        except ChemError:
            refused += 1
    return (
        refused == 5
        and not leidenfrost_gap.applies(quantity("1 um"), quantity("0 mm"), plate, liquid, steam)
        and not leidenfrost_gap.applies(
            quantity("1 um"), quantity("5 mm"), quantity("300 K"), liquid, steam
        )
    )
