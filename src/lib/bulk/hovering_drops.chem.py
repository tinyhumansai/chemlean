"""Hovering drops: a puddle of water floating on its own steam over a plate far above boiling.

A plate much hotter than the boiling point turns the bottom of a drop to steam at once. The steam
cannot leave fast, so its pressure holds the drop up, and the thin layer between plate and drop
slows the heat that reaches the liquid. The drop lasts for minutes, and longer than on a plate at
150 C (Leidenfrost, 1756). A puddle wider than the capillary length is held up by the balance of its
weight, the flow of steam in the gap (lubrication), and the heat conducted through it. That gives
the gap and the time that the puddle lasts (Biance, Clanet, and Quere, Phys. Fluids 15, 1632, 2003).
Their gap is flat. The real one is a bubble with a thin neck, so the numbers are of the right size.
"""

from chemlean import *

_heat_flow = use("heat_flow")
_phases = use("phases")
_surfaces = use("surfaces")
_g = use("constants").standard_gravity

# Water at its boiling point and one atmosphere: the saturation line of the NIST Chemistry WebBook,
# fluid properties of water (https://webbook.nist.gov/chemistry/fluid/, ID C7732185), read to
# 101.325 kPa: 958.4 kg/m^3, 58.92 mN/m, 2256.4 kJ/kg. The Leidenfrost point is that of water on
# polished aluminium, nickel, or silver, 170 C (degassed 178 C) "within a +-15 C band", in
# Bernardin and Mudawar, J. Heat Transfer 121, 894 (1999), Table 5 and text. The band is taken as
# the bound, so the standard uncertainty is 5 K. Copper and rough plates have higher points.
_POINT = measured("443.15(500) K", "Bernardin and Mudawar 1999, Table 5: 170 C, a band of 15 C")
boiling_water = thing(
    "water at its boiling point on a smooth plate",
    boils=quantity("373.15 K"),
    density=quantity("958.4 kg/m^3"),
    tension=quantity("58.92 mN/m"),
    heat=quantity("2256.4 kJ/kg"),
    point=_POINT,
)


def _is(value, unit):
    """Whether this is a quantity of that unit's kind."""
    return isinstance(value, Quantity) and value.dimension == quantity(f"1 {unit}").dimension


def _has(thing_, **units):
    """Whether this thing has each named property, as a quantity of that unit's kind."""
    try:
        return all(_is(getattr(thing_, name), unit) for name, unit in units.items())
    except (AttributeError, ChemError):
        return False


_LIQUID = {"boils": "K", "density": "kg/m^3", "tension": "N/m", "heat": "J/kg", "point": "K"}
_STEAM_KINDS = {
    "mean": "K",
    "density": "kg/m^3",
    "heat_capacity": "J/kg/K",
    "viscosity": "Pa s",
    "conductivity": "W/m/K",
}


def _well_formed(radius, plate, liquid, steam):
    """Whether the arguments are a length, a temperature, a liquid, and steam."""
    return (
        _is(radius, "m")
        and _is(plate, "K")
        and _has(liquid, **_LIQUID)
        and _has(steam, **_STEAM_KINDS)
    )


def _refuse_unless_well_formed(radius, plate, liquid, steam):
    """Raise ChemError that says what is expected, unless the arguments are well formed."""
    if not _well_formed(radius, plate, liquid, steam):
        raise ChemError(
            "give a radius in m, a plate temperature in K, a liquid with boils, density, tension, "
            f"heat and point, and steam with mean, density, heat_capacity, viscosity and "
            f"conductivity, not {radius!r}, {plate!r}, {liquid!r}, {steam!r}"
        )


def _steam(*row):
    names = ("mean", "density", "heat_capacity", "viscosity", "conductivity")
    known = {name: quantity(value) for name, value in zip(names, row, strict=True)}
    return thing("steam at one atmosphere", **known)


# Steam at one atmosphere, the isobar of the same NIST source: temperature, density, specific heat,
# viscosity, and thermal conductivity.
_STEAM = (
    _steam("423.15 K", "0.52326 kg/m^3", "1.9856 kJ/kg/K", "14.192 uPa s", "0.028848 W/m/K"),
    _steam("473.15 K", "0.46645 kg/m^3", "1.9759 kJ/kg/K", "16.204 uPa s", "0.033439 W/m/K"),
    _steam("523.15 K", "0.42113 kg/m^3", "1.9896 kJ/kg/K", "18.249 uPa s", "0.038343 W/m/K"),
)


def steam_in_the_gap(plate, liquid):
    """The steam in the gap, at the mean of the plate and the boiling point of the liquid.

    For water the plate must be at 473.15, 573.15, or 673.15 K, as the table has no other rows.
    """
    if not _is(plate, "K") or not _has(liquid, boils="K"):
        raise ChemError(f"give a plate temperature in K and a liquid with boils, not {plate!r}")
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
    if not _has(liquid, tension="N/m", density="kg/m^3"):
        raise ChemError(f"give a liquid with tension and density, not {liquid!r}")
    return 2 * _surfaces.capillary_length(liquid.tension, liquid.density)


def _heat_per_mass(plate, liquid, steam):
    """The heat to turn liquid at the boiling point to steam at the mean of the film: the latent
    heat, and half the warming of the steam above the boiling point."""
    return liquid.heat + steam.heat_capacity * (plate - liquid.boils) / 2


def _pressure_to_push_out(gap, radius, plate, liquid, steam):
    """The pressure that pushes steam out of a flat gap, added up in six rings from the middle.

    The steam that leaves a radius is what the heat through the gap boiled inside it, and it flows
    between plates (lubrication): pressure gradient = 12 viscosity flow per width / gap^3.
    """
    flux = steam.conductivity * (plate - liquid.boils) / gap / _heat_per_mass(plate, liquid, steam)
    width = radius / 6
    drop = 0 * steam.viscosity * flux * radius * width / (steam.density * gap**3)
    for ring in range(6):
        flow = flux * (ring + exact("1/2")) * width / (2 * steam.density)
        drop += 12 * steam.viscosity * flow / gap**3 * width
    return drop


def _solve_the_gap(radius, plate, liquid, steam):
    """Find the gap where the steam's pressure is density g thickness, by halving 30 times."""
    _refuse_unless_well_formed(radius, plate, liquid, steam)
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

    The point is the highest that the measurement allows. 3.95 is the largest puddle, where steam
    breaks through (Snoeijer, Brunet, and Eggers, Phys. Rev. E 79, 036307, 2009); Burton et al.
    (arXiv:1202.2157) measured the largest water drops to within 4% of it.
    """
    if not _well_formed(radius, plate, liquid, steam):
        return False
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
    bubble with a thin neck (Burton et al., see the theorems). It holds from one capillary length
    to 3.95 of them, above the highest Leidenfrost point measured, and is refused elsewhere.
    """
    _refuse_unless_well_formed(radius, plate, liquid, steam)
    return _gap_by_formula(radius, plate, liquid, steam)


def _let_the_puddle_shrink(first, last, plate, liquid, steam):
    """Boil a puddle from radius `first` to `last` in 40 steps of radius.

    Each step takes the gap from `_solve_the_gap`, and its liquid, pi h R^2 less what is left,
    over the rate of boiling at the middle of the step.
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
    boiling)), with the gap of the first radius: the square root of the radius falls in a straight
    line. The range is that of `film_gap`, at both radii. Approximate: the raw sum takes 40 steps,
    and the gap to it is at most 4.9e-5; with 80 and 160 steps, 1.2e-5 and 3.0e-6.
    """
    _refuse_unless_well_formed(first, plate, liquid, steam)
    _refuse_unless_well_formed(last, plate, liquid, steam)
    gap = film_gap(first, plate, liquid, steam)
    heat = _heat_per_mass(plate, liquid, steam)
    drive = steam.conductivity * (plate - liquid.boils)
    scale = 4 * liquid.density * heat * puddle_thickness(liquid)
    return scale * gap * (1 - sqrt(last / first)) / drive


def _film_steam(plate, liquid, steam):
    """Whether this is the steam at the mean of the plate and the boiling point."""
    return abs(steam.mean - (plate + liquid.boils) / 2) < quantity("0.01 K")


def _a_hovering_gap(gap, radius, plate, liquid, steam):
    """The plate is above the Leidenfrost point, and the puddle is between 1 and 3.95 capillary
    lengths wide, with a gap under a tenth of its thickness, as for `film_gap`, and the steam is
    that at the mean of the plate and the boiling point."""
    return _hovering_puddle(radius, plate, liquid, steam) and _film_steam(plate, liquid, steam)


def _a_hovering_time(time, first, last, plate, liquid, steam):
    """The puddle floats at both radii, as for `film_gap`, the last radius is the smaller, and the
    steam is that at the mean of the plate and the boiling point."""
    return _shrinking_puddle(first, last, plate, liquid, steam) and _film_steam(
        plate, liquid, steam
    )


@law(when=_a_hovering_gap)
def leidenfrost_gap(gap, radius, plate, liquid, steam):
    """Weight, flow of steam in the gap, and conduction through it fix the gap of a puddle, as
    `film_gap` says, with its range."""
    return agrees(gap, film_gap(radius, plate, liquid, steam))


@law(when=_a_hovering_time)
def leidenfrost_lifetime(time, first, last, plate, liquid, steam):
    """A puddle on its own steam shrinks from one radius to another in the time of `shrinking_time`.

    The gap grows as the 1/4 power of the excess over boiling, so the time falls as its -3/4 power.
    """
    return agrees(time, shrinking_time(first, last, plate, liquid, steam))


@law
def leidenfrost_effect(floats, plate, liquid):
    """A drop floats on its own steam if the plate is above the Leidenfrost point of the liquid,
    and spreads and boils away at once if not.

    Approximate: the point is that measured for water on a smooth plate of aluminium, nickel, or
    silver, 170 C within a band of 15 C. Between 155 C and 185 C nothing is claimed: asked there,
    it raises an error and does not answer. Other plates differ: Li et al. floated drops from about
    160 C on theirs.
    """
    if not isinstance(floats, bool) or not _is(plate, "K") or not _has(liquid, point="K"):
        raise ChemError("say True or False, a plate in K, and a liquid with a point")
    return floats == (plate > liquid.point)


# Li et al., arXiv:2209.07784, section 3.1 (10.3 uL on flat aluminium): "a droplet lifetime of
# approximately 80 s (compared to less than 0.5 s at 150 C)", at 165 C. No uncertainty is given.
# This program's own reading: "approximately 80" is 80 rounded to the nearest 10 s, so within 5 s;
# 80(2) s has the bound 6 s, the nearest that `measured` writes. The claim below needs only 25 s.
# 0.5 s is an upper bound, so it is a quantity.
# Pacheco-Vazquez et al., arXiv:2107.00438: "for water tau(T_L) ~ 450 s" for 0.5 mL on
# aluminium at its Leidenfrost temperature, about 210 C, at 2200 m where water boils at 93 C, so not
# at one atmosphere. No uncertainty is given, and "~" says only the size. This program's own
# reading: 450 rounded to the nearest 50 s, so within 25 s; 450(8) s has the bound 24 s. The theorem
# below compares sizes only, to a factor of 1.5.
_hovering_at_165_c = measured("80(2) s", "Li et al., arXiv:2209.07784, section 3.1")
_most_at_150_c = quantity("0.5 s")
_half_a_millilitre = measured("450(8) s", "Pacheco-Vazquez et al., arXiv:2107.00438, tau(T_L)")
_water, _steam_table = boiling_water, _STEAM


@theorem
def a_plate_at_150_c_does_not_float_a_drop_and_one_at_250_c_does():
    """Water floats on smooth aluminium above 185 C at most (Bernardin and Mudawar, Table 5): not at
    150 C, but at 250 C. A drop that floats at 150 C, or sinks at 250 C, is false."""
    cold, hot = quantity("423.15 K"), quantity("523.15 K")
    return (
        leidenfrost_effect(False, cold, _water)
        and leidenfrost_effect(True, hot, _water)
        and not leidenfrost_effect(True, cold, _water)
        and not leidenfrost_effect(False, hot, _water)
    )


@theorem
def a_drop_at_165_c_lasts_fifty_times_longer_than_one_at_150_c():
    """Li et al. timed a 10 microlitre drop on flat aluminium: under 0.5 s at 150 C, about 80 s at
    165 C. A hotter plate keeps the drop far longer. Their plate floats drops from about 160 C, not
    170 C, so the point depends on the plate as well as the liquid. 165 C is inside the 15 C band
    of `leidenfrost_effect`, which claims nothing there and raises, so the 80 s does not
    contradict it."""
    silent = False
    try:
        leidenfrost_effect(True, quantity("438.15 K"), _water)
    except ChemError:
        silent = True
    return _hovering_at_165_c > 50 * _most_at_150_c and silent


@theorem
def the_gap_under_a_puddle_at_200_c_is_within_what_was_measured_under_drops():
    """A puddle of 5 mm radius at 473.15 K floats on about 85 micrometres of steam. Burton et al.
    (arXiv:1202.2157) measured 5 to 100 micrometres under water drops of their usual sizes. That is
    wide: it rules out only a gap twice as thick or a tenth of it."""
    radius, plate = quantity("5 mm"), quantity("473.15 K")
    steam = steam_in_the_gap(plate, _water)
    gap = film_gap(radius, plate, _water, steam)
    return (
        leidenfrost_gap(gap, radius, plate, _water, steam)
        and quantity("5 um") < gap < quantity("100 um")
        and not leidenfrost_gap(2 * gap, radius, plate, _water, steam)
        and not leidenfrost_gap(gap / 10, radius, plate, _water, steam)
    )


@theorem
def half_a_millilitre_boils_down_to_a_drop_in_about_the_measured_lifetime():
    """0.5 mL makes a puddle of 5.6 mm radius, which shrinks to one capillary length at 200 C in
    473 s. Pacheco-Vazquez et al. measured about 450 s in all, at 210 C and 2200 m. The model is 5%
    over though it leaves out the last 0.1 mL: of the right size, and not shown right. Twice or half
    the time fails. Down to half a capillary length the drop is no flat puddle, and the law does not
    say how long that takes."""
    plate = quantity("473.15 K")
    steam = steam_in_the_gap(plate, _water)
    radius = sqrt(quantity("0.5 mL") / (pi * puddle_thickness(_water)))
    last = exact("1.001") * _surfaces.capillary_length(_water.tension, _water.density)
    time = shrinking_time(radius, last, plate, _water, steam)
    return (
        leidenfrost_lifetime(time, radius, last, plate, _water, steam)
        and 2 * _half_a_millilitre < 3 * time
        and 2 * time < 3 * _half_a_millilitre
        and not leidenfrost_lifetime(2 * time, radius, last, plate, _water, steam)
        and not leidenfrost_lifetime(time / 2, radius, last, plate, _water, steam)
        and not leidenfrost_lifetime.applies(time, radius, last / 2, plate, _water, steam)
    )


# Enthalpy of steam on the same NIST isobar (0.101325 MPa), kJ/kg: at 373.15 K and at the means of
# the film for plates at 473.15, 573.15, and 673.15 K. These are computed from the IAPWS-95
# equation of state, not measured, so they are plain quantities.
_ENTHALPY_AT_BOILING = quantity("2675.6 kJ/kg")
_ENTHALPY = (quantity("2776.5 kJ/kg"), quantity("2875.4 kJ/kg"), quantity("2974.5 kJ/kg"))


@theorem
def the_sensible_heat_of_the_steam_adds_to_the_latent_heat_as_the_tables_enthalpy_does():
    """Turning boiling water to steam at the mean of the film takes the latent heat and the warming
    of the steam from 373.15 K to that mean. NIST's enthalpy of steam rises by 100.9, 199.8, and
    298.9 kJ/kg for plates at 473.15, 573.15, and 673.15 K, and `cp (T - boiling) / 2` gives 99.3,
    197.6, and 298.4 kJ/kg: within 2%, as the specific heat varies a little over the range. With
    the sign reversed the heat would fall by that much instead, which fails."""
    ok = True
    for plate, steam, enthalpy in zip(
        (quantity("473.15 K"), quantity("573.15 K"), quantity("673.15 K")),
        _steam_table,
        _ENTHALPY,
        strict=True,
    ):
        sensible = _heat_per_mass(plate, _water, steam) - _water.heat
        table = enthalpy - _ENTHALPY_AT_BOILING
        ok = ok and abs(sensible - table) < table / 50
        ok = ok and not abs(-sensible - table) < table / 50
    return ok


@theorem
def the_gap_is_thick_enough_for_fourier_and_the_heat_of_boiling_is_the_tables():
    """Fourier's law holds in the gap of 85 micrometres and not in half a micrometre, where heat
    flies across. The table of `phases` gives water the boiling point used here and a heat of
    boiling of 2256.8 kJ/kg, 0.02% from the 2256.4 kJ/kg of NIST; a tenth more is refused."""
    radius, plate = quantity("5 mm"), quantity("473.15 K")
    steam = steam_in_the_gap(plate, _water)
    gap = film_gap(radius, plate, _water, steam)
    flux = steam.conductivity * (plate - _water.boils) / gap
    heat = _phases.points(water).boiling_heat / (mass(water) * quantity("1 g/mol"))
    fourier = _heat_flow.fourier
    return (
        fourier.applies(flux, steam.conductivity, gap, plate, _water.boils)
        and fourier(flux, steam.conductivity, gap, plate, _water.boils)
        and not fourier.applies(flux, steam.conductivity, quantity("0.5 um"), plate, _water.boils)
        and _phases.points(water).boils == _water.boils
        and abs(_water.heat - heat) < quantity("1 kJ/kg")
        and not abs(_water.heat - exact("1.1") * heat) < quantity("1 kJ/kg")
    )


@theorem
def ranges_are_tried_on_each_side_and_formulas_hold_just_inside_them():
    """The gap is held to the raw sum in 18 puddles just inside the edges (plates 1 K to 61 K above
    458.15 K, radii 1.001 to 1.051 and 3.899 to 3.949 capillary lengths), and the time at the widest
    range, to a five-thousandth. Steam of another mean than the film's is outside the law's range.
    A plate at 450 K, a puddle of 2 mm or 10 mm, a reversed pair, and a
    last radius under one capillary length are outside."""
    steam, hot, wide = _steam_table[1], quantity("573.15 K"), quantity("5 mm")
    reach = _surfaces.capillary_length(_water.tension, _water.density)
    inside = [
        (wide, quantity("459.15 K") + 12 * k * quantity("1 K"), _water, steam) for k in range(6)
    ]
    for k in range(6):
        near = exact(k) / 100 + exact("1/1000")
        inside += [
            (reach * (1 + near), hot, _water, steam),
            (reach * (exact("3.95") - near), hot, _water, steam),
        ]
    widest = (
        reach * exact("3.89"),
        reach * exact("1.001"),
        quantity("473.15 K"),
        _water,
        _steam_table[0],
    )
    return (
        all(film_gap.applies(*c) and film_gap.gap(*c) < exact("1/1000000") for c in inside)
        and shrinking_time.applies(*widest)
        and shrinking_time.gap(*widest) < exact("1/5000")
        and leidenfrost_gap.applies(quantity("1 um"), wide, hot, _water, steam)
        and not leidenfrost_gap.applies(quantity("1 um"), wide, quantity("473.15 K"), _water, steam)
        and not film_gap.applies(wide, quantity("450 K"), _water, steam)
        and not film_gap.applies(quantity("2 mm"), hot, _water, steam)
        and not film_gap.applies(quantity("10 mm"), hot, _water, steam)
        and not shrinking_time.applies(widest[1], widest[0], *widest[2:])
        and not shrinking_time.applies(widest[0], quantity("2 mm"), *widest[2:])
    )


@theorem
def nonsense_is_refused_with_a_message_and_not_a_bare_error():
    """A plate off the steam table, a puddle of no or negative radius, and a plate below the boiling
    point are refused with a message, or out of range without an error."""
    plate, steam = quantity("573.15 K"), _steam_table[1]
    refused = 0
    for call in (
        lambda: steam_in_the_gap(quantity("500 K"), _water),
        lambda: film_gap(quantity("0 mm"), plate, _water, steam),
        lambda: film_gap(quantity("5 mm"), quantity("300 K"), _water, steam),
        lambda: _solve_the_gap(quantity("-5 mm"), plate, _water, steam),
    ):
        try:
            call()
        except ChemError:
            refused += 1
    return refused == 4 and not leidenfrost_gap.applies(
        quantity("1 um"), 0 * plate, plate, _water, steam
    )
