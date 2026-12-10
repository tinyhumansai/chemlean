"""Heat on the move: conduction, cooling, expansion, radiation, and the churning of a warmed layer.

Heat flows down a temperature slope at a rate set by the conductivity of what it crosses (Fourier).
Where it piles up, the temperature changes as the heat equation says. A warm body also swells,
glows, and cools towards its surroundings. A fluid warmed from below starts to churn once the
Rayleigh number passes a published value. Heat never moves by itself from cold to hot.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_calculus = use("calculus")
_matter = use("matter")
_simulation = use("simulation")
_solids = use("solids")
_statistical = use("statistical_mechanics")
_thermodynamics = use("thermodynamics")

_R, _sigma = _constants.gas_constant, _constants.stefan_boltzmann

# Pure metals, near 300 K. Conductivity is from Wikipedia, "Thermal conductivities of the
# elements" (Lange's Handbook, 300 K). Resistivity is from Wikipedia, "Electrical resistivities of
# the elements (data page)", 300 K column.
_conductivity = {
    "copper": quantity("401 W m^-1 K^-1"),
    "aluminium": quantity("237 W m^-1 K^-1"),
    "silver": quantity("429 W m^-1 K^-1"),
    "gold": quantity("318 W m^-1 K^-1"),
    "iron": quantity("80.4 W m^-1 K^-1"),
}
_resistivity = {
    "copper": quantity("17.25 nohm m"),
    "aluminium": quantity("27.33 nohm m"),
    "silver": quantity("16.29 nohm m"),
    "gold": quantity("22.71 nohm m"),
    "iron": quantity("99.8 nohm m"),
}


def _thick(flux, conductivity, thickness, hot, cold):
    """The slab is at least a micrometre thick: in a thinner film heat can fly across unhindered."""
    return thickness >= quantity("1 um")


@law(when=_thick)
def fourier(flux, conductivity, thickness, hot, cold):
    """Heat flows from hot to cold, per area, as conductivity times temperature drop per length."""
    return flux == conductivity * (hot - cold) / thickness


def entropy_made(flux, hot, cold):
    """The entropy that a steady flow of heat makes each second in each square metre of a slab."""
    return flux / cold - flux / hot


def resistance(thickness, conductivity):
    """How much a layer holds back heat: its thickness over its conductivity, for a unit of area."""
    return thickness / conductivity


def layered_flux(layers, hot, cold):
    """The steady heat flow per area through layers in a row, each as (thickness, conductivity)."""
    return (hot - cold) / sum(resistance(d, k) for d, k in layers)


def temperatures_between(layers, hot, cold):
    """The temperature at each face of the layers, from the hot side to the cold."""
    flux, here = layered_flux(layers, hot, cold), hot
    faces = [hot]
    for d, k in layers:
        here = here - flux * resistance(d, k)
        faces.append(here)
    return faces


@law
def steady_layers(flux, layers, faces):
    """In steady flow the same heat crosses every layer, and each one obeys Fourier's law."""
    return all(
        faces[i] - faces[i + 1] == flux * resistance(d, k) for i, (d, k) in enumerate(layers)
    )


def diffusivity(conductivity, density, heat_capacity):
    """How fast a temperature spreads: conductivity over density times heat per mass and degree."""
    return conductivity / (density * heat_capacity)


@law
def heat_equation(temperature, diffusivity_, place, time):
    """Where a slope of temperature bends, the temperature changes: T_t = D T_xx.

    `temperature` takes a place and a time. This comes from Fourier's law and the conservation of heat.
    """
    x, t = _calculus.variables(place, time, order=2)
    found = temperature(x, t)
    change = _calculus.derivative(found, 1).value
    return agrees(change, diffusivity_ * _calculus.derivative(found, 0, 0).value)


def hump(amplitude, length, diffusivity_):
    """One smooth hump on a rod with both ends held at 0, as it fades: a solution of the heat equation."""

    def temperature(x, t):
        fade = _calculus.exponential(-(pi**2) * diffusivity_ * t / length**2)
        return amplitude * _calculus.sine(pi * x / length) * fade

    return temperature


_CELLS = 21


def _let_a_rod_cool(amplitude, length, diffusivity_, time):
    """Cut a rod into 21 cells that pass heat to their neighbours, and follow them in small steps.

    Both ends are held at 0. The rod starts as a hump, and the temperature of the middle cell is
    read after the time. No cell knows anything but its two neighbours.
    """
    share = diffusivity_ / (length / _CELLS) ** 2

    def rule(state):
        ghosts = (-state[0], *state, -state[-1])
        return tuple(share * (ghosts[i] - 2 * ghosts[i + 1] + ghosts[i + 2]) for i in range(_CELLS))

    start = [amplitude * middle(sin(pi * (2 * i + 1) / (2 * _CELLS))) for i in range(_CELLS)]
    count = 2 + int(middle(2 * time * share).value)
    return _simulation.follow(rule, start, time / count, count)[-1][_CELLS // 2]


@reduction(
    of=_let_a_rod_cool,
    tried=[
        (quantity("1 K"), quantity("1 m"), quantity("1e-4 m^2/s"), quantity("1000 s")),
        (quantity("30 K"), quantity("0.2 m"), quantity("4e-5 m^2/s"), quantity("300 s")),
    ],
    within=exact("0.01"),
)
def rod_middle(amplitude, length, diffusivity_, time):
    """A rod that starts as one smooth hump keeps its shape and fades by e^(-pi^2 D t / L^2).

    Approximate: the cells make the raw rod fade a little slower than the smooth one.
    """
    return amplitude * exp(-(pi**2) * diffusivity_ * time / length**2)


def _near(now, start, surroundings, time_constant, elapsed):
    """The body is within a thirtieth of its surroundings' absolute temperature of them."""
    return abs(start - surroundings) * 30 <= surroundings


@law(when=_near)
def newton_cooling(now, start, surroundings, time_constant, elapsed):
    """A body's temperature difference from its surroundings fades as e^(-t / tau) (Newton).

    Approximate: it takes a loss of heat in proportion to the difference, which radiation only is
    for small ones.
    """
    return agrees(now - surroundings, (start - surroundings) * exp(-elapsed / time_constant))


def _let_a_lump_glow(start, surroundings, capacity, area, emissivity, time):
    """A lump loses heat only by glowing, at e * sigma * A * (T^4 - T_s^4), and gains none back.

    It is followed in 200 steps, and its temperature above the surroundings is read at the end.
    """

    def rule(state):
        (heat,) = state
        return ((-emissivity * _sigma * area * (heat**4 - surroundings**4) / capacity),)

    steps = 200
    return _simulation.follow(rule, [start], time / steps, steps)[-1][0] - surroundings


def _close(start, surroundings, capacity, area, emissivity, time):
    """The lump is within a thirtieth of its surroundings' absolute temperature of them."""
    return abs(start - surroundings) * 30 <= surroundings


@reduction(
    of=_let_a_lump_glow,
    when=_close,
    tried=[
        (
            quantity("310 K"),
            quantity("300 K"),
            quantity("100 J/K"),
            quantity("0.02 m^2"),
            exact("0.9"),
            quantity("600 s"),
        ),
        (
            quantity("296 K"),
            quantity("300 K"),
            quantity("500 J/K"),
            quantity("0.05 m^2"),
            exact("0.5"),
            quantity("5000 s"),
        ),
    ],
    within=exact("0.05"),
)
def glowing_lump(start, surroundings, capacity, area, emissivity, time):
    """A lump that glows towards its surroundings follows Newton's law, with 4 e sigma A T^3 / C.

    Approximate: the rate of cooling is taken at the temperature of the surroundings, so the
    lump cools a little faster than that.
    """
    rate = 4 * emissivity * _sigma * area * surroundings**3 / capacity
    return (start - surroundings) * exp(-rate * time)


def _modest(change, length, coefficient, temperature_change):
    """The temperature changes by at most 30 K: a metal's coefficient then moves by under 5%."""
    return abs(temperature_change) <= quantity("30 K")


@law(when=_modest)
def linear_expansion(change, length, coefficient, temperature_change):
    """A rod grows in proportion to its length and to the temperature change: dL = a L dT.

    Approximate: to 5%, as the coefficient itself changes with temperature.
    """
    predicted = coefficient * length * temperature_change
    return abs(change - predicted) <= abs(predicted) / 20


def _same_colour(emissivity, emitted, absorptivity, absorbed):
    """Both are for the same wavelength of light (and the same direction and polarization)."""
    return emitted == absorbed


@law(when=_same_colour)
def kirchhoff(emissivity, emitted, absorptivity, absorbed):
    """A surface gives off as large a share of the black-body glow as it absorbs of light (Kirchhoff)."""
    return emissivity == absorptivity


def net_heat_gained(emissivity, absorptivity, area, temperature):
    """Heat per second that a body takes from a black enclosure at its own temperature."""
    return (absorptivity - emissivity) * _sigma * area * temperature**4


_gold, _copper, _water = None, None, None


def rayleigh(gap, drop, expansion, viscosity, diffusivity_):
    """How strongly buoyancy drives a layer compared with what holds it back."""
    return _constants.standard_gravity * expansion * drop * gap**3 / (viscosity * diffusivity_)


_CRITICAL = exact("1708")


def _wide_and_warmed_below(churning, gap, width, drop, expansion, viscosity, diffusivity_):
    """The layer is warmer below, and at least ten times wider than deep, so its sides hardly matter."""
    return drop > 0 * drop and width >= 10 * gap


@law(when=_wide_and_warmed_below)
def convection_onset(churning, gap, width, drop, expansion, viscosity, diffusivity_):
    """Between two flat plates a fluid churns exactly when the Rayleigh number is above 1708.

    This is a published number for plates that hold the fluid in place at both faces (Koschmieder).
    """
    return churning == (rayleigh(gap, drop, expansion, viscosity, diffusivity_) > _CRITICAL)


# Water from Wikipedia, "Water (data page)", table of liquid water at 20 C and 25 C.
_water_20 = {
    "expansion": quantity("0.209e-3 K^-1"),
    "viscosity": quantity("1001e-6 Pa s") / quantity("0.9982 kg/L"),
    "diffusivity": quantity("0.5984 W m^-1 K^-1")
    / (quantity("0.9982 kg/L") * quantity("4.183 J g^-1 K^-1")),
}


@theorem
def a_slab_of_copper_passes_400_kilowatts_per_square_metre():
    """A centimetre of copper with a drop of 10 K. Conductivity: Lange's Handbook, 300 K."""
    k, d = _conductivity["copper"], quantity("1 cm")
    drop = quantity("10 K")
    flux = quantity("401000 W/m^2")
    return (
        fourier(flux, k, d, quantity("310 K"), quantity("300 K"))
        and not fourier(2 * flux, k, d, quantity("310 K"), quantity("300 K"))
        and not fourier(-flux, k, d, quantity("310 K"), quantity("300 K"))
        and drop * k / d == flux
    )


@theorem
def a_film_of_a_few_atoms_is_outside_fourier():
    return not fourier.applies(
        quantity("1 W/m^2"),
        quantity("1 W/m/K"),
        quantity("2 nm"),
        quantity("301 K"),
        quantity("300 K"),
    ) and fourier.applies(
        quantity("1 W/m^2"),
        quantity("1 W/m/K"),
        quantity("1 um"),
        quantity("301 K"),
        quantity("300 K"),
    )


@theorem
def heat_never_flows_from_cold_to_hot():
    """Fourier's flow makes entropy, as the second law needs. The reverse flow would destroy it."""
    k, d = _conductivity["aluminium"], quantity("5 mm")
    hot, cold = quantity("350 K"), quantity("290 K")
    flux = k * (hot - cold) / d
    made = entropy_made(flux, hot, cold)
    heat = flux * quantity("1 m^2 s")
    return (
        made > 0 * made
        and _thermodynamics.second_law(-heat / hot, heat / cold)
        and not _thermodynamics.second_law(heat / hot, -heat / cold)
        and not fourier(-flux, k, d, hot, cold)
    )


@theorem
def metals_carry_heat_with_the_electrons_that_carry_charge():
    """Wiedemann and Franz: k * rho / T is the same for all metals, (pi^2/3) (k_B / e)^2.

    Measured conductivity and resistivity are from two tables (see above). The law holds only
    to about 12% for these metals, and the largest gaps are aluminium and iron.
    """
    lorenz = pi**2 / 3 * (_constants.boltzmann / _constants.elementary_charge) ** 2
    room = quantity("300 K")
    ratios = [_conductivity[m] * _resistivity[m] / room / lorenz for m in _conductivity]
    twice, third = 2 * lorenz, lorenz / 3
    return all(abs(r - 1) < exact("0.12") for r in ratios) and not any(
        abs(_conductivity[m] * _resistivity[m] / room / x - 1) < exact("0.12")
        for m in _conductivity
        for x in (twice, third)
    )


@theorem
def two_layers_hold_back_heat_in_a_row_and_not_side_by_side():
    layers = [
        (quantity("5 mm"), _conductivity["copper"]),
        (quantity("5 mm"), _conductivity["iron"]),
    ]
    hot, cold = quantity("400 K"), quantity("300 K")
    flux = layered_flux(layers, hot, cold)
    faces = temperatures_between(layers, hot, cold)
    backwards = temperatures_between(layers[::-1], hot, cold)
    wrong_flux = (
        (hot - cold) * (_conductivity["copper"] + _conductivity["iron"]) / quantity("10 mm")
    )
    return (
        steady_layers(flux, layers, faces)
        and faces[-1] == cold
        and layered_flux(layers[::-1], hot, cold) == flux
        and faces[1] != backwards[1]
        and faces[1] > quantity("380 K")
        and not steady_layers(wrong_flux, layers, faces)
        and flux < _conductivity["iron"] * (hot - cold) / layers[0][0]
    )


@theorem
def diffusivity_of_copper_and_water_agree_with_laser_flash_measurements():
    """Measured: copper 111 mm^2/s and water 0.143 mm^2/s, both at 25 C, by the laser flash method.

    These are from Wikipedia, "Thermal diffusivity" (Casalegno 2010; Blumm and Lindemann). They are
    not worked out from conductivity. Copper is here taken from its crystal and Dulong-Petit, so
    it is only to 5%. Water is from the one table "Water (data page)", at 25 C.
    """
    density = _solids.crystal_density(Cu, _solids.face_centred, quantity("3.597e-10 m"))
    capacity = 3 * _R / _matter.molar_mass(Cu)
    copper = diffusivity(_conductivity["copper"], density, capacity)
    water = diffusivity(
        quantity("0.6072 W m^-1 K^-1"),
        quantity("1 kg") / quantity("1.0029 L"),
        quantity("4.183 J g^-1 K^-1"),
    )
    return (
        abs(copper / quantity("111 mm^2/s") - 1) < exact("0.05")
        and abs(water / quantity("0.143 mm^2/s") - 1) < exact("0.03")
        and not abs(2 * copper / quantity("111 mm^2/s") - 1) < exact("0.3")
    )


@theorem
def a_rod_that_starts_as_a_hump_keeps_its_shape_as_it_fades():
    rate = quantity("1e-4 m^2/s")
    length = quantity("1 m")

    def holds(place, time):
        return heat_equation(
            hump(quantity("5 K"), length, rate), rate, quantity(place), quantity(time)
        )

    wrong = hump(quantity("5 K"), length, 2 * rate)
    return all(holds(x, t) for x in ("0.2 m", "0.5 m") for t in ("10 s", "2000 s")) and not (
        heat_equation(wrong, rate, quantity("0.5 m"), quantity("2000 s"))
    )


@theorem
def a_rod_of_cells_fades_as_the_smooth_solution_does():
    """The reduction was tried on two rods when the file was checked. Here is one more, further."""
    case = (quantity("2 K"), quantity("0.5 m"), quantity("2e-5 m^2/s"), quantity("800 s"))
    return rod_middle.gap(*case) < exact("0.01") and rod_middle(*case) < quantity("2 K") * exact(
        "0.2"
    )


@theorem
def a_warm_lump_cools_as_newton_says_and_not_far_from_it_only():
    """Near its surroundings a glowing lump follows the exponential. Far above them it does not."""
    near = (
        quantity("305 K"),
        quantity("300 K"),
        quantity("100 J/K"),
        quantity("0.02 m^2"),
        exact("0.9"),
        quantity("500 s"),
    )
    far = (
        quantity("500 K"),
        quantity("300 K"),
        quantity("100 J/K"),
        quantity("0.02 m^2"),
        exact("0.9"),
        quantity("500 s"),
    )
    tau = quantity("100 J/K") / (
        4 * exact("0.9") * _sigma * quantity("0.02 m^2") * quantity("300 K") ** 3
    )
    now = quantity("300 K") + glowing_lump(*near)
    return (
        glowing_lump.applies(*near)
        and not glowing_lump.applies(*far)
        and glowing_lump.gap(*far) > exact("0.5")
        and newton_cooling(now, quantity("305 K"), quantity("300 K"), tau, quantity("500 s"))
        and not newton_cooling(
            now, quantity("305 K"), quantity("300 K"), tau / 2, quantity("500 s")
        )
        and not newton_cooling.applies(
            quantity("400 K"), quantity("500 K"), quantity("300 K"), tau, quantity("1 s")
        )
    )


@theorem
def metals_shrink_from_293_k_to_273_k_as_their_coefficients_say():
    """Measured contraction (L293 - L273) / L293 and the coefficient at 293 K, in NBS Monograph 29.

    These are from table 2.1 of Corruccini and Gniewek (1961), https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nbsmonograph29.pdf.
    The coefficient there comes from the same data, so this does not tell the two apart fully.
    """
    drop = quantity("-20 K")
    metals = [("33e-5", "16.7e-6 K^-1"), ("45e-5", "23.0e-6 K^-1"), ("27.8e-5", "14.1e-6 K^-1")]
    length = quantity("1 m")
    return all(
        linear_expansion(-quantity(change) * length, length, quantity(a), drop)
        and not linear_expansion(-2 * quantity(change) * length, length, quantity(a), drop)
        for change, a in metals
    )


@theorem
def aluminium_cooled_to_80_k_is_beyond_a_steady_coefficient():
    """Measured: aluminium shrinks by 391e-5 of its length from 293 K to 80 K (NBS Monograph 29).

    A coefficient of 23.0e-6 per kelvin at 293 K would give 490e-5, 25% too much.
    """
    length, drop, a = quantity("1 m"), quantity("-213 K"), quantity("23.0e-6 K^-1")
    shrink = -quantity("391e-5") * length
    return not linear_expansion.applies(shrink, length, a, drop) and abs(
        shrink / (a * length * drop) - 1
    ) > exact("0.2")


@theorem
def a_surface_that_absorbs_less_than_it_gives_off_would_warm_by_itself():
    """Kirchhoff's law follows from the second law, with the black enclosure of `statistical_mechanics`.

    In a black enclosure all at one temperature, a body that takes in more than it gives off would
    warm above the enclosure, so heat would flow from cold to hot.
    """
    area, temperature = quantity("1 m^2"), quantity("300 K")
    black = _sigma * area * temperature**4
    color = quantity("500 nm")
    plain = net_heat_gained(exact("0.8"), exact("0.8"), area, temperature)
    greedy = net_heat_gained(exact("0.5"), exact("0.9"), area, temperature)
    warmer = temperature + quantity("1 K")
    heat = greedy * quantity("1 s")
    return (
        _statistical.stefan_boltzmann(black, area, temperature)
        and kirchhoff(exact("0.8"), color, exact("0.8"), color)
        and not kirchhoff(exact("0.5"), color, exact("0.9"), color)
        and not kirchhoff.applies(exact("0.8"), color, exact("0.3"), quantity("10 um"))
        and plain == 0 * plain
        and greedy > 0 * greedy
        and not _thermodynamics.second_law(-heat / temperature, heat / warmer)
    )


@theorem
def a_centimetre_of_water_churns_when_the_bottom_is_a_tenth_of_a_degree_warmer():
    """Water at 20 C (Wikipedia, "Water (data page)"): the onset is at 1708, here at a drop of 0.12 K."""
    water = _water_20
    gap, wide = quantity("1 cm"), quantity("20 cm")

    def case(drop, churning):
        return (
            churning,
            gap,
            wide,
            quantity(drop),
            water["expansion"],
            water["viscosity"],
            water["diffusivity"],
        )

    return (
        convection_onset(*case("0.11 K", False))
        and convection_onset(*case("0.13 K", True))
        and not convection_onset(*case("0.13 K", False))
        and abs(
            rayleigh(
                gap,
                quantity("0.12 K"),
                water["expansion"],
                water["viscosity"],
                water["diffusivity"],
            )
            / _CRITICAL
            - 1
        )
        < exact("0.02")
    )


@theorem
def the_onset_depends_on_depth_cubed_and_needs_a_wide_layer():
    water = _water_20
    one, two = quantity("1 cm"), quantity("2 cm")
    drop = quantity("0.1 K")
    ra = lambda gap: rayleigh(
        gap, drop, water["expansion"], water["viscosity"], water["diffusivity"]
    )
    return (
        ra(two) == 8 * ra(one)
        and not convection_onset.applies(
            True, one, one, drop, water["expansion"], water["viscosity"], water["diffusivity"]
        )
        and not convection_onset.applies(
            True, one, 20 * one, -drop, water["expansion"], water["viscosity"], water["diffusivity"]
        )
    )
