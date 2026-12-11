"""Particles in a spinning cell: they sink, spread, and at last settle in a slope (Lamm, 1929).

In an ultracentrifuge, dissolved particles feel two things at once: the spin carries them outward
at a speed s w^2 r, and diffusion spreads them back. The equation of Lamm says how the amount
per volume changes. It has two famous limits. Fast sinking with little spreading gives a sharp
boundary that moves as r exp(s w^2 t). No change at all gives a slope of amount with radius, and
a ratio s / D that tells the mass (Svedberg, 1926).
"""

from chemlean import *

_constants = use("constants")
_R, _k = _constants.gas_constant, _constants.boltzmann
_N_A = _constants.avogadro
_calculus = use("calculus")
_diffusion = use("diffusion")
_fluids = use("fluids")
_statistical = use("statistical_mechanics")
_viscous = use("viscous_flow")

_ARAGON = (
    "S. Aragon and D. K. Hahn, Biophys. J. 91 (2006) 1591, Table 2 (specific volume, hydration), "
    "Table 3 (diffusion at 20 C), https://europepmc.org/api/getPdf?pmcid=PMC1544285"
)
_ERICKSON = (
    "H. P. Erickson, Biol. Proced. Online 11 (2009) 32, Table 4, "
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC3055910/"
)
_UBC = (
    "UBC CHEM 305 notes on sedimentation: hemoglobin s20,w = 4.31 S, "
    "https://groups.chem.ubc.ca/straus/C305_Sedimentation.pdf"
)
_LIBRE = (
    "LibreTexts BCHM 355/455 (Roosevelt University), Protein Purification, Table 1: hemoglobin "
    "4.5 S, 64.5 kDa, no source given, https://bio.libretexts.org/Courses/Roosevelt_University/"
    "BCHM_355_455_Biochemistry_(Roosevelt_University)/01%3A_Unit_1_-_Proteins/"
    "1.05%3A_Protein_Purification/1.5.01%3A_Protein_Purification"
)
_COLVIN = (
    "J. R. Colvin, Can. J. Chem. 30 (1952) 831 (The size and shape of lysozyme), "
    "https://cdnsciencepub.com/doi/pdf/10.1139/v52-100"
)


def _kind(x, unit):
    """Whether `x` is a quantity of the kind of `unit`. A plain number, text or True is not."""
    return isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension


def _need(unit, above_zero=(), **values):
    """Refuse a value that is not a quantity of the kind `unit`, or is not above zero if listed."""
    for name, x in values.items():
        if not _kind(x, unit):
            raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind: {x!r}")
        if name in above_zero and not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _inside(s, D, omega, a, b, count):
    """The cells are wide enough that sinking over one is under the spread over one."""
    return s * omega**2 * b * (b - a) / count < D


def _drift(s, omega):
    """The rate s w^2 at which a particle sinks, per unit of its radius."""
    return s * omega**2


# ---------------------------------------------------------------------------
# The equation of Lamm, and two exact solutions of it.


def _away_from_the_axis(density, s, D, omega, place, time):
    """The place is above zero: the equation divides by the radius."""
    return (
        callable(density)
        and _kind(s, "s")
        and _kind(D, "m^2/s")
        and _kind(omega, "s^-1")
        and _kind(place, "m")
        and _kind(time, "s")
        and place > 0 * place
        and D > 0 * D
    )


@law(when=_away_from_the_axis)
def lamm_equation(density, s, D, omega, place, time):
    """The amount per volume obeys c_t = (1/r) d/dr [ r (D c_r - s w^2 r c) ].

    `density` takes a radius and a time. Both the spreading and the sinking are there, and the
    amount in a ring between two radii changes only by what crosses its two edges.
    """
    x, t = _calculus.variables(place, time, order=2)
    found = density(x, t)
    change = _calculus.derivative(found, 1).value
    down = _calculus.derivative(found, 0).value
    curve = _calculus.derivative(found, 0, 0).value
    flux_part = D * (curve + down / place) - _drift(s, omega) * (2 * found.value + place * down)
    return agrees(change, flux_part)


def spreading_cloud(s, D, omega, start):
    """A cloud that sinks and spreads, an exact solution of Lamm's equation.

    In the frame that moves out with the spin, the radius is y = r exp(-s w^2 t) and the amount
    obeys flat diffusion with the time (1 - exp(-2 s w^2 t)) / (2 s w^2). A Gaussian of
    variance 2 D `start` at time 0 stays a Gaussian there, and so
    c = exp(-2 s w^2 t) exp(-y^2 / (4 D (tau + start))) / (tau + start).
    """
    _need("s", s=s, start=start, above_zero=("start",))
    _need("m^2/s", D=D, above_zero=("D",))
    _need("s^-1", omega=omega)
    sigma = _drift(s, omega)
    if not sigma > 0 * sigma:
        raise ChemError("the cloud needs s and the spin above zero; without them it only spreads")

    def density(r, t):
        # The calculus hands in series of its own for r and t, so only plain mistakes are refused.
        for name, x, unit in (("r", r, "m"), ("t", t, "s")):
            if (
                x is None
                or isinstance(x, str | int | bool)
                or (isinstance(x, Quantity) and not _kind(x, unit))
            ):
                raise ChemError(
                    f"the {name} must be a quantity in {unit} or a unit of its kind: {x!r}"
                )
        if isinstance(t, Quantity) and t < 0 * t:
            raise ChemError("the cloud is an exact solution for times from 0 on: give 0 s or more")
        shrink = _calculus.exponential(-2 * sigma * t)
        tau = (1 - shrink) / (2 * sigma) + start
        return shrink * _calculus.exponential(-(r**2) * shrink / (4 * D * tau)) / tau

    return density


# ---------------------------------------------------------------------------
# The two limits: Svedberg's mass, and the slope that nothing changes.


def _buoyant(mass, s, D, v, rho, T):
    """The spread and temperature are above zero, and the particle is not as dense as the liquid."""
    if not (
        _kind(mass, "kg/mol")
        and _kind(s, "s")
        and _kind(D, "m^2/s")
        and _kind(v, "cm^3/g")
        and _kind(rho, "kg/m^3")
        and _kind(T, "K")
    ):
        return False
    return D > 0 * D and T > 0 * T and v * rho != 1


def svedberg_mass(s, D, v, rho, T):
    """The molar mass s R T / (D (1 - v rho)) of a particle from its s and D."""
    _need("s", s=s)
    _need("m^2/s", D=D, above_zero=("D",))
    _need("cm^3/g", v=v)
    _need("kg/m^3", rho=rho, above_zero=("rho",))
    _need("K", T=T, above_zero=("T",))
    if v * rho == 1:
        raise ChemError("a particle as dense as the liquid does not sink: v times the density is 1")
    mass = s * _R * T / (D * (1 - v * rho))
    if not mass > 0 * mass:
        raise ChemError(
            "s must be above zero for a particle that sinks (v rho under 1), below for one that floats"
        )
    return mass


@law(when=_buoyant)
def svedberg_equation(mass, s, D, v, rho, T):
    """The molar mass is s R T / (D (1 - v rho)), with `v` the volume per mass of the particle.

    It follows from the force balance of sinking and spreading, so it holds at every spin, for
    particles that do not feel each other (a dilute solution). `s` and `D` must be measured in
    the same liquid at the same temperature.
    """
    return agrees(mass, svedberg_mass(s, D, v, rho, T))


def equilibrium_ratio(mass, v, rho, omega, T, inner, outer):
    """How many times more crowded the particles are at `outer` than at `inner`, at rest."""
    _need("kg/mol", mass=mass)
    _need("cm^3/g", v=v)
    _need("kg/m^3", rho=rho, above_zero=("rho",))
    _need("s^-1", omega=omega)
    _need("K", T=T, above_zero=("T",))
    _need("m", inner=inner, outer=outer)
    if inner < 0 * inner:
        raise ChemError("the inner radius must be zero or more")
    return exp(mass * (1 - v * rho) * omega**2 * (outer**2 - inner**2) / (2 * _R * T))


@law
def sedimentation_equilibrium(ratio, mass, v, rho, omega, T, inner, outer):
    """At rest the amount per volume rises as exp(M (1 - v rho) w^2 r^2 / (2 R T))."""
    plain = isinstance(ratio, int | type(exact(1))) and not isinstance(ratio, bool)
    if not (plain or (isinstance(ratio, Quantity) and ratio.dimension == pi.dimension)):
        raise ChemError(f"the ratio must be a plain number, with no unit: {ratio!r}")
    return agrees(ratio, equilibrium_ratio(mass, v, rho, omega, T, inner, outer))


# ---------------------------------------------------------------------------
# Raw physics: cells that keep every particle, stepped in time.

_CELLS = 320
_SLOPE_CELLS = 40
_SHIFT = 40  # the rates in the cells are whole numbers over 2^40
_TOTAL = 1 << 60  # particles in all, as a whole number


def _exact_only(*numbers):
    if any(number.error != 0 for number in numbers):
        raise ChemError("the cells work with exact numbers; give the case without error bounds")


def _stepped(first, count, sigma, steps, start):
    """Cells of width 1 from radius `first`, filled by `start(index, volume)`, after `steps` steps.

    Between two cells the particles that cross in one step of 1/4 are
    r (c_left - c_right + sigma r (c_left + c_right) / 2), where r is the radius of the wall and
    c is the amount over the volume of a cell, (r_out^2 - r_in^2) / 2. The sinking is shared
    evenly between the two sides. The amount that crosses is rounded down to a whole number, and
    the same whole number is taken from one cell and given to the next. So no particle is
    made or lost, whatever the rounding. The outer wall and the inner wall let nothing through.
    """
    walls = [first + i for i in range(count + 1)]
    volume = [(walls[i + 1] ** 2 - walls[i] ** 2) / 2 for i in range(count)]
    into, out = [0] * count, [0] * count
    for i in range(1, count):
        r = walls[i]
        into[i] = int(exact("1/4") * r * (1 + sigma * r / 2) / volume[i - 1] * (1 << _SHIFT))
        out[i] = int(exact("1/4") * r * (1 - sigma * r / 2) / volume[i] * (1 << _SHIFT))
    amount = [start(i, volume[i]) for i in range(count)]
    kept = sum(amount)
    for _ in range(steps):
        cross = [0] + [
            (into[i] * amount[i - 1] - out[i] * amount[i]) >> _SHIFT for i in range(1, count)
        ]
        cross.append(0)
        for i in range(count):
            amount[i] += cross[i] - cross[i + 1]
    if sum(amount) != kept:
        raise ChemError("the cells lost or made a particle, which the steps cannot do")
    return walls, volume, amount


def _evenly(first, count):
    """Start with the same amount per volume everywhere, `_TOTAL` particles in all."""
    last = first + count
    return lambda i, volume: int(_TOTAL * volume / ((last**2 - first**2) / 2))


def _distance_by_cells(s, D, omega, meniscus, bottom, time):
    """Fill a cell evenly, spin it, and find how far the half-height of the boundary has sunk.

    The cell holds 320 equal slices of the distance from `meniscus` to `bottom`. Each slice
    passes particles to the next by sinking and by spreading, in steps of a quarter of the time
    that spreading takes to cross a slice, and keeps every one of them (the whole number of
    particles is the same at the end). The plateau is the amount per volume where, walking in
    from the bottom (where particles pile up), it stops falling by a millionth from one slice to
    the next. The boundary is where the amount per volume first reaches half of it, read linearly
    between the centres of two slices. Nothing in it knows that the boundary moves as
    exp(s w^2 t). The answer is the distance from the meniscus.
    """
    _exact_only(s, D, omega, meniscus, bottom, time)
    width = (bottom - meniscus) / _CELLS
    sigma = (s * omega**2 * width**2 / D).value
    first = (meniscus / width).value
    steps = int((time * D / width**2).value * 4)
    walls, volume, amount = _stepped(first, _CELLS, sigma, steps, _evenly(first, _CELLS))
    density = [exact(amount[i]) / volume[i] for i in range(_CELLS)]
    low = _CELLS - 1
    while density[low - 1] < density[low] * (1 - exact("1e-6")):
        low -= 1
    plateau = density[low]
    for i in range(1, _CELLS):
        if density[i] >= plateau / 2:
            share = (plateau / 2 - density[i - 1]) / (density[i] - density[i - 1])
            return width * (walls[i - 1] + exact("1/2") + share - first)
    raise ChemError("no boundary was found: spin for longer, or give a lower bottom")


def _front_is_clear(s, D, omega, meniscus, bottom, time):
    """The particles sink, the cell is wide enough, and the boundary has room.

    The cells are no wider than the distance D / (s w^2 r) that spreading covers while sinking
    goes one radius. The boundary and five spreads sqrt(2 D t) beyond it, and the pile at the
    bottom (6 D / (s w^2 bottom) thick), are inside the cell. The distance sunk is at least 40
    times D / (s w^2 meniscus): sooner than that the boundary is not yet a step, and its
    half-height is not a clear mark. The number is empirical. Just above it, at 40.2 to 42
    times, the gap of the cells is 0.1% to 0.4%, and with 640 slices it is 0.1% to 0.2%.
    """
    values = (s, D, omega, meniscus, bottom, time)
    if not all(
        _kind(x, u) for x, u in zip(values, ("s", "m^2/s", "s^-1", "m", "m", "s"), strict=True)
    ):
        return False
    if not (s > 0 * s and D > 0 * D and time > 0 * time and bottom > meniscus > 0 * meniscus):
        return False
    sigma = _drift(s, omega)
    front = meniscus * exp(sigma * time)
    clear = front + 5 * sqrt(2 * D * time) + 6 * D / (sigma * bottom) < bottom
    return (
        _inside(s, D, omega, meniscus, bottom, _CELLS)
        and clear
        and front - meniscus > 40 * D / (sigma * meniscus)
    )


_BOUNDARIES = [
    tuple(quantity(x) for x in case)
    for case in [
        ("3 ps", "2e-10 m^2/s", "5000 s^-1", "6 cm", "7 cm", "900 s"),
        ("1 ps", "1.5e-10 m^2/s", "8000 s^-1", "6 cm", "7 cm", "1500 s"),
    ]
]


@reduction(of=_distance_by_cells, tried=_BOUNDARIES, within=exact("0.005"), when=_front_is_clear)
def distance_sunk(s, D, omega, meniscus, bottom, time):
    """The boundary of the sinking particles has moved the meniscus times (exp(s w^2 t) - 1).

    `D` and `bottom` do not change the answer. They only say when it holds. Approximate: the
    cells agree with it to 0.4% of the distance at the edges of its range, and to 0.1% to 0.3%
    inside it. With twice the slices, the gap at the edges is 0.2% or less, so what is left is
    mostly the cells; with twice the steps the gap moves by 0.1% or less.
    """
    return meniscus * (exp(_drift(s, omega) * time) - 1)


def _slope_by_cells(s, D, omega, inner, outer):
    """Fill 40 cells evenly and let them settle, to find how much more crowded the last one is.

    The cells are 1/39 of the distance from `inner` to `outer`, which are the middles of the first
    and last cell. They are stepped (a quarter of the time that spreading takes to cross a cell
    each) 12,800 times. Every particle stays in the cells. The answer is the amount per volume
    of the last cell over the first. Approximate: the cells are 0.13% off the exact answer at the
    edge of the range, where the exponent is near 3 (0.02% with twice the cells).
    """
    _exact_only(s, D, omega, inner, outer)
    width = (outer - inner) / (_SLOPE_CELLS - 1)
    sigma = (s * omega**2 * width**2 / D).value
    first = (inner / width).value - exact("1/2")
    steps = 8 * _SLOPE_CELLS**2
    _, volume, amount = _stepped(first, _SLOPE_CELLS, sigma, steps, _evenly(first, _SLOPE_CELLS))
    return (exact(amount[-1]) / volume[-1]) / (exact(amount[0]) / volume[0])


def _slope_is_mild(s, D, omega, inner, outer):
    """The distances are in order, the spread is above zero, and the slope is under a factor e^3."""
    values = (s, D, omega, inner, outer)
    if not all(_kind(x, u) for x, u in zip(values, ("s", "m^2/s", "s^-1", "m", "m"), strict=True)):
        return False
    if not (D > 0 * D and outer > inner > 0 * inner):
        return False
    return abs(_drift(s, omega) * (outer**2 - inner**2) / (2 * D)) < 3


_SLOPES = [
    tuple(quantity(x) for x in case)
    for case in [
        ("0.4 ps", "1e-10 m^2/s", "600 s^-1", "6 cm", "7 cm"),
        ("0.4 ps", "1e-10 m^2/s", "1200 s^-1", "6 cm", "6.6 cm"),
        ("-0.4 ps", "1e-10 m^2/s", "900 s^-1", "6 cm", "7 cm"),
    ]
]


@reduction(
    of=_slope_by_cells,
    tried=_SLOPES,
    within=exact("0.01"),
    when=_slope_is_mild,
)
def slope_at_rest(s, D, omega, inner, outer):
    """Once nothing changes, the amount per volume rises as exp(s w^2 r^2 / (2 D))."""
    return exp(_drift(s, omega) * (outer**2 - inner**2) / (2 * D))


# ---------------------------------------------------------------------------
# Measured: haemoglobin, and the sizes of two proteins.

svedberg = quantity("1e-13 s")
"""One svedberg, the unit of the sedimentation coefficient s."""

_warm = quantity("293.15 K")  # 20 C, where s20,w and D20,w are quoted
_rho = _fluids.water_density
_eta = _fluids.water_viscosity

# No source prints an error for s of haemoglobin. The three tables that were opened give 4.31, 4.4
# and 4.5 S, so the bound is their half-range, 0.095 (4.405 +- 0.095 holds all three). `measured`
# takes three times the bracket as the bound, hence (32). It is a spread of published values,
# not an error of one measurement. The tetramer also depends on the solution:
# J. Biol. Chem. 271 (1996) 10130-10136 (https://pdfs.semanticscholar.org/ed5f/6deaf128fab0e3ab3ce08be405fd22e71e16.pdf)
# gives 4.7 S for it at zero concentration (pH 9, Tris and salt), s falling as (1 - 0.07 c) with
# c in g/dl, and it splits into dimers when dilute. So this s is for the tetramer only, and
# the conditions of the three tables (and of D and v) are not all printed: see the theorem.
_haemoglobin_s = measured(
    "4.405(32)e-13 s",
    f"spread of {_UBC}: 4.31 S; {_ERICKSON}, Table 4: 4.4 S; {_LIBRE}",
)
# Aragon and Hahn print no error for D. The bound of 0.12 (the bracket 4, times three) is about
# the 0.10 by which D of deoxyhaemoglobin (6.68) differs from that of oxyhaemoglobin in the same
# table. It is an assumption.
_haemoglobin_D = measured(
    "6.78(4)e-11 m^2/s",
    f"{_ARAGON}, Table 3: oxyhaemoglobin A 6.78e-7 cm^2/s (deoxy 6.68), water at 20 C",
)
_haemoglobin_v = measured("0.749(2) cm^3/g", f"{_ARAGON}, Table 2: experimental 0.749")
_haemoglobin_M = measured("64.6(2) kg/mol", f"{_ARAGON}, Table 2: oxyhaemoglobin 64.6 kDa")
_haemoglobin_h = measured("0.30(2) g/g", f"{_ARAGON}, Table 2: experimental hydration 0.30")
_lysozyme_D = measured(
    "10.9(2)e-11 m^2/s", f"{_ARAGON}, Table 3: lysozyme 10.6 and 11.2e-7 cm^2/s, at 20 C"
)
_lysozyme_v = measured("0.703(2) cm^3/g", f"{_ARAGON}, Table 2: experimental 0.703")
_lysozyme_M = measured("14.3(1) kg/mol", f"{_ARAGON}, Table 2: lysozyme 14.3 kDa")
# One paper that measured s, D and v of lysozyme together, each corrected to 20 C in water
# (the sample was in 0.05 M phosphate, pH 6.8, at 29.55 C; v at 25 C, taken to be the same at 20).
# The paper printed 1.87 +- 0.02 (mean of five), 10.4 +- 0.1 (mean of six), and 0.688 +- 0.007.
_colvin_s = measured("1.87(2)e-13 s", f"{_COLVIN}, Table I mean")
_colvin_D = measured("10.4(1)e-11 m^2/s", f"{_COLVIN}, Table II mean")
_colvin_v = measured("0.688(7) cm^3/g", f"{_COLVIN}, eight determinations")
_lysozyme_h = measured("0.34(2) g/g", f"{_ARAGON}, Table 2: experimental hydration 0.34")


@theorem
def measured_s_and_d_give_the_mass_of_haemoglobin():
    """The mass from s and D is the mass from the structure.

    The mass of 64.6 kg/mol is from the structure (the file 1HHO), and s and D are from the cell.
    The mass that s and D give is 62.8 kg/mol, 2.7% under it. The bound on `s` is the spread of
    three published values (4.31, 4.4, 4.5 S), not an error. `D` (Sanders 1981, light scattering)
    and `v` (Svedberg and Pedersen 1940) come from other work than `s`, and their solutions are
    not all printed, so the tetramer in water at 20 C is assumed for all three.
    """
    return svedberg_equation(
        _haemoglobin_M, _haemoglobin_s, _haemoglobin_D, _haemoglobin_v, _rho, _warm
    )


@theorem
def a_wrong_mass_does_not_follow_from_s_and_d():
    wrong = (_haemoglobin_s, _haemoglobin_D, _haemoglobin_v, _rho, _warm)
    return not svedberg_equation(2 * _haemoglobin_M, *wrong) and not svedberg_equation(
        _haemoglobin_M / 2, *wrong
    )


@theorem
def measured_s_d_and_v_of_one_paper_give_the_mass_of_lysozyme():
    """Colvin (1952) measured s, D and v of lysozyme together. They give the mass of its structure.

    The mass that they give is 14.0 kg/mol. The structure (2CDS) has 14.3 kg/mol, which Colvin did
    not have. The paper's own answer from the same three was 14.1 +- 0.5 kg/mol. The bounds here
    are three times the brackets of the paper, and they add up to 15% of the mass (2.1 kg/mol),
    so this is a weak claim: it only refuses a mass twice or half as big. Its `agrees` says
    that so with `within`, which is the size of those bounds and not a slack for the result.
    """
    mass = svedberg_mass(_colvin_s, _colvin_D, _colvin_v, _rho, _warm)

    def holds(claim):
        return agrees(claim, mass, within=quantity("2.5 kg/mol"))

    return holds(_lysozyme_M) and not holds(2 * _lysozyme_M) and not holds(_lysozyme_M / 2)


@theorem
def svedberg_has_no_answer_for_a_particle_as_dense_as_the_liquid():
    light = (quantity("1 cm^3/g"), quantity("1 g/cm^3"))
    return not svedberg_equation.applies(
        _haemoglobin_M, _haemoglobin_s, _haemoglobin_D, *light, _warm
    ) and svedberg_equation.applies(
        _haemoglobin_M, _haemoglobin_s, _haemoglobin_D, _haemoglobin_v, _rho, _warm
    )


@theorem
def a_ball_drags_least_so_the_stokes_radius_of_a_protein_is_above_its_wet_ball():
    """The Stokes radius from D is between 0.79 and 1.5 times that of a ball that holds the water.

    A ball has the least drag for its volume, so the radius from D should be at least that of the
    ball. The ratios are 1.06 for haemoglobin and 1.09 for lysozyme, but the bounds of the
    measurements are too wide to show that they are above 1, so the lower limit only says that D
    is not far above a ball's. The ball is the volume of the protein plus its water (`v` +
    `h` over the density of water). The radius comes from Einstein's D = kT / f and the drag of
    Stokes in `diffusion`. The upper limit is where a protein would be far from round; these two
    meet it, and it is not a law. `h` is a measurement, from other work than D and v, and its
    bound is a guess from its two digits.
    """

    def volume_ratio(D, M, v, h):
        """The cube of the Stokes radius from D, over the cube of the radius of the wet ball."""
        drag_per_metre = _diffusion.friction(_eta, quantity("1 m"))
        stokes = _k * _warm / D / drag_per_metre * quantity("1 m")
        ball = 3 * (v + h / _rho) * M / _N_A / (4 * pi)
        return stokes**3 / ball

    haemoglobin = volume_ratio(_haemoglobin_D, _haemoglobin_M, _haemoglobin_v, _haemoglobin_h)
    lysozyme = volume_ratio(_lysozyme_D, _lysozyme_M, _lysozyme_v, _lysozyme_h)
    return all(exact("1/2") < ratio < exact("27/8") for ratio in (haemoglobin, lysozyme))


@theorem
def a_sinking_protein_creeps_so_the_drag_of_stokes_is_the_right_kind():
    """Haemoglobin at the bottom of a cell at 60,000 revolutions a minute is deep in Stokes' range.

    The speed is s w^2 r, the radius is the Stokes radius from D, and the force is the weight
    that the liquid does not carry. `viscous_flow` accepts that drag for it, and refuses it for a
    ball of 1 mm that moves at 1 m/s. It checks the range only: the size of the drag is
    held by the Svedberg theorems above.
    """
    omega = 2 * pi * quantity("1000 s^-1")
    place = quantity("7 cm")
    speed = _haemoglobin_s * omega**2 * place
    force = _haemoglobin_M * (1 - _haemoglobin_v * _rho) / _N_A * omega**2 * place
    radius = (
        _k * _warm / _haemoglobin_D / _diffusion.friction(_eta, quantity("1 m")) * quantity("1 m")
    )
    return _viscous.stokes_drag.applies(force, _rho, _eta, radius, speed) and not (
        _viscous.stokes_drag.applies(force, _rho, _eta, quantity("1 mm"), quantity("1 m/s"))
    )


# ---------------------------------------------------------------------------
# The equation of Lamm.

_sink = quantity("4e-13 s"), quantity("6e-11 m^2/s"), quantity("1000 s^-1")
_cloud_start = quantity("5000 s")
_spots = [
    (quantity(r), quantity(t)) for r in ("6 cm", "6.5 cm") for t in ("0 s", "1000 s", "5000 s")
]


@theorem
def a_spreading_cloud_solves_lamms_equation():
    """The exact solution c = exp(-2 s w^2 t) exp(-y^2 / (4 D (tau + t0))) / (tau + t0) obeys it."""
    s, D, omega = _sink
    cloud = spreading_cloud(s, D, omega, _cloud_start)
    return all(lamm_equation(cloud, s, D, omega, r, t) for r, t in _spots)


@theorem
def lamms_equation_refuses_a_cloud_with_the_wrong_drift():
    s, D, omega = _sink
    wrong = spreading_cloud(2 * s, D, omega, _cloud_start)

    def still(r, t):
        later = t + _cloud_start
        return _calculus.exponential(-(r**2) / (4 * D * later)) / later

    return not any(lamm_equation(wrong, s, D, omega, r, t) for r, t in _spots) and not any(
        lamm_equation(still, s, D, omega, r, t) for r, t in _spots
    )


@theorem
def lamms_equation_has_no_meaning_on_the_axis():
    s, D, omega = _sink
    cloud = spreading_cloud(s, D, omega, _cloud_start)
    return not lamm_equation.applies(cloud, s, D, omega, quantity("0 cm"), quantity("0 s"))


# ---------------------------------------------------------------------------
# Where it settles.

_slow = quantity("314 s^-1")  # about 3000 revolutions a minute
_in, _out = quantity("6 cm"), quantity("7 cm")


@theorem
def at_rest_the_slope_is_boltzmanns_in_the_spinning_frame():
    """A particle at `r` has the energy -(buoyant mass) w^2 r^2 / 2, and Boltzmann does the rest.

    The buoyant mass is the mass less the liquid it pushes aside.
    """
    buoyant = _haemoglobin_M * (1 - _haemoglobin_v * _rho) / _N_A
    gap = -buoyant * _slow**2 * (_out**2 - _in**2) / 2
    ratio = equilibrium_ratio(_haemoglobin_M, _haemoglobin_v, _rho, _slow, _warm, _in, _out)
    return (
        sedimentation_equilibrium(
            _statistical.boltzmann_ratio(gap, _warm),
            _haemoglobin_M,
            _haemoglobin_v,
            _rho,
            _slow,
            _warm,
            _in,
            _out,
        )
        and ratio > 1
    )


@theorem
def a_slope_with_the_wrong_sign_or_size_is_refused():
    case = (_haemoglobin_M, _haemoglobin_v, _rho, _slow, _warm, _in, _out)
    right = equilibrium_ratio(*case)
    return (
        not sedimentation_equilibrium(1 / right, *case)
        and not sedimentation_equilibrium(right**2, *case)
        and not sedimentation_equilibrium(1 + 0 * right, *case)
    )


@theorem
def at_rest_nothing_crosses_a_ring():
    """On the slope of the law, spreading back (D c') is as big as sinking (s w^2 r c)."""
    s, D, omega = quantity("4.4e-13 s"), quantity("6.78e-11 m^2/s"), _slow

    def amount(r):
        return _calculus.exponential(s * omega**2 * (r**2 - _in**2) / (2 * D))

    def balanced_at(r):
        return agrees(D * _calculus.slope(amount, r), s * omega**2 * r * amount(r))

    return all(balanced_at(r) for r in (_in, quantity("6.5 cm"), _out))


# ---------------------------------------------------------------------------
# Raw physics: the cells.


@theorem
def cells_keep_every_particle_whatever_the_rounding():
    first = exact("37/3")
    start = _evenly(first, 30)
    _, volume, amount = _stepped(first, 30, exact("1/200"), 500, start)
    return sum(amount) == sum(start(i, volume[i]) for i in range(30)) and all(
        a >= 0 for a in amount
    )


@theorem
def cells_refuse_numbers_with_error_bounds():
    try:
        _distance_by_cells(*_BOUNDARIES[0][:5], measured("900(1) s", "a clock"))
    except ChemError as problem:
        return "exact" in str(problem)
    return False


# ---------------------------------------------------------------------------
# The two reductions, inside their ranges and at their edges.


def _bounded(s, D, omega, time):
    return (
        quantity(s),
        quantity(D),
        quantity(omega),
        quantity("6 cm"),
        quantity("7 cm"),
        quantity(time),
    )


@theorem
def the_boundary_sinks_as_exp_s_w_squared_t_to_the_edges_of_its_range():
    """Seven cases at the edges of the range are within 0.5%.

    Three of them have a distance sunk of 40.5 to 41 times D / (s w^2 meniscus), just over the
    lower edge of the range, where the gap is largest (0.3% to 0.4%). The others have narrow
    cells, or the boundary near the bottom.
    """
    edge = [
        _bounded("3 ps", "1.7e-10 m^2/s", "5000 s^-1", "900 s"),
        _bounded("3 ps", "1.7e-10 m^2/s", "5000 s^-1", "600 s"),
        _bounded("3 ps", "2e-10 m^2/s", "5000 s^-1", "394.12 s"),
        _bounded("3 ps", "2e-10 m^2/s", "5000 s^-1", "1050 s"),
        _bounded("1 ps", "1.5e-10 m^2/s", "8000 s^-1", "1500 s"),
        _bounded("1 ps", "1.5e-10 m^2/s", "8000 s^-1", "406.65 s"),
        _bounded("2.5 ps", "1.8e-10 m^2/s", "5500 s^-1", "346.86 s"),
    ]
    return all(
        distance_sunk.applies(*case) and distance_sunk.gap(*case) < exact("0.005") for case in edge
    )


@theorem
def the_boundary_law_stops_when_the_boundary_reaches_the_bottom():
    """After 2000 s the formula puts the boundary below the bottom of the cell, past 6.8 cm of 7."""
    late = _bounded("3 ps", "2e-10 m^2/s", "5000 s^-1", "2000 s")
    s, _, omega, meniscus, _, time = late
    return not distance_sunk.applies(*late) and meniscus * exp(_drift(s, omega) * time) > quantity(
        "6.8 cm"
    )


@theorem
def a_real_protein_in_a_fast_spin_has_too_little_spread_for_the_cells():
    """At 60,000 revolutions a minute the 320 slices are wider than the spread: no claim is made."""
    fast = 2 * pi * quantity("1000 s^-1")
    return not distance_sunk.applies(
        quantity("4.4e-13 s"), quantity("6.78e-11 m^2/s"), fast, _in, _out, quantity("1000 s")
    )


@theorem
def the_slope_at_rest_holds_to_the_edges_of_its_range_in_both_directions():
    """Cases with a change near e^3 up or down, and a long cell, are within 0.5%."""
    edge = [
        (quantity("0.4 ps"), quantity("1e-10 m^2/s"), quantity("1050 s^-1"), _in, _out),
        (quantity("-0.4 ps"), quantity("1e-10 m^2/s"), quantity("1050 s^-1"), _in, _out),
        (
            quantity("0.4 ps"),
            quantity("1e-10 m^2/s"),
            quantity("1500 s^-1"),
            _in,
            quantity("6.2 cm"),
        ),
        (quantity("0.4 ps"), quantity("1e-10 m^2/s"), quantity("30 s^-1"), _in, _out),
        (
            quantity("0.4 ps"),
            quantity("1e-10 m^2/s"),
            quantity("550 s^-1"),
            quantity("0.2 cm"),
            _out,
        ),
        (
            quantity("-0.4 ps"),
            quantity("1e-10 m^2/s"),
            quantity("400 s^-1"),
            quantity("1 cm"),
            _out,
        ),
    ]
    return all(slope_at_rest.applies(*c) and slope_at_rest.gap(*c) < exact("0.005") for c in edge)


@theorem
def the_slope_at_rest_does_not_claim_a_change_beyond_e_cubed():
    return not slope_at_rest.applies(
        quantity("0.4 ps"), quantity("1e-10 m^2/s"), quantity("1200 s^-1"), _in, _out
    ) and not slope_at_rest.applies(
        quantity("0.4 ps"), quantity("1e-10 m^2/s"), quantity("1000 s^-1"), _out, _in
    )
