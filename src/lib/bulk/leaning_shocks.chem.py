"""Shocks that lean to the flow, and what a wall does to them: Mach reflection.

A shock is a thin front where supersonic gas is suddenly squeezed. Mass, momentum, and energy
cross it unchanged (Rankine and Hugoniot), and that fixes everything behind it. A shock that leans
to the flow turns the gas, by an angle that depends on the lean (the theta-beta-Mach relation).
There is a largest turn that one shock can give. When a leaning shock meets a wall, a second shock
must turn the gas back along the wall. That is regular reflection, and it fails when the first
turn is too large for the second shock. Then a third shock, the Mach stem, grows from the wall.

A lean is given by its slope, the tangent of the angle between shock and flow, which keeps the
algebra exact. `ratio` is the ratio of the heat capacities of the gas, 7/5 for air that is not
too hot. The program leaves out the gas's viscosity, heat, and the curved shocks of a real Mach
stem, and takes the Mach stem to be a normal shock.

Everything here is steady flow: a fixed wedge in a stream, or two mirror shocks that meet on a
line. The reflection of a moving blast from the ground is not steady, so it is not claimed here.
Between the angle of von Neumann and the angle of detachment both patterns of reflection are
possible, and these laws do not say which one forms.
"""

from chemlean import *

_blast_waves = use("blast_waves")
_simulation = use("simulation")
_waves = use("waves")

air = exact("7/5")

# Ben-Dor, Ivanov, Vasilev, Elperin, "Hysteresis processes in the regular reflection - Mach
# reflection transition in steady flows", Progress in Aerospace Sciences 38 (2002) 347-387.
_BEN_DOR = "Ben-Dor et al., Progress in Aerospace Sciences 38 (2002) 347, page 351 and Fig. 3"


def _plain(x):
    """Whether x is a plain number: a whole number, a fraction, or a bound on one, but not True."""
    if isinstance(x, bool):
        return False
    if isinstance(x, Quantity):
        return x.dimension == pi.dimension
    return isinstance(x, int | type(exact(1)))


def _numbers(*values):
    """Whether every value is a plain number."""
    return all(_plain(x) for x in values)


def _need_numbers(**values):
    """Refuse text, None, True, and numbers with a unit, which no shock relation takes."""
    for name, x in values.items():
        if not _plain(x):
            raise ChemError(f"`{name}` must be a plain number without a unit, not {x!r}")


def _need_air(ratio):
    """Refuse a ratio of heat capacities that is not above 1."""
    _need_numbers(ratio=ratio)
    if not ratio > 1:
        raise ChemError(f"the ratio of heat capacities must be above 1, not {ratio}")


def _need_shock(ratio, mach):
    """Refuse a flow that is not supersonic: only supersonic gas meets a shock."""
    _need_air(ratio)
    _need_numbers(mach=mach)
    if not mach > 1:
        raise ChemError(f"a shock needs a Mach number above 1, not {mach}")


def _slope_of(degrees):
    """The tangent of an angle given in degrees."""
    angle = degrees * pi / 180
    return sin(angle) / cos(angle)


# Normal shocks: the front stands square to the flow.


def _squeeze(ratio, mach_squared):
    """Pressure and density ratios across a normal shock, from the square of the Mach number."""
    pressure = 1 + 2 * ratio / (ratio + 1) * (mach_squared - 1)
    density = (ratio + 1) * mach_squared / ((ratio - 1) * mach_squared + 2)
    return pressure, density


def pressure_jump(ratio, mach):
    """The pressure behind a normal shock, over the pressure ahead of it."""
    _need_shock(ratio, mach)
    return _squeeze(ratio, mach**2)[0]


def density_jump(ratio, mach):
    """The density behind a normal shock, over the density ahead of it."""
    _need_shock(ratio, mach)
    return _squeeze(ratio, mach**2)[1]


def mach_behind(ratio, mach):
    """The Mach number behind a normal shock, which is below 1."""
    _need_shock(ratio, mach)
    return sqrt(((ratio - 1) * mach**2 + 2) / (2 * ratio * mach**2 - (ratio - 1)))


def state_behind(ratio, density, speed, pressure):
    """Density, speed, and pressure behind a normal shock, as seen from the shock.

    The speed of sound ahead is the square root of ratio * pressure / density. The gas must be
    faster than that: a shock that pulled the gas apart would lower its entropy.
    """
    _need_air(ratio)
    for name, x, unit in (
        ("density", density, "kg m^-3"),
        ("speed", speed, "m/s"),
        ("pressure", pressure, "Pa"),
    ):
        if not isinstance(x, Quantity) or x.dimension != quantity(f"1 {unit}").dimension:
            raise ChemError(f"`{name}` must be a quantity in {unit}, not {x!r}")
        if not x > 0 * x:
            raise ChemError(f"`{name}` must be above zero, not {x}")
    mach_squared = speed**2 * density / (ratio * pressure)
    if not mach_squared > 1:
        raise ChemError("the gas ahead must move faster than its own sound, or no shock forms")
    pressures, densities = _squeeze(ratio, mach_squared)
    return density * densities, speed / densities, pressure * pressures


@law
def rankine_hugoniot(ratio, before, after):
    """Across a shock the flows of mass, momentum, and energy are the same on both sides.

    A state is (density, speed, pressure), and the speed is that of the gas toward the shock.
    This holds for any pair of states, so by itself it allows a shock that pulls gas apart. The
    second law does not (see `state_behind`, which refuses such gas).
    """
    _need_air(ratio)
    for name, state in (("before", before), ("after", after)):
        if not isinstance(state, tuple | list) or len(state) != 3:
            raise ChemError(f"`{name}` must be (density, speed, pressure), not {state!r}")
    (d1, u1, p1), (d2, u2, p2) = before, after
    heat = ratio / (ratio - 1)
    return (
        agrees(d1 * u1, d2 * u2)
        and agrees(p1 + d1 * u1**2, p2 + d2 * u2**2)
        and agrees(heat * p1 / d1 + u1**2 / 2, heat * p2 / d2 + u2**2 / 2)
    )


def _faster_than_sound(ratio, mach, pressure_ratio, density_ratio, mach_after):
    """The gas ahead is supersonic (Mach number above 1), and the gas has a ratio above 1."""
    return (
        _numbers(ratio, mach, pressure_ratio, density_ratio, mach_after) and ratio > 1 and mach > 1
    )


@law(when=_faster_than_sound)
def normal_shock(ratio, mach, pressure_ratio, density_ratio, mach_after):
    """A square shock raises pressure and density, and slows the gas to below the speed of sound.

    The pressure ratio is 1 + 2 g (M^2 - 1) / (g + 1), and the density ratio is
    (g + 1) M^2 / ((g - 1) M^2 + 2). It holds for a gas with a fixed ratio of heat capacities, so
    not for air hot enough to dissociate.
    """
    squeezes = _squeeze(ratio, mach**2)
    return (
        agrees(pressure_ratio, squeezes[0])
        and agrees(density_ratio, squeezes[1])
        and agrees(mach_after, mach_behind(ratio, mach))
    )


# Oblique shocks: the front leans to the flow, and turns it.


def _turn(ratio, mach_squared, sin_squared, cot):
    """The tangent of the turn, from the sine squared and the cotangent of the lean."""
    return (
        2 * cot * (mach_squared * sin_squared - 1)
        / (mach_squared * (ratio + 1 - 2 * sin_squared) + 2)
    )  # fmt: skip


def _slow_down(ratio, mach_squared, sin_squared, cot):
    """The turn, and the square of the Mach number behind, for a shock that leans like this."""
    normal = mach_squared * sin_squared
    tilt = _turn(ratio, mach_squared, sin_squared, cot)
    behind = ((ratio - 1) * normal + 2) / (2 * ratio * normal - (ratio - 1))
    return tilt, behind / (sin_squared * (1 - cot * tilt) ** 2) * (1 + tilt**2)


def _leans(mach_squared, slope):
    """The shock is steeper than the lines of sound, which lean at 1 / sqrt(M^2 - 1)."""
    return slope**2 * (mach_squared - 1) > 1


def _quick(ratio, mach_squared, slope):
    """The turn and the square of the Mach number behind, from the slope of the lean."""
    return _slow_down(ratio, mach_squared, slope**2 / (1 + slope**2), 1 / slope)


def _steep(ratio, mach, slope):
    """The gas ratio and the Mach number are above 1, and the shock is steeper than sound."""
    if not _numbers(ratio, mach, slope):
        return False
    return ratio > 1 and mach > 1 and slope > 0 and _leans(mach**2, slope)


def _steeper(ratio, mach, slope, turn):
    """The gas ratio and the Mach number are above 1, and the shock is steeper than sound."""
    return _numbers(turn) and _steep(ratio, mach, slope)


@law(when=_steeper)
def theta_beta_mach(ratio, mach, slope, turn):
    """The slope of the turn is 2 cot(b) (M^2 sin^2 b - 1) / (M^2 (g + cos 2b) + 2).

    Here b is the angle of the shock to the flow. A shock leans at the slope `slope` and turns
    the flow by an angle with slope `turn`. It is for a weak and for a strong shock alike. It
    holds in a gas of fixed heat capacities, and for a shock that is steeper than a line of sound,
    which leans at 1 / sqrt(M^2 - 1): a flatter one would turn the gas outward and pull it apart.
    """
    return agrees(turn, _quick(ratio, mach**2, slope)[0])


def turn_slope(ratio, mach, slope):
    """The slope of the turn that a shock with this lean gives to the flow."""
    _need_shock(ratio, mach)
    _need_numbers(slope=slope)
    if not _leans(mach**2, slope) or not slope > 0:
        raise ChemError(f"a shock at Mach {mach} must lean steeper than 1 / sqrt(M^2 - 1)")
    return _quick(ratio, mach**2, slope)[0]


def _bracket(holds, low, high, steps):
    """The ends of a range of width (high - low) / 2^steps where `holds` turns from False to True.

    `holds` must be False at `low` and True at `high`, and change only once between them.
    """
    if holds(low) or not holds(high):
        raise ChemError("the ends of the search must lie on different sides")
    for _ in range(steps):
        middle = (low + high) / 2
        low, high = (low, middle) if holds(middle) else (middle, high)
    return low, high


def _bisect(holds, low, high, steps):
    """Where `holds` turns from False to True, as the middle of the range that `_bracket` finds."""
    low, high = _bracket(holds, low, high, steps)
    return (low + high) / 2


def _largest(ratio, mach_squared):
    """The square of the sine of the lean, and its cotangent, where one shock turns the most."""
    g, m = ratio, mach_squared
    sin_squared = (
        (g + 1) * m / 4 - 1 + sqrt((g + 1) * ((g + 1) * m**2 / 16 + (g - 1) * m / 2 + 1))
    ) / (g * m)
    return sin_squared, sqrt((1 - sin_squared) / sin_squared)


def _largest_turn(ratio, mach_squared):
    """The slope of the largest turn, from the square of the Mach number."""
    sin_squared, cot = _largest(ratio, mach_squared)
    return _turn(ratio, mach_squared, sin_squared, cot)


def largest_turn(ratio, mach):
    """The slope of the largest turn that one shock can give to gas at this Mach number."""
    _need_shock(ratio, mach)
    return _largest_turn(ratio, mach**2)


def _front_turn(ratio, across, along):
    """Gas at density 1 and sound speed 1 meets a front, going `across` it and `along` it.

    Mass, momentum, and energy are kept across the front, and the speed along it is not changed.
    Of the two speeds across that keep the flows, one is the speed before. The other is the
    speed behind, which is the product of the roots of the energy equation divided by the first.
    Returns the slope of the turn.
    """
    pressure = 1 / ratio
    heat = ratio / (ratio - 1)
    energy = heat * pressure + across**2 / 2
    after = energy / ((heat - exact("1/2")) * across)
    state = (1, across, pressure), (across / after, after, pressure + across * (across - after))
    if not rankine_hugoniot(ratio, *state):
        raise ChemError("the speed behind the front does not keep mass, momentum, and energy")
    return along * (across - after) / (along**2 + across * after)


def _follow_the_gas(ratio, mach, slope):
    """Send gas of Mach number `mach` at a front that leans at `slope`, and find the turn.

    This works from the three conservation laws alone: it uses neither the formula for the turn
    nor the relations for a normal shock.
    """
    cos_front = 1 / sqrt(1 + slope**2)
    return _front_turn(ratio, mach * slope * cos_front, mach * cos_front)


def _try_every_lean(ratio, mach):
    """Follow gas at ever narrower ranges of leans, and keep the largest turn that is found.

    The speed across the front goes from the speed of sound to the whole flow. The turn rises and
    then falls, so each round throws away the third where it is lower, 45 times. With 30 times the search fell
    short by 3e-10 of the answer at Mach 55, which is too near to `within`; 45 leaves 1e-12.
    """

    def turn(across):
        """The turn of gas that goes `across` the front, at this Mach number."""
        return _front_turn(ratio, across, sqrt(mach**2 - across**2))

    low, high = exact(1), mach
    for _ in range(45):
        first, second = low + (high - low) / 3, high - (high - low) / 3
        low, high = (first, high) if turn(first) < turn(second) else (low, second)
    return turn((low + high) / 2)


_CASES = [
    (air, exact(2), exact("3/4")),
    (air, exact(2), exact(3)),
    (air, exact("3/2"), exact(2)),
    (air, exact(5), exact("1/4")),
    (air, exact(5), exact(10)),
    (exact("5/3"), exact(3), exact(2)),
]


@reduction(of=_follow_the_gas, when=_steep, tried=_CASES, within=exact("1e-9"))
def oblique_turn(ratio, mach, slope):
    """The slope of the turn that a leaning shock gives, from the theta-beta-Mach relation.

    The gas that crosses the front is followed through its three conservation laws instead.
    """
    return turn_slope(ratio, mach, slope)


def _scanned(ratio, mach):
    """The gas ratio is from 11/10 to 5/3, and the Mach number is above 1 and up to 100."""
    if not _numbers(ratio, mach):
        return False
    return exact("11/10") <= ratio <= exact("5/3") and 1 < mach <= 100


@reduction(
    of=_try_every_lean,
    when=_scanned,
    tried=[(air, exact("3/2")), (air, exact(2)), (air, exact(5)), (exact("5/3"), exact(3))],
    within=exact("1e-9"),
)
def largest_turn_by_formula(ratio, mach):
    """The slope of the largest turn, from the closed form for the lean at which it happens.

    The search for the lean is by trying leans, and gets close to the largest turn, but a little
    short of it.
    """
    return largest_turn(ratio, mach)


# A wall: the flow behind the leaning shock must be turned back along it.


def _line_of_sound(mach_squared):
    """The slope of the shock that leans along a line of sound, 1 / sqrt(M^2 - 1)."""
    return 1 / sqrt(mach_squared - 1)


def _behind(ratio, mach, slope):
    """The turn, and the square of the Mach number behind, of a leaning shock."""
    _need_shock(ratio, mach)
    _need_numbers(slope=slope)
    if not (slope > 0 and _leans(mach**2, slope)):
        raise ChemError(f"a shock at Mach {mach} must lean steeper than 1 / sqrt(M^2 - 1)")
    return _quick(ratio, mach**2, slope)


def _can_turn_back(ratio, mach, slope):
    """The gas behind the shock is supersonic, and a second shock can turn it by as much."""
    turn, behind = _behind(ratio, mach, slope)
    if not behind > 1:
        return False
    return turn <= _largest_turn(ratio, behind)


@law(when=_steep)
def detachment_criterion(ratio, mach, slope):
    """A shock can reflect from a wall regularly only if its turn is within the largest of a second.

    The gas behind the shock must still be supersonic, and the turn that the first shock gave
    must be at most the largest that a shock can give to gas at the Mach number behind. This
    holds for gas of fixed heat capacities and for straight shocks in steady flow. It says that
    beyond this lean no regular reflection exists, and not that one forms up to it: between this
    and the criterion of von Neumann a regular reflection is possible but not the only pattern
    that can form, and a wind tunnel at Mach 4.96 broke it down 2.1 degrees early. It is not the
    sonic criterion, which differs a little from it.
    """
    return _can_turn_back(ratio, mach, slope)


def reflected_slope(ratio, mach, slope):
    """The slope of the weaker of the two second shocks that turn the gas back along the wall."""
    if not _can_turn_back(ratio, mach, slope):
        raise ChemError("no second shock can turn the gas back: the reflection cannot be regular")
    turn, behind = _behind(ratio, mach, slope)
    ends = _line_of_sound(behind), 1 / _largest(ratio, behind)[1]
    # Only the ends of a search, which `_bisect` checks, so a number without its bound will do.
    ends = [_simulation.middle(x).value for x in ends]

    def enough(t):
        """The second shock leaning at this slope turns the gas at least this far."""
        return _turn(ratio, behind, t**2 / (1 + t**2), 1 / t) >= turn

    low, high = _bracket(enough, ends[0], ends[1], 40)
    # The turn rises along the whole search, so the slope that gives this turn is in the range.
    return Quantity.bounded((low + high) / 2, pi.dimension, (high - low) / 2)


def _regular(ratio, mach, slope, reflected):
    """The first shock leans steeper than sound, and so does the second to the gas behind it."""
    if not (_steep(ratio, mach, slope) and _numbers(reflected)):
        return False
    behind = _quick(ratio, mach**2, slope)[1]
    return behind > 1 and reflected > 0 and _leans(behind, reflected)


@law(when=_regular)
def regular_reflection(ratio, mach, slope, reflected):
    """Two shocks turn the gas back along the wall: the second turn undoes the first.

    The first shock leans at `slope` to the flow, and the second at `reflected` to the gas that
    has crossed the first. Each turns the gas by the theta-beta-Mach relation. It holds for
    straight shocks in steady flow, and for gas that is still supersonic behind the first shock.
    """
    turn, behind = _quick(ratio, mach**2, slope)
    return agrees(_quick(ratio, behind, reflected)[0], turn)


def _stem_pressure(ratio, mach, slope):
    """Whether the pressure after two shocks is at least that behind a normal shock."""
    behind = _behind(ratio, mach, slope)[1]
    second = reflected_slope(ratio, mach, slope)
    first = _squeeze(ratio, mach**2 * slope**2 / (1 + slope**2))[0]
    last = _squeeze(ratio, behind * second**2 / (1 + second**2))[0]
    return first * last >= _squeeze(ratio, mach**2)[0]


def _can_reflect(ratio, mach, slope):
    """The shock is steeper than sound, and a regular reflection is possible (detachment)."""
    return _steep(ratio, mach, slope) and _can_turn_back(ratio, mach, slope)


@law(when=_can_reflect)
def von_neumann_criterion(ratio, mach, slope):
    """A Mach stem can form only if two shocks leave at least the pressure of a normal one.

    The stem is a normal shock to the flow. It joins the gas behind it to that behind the reflected
    shock at a triple point, and there the pressures must be equal. Below this lean, no stem can
    form. It holds for straight shocks in steady flow, and where regular reflection is possible,
    that is, where the criterion of detachment holds.
    """
    return _stem_pressure(ratio, mach, slope)


def kind_of_reflection(ratio, mach, slope):
    """Say if the reflection is "regular", "either" regular or with a Mach stem, or "Mach"."""
    if not _can_turn_back(ratio, mach, slope):
        return "Mach"
    return "either" if _stem_pressure(ratio, mach, slope) else "regular"


def _in_the_wedge(ratio, mach, steps, holds):
    """The slope where `holds` turns from False to True, from sound up to a steep shock."""
    low = _simulation.middle(_line_of_sound(mach**2) * exact("1.000000001")).value
    return _bisect(holds, low, exact(20), steps)


def detachment_slope(ratio, mach):
    """The steepest shock that can reflect regularly."""
    _need_shock(ratio, mach)

    def beyond(t):
        """No regular reflection is possible for a shock this steep."""
        return not _can_turn_back(ratio, mach, t)

    return _in_the_wedge(ratio, mach, 36, beyond)


def von_neumann_slope(ratio, mach):
    """The flattest shock that can grow a Mach stem while still reflecting regularly, if any."""
    top = detachment_slope(ratio, mach)
    low = _simulation.middle(_line_of_sound(mach**2) * exact("1.0001")).value

    def stem(t):
        """A Mach stem is possible."""
        return _stem_pressure(ratio, mach, t)

    if not stem(top * exact("0.999999999")):
        raise ChemError(f"at Mach {mach} no shock both reflects regularly and can form a Mach stem")
    return _bisect(stem, low, top * exact("0.999999999"), 24)


# What is known, and where it comes from.


def _refused(function, *arguments):
    """The message of the error that a call raises, or an empty text if it raises none."""
    try:
        function(*arguments)
    except ChemError as problem:
        return str(problem)
    return ""


def _near(value, printed, half_unit):
    """The value is within half a unit of the last digit of the number that a table printed."""
    return abs(value - exact(printed)) <= exact(half_unit)


def _slope_between(slope, low, high):
    """The slope is that of an angle from `low` to `high` degrees."""
    return _slope_of(exact(low)) < slope < _slope_of(exact(high))


_GAP = _BEN_DOR + " and Fig. 4 caption on page 352 (experiment of Chpoun et al. at Mach 4.96)"


@theorem
def a_normal_shock_matches_the_table_of_ames():
    """At Mach 2.2, 2.5, and 3, to the digits that the table prints.

    The table is NACA Report 1135 (Ames Research Staff, 1953), Table II, for a ratio of 7/5, read
    from the page: Mach 3 gives M2 = .4752, p2/p1 = 10.33, density 3.857, and temperature 2.679.
    It was worked out from these same equations, so it shows that they are written down
    correctly, and not that gas obeys them.
    """
    rows = [
        ("2.2", ".5471", "5.480", "2.951", "1.857", "0.0005"),
        ("2.5", ".5130", "7.125", "3.333", "2.138", "0.0005"),
        ("3", ".4752", "10.33", "3.857", "2.679", "0.005"),
    ]
    for mach, behind, pressure, density, heat, half in rows:
        m = exact(mach)
        p, d = pressure_jump(air, m), density_jump(air, m)
        ok = (
            _near(p, pressure, half)
            and _near(d, density, "0.0005")
            and _near(p / d, heat, "0.0005")
            and abs(mach_behind(air, m) - exact(behind)) < exact("0.00005")
        )
        if not ok:
            return False
    return True


_STATE = quantity("7 kg m^-3"), quantity("2 m/s"), quantity("5 Pa")  # Sound goes at 1 m/s.


@theorem
def gas_through_a_shock_keeps_mass_momentum_and_energy():
    """Mach 2 gas does. Wrong jumps do not, and a shock that pulls gas apart is refused.

    The law of the normal shock takes the jumps at Mach 2 and 3, and refuses a doubled density
    jump, a gas that stays fast, and a flow below the speed of sound.
    """
    after = state_behind(air, *_STATE)
    density, speed, pressure = _STATE
    isothermal = (density * 3, speed / 3, pressure * 3)
    not_enough = (density * 2, speed / 2, pressure * 2)
    p, d, slow = exact("9/2"), exact("8/3"), sqrt(exact("1/3"))  # Worked by hand for Mach 2.
    return (
        normal_shock(air, exact(2), p, d, slow)
        and normal_shock(air, exact(3), exact("31/3"), exact("27/7"), sqrt(exact("7/31")))
        and not normal_shock(air, exact(2), p, 2 * d, slow)
        and not normal_shock(air, exact(2), p, d, exact(2))
        and not normal_shock.applies(air, exact("1/2"), p, d, slow)
        and not normal_shock.applies(air, exact(1), p, d, slow)
        and rankine_hugoniot(air, _STATE, after)
        and not rankine_hugoniot(air, _STATE, isothermal)
        and not rankine_hugoniot(air, _STATE, not_enough)
        and "faster than its own sound" in _refused(state_behind, air, density, speed / 4, pressure)
    )


@theorem
def the_jumps_hold_for_every_strength_and_gas():
    """For every Mach number above 1 and every gas, the gas is squeezed, but not past a limit.

    The pressure rises, the density rises by less than (g + 1) / (g - 1), and the gas leaves
    slower than sound. This is a proof and not a test of some cases. Below Mach 1 the density
    would fall, which is why no shock forms there.
    """
    g, m = unknown("g", "", above=1), unknown("M2", "", above=1)
    jump, push = (g + 1) * m / ((g - 1) * m + 2), 1 + 2 * g / (g + 1) * (m - 1)
    after = ((g - 1) * m + 2) / (2 * g * m - (g - 1))
    slower = unknown("S", "", above=0)
    with given(slower < 1, slower > 0):
        pulled_apart = show((g + 1) * slower / ((g - 1) * slower + 2) < 1)
    return (
        show(jump > 1)
        and show(jump < (g + 1) / (g - 1))
        and show(push > 1)
        and show(after < 1)
        and pulled_apart
    )


@theorem
def a_strong_shock_is_the_front_of_a_blast():
    """The pressure jump is that of the blast front, less the pressure of the air ahead.

    A front of 12.5 km/s (1250 m in 0.1 s) in air at 100 kPa and 1.25 kg/m^3 is at Mach 37. Behind
    it `blast_waves` has 2 / (g + 1) of the density times the speed squared. Here the jump is worked
    out from the pressure ahead, so the two differ by the share 1 / M^2 and by nothing else. The
    density ratio stays below the limit (g + 1) / (g - 1) of the strong shock, as the blast has it.
    This is the jump across the front, seen from the front, for steady flow through it. How a moving
    blast reflects from the ground is not claimed.
    """
    density, pressure = quantity("1.25 kg m^-3"), quantity("100 kPa")
    speed = _blast_waves.front_speed(quantity("1250 m"), quantity("0.1 s"))
    after = state_behind(air, density, speed, pressure)
    mach_squared = speed**2 * density / (air * pressure)
    ram = _blast_waves.front_pressure(density, quantity("1250 m"), quantity("0.1 s"))
    return (
        after[2] - pressure == ram * (1 - 1 / mach_squared)
        and after[0] / density < _blast_waves.Blast(air).density(exact(1))
        and 1 / mach_squared < exact("1/200")
    )


@theorem
def the_weakest_shock_is_a_wave_of_sound():
    """As a shock gets flatter it turns the gas less, and a flatter one than sound is refused.

    The lines of sound of a source at twice the speed of sound lean at 30 degrees, which
    `waves` has as `mach_cone`. A shock steeper by a millionth of its slope turns the gas by less
    than 1e-5, which is nothing; a shock flatter by as much is refused.
    """
    sound = quantity("340 m/s")
    on_the_cone = _slope_of(exact(30))
    just_steeper, just_flatter = on_the_cone * exact("1.000001"), on_the_cone * exact("0.999999999")
    return (
        _waves.mach_cone(exact(30) * pi / 180, 2 * sound, sound)
        and 0 < turn_slope(air, exact(2), just_steeper) < exact("1e-5")
        and "must lean steeper" in _refused(turn_slope, air, exact(2), just_flatter)
    )


def _cases_of_the_relation():
    """Both sides of the theta-beta-Mach relation, and a wrong one."""
    return [
        (air, exact(2), exact("3/4")),
        (air, exact(2), exact(3)),
        (air, exact(5), exact("1/4")),
        (exact("5/3"), exact(3), exact(2)),
    ]


@theorem
def the_turn_follows_from_the_lean_and_the_gas():
    """Weak and strong leans at Mach 2, 3, and 5 for two gases, a wrong turn, and a flat shock.

    The relation is held against gas that is followed through the three conservation laws (the
    reduction `oblique_turn`), which does not use it. The turn that it gives is not the same as
    a turn that is twice as large. The reduction for the largest turn is held against the search only up to Mach 100.
    """
    right = all(oblique_turn.gap(r, m, t) < exact("1e-9") for r, m, t in _cases_of_the_relation())
    wrong = all(
        not theta_beta_mach(r, m, t, 2 * turn_slope(r, m, t))
        for r, m, t in _cases_of_the_relation()
    )
    return (
        right
        and wrong
        and not theta_beta_mach.applies(air, exact(2), exact("1/2"), exact("1/10"))
        and not oblique_turn.applies(air, exact(2), exact("1/2"))
        and not theta_beta_mach.applies(air, exact("1/2"), exact(2), exact("1/10"))
        and largest_turn_by_formula.applies(air, exact(100))
        and not largest_turn_by_formula.applies(air, exact(101))
        and not largest_turn_by_formula.applies(exact("21/20"), exact(2))
        and not largest_turn_by_formula.applies(air, exact("1/2"))
        and "above 1" in _refused(largest_turn, air, exact(1))
        and "above 1" in _refused(largest_turn, exact("1/2"), exact(2))
    )


_MACH = exact("4.96")
_FIVE = exact(5)


def _seen(degrees, source):
    """An angle printed in the text, as a measured slope and as the slopes at its two bounds.

    The review prints each angle to a tenth of a degree and gives no error, so the bound is one
    unit of the last digit, 0.1 degrees. That is the least that the print allows, not the error of
    the tunnel, which is not printed. The ends are given because a pattern of reflection changes
    only at the two angles, so it is the same all through the bound if it is the same at both ends.
    """
    near = exact(degrees)
    ends = _slope_of(near - exact("0.1")), _slope_of(near + exact("0.1"))
    return _slope_of(measured(f"{degrees}(1)", source)), *ends


def _kind_at(ends, wanted):
    """The pattern of reflection at Mach 4.96 is `wanted` all through the bound of an angle."""
    return all(kind_of_reflection(air, _MACH, t) == wanted for t in ends[1:])


@theorem
def the_two_criteria_give_the_published_angles():
    """The detachment and von Neumann angles at Mach 4.96, and the wedge angles at Mach 5.

    The review of Ben-Dor and others prints, for gas with a ratio of 7/5, shock angles of 39.3 and
    30.9 at Mach 4.96 and wedge angles of 27.8 and 20.9 at Mach 5. Each is worked out here from the
    theta-beta-Mach relation and the pressures alone, so it is a check of the equations against
    a calculation of other people, and not against an experiment. The angles are printed to a
    tenth of a degree, so each is accepted within half that.
    """
    detach, neumann = detachment_slope(air, _MACH), von_neumann_slope(air, _MACH)
    wedge_detach, wedge_neumann = detachment_slope(air, _FIVE), von_neumann_slope(air, _FIVE)
    return (
        _slope_between(detach, "39.25", "39.35")
        and _slope_between(neumann, "30.85", "30.95")
        and _slope_between(turn_slope(air, _FIVE, wedge_detach), "27.75", "27.85")
        and _slope_between(turn_slope(air, _FIVE, wedge_neumann), "20.85", "20.95")
    )


def _dual_domain(ratio, mach):
    """Whether some shock both reflects regularly and can grow a Mach stem, at this Mach number."""
    return _refused(von_neumann_slope, ratio, exact(mach)) == ""


@theorem
def the_two_criteria_meet_at_the_published_critical_mach_numbers():
    """The dual domain begins at Mach 2.202 for a ratio of 7/5 and at 2.470 for 5/3 (Molder).

    Ben-Dor et al. (page 350) print "2.202 for a perfect diatomic gas (g = 7/5) and 2.470 for a
    perfect monatomic gas (g = 5/3)", worked out by Molder from the two criteria. Here no shock that
    can reflect regularly can also grow a stem at 2.2015 and 2.4695, and one can at 2.2025 and
    2.4705: each printed value to its last digit, from both sides. A search for the Mach number
    where this changes gives 2.20209 and 2.46999. These are calculations by others from the same
    two criteria, not experiments. At Mach 2, six leans between sound and the detachment angle can
    all reflect regularly, and none can grow a stem.
    """
    sound, steepest = _line_of_sound(exact(4)), detachment_slope(air, exact(2))
    inside = [sound + (steepest - sound) * k / 7 for k in range(1, 7)]
    five_thirds = exact("5/3")
    top = von_neumann_slope(air, exact("2.2025")), detachment_slope(air, exact("2.2025"))
    return (
        not _dual_domain(air, "2.2015")
        and _dual_domain(air, "2.2025")
        and not _dual_domain(five_thirds, "2.4695")
        and _dual_domain(five_thirds, "2.4705")
        and top[0] < top[1]
        and all(not von_neumann_criterion(air, exact(2), t) for t in inside)
        and all(detachment_criterion(air, exact(2), t) for t in inside)
    )


@theorem
def experiment_finds_regular_and_mach_reflection_where_the_criteria_say():
    """At Mach 4.96 the patterns seen by Chpoun and others lie where the two criteria put them.

    The review prints these angles in its text and in the caption of its Fig. 4. Below the von
    Neumann angle of 30.9 degrees they saw regular reflection (29.5), at 34.5 both (the same
    incident shock gave each, depending on what came before), and at 42, beyond the detachment
    angle of 39.3, only a Mach stem. The regular reflection broke down at 37.2 degrees (printed
    "about 2.1 degrees smaller than the detachment angle"), and a Mach stem is shown at 37.5. This
    is inside the range where both patterns are possible, so it is allowed by what the laws claim:
    the detachment criterion says that no regular reflection exists beyond 39.3, not that one
    lasts up to it. It is early by 2.1 degrees, and the program does not explain why. The review
    says that three-dimensional edge effects and the kind of wind tunnel matter (hysteresis was
    hardly seen in closed tunnels) and that the regular reflection is the less stable. The MR to RR
    change was reported "very close" to the von Neumann angle, with no number, so it is not used.
    """
    low, both, high = (_seen(d, _GAP) for d in ("29.5", "34.5", "42.0"))
    broke, mach_stem = _seen("37.2", _GAP), _seen("37.5", _GAP)
    detach = detachment_slope(air, _MACH)
    return (
        _kind_at(low, "regular")
        and _kind_at(both, "either")
        and _kind_at(high, "Mach")
        and _kind_at(broke, "either")
        and _kind_at(mach_stem, "either")
        and broke[0] < detach
        and not agrees(broke[0], detach)
    )


@theorem
def a_shock_that_leans_too_much_cannot_reflect_regularly():
    """A shock with the lean of 35 degrees at Mach 4.96 can, and one at 42 degrees cannot.

    The second is steeper than the detachment angle, and no second shock can then turn the gas
    back. Asking for the second shock is refused. The first has a pair of shocks whose turns
    cancel, the second of them leaning at the slope found, and no other slope does.
    """
    slope, steep = _slope_of(exact(35)), _slope_of(exact(42))
    second = reflected_slope(air, _MACH, slope)
    return (
        detachment_criterion(air, _MACH, slope)
        and not detachment_criterion(air, _MACH, steep)
        and "cannot be regular" in _refused(reflected_slope, air, _MACH, steep)
        and regular_reflection(air, _MACH, slope, second)
        and not regular_reflection(air, _MACH, slope, second * exact("1.1"))
        and not regular_reflection(air, _MACH, slope, second / 2)
        and not regular_reflection.applies(air, exact(2), exact(10), exact(1))
        and not detachment_criterion.applies(air, exact(2), exact("1/2"))
    )


@theorem
def a_stem_can_grow_only_from_a_steep_enough_shock():
    """At Mach 4.96 a shock leaning at 25 degrees has no stem, and 35 degrees can have one.

    The pressure after the two shocks of a regular reflection is below the pressure behind a normal
    shock for the first, and above it for the second. The criterion is not asked about a shock
    beyond the detachment angle, where no regular reflection exists to compare with.
    """
    shallow, steep, beyond = (_slope_of(exact(d)) for d in (25, 35, 42))
    return (
        not von_neumann_criterion(air, _MACH, shallow)
        and von_neumann_criterion(air, _MACH, steep)
        and not von_neumann_criterion.applies(air, _MACH, beyond)
        and not von_neumann_criterion.applies(air, exact(2), exact("1/2"))
        and kind_of_reflection(air, _MACH, beyond) == "Mach"
    )
