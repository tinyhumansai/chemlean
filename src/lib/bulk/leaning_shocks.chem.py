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
"""

from chemlean import *

_blast_waves = use("blast_waves")
_gases = use("gases")
_waves = use("waves")

air = exact("7/5")

_BEN_DOR = "Ben-Dor, Ivanov, Vasilev, Elperin, Progress in Aerospace Sciences 38 (2002) 347-387"
_NACA = "NACA Report 1135 (Ames Research Staff, 1953), Table II, gamma = 7/5"


def _need_air(ratio):
    """Refuse a ratio of heat capacities that is not above 1."""
    if not ratio > 1:
        raise ChemError(f"the ratio of heat capacities must be above 1, not {ratio}")


def _need_shock(ratio, mach):
    """Refuse a flow that is not supersonic: only supersonic gas meets a shock."""
    _need_air(ratio)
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
    (d1, u1, p1), (d2, u2, p2) = before, after
    heat = ratio / (ratio - 1)
    return (
        agrees(d1 * u1, d2 * u2)
        and agrees(p1 + d1 * u1**2, p2 + d2 * u2**2)
        and agrees(heat * p1 / d1 + u1**2 / 2, heat * p2 / d2 + u2**2 / 2)
    )


def _faster_than_sound(ratio, mach, pressure_ratio, density_ratio, mach_after):
    """The gas ahead is supersonic (Mach number above 1), and the gas has a ratio above 1."""
    return ratio > 1 and mach > 1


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


def _steeper(ratio, mach, slope, turn):
    """The slope is above that of the lines of sound, 1 / sqrt(M^2 - 1), and the ratio is above 1."""
    return ratio > 1 and mach > 1 and slope > 0 and _leans(mach**2, slope)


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
    if not _leans(mach**2, slope) or not slope > 0:
        raise ChemError(f"a shock at Mach {mach} must lean steeper than 1 / sqrt(M^2 - 1)")
    return _quick(ratio, mach**2, slope)[0]


def mach_behind_oblique(ratio, mach, slope):
    """The Mach number behind a leaning shock. Behind a steep one it is below 1."""
    turn_slope(ratio, mach, slope)
    return sqrt(_quick(ratio, mach**2, slope)[1])
