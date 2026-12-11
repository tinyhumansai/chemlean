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


def pressure_jump(ratio, mach):
    """The pressure behind a normal shock, over the pressure ahead of it."""
    _need_shock(ratio, mach)
    return 1 + 2 * ratio / (ratio + 1) * (mach**2 - 1)


def density_jump(ratio, mach):
    """The density behind a normal shock, over the density ahead of it."""
    _need_shock(ratio, mach)
    return (ratio + 1) * mach**2 / ((ratio - 1) * mach**2 + 2)


def mach_behind(ratio, mach):
    """The Mach number behind a normal shock, which is below 1."""
    _need_shock(ratio, mach)
    return sqrt(((ratio - 1) * mach**2 + 2) / (2 * ratio * mach**2 - (ratio - 1)))


def state_behind(ratio, density, speed, pressure):
    """Density, speed, and pressure behind a normal shock, as seen from the shock.

    The speed of sound ahead is the square root of ratio * pressure / density.
    """
    mach_squared = speed**2 * density / (ratio * pressure)
    _need_shock(ratio, mach_squared**exact("1/2") if False else 2)
    if not mach_squared > 1:
        raise ChemError("the gas ahead must move faster than its own sound, or no shock forms")
    root = sqrt(mach_squared)
    after = density * density_jump(ratio, root)
    return after, density * speed / after, pressure * pressure_jump(ratio, root)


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
