"""Surfaces of liquids: surface tension as energy per area, and what it does to drops and tubes.

A surface costs energy, so a liquid pulls itself into the least area that it can. That one fact
gives the pressure inside a drop or bubble (Young and Laplace), the climb of a liquid in a thin
tube (Jurin), the break-up of a jet into drops (Plateau and Rayleigh), and the higher vapour
pressure of small drops (Kelvin). Each formula is held against a raw search for the least energy.
Gravity matters only on scales above the capillary length, which is about 2.7 mm for water.
"""

from chemlean import *

_constants = use("constants")
_fluids = use("fluids")
_thermodynamics = use("thermodynamics")
_calculus = use("calculus")

_R = _constants.gas_constant
_g = _constants.standard_gravity


def surface_energy(tension, area):
    """The energy that a surface of this area holds, above the same liquid inside."""
    return tension * area


def capillary_length(tension, density, gravity=_g):
    """The size above which gravity beats surface tension: the square root of tension over weight."""
    return sqrt(tension / (density * gravity))


def curvature(radius, other=None):
    """How much a surface bends: one over each radius, added. A radius is negative if the surface
    is hollow, as in a meniscus that climbs the wall. `other` is None for a surface that is
    straight in the other direction, as along a jet."""
    return 1 / radius + (0 * (1 / radius) if other is None else 1 / other)


@law
def film_pull(force, tension, length):
    """A film with two faces pulls on a bar of this length with twice the tension times the length.

    Tension is force per length, and so it is also energy per area.
    """
    return agrees(force, 2 * tension * length)


def _smooth(excess, tension, radius, other=None):
    """The smaller radius of the surface is at least 1 nm."""
    return min(abs(radius), abs(radius if other is None else other)) >= quantity("1 nm")


@law(when=_smooth)
def laplace(excess, tension, radius, other=None):
    """The pressure just inside a curved surface is higher by the tension times its curvature.

    A drop of radius r has 2 tension / r. Approximate: the surface must be much thicker than
    a molecule, and it is taken to be at rest. Droplets down to 1 nm keep nearly the tension of
    the bulk liquid (Dobruskin, arXiv:1006.2542, section on surface layers).
    """
    return agrees(excess, tension * curvature(radius, other))


def _hollow(height, tension, density, radius, angle):
    """The radius of the tube is below a fifth of the capillary length."""
    return radius * 5 < capillary_length(tension, density)


def jurin_height(tension, density, radius, angle):
    """How far a liquid climbs a thin tube, above the pool: 2 tension cos(angle) / (density g r).

    A liquid that wets the glass has a small angle and climbs. One with an angle over a quarter
    turn is pushed down, and the height is negative.
    """
    return 2 * tension * cos(angle) / (density * _g * radius)


@law(when=_hollow)
def jurin(height, tension, density, radius, angle):
    """A liquid climbs a thin tube until the weight of the column equals the pull of the wall.

    Approximate: to about 1% when the tube is under a fifth of the capillary length wide, as the
    meniscus is then a part of a sphere and holds a little liquid more than the column does.
    The height is that of the lowest point of the meniscus.
    """
    return agrees(height, jurin_height(tension, density, radius, angle))


def _grow_a_drop(tension, radius):
    """Blow up a drop a little and down a little, and find the pressure that balances the energy.

    The surface costs tension times area, and the pressure lends back pressure times volume. The
    pressure is searched by halving, until the two changes cancel. A common factor of 4 pi is
    left out of area and volume. It cancels.
    """
    step = radius / 100
    area = (radius + step) ** 2 - (radius - step) ** 2
    volume = ((radius + step) ** 3 - (radius - step) ** 3) / 3
    low, high = 0 * tension / radius, tension / radius
    while tension * area - high * volume > 0 * tension * area:
        high = 2 * high
    for _ in range(60):
        middle = (low + high) / 2
        if tension * area - middle * volume > 0 * tension * area:
            low = middle
        else:
            high = middle
    return (low + high) / 2


@reduction(
    of=_grow_a_drop,
    tried=[
        (quantity("72.74 mN/m"), quantity("1 mm")),
        (quantity("22.657 mN/m"), quantity("5 um")),
        (quantity("486 mN/m"), quantity("40 nm")),
    ],
    within=exact("1/10000"),
)
def drop_excess_pressure(tension, radius):
    """The pressure inside a drop is 2 tension / radius higher. Inside a bubble of soap, with
    two faces, it is twice that."""
    return 2 * tension / radius


def _lift_by_energy(tension, density, radius, angle):
    """Lift a liquid in a tube and find the height of least energy, by halving.

    Three energies add up. The wall that the liquid wets gains tension times cos(angle) per area.
    The meniscus is part of a sphere that meets the wall at the angle, and it holds tension times
    its area. The liquid in the tube, and in the meniscus, is lifted against gravity. A common
    factor of pi is left out. The result is the height of the lowest point of the meniscus.
    """
    cap_radius = radius / cos(angle)
    sag = cap_radius * (1 - sin(angle))
    lifted = radius**2 * sag - cap_radius * sag**2 + sag**3 / 3

    def slope(height):
        wall = -2 * tension * radius * cos(angle)
        weight = density * _g * (radius**2 * height + lifted)
        return wall + weight

    low, high = 0 * radius, radius
    while slope(high) < 0 * tension * radius:
        high = 2 * high
    for _ in range(40):
        middle = (low + high) / 2
        if slope(middle) < 0 * tension * radius:
            low = middle
        else:
            high = middle
    return (low + high) / 2 + sag * 0


def _wets_and_is_thin(tension, density, radius, angle):
    """The tube is under a fifth of the capillary length wide, and the liquid wets it."""
    return _hollow(0, tension, density, radius, angle) and angle < pi / 3 + exact("0.01")


@reduction(
    of=_lift_by_energy,
    when=_wets_and_is_thin,
    tried=[
        (quantity("72.74 mN/m"), quantity("998.2 kg/m^3"), quantity("0.5 mm"), 0 * pi),
        (quantity("72.74 mN/m"), quantity("998.2 kg/m^3"), quantity("0.2 mm"), pi / 3),
        (quantity("22.657 mN/m"), quantity("766.25 kg/m^3"), quantity("0.5 mm"), pi / 18),
    ],
    within=exact("1/100"),
)
def jurin_by_formula(tension, density, radius, angle):
    """The height of the meniscus follows Jurin's formula, with its pull and weight.

    Approximate, to 1%, for a wetting liquid in a tube under a fifth of the capillary length wide.
    """
    return jurin_height(tension, density, radius, angle)
