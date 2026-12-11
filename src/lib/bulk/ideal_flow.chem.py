"""Flow with no friction: d'Alembert's paradox, Kutta and Joukowski's lift, and Helmholtz's vortices.

Without friction, a steady flow past a body pushes on it from the front and the back alike, and the
body feels no drag. Circulation around it gives a push at a right angle to the flow, a lift. Vortices
stay with the fluid and keep their strength. The pressure over a body is added up panel by panel,
and whirls are followed in time. Nature does feel drag, and it comes from the friction that these
laws leave out.

All of it is approximate in the same way: the fluid cannot be squeezed, it has no friction, and its
flow has no whirl except the ones that are put in. Sums over panels leave an error that shrinks as
the square of the panel size.
"""

from chemlean import *

_fluids = use("fluids")
_viscous = use("viscous_flow")
_calculus = use("calculus")
_simulation = use("simulation")

_PANELS = 256
_METRE, _SECOND = quantity("1 m"), quantity("1 s")


# Flow past a body, with the pressure added up over its surface.


def body(radius, focus, centre):
    """A smooth body that a flow with no friction passes, along its length, in two dimensions.

    It is a circle of `radius` around `centre` (two lengths, from the middle of the plane), moved by
    z -> z + focus^2 / z (Joukowski). With `centre` at 0 it is an ellipse, and a circle with
    `focus` 0. A centre off the middle bends it into a lopsided shape with a fat nose and a thin
    tail. The circle must surround both points z = focus and z = -focus, or the body has a corner.
    """
    x, y = centre
    if not (radius > 0 * radius and focus >= 0 * radius):
        raise ChemError("the radius must be above zero and the focus must not be below zero")
    if not ((focus - x) ** 2 + y**2 < radius**2 and (focus + x) ** 2 + y**2 < radius**2):
        raise ChemError("the circle must surround both foci, so move its centre or make it bigger")
    return thing("body", radius=radius, focus=focus, centre=(x, y))


def _length(z):
    return sqrt(z.re**2 + z.im**2)


def pressure_force(shape, density, speed, circulation, incidence):
    """The drag and the lift on a body per length, as the sum over 256 panels (see `panel_force`)."""
    return panel_force(shape, density, speed, circulation, incidence, _PANELS)


def panel_force(shape, density, speed, circulation, incidence, panels):
    """Add up the pressure over the surface of a body in a steady flow, per length of the body.

    Gives the part of the force along the flow (the drag) and across it (the lift), with the lift
    positive when the circulation runs clockwise. The flow comes at `incidence` radians, a plain
    number, to the length of the body. Its speed along the surface is worked out from a complex
    velocity potential, then Bernoulli gives the pressure on each of `panels` panels, and the force is the
    sum of pressure times panel. A pressure that is the same everywhere adds up to nothing on a
    closed body, so it is left out: the pressures are those above the far-away one.
    """
    a, c = shape.radius, shape.focus / shape.radius
    middle_ = amplitude(shape.centre[0] / a, shape.centre[1] / a)
    flow_in, flow_out = phase(incidence), phase(-incidence)
    swirl = amplitude(0, circulation / (speed * a) / (2 * pi))
    edges = []
    for k in range(panels + 1):
        z = middle_ + phase(2 * pi * k / panels)
        edges.append(z + c * c / z)
    along = across = exact(0)
    for k in range(panels):
        turn = phase(2 * pi * (2 * k + 1) / (2 * panels))
        z = middle_ + turn
        velocity = flow_out - flow_in / (turn * turn) + swirl / turn
        v = _length(velocity) / _length(1 - c * c / (z * z))
        side = edges[k + 1] - edges[k]
        along -= (1 - v * v) * side.im
        across += (1 - v * v) * side.re
    scale = density * speed**2 * a / 2
    return (
        scale * (along * cos(incidence) + across * sin(incidence)),
        scale * (across * cos(incidence) - along * sin(incidence)),
    )


def pressure_lift(density, speed, circulation, shape, incidence):
    """The lift on a body per length, from the sum of the pressure over its surface."""
    return pressure_force(shape, density, speed, circulation, incidence)[1]


def pressure_drag(density, speed, circulation, shape, incidence):
    """The drag on a body per length, from the sum of the pressure over its surface."""
    return pressure_force(shape, density, speed, circulation, incidence)[0]


def _resolved(density, speed, circulation, shape, incidence):
    """The circle clears both foci by a tenth of its radius, and the circulation is at least half the speed times the radius.

    The first keeps the tail from getting too thin for panels. The second keeps the lift well above
    what a sum over panels gets wrong even with no circulation.
    """
    a, c = shape.radius, shape.focus
    x, y = shape.centre
    clear = all((c * s - x) ** 2 + y**2 < (9 * a / 10) ** 2 for s in (1, -1))
    return clear and 2 * abs(circulation) >= speed * a


_shapes = [
    body(quantity("1 m"), quantity("0.6 m"), (quantity("-0.1 m"), quantity("0.15 m"))),
    body(quantity("1 m"), quantity("0.5 m"), (quantity("0 m"), quantity("0 m"))),
    body(quantity("2 m"), quantity("1.5 m"), (quantity("-0.2 m"), quantity("-0.1 m"))),
]
_AIR, _WIND = quantity("1.2 kg/m^3"), quantity("10 m/s")


@reduction(
    of=pressure_lift,
    tried=[
        (_AIR, _WIND, quantity("5 m^2/s"), _shapes[0], exact("1/10")),
        (_AIR, _WIND, quantity("-6 m^2/s"), _shapes[1], exact("-1/5")),
        (_AIR, quantity("40 m/s"), quantity("45 m^2/s"), _shapes[2], exact("3/10")),
    ],
    within=exact("0.001"),
    when=_resolved,
)
def lift_from_circulation(density, speed, circulation, shape, incidence):
    """The lift per length is the density, the speed, and the circulation (Kutta and Joukowski).

    The shape of the body and the angle of the flow do not matter.
    """
    return density * speed * circulation
