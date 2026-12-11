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


def _not_squeezed(*case):
    """The flow is below three tenths of the speed of sound, so air can be taken as not squeezed.

    The speed of sound is the last number of the case, and the speed of the flow is the one before.
    """
    return 10 * case[-2] < 3 * case[-1]


@law(when=_not_squeezed)
def kutta_joukowski(lift, density, speed, circulation, sound_speed):
    """A body in a steady flow with no friction is pushed across the flow by density x speed x circulation.

    The push is per length of a long body, and the same for any shape. The circulation is that of
    the speed along any loop around the body, and it is what makes the pressure higher on one side.
    Approximate: friction, and the squeezing of the fluid, are left out, and the flow must be steady.
    """
    return agrees(lift, density * speed * circulation)


@law(when=_not_squeezed)
def d_alembert(drag, density, speed, size, sound_speed):
    """A body in a steady flow with no friction, without whirls, feels no force along the flow.

    `size` is the width of the body for one of unit length, or its frontal area, so that density x
    speed squared x size is a force of the same kind as the drag. Approximate: the paradox is that
    nature disagrees, as the next programs and the theorems here show. The flow has to stay
    attached to the body, and no whirls may leave it.
    """
    return agrees(drag, 0 * density * speed**2 * size)


def sphere_pressure_force(radius, density, speed):
    """The force of pressure on a ball in a steady flow with no friction, as two numbers.

    The first is the force along the flow on the whole ball, and the second the one on its upstream
    half alone. Flow past a ball has a velocity potential of (3/2) speed x radius x cos(angle) on
    its surface. The speed along the surface is the change of that over each of 64 rings, divided
    by the length of the ring along the surface, and Bernoulli gives the pressure on each ring.
    The pressures are those above the far-away one.
    """
    rings = 64
    whole = front = exact(0)
    for k in range(rings):
        angle, next_ = pi * k / rings, pi * (k + 1) / rings
        slope = 3 * (cos(next_) - cos(angle)) / (2 * (next_ - angle))
        push = -(1 - slope**2) * (sin(next_) ** 2 - sin(angle) ** 2)
        whole += push
        if 2 * k + 1 > rings:
            front += push
    scale = pi * radius**2 * density * speed**2 / 2
    return whole * scale, front * scale


# Whirls. A point whirl turns the fluid around it at a speed of circulation / (2 pi distance).


def whirl_velocity(at, whirls):
    """The velocity at a place, `(x, y)`, from whirls given as `(circulation, (x, y))`.

    Counterclockwise circulation is positive. A place on a whirl itself is an error: the speed there
    would be endless.
    """
    x, y = at
    u = v = 0 * _METRE / _SECOND
    for strength, (px, py) in whirls:
        dx, dy = x - px, y - py
        closeness = dx * dx + dy * dy
        if not closeness > 0 * closeness:
            raise ChemError("a point whirl has an endless speed at its own place")
        u -= strength * dy / (2 * pi * closeness)
        v += strength * dx / (2 * pi * closeness)
    return u, v


def _carried(strengths, count):
    """How fast every place in a state changes: whirls are carried by the others, loops by all."""

    def rule(state):
        places = [(state[i], state[i + 1]) for i in range(0, len(state), 2)]
        whirls = list(zip(strengths, places[:count], strict=True))
        rates = []
        for i, place in enumerate(places):
            others = [w for j, w in enumerate(whirls) if j != i] if i < count else whirls
            rates += whirl_velocity(place, others)
        return tuple(rates)

    return rule


def follow_whirls(strengths, places, step, count, loop=()):
    """The places of whirls, and of fluid points on a `loop` around them, after each of `count` steps.

    Each whirl is carried by the flow of all the others, and each point of the loop by the flow of
    all whirls. A state lists every `x` and `y`, whirls first. Steps follow Runge and Kutta, so
    half the step leaves about a sixteenth of the error.
    """
    if len(strengths) != len(places):
        raise ChemError("each whirl needs a circulation and a place")
    start = [x for place in [*places, *loop] for x in place]
    return _simulation.follow(_carried(strengths, len(places)), start, step, count)


def loop_circulation(state, strengths):
    """The circulation around the loop in a state of `follow_whirls`: the speed along it, added up.

    Its points are the ones after the whirls, in order, and the last joins the first. The speed is
    averaged over each side, so a loop with few points leaves an error that shrinks with the square
    of their spacing.
    """
    count = len(strengths)
    places = [(state[i], state[i + 1]) for i in range(0, len(state), 2)]
    whirls = list(zip(strengths, places[:count], strict=True))
    loop = places[count:]
    speeds = [whirl_velocity(p, whirls) for p in loop]
    total = 0 * _METRE * _METRE / _SECOND
    for k, (a, b) in enumerate(zip(loop, [*loop[1:], loop[0]], strict=True)):
        (ua, va), (ub, vb) = speeds[k], speeds[(k + 1) % len(loop)]
        total += (ua + ub) * (b[0] - a[0]) / 2 + (va + vb) * (b[1] - a[1]) / 2
    return total


def curl(velocity):
    """The vorticity of a velocity field: a function of three series that gives three series."""

    def vorticity(x, y, z):
        u, v, w = (x * 0 + part for part in velocity(x, y, z))
        d = _calculus.derivative
        return d(w, 1) - d(v, 2), d(u, 2) - d(w, 0), d(v, 0) - d(u, 1)

    return vorticity


@law
def vortex_lines_do_not_end(vorticity, point):
    """The vorticity of a flow has no source: its vortex lines close, or reach the edge (Helmholtz).

    `vorticity` takes three series, `x`, `y`, and `z`, and gives its three parts as series. The
    law asks that its divergence is 0 at `point`. Then what goes into a piece of vortex tube comes
    out of it, and the strength of the tube is the same along it. Holds for any fluid, since it is
    only about what a vorticity can be: it is the curl of a speed.
    """
    x, y, z = _calculus.variables(*point, order=2)
    wx, wy, wz = vorticity(x, y, z)
    d = _calculus.derivative
    return agrees((d(wx, 0) + d(wy, 1) + d(wz, 2)).value, 0)


def _unspread(here, there, radius, age, viscosity):
    """Friction has spread the vorticity by under a tenth of the radius of the tube: 400 nu t < r^2.

    A whirl spreads over a width of about the root of 4 x viscosity x time (Lamb and Oseen).
    """
    return 400 * viscosity * age < radius**2


@law(when=_unspread)
def helmholtz_tube(here, there, radius, age, viscosity):
    """The strength of a vortex tube is the same along it: vorticity x cross-section (Helmholtz).

    `here` and `there` each hold a vorticity and the area of the tube at the place. The tube may
    stretch, and it then spins faster where it is thinner. Holds for flow without friction, so
    for a tube that was made not long ago, as far as its `radius` is concerned.
    """
    return agrees(here[0] * here[1], there[0] * there[1])
