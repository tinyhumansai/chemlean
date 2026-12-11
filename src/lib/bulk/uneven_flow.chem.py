"""A small ball in slow flow that is not the same everywhere: the laws of Faxen.

Stokes gave the drag on a ball in flow that is the same everywhere. Where the flow bends, the ball
feels different speeds on different sides, and Faxen showed that the drag follows the average
of the flow over the ball's surface: the speed at its centre, plus a^2/6 times how much the flow
curves there. The flow's spin turns the ball. A ball that nothing pushes then lags the fluid at its
centre, which is why a ball in the middle of a pipe is slower than the water there. This is not the
wall correction that Faxen also found, for a ball moving beside a wall. No wall is in the model.
"""

from functools import cache as _cache

from chemlean import *

_fluids = use("fluids")
_viscous = use("viscous_flow")
_calculus = use("calculus")


def _plus(terms):
    """Add quantities, starting from the first."""
    terms = list(terms)
    return sum(terms[1:], terms[0])


def _size(v):
    """The length of a vector of quantities."""
    return sqrt(_plus(x * x for x in v))


def _all_agree(found, expected):
    return all(agrees(f, e) for f, e in zip(found, expected, strict=True))


@_cache
def _directions(bands, /):
    """Directions out of a sphere, each with its share of the surface. The shares add up to 1.

    The sphere is cut into rings that are equally wide in t = tan(theta / 2), which is a ratio of
    whole numbers for each ring, so no root is needed. Each ring has four points, a quarter turn
    apart, and a mirror ring below. Rings in the middle of a step count 2/3 and rings on the edges
    of steps 1/3, which is Simpson's rule: its error falls by 16 when the steps are halved.
    """
    rings = [(exact(f"{2 * k + 1}/{2 * bands}"), exact("2/3")) for k in range(bands)]
    edge = exact("1/3")
    rings += [(exact(f"{j}/{bands}"), edge / (1 + (j == bands))) for j in range(1, bands + 1)]
    points = []
    for t, count in rings:
        wide = 1 + t * t
        up, out = (1 - t * t) / wide, 2 * t / wide
        share = count * t / wide**2  # the area of the ring, up to a factor that all rings share
        for side in (up, -up):
            for direction in ((out, 0, side), (0, out, side), (-out, 0, side), (0, -out, side)):
                points.append((direction, share))
    total = sum(share for _, share in points)
    return tuple((direction, share / total) for direction, share in points)


def _seen(flow, centre, radius, bands):
    """The direction, share, and flow at each piece of the surface of a ball."""
    return [
        (n, share, flow(*(c + radius * k for c, k in zip(centre, n, strict=True))))
        for n, share in _directions(bands)
    ]


def surface_average(flow, centre, radius, bands=10):
    """The average of a flow over the surface of a ball, from the flow alone.

    `flow(x, y, z)` gives the three parts of the speed. The ball is cut into `16 * bands` pieces of
    different size, and the flow at each piece is weighted by its area. Nothing of Faxen is used.
    """
    seen = _seen(flow, centre, radius, bands)
    return tuple(_plus(share * u[i] for _, share, u in seen) for i in range(3))


def spin_from_surface(flow, centre, radius, bands=10):
    """The spin that a ball gets from the flow, found from its surface alone.

    Flow that turns like a solid at w moves the point at direction n at w x (a n), and the average
    of n x u over the surface is then 2/3 of w times a. So 3 / (2 a) times it is the spin.
    """
    seen = _seen(flow, centre, radius, bands)
    turned = [
        (share, (n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]))
        for n, share, u in seen
    ]
    return tuple(3 * _plus(share * v[i] for share, v in turned) / (2 * radius) for i in range(3))


def _slopes(flow, at, *by):
    """Each part of the flow, differentiated by the coordinates named in `by` (0, 1, or 2).

    A part that does not change comes back as a plain 0, so it is given its unit here.
    """
    x, y, z = _calculus.variables(*at, order=2)
    unit = Quantity(exact(1), flow(*at)[0].dimension) / Quantity(exact(1), at[0].dimension) ** len(
        by
    )
    found = [_calculus.derivative(0 * x + part, *by).value for part in flow(x, y, z)]
    return [f if isinstance(f, Quantity) else f * unit for f in found]


def laplacian(flow, at):
    """How much the flow curves at a point: the second slopes of each part, added up.

    `flow` takes x, y, and z as quantities and gives the three parts of the speed as quantities.
    """
    ones = [_slopes(flow, at, j, j) for j in range(3)]
    return tuple(_plus(ones[j][i] for j in range(3)) for i in range(3))


def curl(flow, at):
    """How much the flow turns at a point, twice the spin of a leaf that floats in it."""
    d = [_slopes(flow, at, j) for j in range(3)]  # d[j][i]: part i by coordinate j
    return (d[1][2] - d[2][1], d[2][0] - d[0][2], d[0][1] - d[1][0])


def poiseuille(centre_speed, pipe_radius):
    """The flow of a round pipe along z with its axis at x = y = 0, as a function of x, y, and z."""
    nothing = 0 * centre_speed
    return lambda x, y, z: (nothing, nothing, centre_speed * (1 - (x**2 + y**2) / pipe_radius**2))


def _against_fluid(flow, curving, velocity, radius):
    """What the ball moves against: the flow averaged over the ball, less the ball's speed."""
    return tuple(f + radius**2 * c / 6 - v for f, c, v in zip(flow, curving, velocity, strict=True))


def _creeping(force, density, viscosity, radius, velocity, flow, curving):
    """The ball creeps: the Reynolds number of its speed against the fluid is below 0.1."""
    seen = _size(_against_fluid(flow, curving, velocity, radius))
    return _fluids.reynolds(density, seen, 2 * radius, viscosity) < exact("0.1")


@law(when=_creeping)
def faxen_force(force, density, viscosity, radius, velocity, flow, curving):
    """The force of the fluid on a ball: Stokes drag, with the flow averaged over the ball.

    It is 6 pi mu a times (the flow at the centre + a^2/6 times its curving there - the ball's
    speed), for each direction. `flow` and `curving` are the speed and its Laplacian at the
    centre of the ball, if the ball were not there. Exact when the flow around is itself a
    creeping one, as its curving then does not change from place to place, and the average over the
    surface has no more terms. Otherwise off by terms of order a^4. The walls are far away, and the
    ball creeps: the Reynolds number of its speed against the fluid is below 0.1.
    """
    seen = _against_fluid(flow, curving, velocity, radius)
    return _all_agree(force, tuple(6 * pi * viscosity * radius * s for s in seen))


def _half(turning, spin):
    return tuple(c / 2 - s for c, s in zip(turning, spin, strict=True))


def _turning_slowly(torque, density, viscosity, radius, spin, turning):
    """The ball turns slowly against the fluid: the Reynolds number of its rim is below 0.1."""
    seen = _size(_half(turning, spin)) * radius
    return _fluids.reynolds(density, seen, radius, viscosity) < exact("0.1")


@law(when=_turning_slowly)
def faxen_torque(torque, density, viscosity, radius, spin, turning):
    """The torque of the fluid on a ball: 8 pi mu a^3 times (half the curl of the flow - the spin).

    `turning` is the curl of the flow at the centre of the ball. A ball that nothing turns
    spins at half of it. The Reynolds number of the ball's rim against the fluid is below 0.1.
    """
    return _all_agree(
        torque, tuple(8 * pi * viscosity * radius**3 * s for s in _half(turning, spin))
    )


def _small_in_the_pipe(centre_speed, ball_radius, pipe_radius, offset):
    """The ball is at most a fifth as wide as the pipe, and lies wholly inside it."""
    zero = 0 * offset
    return zero < ball_radius * 5 <= pipe_radius and zero <= offset < pipe_radius - ball_radius


def _off_the_axis(centre_speed, ball_radius, pipe_radius, offset):
    """As for the speed, and the ball is off the axis, where the flow does not turn."""
    return (
        _small_in_the_pipe(centre_speed, ball_radius, pipe_radius, offset) and offset > 0 * offset
    )


def _average_in_a_pipe(centre_speed, ball_radius, pipe_radius, offset):
    """The speed of a ball that nothing pushes: the flow averaged over its surface in pieces."""
    where = (offset, 0 * offset, 0 * offset)
    return surface_average(poiseuille(centre_speed, pipe_radius), where, ball_radius)[2]


def _spin_in_a_pipe(centre_speed, ball_radius, pipe_radius, offset):
    """The spin of a ball that nothing turns, about the y axis, found from n x u on its surface."""
    where = (offset, 0 * offset, 0 * offset)
    return spin_from_surface(poiseuille(centre_speed, pipe_radius), where, ball_radius)[1]


_radius, _speed = quantity("1 cm"), quantity("2 cm/s")
_cases = [
    (_speed, _radius / 20, _radius, quantity("0 m")),
    (_speed, _radius / 5, _radius, quantity("0 m")),
    (_speed, _radius / 10, _radius, _radius / 2),
    (_speed, _radius / 5, _radius, 3 * _radius / 5),
    (_speed, _radius / 20, _radius, 9 * _radius / 10),
]


@reduction(of=_average_in_a_pipe, when=_small_in_the_pipe, tried=_cases, within=exact("0.00005"))
def free_ball_speed(centre_speed, ball_radius, pipe_radius, offset):
    """How fast a ball that nothing pushes goes along a pipe, `offset` from the axis.

    The speed of the fluid at the centre of the ball, less 2/3 of (a / R)^2 times the speed on the
    axis. So it always lags, more for a larger ball. The walls are not in the model: they slow a
    real ball further, by an amount that this program does not know. Approximate: to 1 part in
    20,000 of the average that it replaces, which is the error of the raw sum.
    """
    return centre_speed * (1 - (offset**2 + 2 * ball_radius**2 / 3) / pipe_radius**2)


@reduction(of=_spin_in_a_pipe, when=_off_the_axis, tried=_cases[2:], within=exact("0.00005"))
def free_ball_spin(centre_speed, ball_radius, pipe_radius, offset):
    """How fast a ball that nothing turns spins in a pipe, about the axis across its path.

    Half the curl of the flow at the centre of the ball: the offset times the speed on the axis,
    over the radius of the pipe squared. The size of the ball does not matter, as the flow is no
    more than quadratic. The walls are not in the model.
    """
    return offset * centre_speed / pipe_radius**2


_water, _mu, _bead = quantity("1000 kg/m^3"), quantity("0.93 mPa s"), quantity("0.77 um")
_no_speed, _no_turn, _no_force, _no_torque = (
    quantity("0 m/s"),
    quantity("0 s^-1"),
    quantity("0 N"),
    quantity("0 N m"),
)
_none, _flat = (_no_speed,) * 3, (quantity("0 m^-1 s^-1"),) * 3
_still, _calm, _free = (_no_force,) * 3, (_no_torque,) * 3, (_no_turn,) * 3


@theorem
def a_bead_in_still_water_feels_the_drag_that_stokes_found():
    """Beads 1.54 um wide in water were measured to drag at 13.4(2) nN s/m. Then 2/3 or 3/2 of it fail.

    The flow is the same everywhere, so only the first part of the law is tested, and not the part
    for curving. The viscosity of water at 23 C and the width of the bead are the values that the
    authors give, with 2.3% for both together, inside the bound of the measurement.
    """
    # Schaffer, Norrelykke and Howard, Langmuir 23, 3654 (2007), arXiv:physics/0603037, Sect. V.A.
    drag = measured("13.4(2) nN s/m", "Schaffer et al. 2007, bulk value, mean of 21 beads")
    slip = quantity("1 um/s")
    pushed = (_no_speed, _no_speed, -slip)

    def agree(per_speed):
        force = (_no_force, _no_force, per_speed * slip)
        return faxen_force(force, _water, _mu, _bead, pushed, _none, _flat)

    return agree(drag) and not agree(drag * 2 / 3) and not agree(drag * 3 / 2)


@theorem
def a_ball_in_a_shear_flow_goes_with_the_fluid_but_spins_at_half_the_shear():
    """In u = (g y, 0, 0) the flow does not curve, so only the spin changes (Jeffery, 1922)."""
    shear, where = quantity("3 s^-1"), (quantity("0.2 m"),) * 3

    def flow(x, y, z):
        return (shear * y, 0 * shear * y, 0 * shear * y)

    here, turning = flow(*where), curl(flow, where)
    half = tuple(c / 2 for c in turning)
    return (
        _all_agree(laplacian(flow, where), _flat)
        and faxen_force(_still, _water, _mu, _bead, here, here, laplacian(flow, where))
        and faxen_torque(_calm, _water, _mu, _bead, half, turning)
        and not faxen_torque(_calm, _water, _mu, _bead, _free, turning)
        and agrees(half[2], -shear / 2)
    )


@theorem
def a_ball_spinning_in_still_water_is_slowed_by_a_torque_of_8_pi_mu_a_cubed():
    """A ball that turns at w in still fluid feels 8 pi mu a^3 w against it, as in the textbooks.

    The same torque pushes a ball held still in flow that spins at w, which is half its curl.
    """
    spin = quantity("0.0002 s^-1")
    turn, double = (_no_turn, _no_turn, spin), (_no_turn, _no_turn, 2 * spin)
    torque = 8 * pi * _mu * _bead**3 * spin
    against, pushed = (_no_torque, _no_torque, -torque), (_no_torque, _no_torque, torque)
    return (
        faxen_torque(against, _water, _mu, _bead, turn, _free)
        and faxen_torque(pushed, _water, _mu, _bead, _free, double)
        and not faxen_torque(pushed, _water, _mu, _bead, turn, _free)
        and not faxen_torque(
            (_no_torque, _no_torque, -torque * 3 / 4), _water, _mu, _bead, turn, _free
        )
    )


@theorem
def the_curving_of_a_pipe_flow_is_its_pressure_drop_over_the_viscosity():
    """For a creeping flow mu times the Laplacian of the speed is the slope of the pressure."""
    pipe, drop, viscosity = quantity("1 cm"), quantity("4 Pa/m"), quantity("1 mPa s")
    centre = _viscous.through_a_pipe(pipe, drop, viscosity)(quantity("0 m"))
    flow = poiseuille(centre, pipe)
    curving = laplacian(flow, (quantity("2 mm"), quantity("1 mm"), quantity("3 mm")))
    return agrees(curving[2], -drop / viscosity) and agrees(curving[0], 0 * curving[2])


@theorem
def the_flow_of_a_pipe_is_a_creeping_flow_so_the_law_has_no_more_terms():
    """It obeys the equations of Navier and Stokes, and is a parabola: no slopes past the second."""
    friction, drop = exact(2), exact(8)

    def pipe(t, x, y, z):
        return -drop * z, 0, 0, drop * (1 - x**2 - y**2) / (4 * friction)

    event = (exact("1/2"), exact("1/3"), exact("1/4"), 1)
    return _viscous.navier_stokes(_viscous.Flow(pipe, friction, event))


@theorem
def a_ball_on_the_axis_of_a_pipe_goes_slower_by_two_thirds_of_a_over_r_squared():
    """A ball 1/20 as wide as the pipe goes at 599/600 of the speed on the axis, with no push."""
    pipe, ball, centre, zero = quantity("1 cm"), quantity("0.5 mm"), _speed, quantity("0 m")
    flow, at = poiseuille(centre, pipe), (zero,) * 3
    goes = free_ball_speed(centre, ball, pipe, zero)
    velocity = (_no_speed, _no_speed, goes)
    push = faxen_force(_still, _water, _mu, ball, velocity, flow(*at), laplacian(flow, at))
    return goes == centre * exact("599/600") and push


@theorem
def the_formula_makes_every_ball_lag_the_water_at_its_centre_and_a_bigger_ball_lag_more():
    """For every size, pipe, and offset `s`, with `u` the speed on the axis."""
    u = unknown("u", "m/s", above=0)
    a, b, pipe, s = (unknown(n, "m", above=0) for n in ("a", "b", "R", "s"))

    def goes(size):
        return free_ball_speed.formula(u, size, pipe, s)

    with given(pipe > a, a > 0):
        slower_than_water = show(goes(a) < u * (1 - s**2 / pipe**2), using=[u * a * a > 0])
    with given(b > a, a > 0, pipe > 0):
        bigger_lags = show(goes(b) < goes(a), using=[u * (b * b - a * a) > 0])
    return slower_than_water and bigger_lags


@theorem
def a_ball_off_the_axis_spins_and_one_on_the_axis_does_not():
    """The spin is the offset times the speed on the axis, over R^2. On the axis it is nothing."""
    pipe, ball, offset, zero = quantity("1 cm"), quantity("1 mm"), quantity("4 mm"), quantity("0 m")
    spin = free_ball_spin(_speed, ball, pipe, offset)
    flow = poiseuille(_speed, pipe)
    turning = curl(flow, (offset, zero, zero))
    return (
        agrees(spin, quantity("0.8 s^-1"))
        and agrees(turning[1] / 2, spin)
        and all(agrees(s, _no_turn) for s in spin_from_surface(flow, (zero,) * 3, ball))
    )


@theorem
def the_formulas_hold_at_the_corners_of_their_range():
    """The widest ball, and the ball nearest the wall, are still within the tolerance."""
    pipe = quantity("1 cm")
    corners = [
        (_speed, pipe / 5, pipe, pipe * exact("0.799")),
        (_speed, pipe / 20, pipe, pipe * exact("0.949")),
        (_speed, pipe / 100, pipe, pipe * exact("0.989")),
        (_speed, pipe / 5, pipe, pipe * exact("0.4")),
        (_speed, pipe / 10, pipe, pipe * exact("0.899")),
        (_speed, pipe / 5, pipe, quantity("0 m")),
    ]
    limit = exact("0.00005")
    return all(abs(free_ball_speed.gap(*c)) < limit for c in corners) and all(
        abs(free_ball_spin.gap(*c)) < limit for c in corners[:-1]
    )


@theorem
def more_pieces_do_not_move_the_average_or_the_spin():
    """Twice and four times as many pieces move each by less than a third of the tolerance."""
    pipe, zero = quantity("1 cm"), quantity("0 m")
    flow, ball, where = poiseuille(_speed, pipe), pipe / 5, (pipe * exact("0.79"), zero, zero)
    speed, spin = surface_average(flow, where, ball)[2], spin_from_surface(flow, where, ball)[1]
    third = exact("0.00005") / 3
    return all(
        abs(surface_average(flow, where, ball, bands)[2] - speed) / speed < third
        and abs(spin_from_surface(flow, where, ball, bands)[1] - spin) / spin < third
        for bands in (20, 40)
    )


@theorem
def balls_that_are_too_fast_too_wide_or_too_near_the_wall_are_outside_the_laws():
    """A ball 0.5 mm wide in water creeps below 0.09 mm/s, and turns slowly below 0.37 / s.

    A ball in a pipe is covered up to a fifth of the pipe's width, and while it lies inside.
    """
    ball, pipe, zero = quantity("0.5 mm"), quantity("1 cm"), quantity("0 m")

    def force_case(speed):
        return (_still, _water, _mu, ball, (_no_speed, _no_speed, speed), _none, _flat)

    def torque_case(spin):
        return (_calm, _water, _mu, ball, (_no_turn, _no_turn, spin), _free)

    return (
        faxen_force.applies(*force_case(quantity("90 um/s")))
        and not faxen_force.applies(*force_case(quantity("100 um/s")))
        and not faxen_force.applies(*force_case(quantity("1 m/s")))
        and faxen_torque.applies(*torque_case(quantity("0.3 s^-1")))
        and not faxen_torque.applies(*torque_case(quantity("0.5 s^-1")))
        and free_ball_speed.applies(_speed, pipe / 5, pipe, zero)
        and not free_ball_speed.applies(_speed, pipe * exact("0.21"), pipe, zero)
        and not free_ball_speed.applies(_speed, pipe / 5, pipe, pipe * exact("0.8"))
        and not free_ball_speed.applies(_speed, pipe / 5, pipe, -pipe / 10)
        and not free_ball_speed.applies(_speed, zero, pipe, zero)
        and free_ball_spin.applies(_speed, pipe / 10, pipe, pipe / 2)
        and not free_ball_spin.applies(_speed, pipe / 10, pipe, zero)
    )
