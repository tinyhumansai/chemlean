"""Things held to a path, a surface, or a wire, solved without the forces that hold them.

D'Alembert's principle (1743) says that along any small shift that the constraints allow, the
forces that do the work add up to the masses times the accelerations: the sum of (force - mass x
acceleration) . shift is zero. The pull of a rod, the push of a surface or the tension of a string
never appears, so the motion of a pendulum, an Atwood machine or a block on a movable wedge comes
from one equation for each way that the system can move. It holds only for constraints that do no
work on an allowed shift: a rough surface does, and so does a wire that is being moved.
"""

from chemlean import *

_mechanics = use("mechanics")
_least_action = use("least_action")
_g = use("constants").standard_gravity

_KG, _M, _S = quantity("1 kg"), quantity("1 m"), quantity("1 s")
_ACC, _FORCE = quantity("1 m s^-2"), quantity("1 N")
_PAPER = (
    "UCCS PES 1150 lab 5, Newton's Laws II, Part B, https://academics.uccs.edu/rtirado/PES_1150_Lab/Pes_1150_Lab5.pdf: "
    "printed to 3 digits with no uncertainty, so the last digit is taken as one standard uncertainty"
)


def _dot(row, shift):
    """The sum of products of two lists of the same length, as one number with a unit."""
    if len(row) != len(shift) or not shift:
        raise ChemError("give one number per direction in the row and in the shift, and at least one")
    total = None
    for a, b in zip(row, shift, strict=True):
        total = a * b if total is None else total + a * b
    return total


def virtual_work(masses, forces, accelerations, shift):
    """The sum of (force - mass x acceleration) times the shift, for each direction of each body.

    The lists give one number per direction, so a body that moves in a plane takes two places.
    """
    if not len(masses) == len(forces) == len(accelerations) == len(shift):
        raise ChemError("give a mass, a force, an acceleration and a shift for each direction")
    return _dot([f - m * a for m, f, a in zip(masses, forces, accelerations, strict=True)], shift)


def _allowed(masses, forces, accelerations, rows, shift):
    """The shift is not zero, and no constraint changes along it.

    Each constraint is a row: how fast the thing that is held fixed changes with each direction,
    so that its dot product with an allowed shift is zero.
    """
    if not len(masses) == len(forces) == len(accelerations) == len(shift):
        raise ChemError("give a mass, a force, an acceleration and a shift for each direction")
    moves = any(not agrees(d, 0 * d) for d in shift)
    return moves and all(agrees(_dot(r, shift), 0 * _dot(r, shift)) for r in rows)


@law(when=_allowed)
def d_alembert(masses, forces, accelerations, rows, shift):
    """Along a shift that the constraints allow, the work of force - mass x acceleration is zero.

    `forces` are everything except the forces of constraint, and `rows` are the constraints.
    Friction on a surface that the body slides on is not a force of constraint in this sense:
    list it among the forces, or the law is false.
    """
    work = virtual_work(masses, forces, accelerations, shift)
    return agrees(work, 0 * work)


def _solve(rows):
    """Solve linear equations exactly. Each row is the coefficients and then the right side."""
    rows = [list(r) for r in rows]
    for i in range(len(rows)):
        j = next((k for k in range(i, len(rows)) if rows[k][i] != 0), None)
        if j is None:
            raise ChemError("the constraints leave the motion undetermined")
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for k in range(len(rows)):
            if k != i:
                rows[k] = [a - rows[k][i] * b for a, b in zip(rows[k], rows[i], strict=True)]
    return [r[-1] for r in rows]


def atwood_acceleration(first, second, gravity):
    """How fast the first mass goes down on a string over a light pulley, from the principle.

    One shift (the first mass down by d, the second up by d) gives (m1 - m2) g = (m1 + m2) a.
    """
    return (first - second) * gravity / (first + second)


def wedge_accelerations(block, wedge, sine, cosine, gravity):
    """A block slides on a wedge, and the wedge on the floor, both without friction.

    The face goes down towards +x at an angle with the given sine and cosine. Gives the acceleration
    of the wedge along x, and of the block along the face, from the two shifts of the principle.
    Plain numbers in kg, m and s.
    """
    m, big = block, wedge
    along, slide = _solve(
        [
            [big + m, m * cosine, 0],
            [m * cosine, m, m * gravity * sine],
        ]
    )
    return along, slide


def _with_newton(block, wedge, sine, cosine, gravity):
    """The same from Newton's second law for each body, with the push between them as a third unknown."""
    m, big = block, wedge
    along, slide, _ = _solve(
        [
            [big, 0, sine, 0],
            [m, m * cosine, -sine, 0],
            [0, -m * sine, -cosine, -m * gravity],
        ]
    )
    return along, slide


def _wedge_case(along, slide):
    """The wedge case (1 kg block, 3 kg wedge, a 3-4-5 face, g = 9.8) with the given accelerations.

    The directions are the wedge x, the block x and the block y. The only force is gravity on the block.
    """
    m, big, sine, cosine = _BLOCK, _WEDGE, _SINE, _COSINE
    masses = (big * _KG, m * _KG, m * _KG)
    forces = (0 * _FORCE, 0 * _FORCE, -m * _G * _FORCE)
    accelerations = (along * _ACC, (along + slide * cosine) * _ACC, -slide * sine * _ACC)
    return masses, forces, accelerations, [(-sine, sine, cosine)]


_BLOCK, _WEDGE, _SINE, _COSINE, _G = 1, 3, exact("3/5"), exact("4/5"), exact("9.8")
_CM = quantity("1 cm")
_WEDGE_SHIFTS = ((1, 1, 0), (0, _COSINE, -_SINE))  # both move together, or the block alone


def _small(shift):
    return tuple(x * _CM for x in shift)


@theorem
def a_block_on_a_wedge_moves_the_same_by_the_principle_and_by_newton():
    """Both routes give the wedge -7/5 m/s^2 and the block 7 m/s^2 along the face, with no push solved for."""
    by_principle = wedge_accelerations(_BLOCK, _WEDGE, _SINE, _COSINE, _G)
    by_newton = _with_newton(_BLOCK, _WEDGE, _SINE, _COSINE, _G)
    return by_principle == by_newton == (exact("-7/5"), exact(7))


@theorem
def the_principle_holds_for_each_shift_that_the_wedge_allows_and_fails_for_a_fixed_wedge():
    """The wedge case holds for both shifts. Holding the wedge still, as if it were bolted, breaks it."""
    case = _wedge_case(exact("-7/5"), exact(7))
    fixed = _wedge_case(exact(0), _G * _SINE)
    return (
        all(d_alembert(*case, _small(shift)) for shift in _WEDGE_SHIFTS)
        and not d_alembert(*fixed, _small(_WEDGE_SHIFTS[0]))
        and not d_alembert.applies(*case, _small((0, 1, 0)))
    )


@theorem
def lagranges_equations_give_the_same_wedge():
    """The rule of Euler and Lagrange, from least_action, on the coordinates (wedge x, distance along the face)."""

    def lagrangian(x, s, u, v):
        block_x, block_y = u + v * _COSINE, v * _SINE
        return (
            _WEDGE * u**2 / 2
            + _BLOCK * (block_x**2 + block_y**2) / 2
            + _BLOCK * _G * _SINE * s
            + 0 * x
        )

    along, slide = _least_action.accelerations(lagrangian, (exact(0), exact(0)), (exact(1), exact(2)))
    return agrees(along, exact("-7/5")) and agrees(slide, exact(7))


def _swing(length_x, length_y, speed, mass_):
    """A bob at (x, y) from the pivot, on a rod, moving at `speed`: its acceleration by plain kinematics.

    The part along the path is gravity along it, and the part towards the pivot is speed^2 / length.
    """
    length = sqrt(length_x**2 + length_y**2)
    path = (-length_y / length, length_x / length)
    path = (path[0], path[1]) if path[1] < 0 else (-path[0], -path[1])
    along = _G * _ACC * (-path[1])
    towards = speed**2 / length
    return (
        along * path[0] - towards * length_x / length,
        along * path[1] - towards * length_y / length,
    )


@theorem
def a_pendulum_obeys_the_principle_without_its_rod():
    """A bob 3 m across and 4 m below the pivot, moving at 2 m/s, with its acceleration from kinematics.

    Along the path the work is zero. Along the rod it is not, which is why the shift is refused.
    A bob whose path acceleration is wrong by one fifth fails.
    """
    mass_, at = 2 * _KG, (exact(3) * _M, exact(-4) * _M)
    acceleration = _swing(*at, quantity("2 m/s"), mass_)
    forces = (0 * _FORCE, -mass_ * _G * _ACC)
    rod = [(3, -4)]
    tangent = (4 * _CM, 3 * _CM)
    masses = (mass_, mass_)
    wrong = (acceleration[0] * exact("6/5"), acceleration[1] * exact("6/5"))
    return (
        d_alembert(masses, forces, acceleration, rod, tangent)
        and not d_alembert(masses, forces, wrong, rod, tangent)
        and not d_alembert.applies(masses, forces, acceleration, rod, (3 * _CM, -4 * _CM))
    )


def _atwood_case(first, second, acceleration):
    """The case of two masses on a string over a pulley, both measured downwards."""
    forces = (first * _g, second * _g)
    return (first, second), forces, (acceleration, -acceleration), [(1, 1)]


@theorem
def an_atwood_machine_needs_no_tension():
    """Masses of 0.5 and 0.3 kg. The principle gives the acceleration, and Newton finds the same tension twice.

    One mass is held back by the string, the other pulled up by it. The principle never needed that number.
    A formula without the second mass in the total fails.
    """
    first, second = quantity("0.5 kg"), quantity("0.3 kg")
    a = atwood_acceleration(first, second, _g)
    pull_one, pull_two = first * (_g - a), second * (_g + a)
    wrong = (first - second) * _g / first
    shift = (_CM, -_CM)
    return (
        a == _g / 4
        and d_alembert(*_atwood_case(first, second, a), shift)
        and not d_alembert(*_atwood_case(first, second, wrong), shift)
        and _mechanics.newton_second(first * _g - pull_one, first, a)
        and _mechanics.newton_second(pull_two - second * _g, second, a)
        and pull_one == pull_two
        and not d_alembert.applies(*_atwood_case(first, second, a), (_CM, _CM))
    )


@theorem
def a_lever_balances_when_its_virtual_work_is_zero():
    """Archimedes' law of the lever as the case with no acceleration: 6 kg at 1 m against 2 kg at 3 m.

    The lever turns about its pivot, so the shifts are 1 up and 3 down. With the 2 kg at 2 m it does not balance.
    """
    masses = (6 * _KG, 2 * _KG)
    forces = (-6 * _KG * _g, -2 * _KG * _g)
    rest = (0 * _ACC, 0 * _ACC)
    rows, shift = [(3, 1)], (1 * _CM, -3 * _CM)
    short_arm = ([(2, 1)], (1 * _CM, -2 * _CM))
    return (
        d_alembert(masses, forces, rest, rows, shift)
        and not d_alembert(masses, forces, rest, *short_arm)
        and not d_alembert.applies(masses, forces, rest, rows, (_CM, _CM))
    )


@theorem
def friction_is_not_a_constraint_that_the_principle_can_drop():
    """A block slides down a 3-4-5 slope that has friction of a quarter of the push, at 2g/5 down the slope.

    Treating friction as a force of constraint leaves a gap of m g mu cos. Listed as a force, it closes.
    """
    mass_, a = quantity("2 kg"), _g * exact("2/5")
    up, along = (_SINE, _COSINE), (_COSINE, -_SINE)
    down_slope = tuple(x * a for x in along)
    gravity = (0 * _FORCE, -mass_ * _g)
    friction = tuple(-exact("1/4") * mass_ * _g * _COSINE * x for x in along)
    masses = (mass_, mass_)
    shift = tuple(x * _CM for x in along)
    rows = [up]
    with_friction = tuple(g + f for g, f in zip(gravity, friction, strict=True))
    return (
        d_alembert(masses, with_friction, down_slope, rows, shift)
        and not d_alembert(masses, gravity, down_slope, rows, shift)
        and agrees(virtual_work(masses, gravity, down_slope, shift), mass_ * _g * _COSINE * _CM / 4)
    )


@theorem
def a_wire_that_is_moved_does_work_on_the_bead_along_the_real_path():
    """A bead on a straight wire turning at 2 rad/s, 3 m out and sliding out at 1 m/s, with nothing pulling it.

    Its acceleration is 4 m/s^2 across the wire. The shift along the wire at a fixed moment is allowed
    and gives zero. The real motion in 10 ms goes across the wire too, so it is refused, and the work
    on it is not zero: the wire does work, and the principle is no longer about it.
    """
    mass_, wire = 2 * _KG, [(0, 1)]
    masses, still = (mass_, mass_), (0 * _FORCE, 0 * _FORCE)
    acceleration = (0 * _ACC, quantity("4 m s^-2"))
    along = (quantity("1 cm"), quantity("0 cm"))
    real = (quantity("1 m/s") * quantity("10 ms"), quantity("6 m/s") * quantity("10 ms"))
    work = virtual_work(masses, still, acceleration, real)
    return (
        d_alembert(masses, still, acceleration, wire, along)
        and not d_alembert.applies(masses, still, acceleration, wire, real)
        and agrees(work, quantity("-4.8 N m") * exact("1/10"))
    )


@theorem
def it_refuses_what_it_cannot_read():
    """Lists of different lengths, or a shift of nothing, are not cases."""
    mass_ = _KG
    try:
        d_alembert((mass_,), (0 * _FORCE, 0 * _FORCE), (0 * _ACC,), [], (_CM,))
    except ChemError as problem:
        lengths = "for each direction" in str(problem)
    else:
        lengths = False
    return lengths and not d_alembert.applies((mass_,), (0 * _FORCE,), (0 * _ACC,), [], (0 * _CM,))


_DIGITS = 300


def _in_range(first, second, time):
    """Each mass is between 50 g and 2 kg, one is at most ten times the other, they differ by at least a tenth of their sum, and the fall lasts 0.2 to 0.5 s.

    A string stretches a little, and rings a little. With masses nearly alike the fall is slow, and the ringing is
    a larger share of it.
    """
    low, high = _KG / 20, 2 * _KG
    heavy, light = (first, second) if first > second else (second, first)
    return (
        low <= light
        and heavy <= high
        and heavy <= 10 * light
        and 10 * (heavy - light) >= heavy + light
        and _S / 5 <= time <= _S / 2
    )


def _let_go_on_a_stiff_string(first, second, time):
    """Let go, and follow both masses on a stretchy string over a pulley, and say how far the first fell.

    The string pulls by its stretch times a stiffness, chosen so that it stretches by 0.2 mm under the
    weight of both masses. It makes the masses ring a little, and it goes slack nowhere in this fall.
    The pulley and the string have no mass and no friction. Each step is at most a sixteenth of the time of one
    ring. Each changes the speeds for half a step, then the places, then the speeds again.
    """
    with digits(_DIGITS):
        one = pi / pi  # As near to one as the digits kept: exact fractions would grow. Plain numbers in kg, m, s are far faster.
        m1, m2, total, pull = first / _KG * one, second / _KG * one, time / _S * one, _g / _ACC * one
        ring = (m1 + m2) * pull * 5000
        steps = 20
        while total > steps * sqrt(m1 * m2 / (m1 + m2) / ring) / 32:
            steps += 10
        step = total / steps
        x = y = u = v = 0 * one

        def pulls(x, y):
            tension = ring * (x + y)
            return pull - tension / m1, pull - tension / m2

        a, b = pulls(x, y)
        for _ in range(steps):
            u, v = u + a * step / 2, v + b * step / 2
            x, y = x + u * step, y + v * step
            a, b = pulls(x, y)
            u, v = u + a * step / 2, v + b * step / 2
        return x * _M


@reduction(
    of=_let_go_on_a_stiff_string,
    when=_in_range,
    tried=[
        (quantity("0.5 kg"), quantity("0.3 kg"), quantity("0.4 s")),
        (quantity("1 kg"), quantity("0.1 kg"), quantity("0.5 s")),
        (quantity("61.2 g"), quantity("50 g"), quantity("0.2 s")),
    ],
    within=exact("0.003"),
)
def atwood_fall(first, second, time):
    """How far the first mass falls from rest in a given time (upwards if it is the lighter).

    Half the acceleration of the principle times the time squared.
    """
    return atwood_acceleration(first, second, _g) * time**2 / 2


@theorem
def a_real_machine_agrees_with_the_ideal_one_and_runs_a_little_slow():
    """Masses of 149.1 g and 169.7 g were let go, and a fit to the heights gave 0.619 m/s^2 (a lab report).

    The ideal answer is 0.634 m/s^2, 2.3% more than the fit, as is expected when the pulley has to turn.
    The uncertainty of the two masses alone is larger than that, so it is agreement and not more.
    A formula that leaves the lighter mass out of the total gives 1.19 m/s^2, and one that leaves out the
    second mass of the difference 0.1 m/s^2: both fail. The report gives no uncertainty, so the last
    digit of each number is taken as one standard uncertainty.
    """
    light, heavy = measured("0.1491(1) kg", _PAPER), measured("0.1697(1) kg", _PAPER)
    seen = measured("0.619(1) m s^-2", _PAPER)
    ideal = atwood_acceleration(heavy, light, _g)
    no_total = (heavy - light) * _g / heavy
    no_difference = _g * heavy / (heavy + light)
    return (
        agrees(seen, ideal)
        and not agrees(seen, no_total)
        and not agrees(seen, no_difference)
        and not agrees(seen, 2 * ideal)
    )


@theorem
def the_formula_holds_inside_its_range_and_is_refused_outside():
    """A tenth of a percent inside, at the edges of the range. Outside, the stiff string rings too much.

    Two masses nearly alike fall so slowly that the ringing of the string is 1.3% of the fall, and a
    quarter of a second is the shortest fall the range allows. Equal masses do not fall at all.
    """
    edges = [
        (quantity("50 g"), quantity("61.2 g"), quantity("0.2 s")),
        (quantity("2 kg"), quantity("0.2 kg"), quantity("0.5 s")),
        (quantity("0.2 kg"), quantity("2 kg"), quantity("0.2 s")),
        (quantity("0.2 kg"), quantity("0.1 kg"), quantity("0.5 s")),
    ]
    near = (quantity("50 g"), quantity("51 g"), quantity("0.4 s"))
    return (
        all(atwood_fall.applies(*case) and atwood_fall.gap(*case) < exact("0.003") for case in edges)
        and not atwood_fall.applies(*near)
        and atwood_fall.gap(*near) > exact("0.003")
        and not atwood_fall.applies(quantity("1 kg"), quantity("1 kg"), quantity("0.4 s"))
    )
