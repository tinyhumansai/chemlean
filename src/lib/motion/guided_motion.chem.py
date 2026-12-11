"""Things held to a path, a surface, or a wire, solved without the forces that hold them.

D'Alembert's principle (1743) says that along any small shift that the constraints allow, the
forces that do the work add up to the masses times the accelerations: the sum of (force - mass x
acceleration) . shift is zero. The pull of a rod, the push of a surface or the tension of a string
never appears, so a pendulum, an Atwood machine or a block on a movable wedge needs one equation
for each way that it can move. It holds only for constraints that do no work on an allowed shift.
A rough surface does work, and so does a wire that is being moved.
"""

from chemlean import *

_mechanics = use("mechanics")
_least_action = use("least_action")
_g = use("constants").standard_gravity

_KG, _M, _S, _CM = quantity("1 kg"), quantity("1 m"), quantity("1 s"), quantity("1 cm")
_ACC, _FORCE = quantity("1 m s^-2"), quantity("1 N")
_PAPER = (
    "UCCS PES 1150 lab 5, Newton's Laws II, Part B "
    "(https://academics.uccs.edu/rtirado/PES_1150_Lab/Pes_1150_Lab5.pdf); "
    "no uncertainty is printed, so the last digit is taken as one standard uncertainty"
)


def _dot(row, shift):
    """The sum of products of two lists of the same length, as one number with a unit."""
    if len(row) != len(shift) or not shift:
        raise ChemError("give one number per direction in each row and in the shift")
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

    Each constraint is a row: how fast the thing that is held fixed changes with each direction.
    The shift is allowed if its dot product with every row is zero. It is a shift at one moment,
    so a wire that moves is held still for it.
    """
    if not len(masses) == len(forces) == len(accelerations) == len(shift):
        raise ChemError("give a mass, a force, an acceleration and a shift for each direction")
    moves = any(not agrees(d, 0 * d) for d in shift)
    return moves and all(agrees(_dot(r, shift), 0 * _dot(r, shift)) for r in rows)


@law(when=_allowed)
def d_alembert(masses, forces, accelerations, rows, shift):
    """Along a shift that the constraints allow, force - mass x acceleration does no work.

    `forces` are all but the forces of constraint, and `rows` are the constraints. Friction on a
    surface that the body slides on is not one of those: list it among the forces, or the law is false.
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

    The face goes down towards +x at an angle with the given sine and cosine. Gives the
    acceleration of the wedge along x and of the block along the face, from the principle for the
    two shifts: wedge and block together, and the block alone. Plain numbers in kg, m and s.
    """
    return _solve(
        [[wedge + block, block * cosine, 0], [block * cosine, block, block * gravity * sine]]
    )


def _wedge_by_newton(block, wedge, sine, cosine, gravity):
    """The same from Newton's second law for each body, with the push between them as a third unknown."""
    return _solve(
        [
            [wedge, 0, sine, 0],
            [block, block * cosine, -sine, 0],
            [0, -block * sine, -cosine, -block * gravity],
        ]
    )[:2]


_BLOCK, _WEDGE, _SINE, _COSINE, _G = 1, 3, exact("3/5"), exact("4/5"), exact("9.8")
_TOGETHER, _ALONE = (1, 1, 0), (0, _COSINE, -_SINE)  # shifts of (wedge x, block x, block y)


def _wedge_case(along, slide):
    """The 1 kg block on the 3 kg wedge with a 3-4-5 face, g = 9.8, and these accelerations.

    The directions are the wedge x, the block x and the block y. Only gravity on the block is a force.
    """
    masses = (_WEDGE * _KG, _BLOCK * _KG, _BLOCK * _KG)
    forces = (0 * _FORCE, 0 * _FORCE, -_BLOCK * _G * _FORCE)
    accelerations = (along * _ACC, (along + slide * _COSINE) * _ACC, -slide * _SINE * _ACC)
    return masses, forces, accelerations, [(-_SINE, _SINE, _COSINE)]


def _small(shift):
    return tuple(x * _CM for x in shift)


@theorem
def a_block_on_a_wedge_moves_the_same_by_the_principle_and_by_newton():
    """Both routes give -7/5 m/s^2 for the wedge and 7 m/s^2 for the block along the face."""
    by_principle = wedge_accelerations(_BLOCK, _WEDGE, _SINE, _COSINE, _G)
    by_newton = _wedge_by_newton(_BLOCK, _WEDGE, _SINE, _COSINE, _G)
    return by_principle == by_newton == [exact("-7/5"), exact(7)]


@theorem
def the_principle_holds_for_each_shift_the_wedge_allows_and_fails_for_a_bolted_wedge():
    """The wedge case holds for both shifts. Holding the wedge still, as if bolted down, breaks it.

    A shift that moves the block off the face is not allowed, and is refused.
    """
    case = _wedge_case(exact("-7/5"), exact(7))
    bolted = _wedge_case(exact(0), _G * _SINE)
    return (
        all(d_alembert(*case, _small(shift)) for shift in (_TOGETHER, _ALONE))
        and not d_alembert(*bolted, _small(_TOGETHER))
        and not d_alembert.applies(*case, _small((0, 1, 0)))
    )


@theorem
def lagranges_equations_give_the_same_wedge():
    """The rule of Euler and Lagrange from least_action, for (wedge x, distance along the face)."""

    def lagrangian(x, s, u, v):
        block_x, block_y = u + v * _COSINE, v * _SINE
        energy = _WEDGE * u**2 / 2 + _BLOCK * (block_x**2 + block_y**2) / 2
        return energy + _BLOCK * _G * _SINE * s + 0 * x

    along, slide = _least_action.accelerations(lagrangian, (0, 0), (exact(1), exact(2)))
    return agrees(along, exact("-7/5")) and agrees(slide, exact(7))


@theorem
def a_pendulum_obeys_the_principle_without_its_rod():
    """A 2 kg bob 3 m across and 4 m below its pivot moves at 2 m/s. Its acceleration is gravity along
    the arc, 3/5 g towards the lowest point, and v^2 / L = 4/5 m/s^2 towards the pivot.

    Along the arc the work is zero. Along the rod it is not, so that shift is refused. An
    acceleration that is a fifth too large fails.
    """
    mass_, g = 2 * _KG, _g
    arc, out = (exact("-4/5"), exact("-3/5")), (exact("3/5"), exact("-4/5"))
    along, centripetal = g * exact("3/5"), quantity("4/5 m s^-2")
    acceleration = tuple(along * a - centripetal * o for a, o in zip(arc, out, strict=True))
    masses, forces = (mass_, mass_), (0 * _FORCE, -mass_ * g)
    rod, tangent = [(3, -4)], (4 * _CM, 3 * _CM)
    wrong = tuple(a * exact("6/5") for a in acceleration)
    return (
        d_alembert(masses, forces, acceleration, rod, tangent)
        and not d_alembert(masses, forces, wrong, rod, tangent)
        and not d_alembert.applies(masses, forces, acceleration, rod, (3 * _CM, -4 * _CM))
    )


def _atwood_case(first, second, acceleration):
    """Two masses on a string over a pulley, both places measured downwards."""
    return (first, second), (first * _g, second * _g), (acceleration, -acceleration), [(1, 1)]


@theorem
def an_atwood_machine_needs_no_tension():
    """Masses of 0.5 and 0.3 kg fall at g/4. Newton finds the tension twice, and it agrees.

    The principle never needed that number. A formula that leaves the second mass out of the
    total fails, and so does a shift that stretches the string.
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
    """Archimedes' law of the lever, with no acceleration: 6 kg at 1 m against 2 kg at 3 m.

    The shifts are 1 cm up and 3 cm down. With the 2 kg at 2 m it does not balance.
    """
    masses, forces = (6 * _KG, 2 * _KG), (-6 * _KG * _g, -2 * _KG * _g)
    rest = (0 * _ACC, 0 * _ACC)
    short_arm = ([(2, 1)], (1 * _CM, -2 * _CM))
    return (
        d_alembert(masses, forces, rest, [(3, 1)], (1 * _CM, -3 * _CM))
        and not d_alembert(masses, forces, rest, *short_arm)
        and not d_alembert.applies(masses, forces, rest, [(3, 1)], (_CM, _CM))
    )


@theorem
def friction_is_not_a_constraint_that_the_principle_can_drop():
    """A 2 kg block slides down a 3-4-5 slope at 2g/5, with friction of a quarter of the push.

    As a force of constraint, friction leaves a gap of m g cos / 4 times the shift. Listed
    among the forces, it closes.
    """
    mass_, a = 2 * _KG, _g * exact("2/5")
    down = (_COSINE, -_SINE)
    gravity = (0 * _FORCE, -mass_ * _g)
    friction = tuple(-exact("1/4") * mass_ * _g * _COSINE * x for x in down)
    both = tuple(f + r for f, r in zip(gravity, friction, strict=True))
    masses, slide, shift = (mass_, mass_), tuple(x * a for x in down), _small(down)
    rows = [(_SINE, _COSINE)]
    gap = virtual_work(masses, gravity, slide, shift)
    return (
        d_alembert(masses, both, slide, rows, shift)
        and not d_alembert(masses, gravity, slide, rows, shift)
        and agrees(gap, mass_ * _g * _COSINE * _CM / 4)
    )


@theorem
def a_wire_that_is_moved_does_work_on_the_bead_along_the_real_path():
    """A bead on a straight wire turning at 2 rad/s, 3 m out and sliding out at 1 m/s, with no force.

    Its acceleration is 4 m/s^2 across the wire. The shift along the wire at a fixed moment is
    allowed, and gives zero. The real motion in 10 ms goes across the wire too, so it is refused,
    and its work is not zero: the wire does work on it, and the principle is not about that.
    """
    mass_, wire = 2 * _KG, [(0, 1)]
    masses, still = (mass_, mass_), (0 * _FORCE, 0 * _FORCE)
    acceleration = (0 * _ACC, quantity("4 m s^-2"))
    along = (_CM, 0 * _CM)
    real = (quantity("1 m/s") * quantity("10 ms"), quantity("6 m/s") * quantity("10 ms"))
    work = virtual_work(masses, still, acceleration, real)
    return (
        d_alembert(masses, still, acceleration, wire, along)
        and not d_alembert.applies(masses, still, acceleration, wire, real)
        and agrees(work, quantity("-0.48 N m"))
    )


@theorem
def it_refuses_what_it_cannot_read():
    """Lists of different lengths are refused with a message, and a shift of nothing is not a shift."""
    try:
        d_alembert((_KG,), (0 * _FORCE, 0 * _FORCE), (0 * _ACC,), [], (_CM,))
    except ChemError as problem:
        said = "for each direction" in str(problem)
    else:
        said = False
    nothing = d_alembert.applies((_KG,), (0 * _FORCE,), (0 * _ACC,), [], (0 * _CM,))
    return said and not nothing


_DIGITS = 250  # The bounds of a ringing string grow fast, and these keep them small.


def _in_range(first, second, time):
    """Each mass is 50 g to 2 kg, they differ by a tenth of their sum to a factor of ten, and the
    fall lasts 0.2 to 0.5 s.

    With masses that are nearly alike the fall is slow, and the ringing of the string is a larger
    share of it.
    """
    heavy, light = (first, second) if first > second else (second, first)
    return (
        _KG / 20 <= light
        and heavy <= 2 * _KG
        and heavy <= 10 * light
        and 10 * (heavy - light) >= heavy + light
        and _S / 5 <= time <= _S / 2
    )


def _let_go_on_a_stiff_string(first, second, time):
    """Let go, follow both masses on a stretchy string over a pulley, and say how far the first fell.

    The string pulls by its stretch times a stiffness, chosen so that it stretches by 0.2 mm under
    the weight of both masses. The masses ring a little, and the string goes slack nowhere. The
    pulley and the string have no mass and no friction. A step is at most a sixteenth of one ring,
    and changes the speeds for half a step, then the places, then the speeds again.
    """
    with digits(_DIGITS):
        one = pi / pi  # As near to one as the digits kept: exact fractions would grow.
        m1, m2, total = first / _KG * one, second / _KG * one, time / _S * one
        pull = _g / _ACC * one  # In kg, m and s as plain numbers, which is far faster.
        ring = (m1 + m2) * pull * 5000
        steps = 20
        while total > steps * sqrt(m1 * m2 / (m1 + m2) / ring) / 16:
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
def the_formula_holds_inside_its_range_and_is_refused_outside():
    """At two corners of the range the formula and the stiff string differ by under 0.3%.

    Masses of 50 g and 51 g fall so slowly that the ringing of the string is 1.3% of the fall,
    so they are outside. Equal masses do not fall at all.
    """
    corners = [
        (quantity("50 g"), quantity("61.2 g"), quantity("0.2 s")),
        (quantity("2 kg"), quantity("0.2 kg"), quantity("0.5 s")),
    ]
    near = (quantity("50 g"), quantity("51 g"), quantity("0.4 s"))
    return (
        all(atwood_fall.applies(*c) and atwood_fall.gap(*c) < exact("0.003") for c in corners)
        and not atwood_fall.applies(*near)
        and atwood_fall.gap(*near) > exact("0.003")
        and not atwood_fall.applies(_KG, _KG, quantity("0.4 s"))
    )


@theorem
def a_real_machine_agrees_with_the_ideal_one_and_runs_a_little_slow():
    """Masses of 149.1 g and 169.7 g were let go, and a fit to the heights gave 0.619 m/s^2.

    The ideal answer is 0.634 m/s^2, which is 2.3% more than the fit, as expected when the pulley
    has to turn. The uncertainty of the two masses alone is larger than that, so this is
    agreement and no more. Leaving the lighter mass out of the total gives 1.19 m/s^2, and
    doubling the answer gives 1.27 m/s^2: both fail. It is a lab report that gives no uncertainty.
    """
    light, heavy = measured("0.1491(1) kg", _PAPER), measured("0.1697(1) kg", _PAPER)
    seen = measured("0.619(1) m s^-2", _PAPER)
    ideal = atwood_acceleration(heavy, light, _g)
    return (
        agrees(seen, ideal)
        and not agrees(seen, (heavy - light) * _g / heavy)
        and not agrees(seen, 2 * ideal)
    )
