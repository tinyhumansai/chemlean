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
_ACC, _FORCE, _STIFF = quantity("1 m s^-2"), quantity("1 N"), quantity("1 N/m")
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
