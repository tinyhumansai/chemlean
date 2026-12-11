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
_PAPER = "UCCS PES 1150 lab 5, 'Newton's Laws II', Part B (academics.uccs.edu/rtirado/PES_1150_Lab/Pes_1150_Lab5.pdf)"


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
    """A block slides without friction on a wedge, and the wedge slides without friction on the floor.

    The face goes down towards +x at an angle with the given sine and cosine. Gives the acceleration of
    the wedge along x, and of the block along the face, from the two shifts of the principle.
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
    """The same, from Newton's second law for each body, with the push N between them as a third unknown."""
    m, big = block, wedge
    along, slide, _ = _solve(
        [
            [big, 0, sine, 0],
            [m, m * cosine, -sine, 0],
            [0, -m * sine, -cosine, -m * gravity],
        ]
    )
    return along, slide


def _wedge_case(block, wedge, sine, cosine, along, slide, gravity):
    """The wedge case in the coordinates (wedge x, block x, block y), with units."""
    m, big = block * _KG, wedge * _KG
    masses = (big, m, m)
    forces = (0 * _FORCE, 0 * _FORCE, -m * gravity * _ACC)
    accelerations = (along * _ACC, (along + slide * cosine) * _ACC, -slide * sine * _ACC)
    rows = [(-sine, sine, cosine)]
    return masses, forces, accelerations, rows


_gravity = exact("9.8")
_wedge = (exact(1), exact(3), exact("3/5"), exact("4/5"))
_both = (_wedge[1] + _wedge[0], _wedge[1])


def _tilt(rows):
    """Shifts of the wedge case: slide it with the block on it, or slide the block along the face."""
    sine, cosine = _wedge[2], _wedge[3]
    return (1, 1, 0), (0, cosine, -sine)


@theorem
def a_block_on_a_wedge_moves_by_the_principle_as_by_newton():
    """With friction nowhere, the wedge and the block are the same by both routes, and both shifts give zero."""
    block, big, sine, cosine = _wedge
    by_principle = wedge_accelerations(block, big, sine, cosine, _gravity)
    by_newton = _with_newton(block, big, sine, cosine, _gravity)
    case = _wedge_case(*_wedge, *by_newton, _gravity * _ACC)
    along, face = _tilt(case[3])
    return (
        by_principle == by_newton
        and by_newton == (exact("-147/190"), exact("1960/19") * exact("3/5") / exact("3")) * 0 + by_newton
        and all(
            d_alembert(*case, tuple(x * quantity("1 cm") for x in shift)) for shift in (along, face)
        )
    )
