"""Molecules that find their own shape, with nothing to hold them but electrons.

Put nuclei anywhere, and let their electrons push them until nothing pushes any more. Water comes
out bent, ammonia a low pyramid, and hydrogen cyanide straight. No angle goes in, and no rule about
bonds. `moving_nuclei` does the same for the length of one bond.

Chemists get nearly the same from counting. Groups of electrons around an atom keep as far apart
as they can, and n groups spread evenly have angles whose cosine is -1 / (n - 1). Here that formula
is compared with the nuclei that settle.

The electrons come from `molecular_orbitals`, with few orbitals for each atom. So lengths are good
to 6%, and the angles of water and ammonia come out 4.5 and 2.5 degrees too small. With more
orbitals they are within about 1 degree. The nuclei are followed only to where they rest, without
the swinging that quantum mechanics never lets stop. Lengths are in Bohr radii, energies in
hartrees, and angles in degrees.
"""

from functools import cache as _cache

from chemlean import *

_calculus = use("calculus")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_degree = pi / 180


def _near(x):
    """A number as a short fraction. Where the nuclei are tried is ours to choose."""
    plain = x.value if isinstance(x, Quantity) else x
    return exact(round(plain * 10**9)) / 10**9


def _direction(angle, turn):
    """One unit away from the centre, at this angle from the first bond, turned around it."""
    side = sin(angle * _degree)
    return side * cos(turn * _degree), side * sin(turn * _degree), cos(angle * _degree)


def _placed(numbers):
    """The place of each neighbour, from its length, angle, and turn around the first bond.

    The first neighbour needs only a length, and the second no turn, since turning the molecule
    as a whole changes nothing.
    """
    first, *rest = numbers
    rows = [(first, 0, 0)]
    if rest:
        rows.append((rest[0], rest[1], 0))
    rows += [tuple(rest[k : k + 3]) for k in range(2, len(rest), 3)]
    return [tuple(_near(size * x) for x in _direction(*way)) for size, *way in rows]


# Where neighbours start: at uneven lengths, and at angles that no molecule here has.
_START = [
    (exact("1.9"),),
    (exact("2.1"), 95),
    (exact(2), 100, 105),
    (exact("2.2"), 85, 230),
]
# How far each number is moved to feel the push. Below that, nuclei count as settled.
_NUDGES = (exact("0.001"), exact("0.05"), exact("0.05"))
_STILL = (exact("0.003"), exact("0.15"), exact("0.15"))
_LEAPS = (exact("0.3"), 15, 15)  # The furthest that one step may go.


def _times(table, numbers):
    return [sum((x * y for x, y in zip(row, numbers, strict=True)), exact(0)) for row in table]


def _learned(back, step, change):
    """A better guess of how far each push moves the nuclei, from what the last step did.

    It is the rule of Broyden, Fletcher, Goldfarb, and Shanno. `back` is the guess as a table, and
    `change` is how much the slopes changed over the step.
    """
    along = sum(x * y for x, y in zip(step, change, strict=True))
    if along <= 0:
        return back  # The curve bends the wrong way here, and would teach nonsense.
    felt = _times(back, change)
    size = range(len(step))
    share = (1 + sum(x * y for x, y in zip(change, felt, strict=True)) / along) / along
    return [
        [
            _near(
                back[i][j]
                + share * step[i] * step[j]
                - (felt[i] * step[j] + step[i] * felt[j]) / along
            )
            for j in size
        ]
        for i in size
    ]


@_cache
def settled(centre, neighbours, charge=0):
    """Let the nuclei around a central one be pushed by the electrons until they rest.

    It gives the place of each neighbour. The push is found by moving each nucleus a little and
    solving the electrons again. All nuclei are free, so a symmetry in the result is found and not
    assumed. Two to four neighbours.
    """
    if not 2 <= len(neighbours) <= len(_START):
        raise ChemError("an angle needs a central atom with two to four neighbours")
    kinds = [k for row in _START[: len(neighbours)] for k in range(len(row))]
    now = [exact(x) for row in _START[: len(neighbours)] for x in row]

    def energy(numbers):
        places = zip(neighbours, _placed(numbers), strict=True)
        found = _orbitals.Molecule([(centre, (0, 0, 0)), *places], charge=charge).energy
        return found.value

    def nudged(i, way):
        moved = list(now)
        moved[i] += way * _NUDGES[kinds[i]]
        return energy(moved)

    # First feel both ways, which also tells how stiff each number is.
    level, slopes, bends = energy(now), [], []
    for i, kind in enumerate(kinds):
        ahead, behind, nudge = nudged(i, 1), nudged(i, -1), _NUDGES[kind]
        slopes.append((ahead - behind) / (2 * nudge))
        bends.append(abs(ahead + behind - 2 * level) / nudge**2)
    back = [
        [_near(1 / b) if i == j else exact(0) for j in range(len(now))] for i, b in enumerate(bends)
    ]
    for _ in range(40):
        step = [-x for x in _times(back, slopes)]
        longest = max(abs(x) / _LEAPS[k] for x, k in zip(step, kinds, strict=True))
        if all(abs(x) < _STILL[k] for x, k in zip(step, kinds, strict=True)):
            return _placed(now)
        step = [_near(x / max(longest, 1)) for x in step]
        now = [x + y for x, y in zip(now, step, strict=True)]
        before, level, slopes = slopes, energy(now), []
        for i, kind in enumerate(kinds):
            # One side is enough now. The stiffness at the start corrects for most of the rest, and
            # what remains is a small part of a nudge.
            nudge = _NUDGES[kind]
            slopes.append((nudged(i, 1) - level) / nudge - bends[i] * nudge / 2)
        change = [x - y for x, y in zip(slopes, before, strict=True)]
        back = _learned(back, step, change)
    raise ChemError("these nuclei did not come to rest")


def between(one, other):
    """The angle between two bonds, from the places of their ends around a centre at 0."""
    size = sqrt(sum(x**2 for x in one) * sum(x**2 for x in other))
    level = _near(sum(x * y for x, y in zip(one, other, strict=True)) / size)
    return 180 if level <= -1 else _calculus.arccosine(level) / _degree
