"""Fluid that flows, followed cell by cell: Navier and Stokes with nothing known in advance.

The equations of `viscous_flow` can be checked anywhere, but few flows that obey them can be written
down. Here a flat sheet of fluid is cut into square cells. At every moment the fluid carries its
own speed along, friction evens the speed out, something may push it, and pressure keeps it from
piling up. Put it into a `world`, and it flows.

Speeds sit on the edges of the cells and pressure in their middles (Harlow and Welch, Phys. Fluids
8, 2182, 1965), so what leaves one cell enters the next one. Numbers are kept to 28 digits.

This is an estimate. Its error comes from the size of the cells, and half the size leaves about a
quarter of it. The flow is the same at every depth, so real turbulence, which needs depth, does not
form. Whirls smaller than a few cells are lost.
"""

from decimal import Decimal as _Decimal
from functools import cache as _cache
from operator import mul as _mul

from chemlean import *

_fluids = use("fluids")
_viscous = use("viscous_flow")
_simulation = use("simulation")

_NONE, _HALF = _Decimal(0), _Decimal("0.5")
_METRE, _SPEED = quantity("1 m"), quantity("1 m/s")
_GAIN, _SPREAD = quantity("1 m s^-2"), quantity("1 m^2/s")


def _plain(x, unit):
    """A quantity as a plain number of some unit, to 28 digits."""
    value = _simulation.middle(x / unit).value
    return _Decimal(value.numerator) / value.denominator


class Grid:
    """Two numbers for each cell: along x on its left edge, and along y on its lower edge.

    Both are counted in `unit`, so a grid of speeds cannot be added to one of accelerations.
    """

    def __init__(self, along, up, unit):
        """Take each part as a list of columns."""
        self.along, self.up, self.unit = along, up, unit

    def __add__(self, other):
        """Add two grids of the same kind."""
        if not isinstance(other, Grid) or other.unit != self.unit:
            raise ChemError("only a grid of the same size and kind can be added to a grid")

        def added(one, two):
            return [
                [a + b for a, b in zip(p, q, strict=True)] for p, q in zip(one, two, strict=True)
            ]

        return Grid(added(self.along, other.along), added(self.up, other.up), self.unit)

    def __mul__(self, by):
        """Multiply by a number or a quantity, such as a time."""
        by = by if isinstance(by, Quantity) else Quantity(exact(by))
        unit = Quantity(exact(1), by.dimension)
        size = _plain(by, unit)
        along, up = ([[a * size for a in row] for row in part] for part in (self.along, self.up))
        return Grid(along, up, self.unit * unit)

    @property
    def fastest(self):
        """The most that any cell can have, along x and y together."""
        along, up = (max(abs(a) for row in part for a in row) for part in (self.along, self.up))
        return exact(str(along + up)) * self.unit


def fluid(
    cells, size, density, viscosity, *, walls=(False, False), slide=None, push=None, swirl=None
):
    """A sheet of fluid, as columns and rows of square cells that are `size` wide.

    `walls` says whether walls close it along x and along y. Without them, what leaves on one side
    comes back in on the other. Fluid sticks to a wall, and the upper one can `slide` along x.
    `push` is a force per volume along x and y, such as a pressure that drops along a pipe.

    The fluid starts at rest, or along the lines on which `swirl(x, y)` stays the same. That is a
    speed times a length, and its slope is the speed, so no fluid piles up whatever the swirl is.
    """
    columns, rows = cells
    if columns < 1 or rows < 1:
        raise ChemError("a fluid needs at least one cell along x and along y")
    if not (size > 0 * size and density > 0 * density and viscosity > 0 * viscosity):
        raise ChemError("the size of a cell, the density, and the viscosity must be above zero")
    if slide is not None and not walls[1]:
        raise ChemError("only a wall can slide; close the fluid along y with walls=(..., True)")
    none = 0 * density * _GAIN
    edges = [[0 * size * _SPEED] * (rows + 1) for _ in range(columns + 1)]
    if swirl is not None:
        edges = [[swirl(i * size, j * size) for j in range(rows + 1)] for i in range(columns + 1)]
    along = [
        [_plain((edges[i][j + 1] - edges[i][j]) / size, _SPEED) for j in range(rows)]
        for i in range(columns + 1)
    ]
    up = [
        [_plain((edges[i][j] - edges[i + 1][j]) / size, _SPEED) for j in range(rows + 1)]
        for i in range(columns)
    ]
    # Cosines and sines are off by a little, so one side may miss the other by that much.
    tiny = _Decimal("1e-20") * (1 + max(abs(a) for part in (along, up) for row in part for a in row))
    for start, end, wall in (
        (along[0], along[-1], walls[0]),
        ([row[0] for row in up], [row[-1] for row in up], walls[1]),
    ):
        if any(abs(a - b) > tiny for a, b in zip(start, end, strict=True)):
            raise ChemError("the swirl must be the same on opposite sides of the fluid")
        if wall and any(abs(a) > tiny for a in start):
            raise ChemError("the swirl must not change along a wall, or fluid would pass through it")
    if walls[0]:
        along[0] = [_NONE] * rows
    if walls[1]:
        up = [[_NONE, *row[1:]] for row in up]
    return thing(
        "fluid",
        flow=Grid(along[:-1], [row[:-1] for row in up], _SPEED),
        size=size,
        density=density,
        viscosity=viscosity,
        walls=tuple(walls),
        slide=0 * _SPEED if slide is None else slide,
        push=(none, none) if push is None else tuple(push),
    )


@_cache
def _waves(count, wall):
    """The patterns of pressure along a row of cells, and how strongly each one bends.

    Walls allow cosines that are level at both ends. Otherwise they are the waves that fit around.
    The sum over all cells of one pattern times another is 0, and of one times itself is 1.
    """
    patterns, bends = [], []
    for k in range(count):
        turns = exact(k) / (2 * count) if wall else exact(k) / count
        if wall:
            row = [cos(2 * pi * turns * (j + 1 / 2)) for j in range(count)]
        elif 2 * k <= count:
            row = [cos(2 * pi * turns * j) for j in range(count)]
        else:
            row = [sin(2 * pi * turns * j) for j in range(count)]
        length = sqrt(sum(x**2 for x in row))
        patterns.append([_plain(x / length, 1) for x in row])
        bends.append(_plain(2 * cos(2 * pi * turns) - 2, 1))
    return patterns, bends


def _times(a, b):
    """The product of two tables of numbers, the second given by its columns."""
    return [[sum(map(_mul, row, column)) for column in b] for row in a]


def _pressure(pile, walls):
    """The pressure whose push undoes what piles up in each cell.

    It is split into waves along x and y, and each wave is settled on its own. No other method is
    as quick for a sheet this small, and it leaves only the error of rounding.
    """
    (xs, bend_x), (ys, bend_y) = _waves(len(pile), walls[0]), _waves(len(pile[0]), walls[1])
    waves = _times(_times(xs, list(zip(*pile, strict=True))), ys)
    for i, a in enumerate(bend_x):
        for j, b in enumerate(bend_y):
            waves[i][j] = waves[i][j] / (a + b) if i or j else _NONE  # The level is free.
    across = list(zip(*ys, strict=True))
    return _times(list(zip(*xs, strict=True)), list(zip(*_times(waves, across), strict=True)))


def _piles(along, up):
    """How much more leaves each cell than enters it, times the size of a cell."""
    columns, rows = len(along), len(along[0])
    return [
        [
            along[(i + 1) % columns][j] - along[i][j] + up[i][(j + 1) % rows] - up[i][j]
            for j in range(rows)
        ]
        for i in range(columns)
    ]


def _changes(here):
    """How fast the speeds in a fluid change."""
    u, v, size = here.flow.along, here.flow.up, _plain(here.size, _METRE)
    slide = _plain(here.slide, _SPEED)
    rub = _plain(here.viscosity / here.density, _SPREAD) / size**2
    push_x, push_y = (_plain(push / here.density, _GAIN) for push in here.push)
    carry = 1 / (4 * size)
    columns, rows = len(u), len(u[0])
    closed_x, closed_y = here.walls
    du, dv = [], []
    for i in range(columns):
        left, right = i - 1, (i + 1) % columns
        u0, u1, u2, v0, v1, v2 = u[left], u[i], u[right], v[left], v[i], v[right]
        gain_u, gain_v = [], []
        for j in range(rows):
            above = (j + 1) % rows
            # Behind a wall, a speed is mirrored, so that the fluid sticks to the wall itself.
            x, y = u1[j], v1[j]
            low = -x if closed_y and j == 0 else u1[j - 1]
            high = 2 * slide - x if closed_y and above == 0 else u1[above]
            near = -y if closed_x and i == 0 else v0[j]
            far = -y if closed_x and right == 0 else v2[j]
            if closed_x and i == 0:
                gain_u.append(_NONE)
            else:
                ahead, behind = x + u2[j], x + u0[j]
                gain_u.append(
                    push_x
                    - carry
                    * (
                        ahead * ahead
                        - behind * behind
                        + (x + high) * (v1[above] + v0[above])
                        - (x + low) * (y + v0[j])
                    )
                    + rub * (u2[j] + u0[j] + high + low - 4 * x)
                )
            if closed_y and j == 0:
                gain_v.append(_NONE)
            else:
                ahead, behind = y + v1[above], y + v1[j - 1]
                gain_v.append(
                    push_y
                    - carry
                    * (
                        ahead * ahead
                        - behind * behind
                        + (y + far) * (u2[j] + u2[j - 1])
                        - (y + near) * (x + u1[j - 1])
                    )
                    + rub * (v1[above] + v1[j - 1] + far + near - 4 * y)
                )
        du.append(gain_u)
        dv.append(gain_v)
    pressure = _pressure(_piles(du, dv), here.walls)
    for i in range(columns):
        p, before = pressure[i], pressure[i - 1]
        if not (closed_x and i == 0):
            du[i] = [a - (b - c) for a, b, c in zip(du[i], p, before, strict=True)]
        dv[i] = [
            a if closed_y and j == 0 else a - (p[j] - p[j - 1]) for j, a in enumerate(dv[i])
        ]
    found = Grid(du, dv, _GAIN)
    _check_piles(found)
    return found


def _check_piles(grid):
    """Do not trust the pressure: add up again what enters and leaves each cell."""
    largest = max(abs(a) for part in (grid.along, grid.up) for row in part for a in row)
    if any(abs(a) > largest * _Decimal("1e-18") for row in _piles(grid.along, grid.up) for a in row):
        raise ChemError("the pressure does not keep the fluid from piling up")


def longest_tick(here):
    """The longest tick that can follow this fluid, or `None` if any can.

    In a tick, fluid must not cross a whole cell, and friction must not even out more than there is.
    The method stands 2.7 times the second limit that a single look per tick would (Runge and
    Kutta).
    """
    fastest = here.flow.fastest
    if here.slide > fastest:
        fastest = here.slide
    by_friction = exact("2.7") * here.density * here.size**2 / (8 * here.viscosity)
    if fastest == 0 * fastest:
        return by_friction
    by_speed = here.size / fastest
    return by_speed if by_speed < by_friction else by_friction


@rule
def flows(world_):
    """Fluid carries its own speed along, is evened out by friction, and never piles up.

    These are the equations of Navier and Stokes for a flat flow. Approximate: no whirl is smaller
    than a few cells, and the fluid is not squeezed, so it is far slower than sound. Friction turns
    motion into heat, so this cannot be followed back.
    """
    rates = {}
    for name, one in world_.things.items():
        if one.name == "fluid":
            longest = longest_tick(one)
            if world_.tick > longest:
                raise ChemError(
                    f"a tick of {world_.tick} is too long for '{name}'; "
                    f"it needs one of at most {longest}, or larger cells"
                )
            rates[name] = {"flow": _changes(one)}
    return rates


def speed_at(here, place):
    """The speed of the fluid at a place, along x and y, evened out between the nearest edges."""
    count = len(here.flow.along), len(here.flow.along[0])
    spot = [_plain(x, here.size) for x in place]
    for x, n, closed in zip(spot, count, here.walls, strict=True):
        if closed and not 0 <= x <= n:
            raise ChemError(f"there is no fluid at {', '.join(map(str, place))}")

    def read(part, way, i, j):
        """A speed on the grid, or beyond its sides."""
        at, sign, extra = [i, j], 1, 0
        for k in (0, 1):
            if here.walls[k] and not 0 <= at[k] < count[k]:
                if k == way:
                    return _NONE  # On the wall itself.
                if k == 1 and at[k] > 0:
                    extra = 2 * _plain(here.slide, _SPEED)
                at[k], sign = 0 if at[k] < 0 else count[k] - 1, -1
            at[k] %= count[k]
        return extra + sign * part[at[0]][at[1]]

    found = []
    for way, part in enumerate((here.flow.along, here.flow.up)):
        shifted = [x if k == way else x - _HALF for k, x in enumerate(spot)]
        (i, a), (j, b) = ((int(x // 1) - (x < 0 and x % 1 != 0), x) for x in shifted)
        a, b = a - i, b - j
        mixed = (1 - a) * ((1 - b) * read(part, way, i, j) + b * read(part, way, i, j + 1)) + a * (
            (1 - b) * read(part, way, i + 1, j) + b * read(part, way, i + 1, j + 1)
        )
        found.append(exact(str(mixed)) * _SPEED)
    return tuple(found)


def mean_speed(here):
    """The speed along x, on average over the whole fluid."""
    numbers = [a for row in here.flow.along for a in row]
    return exact(str(sum(numbers) / len(numbers))) * _SPEED
