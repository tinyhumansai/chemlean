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

_NONE = _Decimal(0)
_METRE, _SPEED, _FRICTION = quantity("1 m"), quantity("1 m/s"), quantity("1 m^2/s")
_GAIN = quantity("1 m s^-2")


def _plain(x, unit=1):
    """A quantity as a plain number of some unit, to 28 digits."""
    value = _simulation.middle(x / unit + exact(0)).value
    return _Decimal(value.numerator) / value.denominator


class Grid:
    """Two numbers for each cell: along x on its left edge, and along y on its lower edge.

    Both are counted in `unit`, so speeds cannot be added to anything else.
    """

    def __init__(self, along, up, unit):
        """Take the numbers as a list of columns."""
        self.along, self.up, self.unit = along, up, unit

    def __add__(self, other):
        """Add two grids of the same kind."""
        if not isinstance(other, Grid) or other.unit != self.unit:
            raise ChemError("only a grid of the same size and kind can be added to a grid")
        return Grid(
            *(
                [[a + b for a, b in zip(p, q, strict=True)] for p, q in zip(one, two, strict=True)]
                for one, two in ((self.along, other.along), (self.up, other.up))
            ),
            self.unit,
        )

    def __mul__(self, by):
        """Multiply by a number or quantity."""
        one = 1 + 0 * self.unit / self.unit  # A number that counts as a quantity.
        unit = by * one
        unit = unit / unit.value if unit.value else unit
        size = _plain(by * one, unit)
        return Grid(
            *([[a * size for a in column] for column in part] for part in (self.along, self.up)),
            self.unit * unit,
        )
