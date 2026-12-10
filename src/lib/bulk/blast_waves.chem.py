"""A great explosion in air, from very little matter: the blast wave of Taylor and Sedov.

Once the blast has swept up far more air than the bomb or star weighed, only three numbers
still matter: the energy, the density of the air ahead, and the time. Just one length can be
made from them, so the radius has to grow as (energy * time^2 / density)^(1/5). Taylor worked
this out in 1941, and von Neumann and Sedov found the flow inside as an exact formula.

This program does not take that formula on trust. It puts the flow into the equations of a
moving gas, checks what happens at the front, and adds up the energy inside.

A place inside is named by its `depth`: 0 at the front, and falling without limit towards the
middle. `index` is the ratio of the two heat capacities of the gas, and 7/5 suits air that is not
too hot.
"""

from chemlean import *

_calculus = use("calculus")
_mechanics = use("mechanics")
_exp, _log = _calculus.exponential, _calculus.logarithm

air_index = exact("7/5")


class Blast:
    """The exact flow inside a strong blast, for a gas with this ratio of heat capacities.

    Sizes are compared with the front: radius 1, and density 1 for the air ahead of it. The
    formula is from Landau and Lifshitz, Fluid Mechanics, section 106.
    """

    def __init__(self, index):
        """Work out the powers in the formula."""
        if not 1 < index < 2:
            raise ChemError(f"the ratio of heat capacities must be between 1 and 2, not {index}")
        g = self.index = index
        first = -(13 * g**2 - 7 * g + 12) / ((3 * g - 1) * (2 * g + 1))
        self._radius_powers = (exact(-2), first, 5 * (g - 1) / (2 * g + 1))
        self._density_powers = (3 / (2 * g + 1), -first / (2 - g), -2 / (2 - g))
        self._step = (g - 1) / (g + 1)

    def pace(self, depth):
        """The speed of the gas, compared with a point that keeps its share of the radius."""
        return (1 + self._step * _exp(depth)) / self.index

    def _log_spread(self, depth):
        g = self.index
        return _log((g + 1) / (7 - g) * (5 - (3 * g - 1) * self.pace(depth)))

    def log_radius(self, depth):
        """The logarithm of the distance from the middle, as a share of the radius."""
        a, b, c = self._radius_powers
        speed = _log((self.index + 1) / 2 * self.pace(depth))
        return (a * speed + b * self._log_spread(depth) + c * depth) / 5

    def density(self, depth):
        """The density, compared with the air ahead."""
        a, b, c = self._density_powers
        rest = _log((1 - self.pace(depth)) / self._step)
        return _exp(a * depth + b * self._log_spread(depth) + c * rest) / self._step

    def heat(self, depth):
        """Pressure over density, in units of the squared speed of a point that keeps its share."""
        pace = self.pace(depth)
        return (self.index - 1) * (1 - pace) * pace**2 / (2 * self._step * _exp(depth))

    def flow(self, depth, time):
        """Density, speed, and pressure as series of place and time, at one depth and time.

        The radius of the front is time^(2/5) here. The formula gives the place for each depth,
        so it is turned around: one step of Newton's method is exact to first order.
        """
        (u,) = _calculus.variables(depth, order=1)
        place = self.log_radius(u)
        front = exp(exact("2/5") * log(time))
        r, t = _calculus.variables(front * exp(place.value), time, order=1)
        off = _log(r) - exact("2/5") * _log(t) - place.value
        there = depth + off / _calculus.derivative(place, 0).value
        keeps = exact("2/5") * r / t
        density = self.density(there)
        return r, density, keeps * self.pace(there), density * self.heat(there) * keeps**2

    def energy_number(self):
        """The energy of the blast, divided by density * radius^5 / time^2.

        It adds up the energy of motion and of heat over every shell. The part beyond a depth of
        -60 is not computed but bounded. With x = e^depth, density goes there as a power x^p,
        radius^5 as x^q, and heat as 1 / x, each times factors that are smooth in x. As x is
        below 1e-26 they are constant to far better than a tenth. So the shells shrink as x^s
        with s = p + q - 1 > 0, and together they hold the last one divided by s.
        """

        def shell(depth):
            (u,) = _calculus.variables(depth.value if hasattr(depth, "value") else depth, order=1)
            return u

        raise ChemError("draft")
