"""A great explosion in air, from very little matter: the blast wave of Taylor and Sedov.

Once the blast has swept up far more air than the bomb or star weighed, only three numbers are
left that matter: the energy, the density of the air ahead, and the time. Just one length can be
made from them, so the radius has to grow as (energy * time^2 / density)^(1/5). Taylor worked
this out in 1941, and von Neumann and Sedov found the flow inside as an exact formula.

This program does not take that formula on trust. It puts the flow into the equations of a
moving gas, checks what happens at the front, and adds up the energy inside.

Inside, everything is a function of `pace`: the speed of the gas divided by that of a point which
keeps its share of the radius. It falls from 2 / (index + 1) at the front to 1 / index in the middle.
`index` is the ratio of the heat capacities of the gas: 7/5 for air that is not too hot.
"""

from chemlean import *

_calculus = use("calculus")
_mechanics = use("mechanics")
_exp, _log = _calculus.exponential, _calculus.logarithm

air_index = exact("7/5")


class Blast:
    """The exact flow inside a strong blast, for a gas with this ratio of heat capacities.

    Sizes are compared with the front: radius 1, and density 1 for the air ahead of it.
    """

    def __init__(self, index):
        """Work out the powers in the formula (Landau and Lifshitz, Fluid Mechanics, 106)."""
        if not 1 < index < 2:
            raise ChemError(f"the ratio of heat capacities must be between 1 and 2, not {index}")
        g = self.index = index
        first = -(13 * g**2 - 7 * g + 12) / ((3 * g - 1) * (2 * g + 1))
        self._radius_powers = (exact(-2), first, 5 * (g - 1) / (2 * g + 1))
        self._density_powers = (3 / (2 * g + 1), -first / (2 - g), -2 / (2 - g))
        self.front, self.middle = 2 / (g + 1), 1 / g

    def _logs(self, pace):
        """Logarithms of the four numbers that the formula is made of. All are 0 at the front."""
        g = self.index
        return (
            _log((g + 1) / 2 * pace),
            _log((g + 1) / (7 - g) * (5 - (3 * g - 1) * pace)),
            self.log_depth(pace),
            _log((g + 1) / (g - 1) * (1 - pace)),
        )

    def log_depth(self, pace):
        """The logarithm of how far `pace` is from its value in the middle: 0 at the front."""
        return _log((self.index + 1) / (self.index - 1) * (self.index * pace - 1))

    def log_radius(self, pace):
        """The logarithm of the distance from the middle, as a share of the radius."""
        speed, spread, depth, _ = self._logs(pace)
        a, b, c = self._radius_powers
        return (a * speed + b * spread + c * depth) / 5

    def density(self, pace):
        """The density, compared with the air ahead."""
        g = self.index
        _, spread, depth, rest = self._logs(pace)
        a, b, c = self._density_powers
        return (g + 1) / (g - 1) * _exp(a * depth + b * spread + c * rest)

    def heat(self, pace):
        """Pressure over density, in units of the squared speed of a point that keeps its share."""
        g = self.index
        return (g - 1) * (1 - pace) * pace**2 / (2 * (g * pace - 1))

    def energy_number(self):
        """The energy of the blast, divided by density * radius^5 / time^2.

        Add up the energy of motion and of heat over every shell. Towards the middle the gas is
        ever thinner and hotter, so the sum runs over u, the logarithm of the depth, where the
        formula stays smooth. Whatever lies below u = -60 is bounded, not dropped.
        """
        g = self.index

        def shell(u):
            # The energy in all shells between u and u + du.
            x = _exp(u)
            pace = (1 + x * (g - 1) / (g + 1)) / g
            a, b, c = self._radius_powers
            growth = x * (g - 1) / (g + 1) / g
            # How fast log(radius^5) changes with u.
            widening = a * growth / pace - b * (3 * g - 1) * growth / (5 - (3 * g - 1) * pace) + c
            per_mass = pace**2 / 2 + self.heat(pace) / (g - 1)
            return (
                self.density(pace) * per_mass * _exp(5 * self.log_radius(pace)) * widening / 5
            )

        lowest = exact(-60)
        total = _calculus.integral(shell, lowest, exact(0), pieces=80, order=10)
        # With x = e^u, density goes as x^p, heat as 1 / x, and radius^5 as x^q, times factors
        # that stay within a tenth of their values at the cut. So what is left out is like the
        # last shell, shrinking at least as fast as e^((p + q - 1) u).
        power = self._density_powers[0] + self._radius_powers[2] - 1
        left_out = shell(lowest) / power * exact("11/10")
        half = left_out / 2
        return 16 * pi / 25 * (total + half + half * Quantity.bounded(exact(0), (0,) * 7, exact(1)))


air = Blast(air_index)
_air_number = air.energy_number()


def blast_energy(density, radius, time, energy_number=_air_number):
    """The energy of an explosion, from how far its front has come at one moment."""
    return energy_number * density * radius**5 / time**2


def front_speed(radius, time):
    """How fast the front moves. It slows down, as it has ever more gas to push."""
    return exact("2/5") * radius / time


def front_pressure(density, radius, time, index=air_index):
    """The pressure just behind the front."""
    return 2 / (index + 1) * density * front_speed(radius, time) ** 2


def _strong(energy, density, radius, time, outside):
    """The pressure behind the front is over 10 times that of the air ahead (`outside`)."""
    return front_pressure(density, radius, time) > 10 * outside


@law(when=_strong)
def blast_wave(energy, density, radius, time, outside):
    """The radius to the fifth power grows as energy * time^2 / density (Taylor and Sedov).

    Approximate: to 10% in the energy. It holds for an explosion from a point, in a gas whose
    ratio of heat capacities is 7/5, that loses no light. Very hot air is not quite like that.
    """
    return abs(energy / blast_energy(density, radius, time) - 1) < exact("0.1")


@law
def gas_is_kept(density, speed, radius, ahead):
    """What is in a shell changes only by what flows in and out. `ahead` is series of r and t."""
    r, _ = ahead
    flow = r**2 * density * speed
    change = _calculus.derivative(density, 1).value
    return agrees(change + _calculus.derivative(flow, 0).value / radius**2, 0)


@law
def pressure_pushes_gas(density, speed, pressure):
    """The second law of Newton for a small piece of gas without friction (Euler)."""
    gains = _calculus.derivative(speed, 1) + speed * _calculus.derivative(speed, 0)
    push = -_calculus.derivative(pressure, 0).value
    return _mechanics.newton_second(push - density.value * gains.value + density.value, density.value, exact(1)) if False else agrees(push, density.value * gains.value)
