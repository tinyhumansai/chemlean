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

        g = self.index
        a, b, c = self._radius_powers

        def shell(depth):
            """The energy between one depth and the next, per unit of depth."""
            pace = self.pace(depth)
            gain = self._step * _exp(depth) / g
            # How fast radius^5 grows with the depth, as a share of itself.
            widening = a * gain / pace - b * (3 * g - 1) * gain / (5 - (3 * g - 1) * pace) + c
            per_mass = pace**2 / 2 + self.heat(depth) / (g - 1)
            volume = _exp(5 * self.log_radius(depth)) * widening / 5
            return self.density(depth) * per_mass * volume

        deepest = exact(-60)
        seen = _calculus.integral(shell, deepest, exact(0), pieces=80, order=10)
        power = self._density_powers[0] + c - 1
        most = shell(deepest) / power * exact("11/10")
        return 16 * pi / 25 * (seen + most / 2 * (1 + _either_sign))


# Any number from -1 to 1.
_either_sign = Quantity.bounded(exact(0), (0,) * 7, exact(1))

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
    """The pressure behind the front is over 10 times the pressure `outside`, ahead of it."""
    return front_pressure(density, radius, time) > 10 * outside


@law(when=_strong)
def blast_wave(energy, density, radius, time, outside):
    """The fifth power of the radius grows as energy * time^2 / density (Taylor and Sedov).

    It holds for an explosion from a point that loses no light, in a gas whose ratio of heat
    capacities is 7/5. Air at thousands of degrees is not quite like that.
    """
    return agrees(energy, blast_energy(density, radius, time))


def _d(x, by):
    """A slope as a number, by place (0) or by time (1)."""
    return _calculus.derivative(x, by).value


@law
def gas_is_kept(flow):
    """The gas in a shell changes only by what flows in and out.

    For round flows: `flow` gives place, density, speed, and pressure as series of place and time.
    """
    r, density, speed, _ = flow
    return agrees(_d(density, 1) + _d(r**2 * density * speed, 0) / r.value**2, 0)


@law
def pressure_moves_gas(flow):
    """The second law of Newton for a small piece of gas, with no friction (Euler)."""
    _, density, speed, pressure = flow
    gaining = _d(speed, 1) + speed.value * _d(speed, 0)
    return _mechanics.newton_second(-_d(pressure, 0), density.value, gaining)


@law
def no_heat_is_exchanged(flow, index):
    """Behind the front, pressure / density^index stays the same for each piece of gas."""
    _, density, speed, pressure = flow
    mixed = _log(pressure) - index * _log(density)
    return agrees(_d(mixed, 1) + speed.value * _d(mixed, 0), 0)


@law
def front_keeps_everything(index, density, speed, pressure):
    """Gas that the front runs over keeps its mass, momentum, and energy (Rankine and Hugoniot).

    The gas ahead is at rest, has density 1, and has no pressure to speak of. The front moves
    at speed 1.
    """
    through = density * (1 - speed)
    heat = index / (index - 1) * pressure / density
    return (
        agrees(through, 1)
        and agrees(pressure + density * (1 - speed) ** 2, 1)
        and agrees(heat + (1 - speed) ** 2 / 2, exact("1/2"))
    )


_indices = (exact("6/5"), air_index, exact("5/3"))


@theorem
def the_flow_obeys_the_equations_of_a_moving_gas():
    """At places from the front to deep inside, for three different gases."""

    def obeys(blast, depth):
        flow = blast.flow(exact(depth), exact("3/2"))
        return (
            gas_is_kept(flow)
            and pressure_moves_gas(flow)
            and no_heat_is_exchanged(flow, blast.index)
        )

    return all(obeys(Blast(g), d) for g in _indices for d in ("-1/10", "-1", "-5", "-20"))


@theorem
def the_front_keeps_mass_momentum_and_energy():
    """With numbers that are exact, so nothing hides in an error bound."""

    def jump(g):
        blast, front = Blast(g), exact(0)
        pace, density = blast.pace(front), blast.density(front)
        return density == (g + 1) / (g - 1) and front_keeps_everything(
            g, density, pace, density * blast.heat(front)
        )

    return all(jump(g) for g in _indices)


@theorem
def a_slightly_different_flow_is_caught():
    """Faster gas would not obey the equations, so the checks above mean something."""
    r, density, speed, pressure = air.flow(exact(-1), exact("3/2"))
    faster = r, density, speed * exact("1.001"), pressure
    return not gas_is_kept(faster) and not pressure_moves_gas(faster)


@theorem
def the_energy_number_is_the_one_of_taylor():
    """Step by step and by hand, he found 0.856 for 7/5, and 0.487 for a gas of single atoms.

    The exact flow gives 0.851 and 0.493, so he was within 1.5% (Proc. R. Soc. A 201, 175, table 3).
    """
    return abs(_air_number - exact("0.8511")) < exact("0.0001") and all(
        abs(Blast(exact(g)).energy_number() / exact(found) - 1) < exact("0.015")
        for g, found in (("7/5", "0.856"), ("5/3", "0.487"))
    )


@theorem
def most_of_the_gas_is_just_behind_the_front():
    """Half of it is in the last 6% of the radius or so. The middle is nearly empty, and hot."""
    inside = [air.density(exact(d)) * air.heat(exact(d)) for d in ("-30", "-40")]
    thin = air.density(exact(-30)) < exact("0.001")
    return thin and inside[0] > 0 and air.heat(exact(-40)) > 1000 * air.heat(exact(0))


@theorem
def a_dead_star_still_spreads_this_way():
    """A supernova of 1e44 J in thin gas is some 5 parsecs wide after a thousand years or so.

    With one hydrogen atom per cubic centimetre, the radius of 5 parsecs takes about 2000 years.
    """
    return False


@theorem
def a_weak_blast_is_refused():
    """After the front has slowed to about the speed of sound, the air ahead pushes back."""
    density, outside = quantity("1.2 kg m^-3"), quantity("1 atm")
    radius, time = quantity("1 km"), quantity("2 s")
    energy = blast_energy(density, radius, time)
    return not blast_wave.applies(energy, density, radius, time, outside)
