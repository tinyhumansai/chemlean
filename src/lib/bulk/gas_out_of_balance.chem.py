"""A gas that is out of balance, and how its molecules' collisions bring it back (Boltzmann's equation).

Boltzmann's equation says how the share of molecules with each velocity changes: they fly freely, and
they change velocity when two meet. Here the velocities are a small grid, so the collision term is a
finite sum, and the gas has the same share everywhere, so only collisions act. Collisions keep the
number, momentum and energy. The quantity H (the sum of share times its logarithm) never rises, which
is Boltzmann's H theorem. What stays still is the Maxwell distribution. A lopsided gas of four velocities
is followed exactly, and held against molecules that collide at random, which is the raw physics. At
the end the equation is held against measured argon: the ratio of its heat capacity times viscosity to its
heat conductivity, as Chapman and Enskog worked it out from this equation.
"""

from random import Random as _Random

from chemlean import *

_calculus = use("calculus")
_constants = use("constants")
_gases = use("gases")
_statistical = use("statistical_mechanics")

_PER_SECOND = quantity("1 s^-1")


def _plain_velocities(reach):
    return tuple((x, y) for x in range(-reach, reach + 1) for y in range(-reach, reach + 1))


def _energy_of(velocity):
    return velocity[0] ** 2 + velocity[1] ** 2


class Lattice:
    """The velocities a molecule may have, and every pair of them that can meet and part.

    Velocities are pairs of whole numbers. A meeting takes two velocities to two others with the
    same sum (momentum) and the same sum of squares (energy), and each such meeting can also happen
    backwards. Only pairs that really change are listed.
    """

    def __init__(self, velocities):
        """List every meeting between the velocities given."""
        self.velocities = tuple(velocities)
        self.meetings = tuple(
            ((v, w), (a, b))
            for v in self.velocities
            for w in self.velocities
            for a in self.velocities
            for b in self.velocities
            if (v[0] + w[0], v[1] + w[1]) == (a[0] + b[0], a[1] + b[1])
            and _energy_of(v) + _energy_of(w) == _energy_of(a) + _energy_of(b)
            and (a, b) not in ((v, w), (w, v))
        )


broadwell = Lattice(((1, 0), (-1, 0), (0, 1), (0, -1)))
nine = Lattice(_plain_velocities(1))


def collision_change(lattice, share, rate):
    """How fast each share changes, only by collisions: rate times gains minus losses.

    `share` gives the share of molecules for each velocity. For each meeting of v and w that leaves as a
    and b, the gain is share(a) share(b) and the loss share(v) share(w). Both are products, as
    molecules are taken to meet without having met before (Boltzmann's chaos assumption).
    """
    if set(share) != set(lattice.velocities):
        raise ChemError("give one share for each velocity of the lattice, and no others")
    change = {v: 0 * rate for v in lattice.velocities}
    for (v, w), (a, b) in lattice.meetings:
        change[v] += rate * (share[a] * share[b] - share[v] * share[w])
    return change


def heaviness(change, share):
    """How fast H, the sum of share times its logarithm, changes, if the shares change this way."""
    if any(not x > 0 for x in share.values()):
        raise ChemError(
            "H needs every share above zero, because the logarithm of zero is not a number"
        )
    return sum(((1 + log(share[v])) * change[v] for v in share), 0 * _PER_SECOND)


@law
def collisions_keep_what_they_must(change):
    """Collisions change the number, the momentum and the energy of the molecules by nothing.

    The change is how fast each velocity's share changes, and each velocity is a pair of whole numbers.
    """
    zero = 0 * _PER_SECOND
    return (
        sum(change.values(), zero) == zero
        and all(sum((v[i] * x for v, x in change.items()), zero) == zero for i in (0, 1))
        and sum((_energy_of(v) * x for v, x in change.items()), zero) == zero
    )


@law
def h_never_rises(share, change):
    """Collisions never raise H (Boltzmann's H theorem), and leave it alone only if nothing changes."""
    if all(x == 0 * _PER_SECOND for x in change.values()):
        return True
    return heaviness(change, share) < 0 * _PER_SECOND


@law
def maxwell_distribution_stays(change):
    """A gas whose collisions change no share is a Maxwell distribution: gains equal losses."""
    return all(agrees(x, 0 * _PER_SECOND, within=quantity("1e-9 s^-1")) for x in change.values())


def discrete_maxwellian(a, b, c, d):
    """A share a b^(x+1) c^(y+1) d^(x^2+y^2) for each of the nine velocities, which sum is not one.

    Its logarithm is a sum of the number, momentum and energy of the velocity. So this is the Maxwell
    distribution for those, written for the grid: d is exp(-m u^2 / 2 k T), as a speed u of 1 grid step.
    """
    return {v: a * b ** (v[0] + 1) * c ** (v[1] + 1) * d ** _energy_of(v) for v in nine.velocities}


def lopsided_shares(rate, along, time):
    """The shares of the four velocities of the Broadwell gas after a time, as a series if `time` is one.

    At the start `along` of all molecules fly along x, half each way, and the rest along y. This is
    the solution of Boltzmann's equation for that lattice: the two shares along x are 1/4 plus the
    start's surplus, which fades as exp(-2 rate time).
    """
    fade = _calculus.exponential(-2 * rate * time)
    each_x = 1 / 4 + (along / 2 - 1 / 4) * fade
    return {(1, 0): each_x, (-1, 0): each_x, (0, 1): 1 / 2 - each_x, (0, -1): 1 / 2 - each_x}


@law
def boltzmann_equation(shares_in_time, rate, time):
    """The shares follow Boltzmann's equation for a gas that is the same everywhere: each one
    changes at the rate that collisions give it, which is the slope of the share in time.

    `shares_in_time(time)` gives each velocity's share, as a number or a series in time.
    """
    when = _calculus.variables(time, order=1)[0]
    found = shares_in_time(when)
    now = {v: x.value for v, x in found.items()}
    ruled = collision_change(broadwell, now, rate)
    return all(
        agrees(_calculus.derivative(x, 0).value, ruled[v], within=quantity("1e-9 s^-1"))
        for v, x in found.items()
    )


def lopsidedness(rate, time):
    """The share of molecules that fly along x minus the share along y, if all began along x.

    It falls as exp(-2 rate time), from `lopsided_shares`.
    """
    shares = lopsided_shares(rate, exact(1), time)
    return 2 * (shares[(1, 0)] + shares[(-1, 0)]) - 1


def _by_dice(rate, time):
    """Let 20000 molecules meet at random, two at a time, and say how lopsided they still are.

    Each molecule flies one of four ways, east, west, north, south, and starts east or west. Each
    step picks two different molecules. If they fly the opposite way along one line, they turn to fly
    along the other line, one each way, and else nothing happens. A step takes 1 / (20000 - 1) of the
    time that rate stands for, which is what makes each pair meet at the rate 2 rate / 20000.
    """
    count_ = 20000
    steps = (rate * time * (count_ - 1)).value
    steps = steps.numerator // steps.denominator
    draw = _Random(7)
    ways = [i % 2 for i in range(count_)]
    for _ in range(steps):
        i = draw.randrange(count_)
        j = draw.randrange(count_ - 1)
        j += j >= i
        if ways[i] // 2 == ways[j] // 2 and ways[i] != ways[j]:
            across = 0 if ways[i] >= 2 else 2
            first = draw.randrange(2)
            ways[i], ways[j] = across + first, across + 1 - first
    along_x = sum(1 for w in ways if w < 2)
    return exact(2 * along_x - count_) / count_ * quantity("1")


def _later_than_nothing(rate, time):
    """The time is over a tenth, and at most three quarters, of the time that `rate` stands for."""
    return exact("1/10") < rate * time <= exact("3/4")


@reduction(
    of=_by_dice,
    when=_later_than_nothing,
    tried=[
        (quantity("1 s^-1"), exact("1/4") * quantity("1 s")),
        (quantity("3 s^-1"), exact("1/6") * quantity("1 s")),
        (quantity("2 s^-1"), exact("3/8") * quantity("1 s")),
        (quantity("1 s^-1"), exact("3/4") * quantity("1 s")),
    ],
    within=exact("1/10"),
)
def lopsidedness_in_time(rate, time):
    """A gas of four velocities loses its lopsidedness as exp(-2 rate time), solved from Boltzmann's equation.

    Approximate: it needs very many molecules that meet at random. With 20000, the dice differ from it
    by a few shares in a hundred.
    """
    return lopsidedness(rate, time)


class Fluid:
    """A gas as it was measured: its density, heat capacity, viscosity and heat conductivity.

    `molar_mass` is an exact amount in g/mol, such as `mass(Ar) * quantity("1 g/mol")`. The others are measured, and come with the bounds
    that their source states.
    """

    def __init__(
        self, name, molar_mass, temperature, density, heat_capacity, viscosity, conductivity
    ):
        """Hold the numbers of one gas at one temperature."""
        self.name, self.molar_mass, self.temperature = name, molar_mass, temperature
        self.density, self.heat_capacity = density, heat_capacity
        self.viscosity, self.conductivity = viscosity, conductivity

    @property
    def molecule_mass(self):
        """The mass of one molecule."""
        return self.molar_mass / _constants.avogadro

    @property
    def prandtl(self):
        """Heat capacity times viscosity over heat conductivity, which has no unit."""
        return self.heat_capacity * self.viscosity / self.conductivity


def hard_sphere_viscosity(mass_, temperature, diameter):
    """The viscosity of a thin gas of hard balls, from the first step of Chapman and Enskog:
    5/16 sqrt(pi m k T) / (pi d^2)."""
    return 5 * sqrt(pi * mass_ * _constants.boltzmann * temperature) / (16 * pi * diameter**2)


def effective_diameter(fluid):
    """The ball width that gives the viscosity of this gas, as worked out by `hard_sphere_viscosity`."""
    mass_, k = fluid.molecule_mass, _constants.boltzmann
    return sqrt(5 * sqrt(pi * mass_ * k * fluid.temperature) / (16 * pi * fluid.viscosity))


def thin(fluid):
    """The balls take up under 1/100 of a cube of side d, per molecule: n d^3 < 1/100, with d from viscosity."""
    return fluid.density / fluid.molecule_mass * effective_diameter(fluid) ** 3 < exact("1/100")


def one_atom_and_thin(fluid):
    """The gas is thin (n d^3 under 1/100), and heat capacity per molecule is 5/2 k to within 1/50."""
    per_molecule = fluid.heat_capacity * fluid.molecule_mass / _constants.boltzmann
    return thin(fluid) and abs(per_molecule - exact("5/2")) < exact("1/50")


@law(when=one_atom_and_thin)
def prandtl_two_thirds(fluid):
    """In a thin gas of single atoms, heat capacity times viscosity over heat conductivity is 2/3.

    This is Chapman and Enskog's solution of Boltzmann's equation. Approximate: its next step
    changes the number by under 1/1000 for the gases it was tried on, and what is measured is not better.
    """
    return agrees(fluid.prandtl, exact("2/3"))


_NIST = "NIST Chemistry WebBook fluid properties, 1 atm isobar (Lemmon and Jacobsen 2004 transport equations)"
_UNCERTAINTY = "viscosity 0.5%, conductivity 2% (dilute gas, taken as 3 standard deviations)"


def _argon(kelvin, density, heat, viscosity, conductivity):
    return Fluid(
        "argon",
        mass(Ar) * quantity("1 g/mol"),
        quantity(f"{kelvin} K"),
        measured(f"{density} kg/m^3", _NIST),
        measured(f"{heat} J g^-1 K^-1", _NIST),
        measured(f"{viscosity} uPa s", f"{_NIST}; {_UNCERTAINTY}"),
        measured(f"{conductivity} W/m/K", f"{_NIST}; {_UNCERTAINTY}"),
    )


cold_argon = _argon(200, "2.4413(1)", "0.52369(1)", "15.998(27)", "0.012540(84)")
room_argon = _argon(300, "1.6238(1)", "0.52154(1)", "22.741(38)", "0.017837(119)")
hot_argon = _argon(400, "1.2171(1)", "0.52094(1)", "28.704(48)", "0.022516(150)")
room_nitrogen = Fluid(
    "nitrogen",
    2 * mass(N) * quantity("1 g/mol"),
    quantity("300 K"),
    measured("1.1382(1) kg/m^3", _NIST),
    measured("1.0414(1) J g^-1 K^-1", _NIST),
    measured("17.890(30) uPa s", f"{_NIST}; {_UNCERTAINTY}"),
    measured("0.025969(173) W/m/K", f"{_NIST}; {_UNCERTAINTY}"),
)
crushed_argon = Fluid(
    "argon at 100 MPa",
    mass(Ar) * quantity("1 g/mol"),
    quantity("300 K"),
    measured("964.82(1) kg/m^3", "NIST Chemistry WebBook fluid properties, 300 K isotherm"),
    measured("0.77613(1) J g^-1 K^-1", "NIST Chemistry WebBook fluid properties, 300 K isotherm"),
    measured(
        "75.589(504) uPa s",
        "NIST WebBook; Lemmon and Jacobsen 2004, section 5: about 2% at 100 MPa, 3 sd",
    ),
    measured(
        "0.070570(1176) W/m/K", "NIST WebBook; Lemmon and Jacobsen 2004, section 5: up to 5%, 3 sd"
    ),
)

_tame = {
    v: exact(n) / 20 for v, n in zip(nine.velocities, (1, 3, 2, 5, 4, 1, 2, 1, 1), strict=True)
}
_tame = {v: x / sum(_tame.values()) for v, x in _tame.items()}
_four = {(1, 0): exact("3/10"), (-1, 0): exact("1/5"), (0, 1): exact("1/10"), (0, -1): exact("2/5")}
_rate = quantity("1 s^-1")
_second = quantity("1 s")


@theorem
def collisions_keep_number_momentum_and_energy():
    return all(
        collisions_keep_what_they_must(collision_change(lattice, share, _rate))
        for lattice, share in ((broadwell, _four), (nine, _tame))
    )


@theorem
def a_collision_that_only_loses_molecules_is_refused():
    only_loss = {v: -x * _rate for v, x in _four.items()}
    return not collisions_keep_what_they_must(only_loss)


@theorem
def collisions_move_a_lopsided_gas_and_never_raise_h():
    changes = [
        collision_change(lattice, share, _rate)
        for lattice, share in ((broadwell, _four), (nine, _tame))
    ]
    shares = (_four, _tame)
    moving = all(any(not x == 0 * _rate for x in c.values()) for c in changes)
    falling = all(h_never_rises(s, c) for s, c in zip(shares, changes, strict=True))
    backwards = all(
        not h_never_rises(s, {v: -x for v, x in c.items()})
        for s, c in zip(shares, changes, strict=True)
    )
    return moving and falling and backwards


@theorem
def maxwell_distributions_do_not_change_and_others_do():
    stays = [
        discrete_maxwellian(a, b, c, d)
        for a, b, c, d in ((1, 2, 3, 5), (exact("1/7"), 1, exact("3/2"), exact("1/3")))
    ]
    quiet = all(maxwell_distribution_stays(collision_change(nine, s, _rate)) for s in stays)
    return quiet and not maxwell_distribution_stays(collision_change(nine, _tame, _rate))


@theorem
def maxwell_distributions_do_not_change_for_every_choice_of_their_numbers():
    a, b, c, d = (unknown(name, "", above=0) for name in "abcd")
    share = discrete_maxwellian(a, b, c, d)
    change = collision_change(nine, share, _rate)
    return all(x == 0 * _rate for x in change.values())


def _h(share):
    """H of a gas: the sum of share times the logarithm of share."""
    return sum((x * log(x) for x in share.values()), exact(0) * quantity("1"))


@theorem
def a_lopsided_gas_follows_boltzmanns_equation_and_a_wrong_rate_does_not():
    def right(t):
        return lopsided_shares(_rate, exact("3/4"), t)

    def too_slow(t):
        return lopsided_shares(_rate / 2, exact("3/4"), t)

    times = [exact(n) * _second / 4 for n in (0, 1, 3)]
    return all(boltzmann_equation(right, _rate, t) for t in times) and not boltzmann_equation(
        too_slow, _rate, times[1]
    )


@theorem
def a_lopsided_gas_ends_up_even_and_h_falls_on_the_way():
    at = [lopsided_shares(_rate, exact("3/4"), exact(n) * _second) for n in (0, 1, 2, 12)]
    falls = all(_h(a) > _h(b) for a, b in zip(at, at[1:], strict=False))
    even = abs(at[-1][(1, 0)] - exact("1/4")) < exact("1e-9")
    return falls and even and _h(at[-1]) > -4 * exact("1/4") * log(exact(4)) - exact("1e-9")


@theorem
def the_half_life_of_lopsidedness_is_log_2_over_2_rate():
    half = log(exact(2)) / (2 * _rate)
    return agrees(lopsidedness(_rate, half), exact("1/2"))


@theorem
def the_formula_for_lopsidedness_holds_on_both_sides_of_its_range():
    inside = [(_rate, exact(n) * _second / 8) for n in (1, 2, 4, 6)]
    close = [(_rate, exact(n) * _second / 100) for n in (11, 12, 70, 74, 75)]
    edges = all(lopsidedness_in_time.gap(*c) < exact("1/10") for c in inside + close)
    outside = [(_rate, exact(n) * _second / 100) for n in (5, 200)]
    return edges and not any(lopsidedness_in_time.applies(*c) for c in outside)


@theorem
def argon_has_the_heat_to_viscosity_ratio_of_balls_that_bounce():
    return all(prandtl_two_thirds(f) for f in (cold_argon, room_argon, hot_argon))


@theorem
def nitrogen_and_crushed_argon_are_outside_and_miss_two_thirds():
    outside = not prandtl_two_thirds.applies(room_nitrogen) and not prandtl_two_thirds.applies(
        crushed_argon
    )
    miss = not agrees(room_nitrogen.prandtl, exact("2/3")) and not agrees(
        crushed_argon.prandtl, exact("2/3")
    )
    return outside and miss


@theorem
def hard_balls_do_not_get_the_growth_of_argons_viscosity_with_heat():
    """Hard balls of the width that fits room temperature give 26.3 at 400 K, but it is measured as 28.7."""
    d = effective_diameter(room_argon)
    guess = hard_sphere_viscosity(room_argon.molecule_mass, hot_argon.temperature, d)
    return guess < hot_argon.viscosity * exact(
        "19/20"
    ) and hot_argon.viscosity > room_argon.viscosity * sqrt(exact("4/3"))


@theorem
def argon_at_one_atmosphere_is_the_ideal_gas_the_equation_assumes():
    volume = _gases.ideal_gas_volume(
        quantity("101325 Pa"), exact(1) * quantity("1 mol"), room_argon.temperature
    )
    ideal = room_argon.molar_mass * quantity("1 mol") / volume
    return abs(ideal - room_argon.density) < room_argon.density / 100


@theorem
def a_gas_with_the_weights_of_the_boltzmann_distribution_does_not_change():
    step = quantity("300 m/s")
    d = _statistical.boltzmann_ratio(room_argon.molecule_mass * step**2 / 2, room_argon.temperature)
    share = discrete_maxwellian(1, 1, 1, d)
    return maxwell_distribution_stays(collision_change(nine, share, _rate))
