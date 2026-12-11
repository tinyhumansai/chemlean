"""A gas out of balance and how collisions bring it back: Boltzmann's equation.

Boltzmann's equation says how the share of molecules with each velocity changes: molecules fly
freely, and change velocity when two meet. Here the velocities form a small grid. First the gas is
the same everywhere, so only collisions act, and they are a finite sum. They keep the number, the
momentum and the energy. H, the sum of share times its logarithm, never rises (the H theorem). The
state that stays is the Maxwell distribution. A lopsided gas of four velocities is solved exactly
and held against molecules that meet at random. Last, the equation is held against measured argon:
Chapman and Enskog worked out from it that heat capacity times viscosity over heat conductivity
is 2/3.

Free flight is held too, in a model with few velocities (Broadwell's kind): on a row of places,
east and west movers hop one place per tick and the others stay, and each tick they meet in
between. The whole equation, df/dt + v df/dx = collisions, is checked by slopes in time and
space on exact solutions, and the row keeps the number, the momentum and the energy.
"""

from fractions import Fraction as _Fraction
from itertools import pairwise as _pairwise
from random import Random as _Random

from chemlean import *

_calculus = use("calculus")
_constants = use("constants")
_gases = use("gases")
_statistical = use("statistical_mechanics")

_PER_SECOND, _SECOND = quantity("1 s^-1"), quantity("1 s")
_NO_UNIT = quantity("1")
_METRE, _PER_METRE, _SPEED = quantity("1 m"), quantity("1 m^-1"), quantity("1 m/s")


def _plain(x):
    """Whether x is a whole number or a fraction (and not True or False)."""
    return isinstance(x, int | _Fraction) and not isinstance(x, bool)


def _says(x, unit, what, above_zero=False):
    """Refuse x unless it is a quantity in the unit's dimension, above zero if asked.

    `unit` is text such as "s^-1".
    """
    one = quantity(f"1 {unit}")
    if not (isinstance(x, Quantity) and x.dimension == one.dimension):
        raise ChemError(f"give {what} as a quantity in {unit}, not {x!r}")
    if above_zero and not x > 0 * one:
        raise ChemError(f"give {what} above zero, not {x}")


def _number(x, what, above_zero=False):
    """Refuse x unless it is a plain number or one without a unit (a series is let through)."""
    if x is None or isinstance(x, str | bytes | bool) or callable(x):
        raise ChemError(f"give {what} as a number, not {x!r}")
    if isinstance(x, Quantity) and x.dimension != _NO_UNIT.dimension:
        raise ChemError(f"give {what} without a unit, not {x}")
    if _plain(x) and (x <= 0 if above_zero else x < 0):
        raise ChemError(f"give {what} {'above' if above_zero else 'at least'} zero, not {x}")


def _rate(rate, what="the rate"):
    """Refuse a rate unless it is a quantity in 1/s above zero, or a plain number above zero."""
    if isinstance(rate, Quantity):
        _says(rate, "s^-1", what, above_zero=True)
    elif not _plain(rate) or rate <= 0:
        raise ChemError(f"give {what} as a quantity in s^-1 above zero (or a number), not {rate!r}")


def _by_velocity(table, lattice, what):
    """Refuse a table unless it has one entry for each velocity of the lattice."""
    if not isinstance(table, dict) or set(table) != set(lattice.velocities):
        raise ChemError(f"give {what} as a dict with one entry for each velocity of the lattice")


def _energy_of(velocity):
    return velocity[0] ** 2 + velocity[1] ** 2


class Lattice:
    """The velocities a molecule may have, and every meeting of two that changes them.

    Velocities are pairs of whole numbers. A meeting takes two velocities to two others with the
    same sum (momentum) and the same sum of squares (energy). Each can also happen backwards.
    """

    def __init__(self, velocities):
        """List every meeting between the velocities given."""
        if not isinstance(velocities, list | tuple) or not velocities:
            raise ChemError("give the velocities as a list of pairs of whole numbers")
        if any(
            not isinstance(v, tuple) or len(v) != 2 or not all(type(i) is int for i in v)
            for v in velocities
        ):
            raise ChemError("give each velocity as a pair of whole numbers, such as (1, 0)")
        if len(set(velocities)) != len(velocities):
            raise ChemError("give each velocity once")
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
nine = Lattice([(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1)])


def collision_change(lattice, share, rate):
    """How fast each share changes by collisions alone: rate times gains minus losses.

    A meeting of v and w that leaves as a and b gains share(a) share(b) and loses share(v) share(w).
    Both are products: molecules meet without having met before (Boltzmann's chaos assumption).
    """
    if not isinstance(lattice, Lattice):
        raise ChemError("give a lattice such as `broadwell` or `nine`")
    _by_velocity(share, lattice, "the shares")
    for x in share.values():
        _number(x, "each share")
    _rate(rate)
    change = {v: 0 * rate for v in lattice.velocities}
    for (v, w), (a, b) in lattice.meetings:
        change[v] += rate * (share[a] * share[b] - share[v] * share[w])
    return change


def _rates_of(table, number=False):
    """Refuse a table unless it is a dict of rates in 1/s (or numbers, if asked)."""
    if not isinstance(table, dict) or not table:
        raise ChemError("give a dict with one entry for each velocity")
    for x in table.values():
        if number:
            _number(x, "each share")
        else:
            _says(x, "s^-1", "each change")


def h_rate(change, share):
    """How fast H, the sum of share times its logarithm, changes if the shares change this way."""
    _rates_of(change)
    _rates_of(share, number=True)
    if set(share) != set(change):
        raise ChemError("give a change and a share for the same velocities")
    if any(not x > 0 for x in share.values()):
        raise ChemError("H needs every share above zero: the logarithm of zero is no number")
    return sum(((1 + log(share[v])) * change[v] for v in share), 0 * _PER_SECOND)


@law
def collisions_keep_what_they_must(change):
    """Collisions change the number, the momentum and the energy of the molecules by nothing.

    `change` gives how fast the share of each velocity changes.
    """
    _rates_of(change)
    zero = 0 * _PER_SECOND
    return (
        sum(change.values(), zero) == zero
        and all(sum((v[i] * x for v, x in change.items()), zero) == zero for i in (0, 1))
        and sum((_energy_of(v) * x for v, x in change.items()), zero) == zero
    )


@law
def h_never_rises(share, change):
    """Collisions never raise H (Boltzmann's H theorem), and stop it only if no share changes."""
    _rates_of(change)
    if all(x == 0 * _PER_SECOND for x in change.values()):
        return True
    return h_rate(change, share) < 0 * _PER_SECOND


@law
def maxwell_distribution_stays(change):
    """A gas whose shares do not change by collisions is a Maxwell distribution."""
    _rates_of(change)
    return all(agrees(x, 0 * _PER_SECOND, within=quantity("1e-9 s^-1")) for x in change.values())


def discrete_maxwellian(a, b, c, d):
    """The shares a b^(x+1) c^(y+1) d^(x^2+y^2) on the nine velocities, not scaled to sum to one.

    Their logarithm is a number plus momentum and energy times numbers, which collisions keep. This
    is the Maxwell distribution on the grid, where d is exp(-m u^2 / 2 k T) for a grid step u.
    """
    for x in (a, b, c, d):
        _number(x, "each of a, b, c and d", above_zero=True)
    return {v: a * b ** (v[0] + 1) * c ** (v[1] + 1) * d ** _energy_of(v) for v in nine.velocities}


def _time(time):
    """Refuse a time unless it is a quantity in s, not below zero (a series is let through)."""
    if isinstance(time, Quantity):
        _says(time, "s", "the time")
        if time < 0 * _SECOND:
            raise ChemError(f"give the time at zero or later, not {time}")
    elif time is None or isinstance(time, str | bytes | bool | int | _Fraction) or callable(time):
        raise ChemError(f"give the time as a quantity in s, not {time!r}")


def lopsided_shares(rate, along, time):
    """The shares of the four velocities of `broadwell` after a time, as series if `time` is one.

    At the start the share `along` of all molecules fly along x, half each way, and the rest along
    y. Solving Boltzmann's equation for the lattice: each x share is 1/4 plus a surplus that fades
    as exp(-2 rate time).
    """
    _rate(rate)
    _number(along, "the share that flies along x")
    if _plain(along) and along > 1:
        raise ChemError(f"give the share along x between 0 and 1, not {along}")
    _time(time)
    fade = _calculus.exponential(-2 * rate * time)
    each_x = 1 / 4 + (along / 2 - 1 / 4) * fade
    return {(1, 0): each_x, (-1, 0): each_x, (0, 1): 1 / 2 - each_x, (0, -1): 1 / 2 - each_x}


@law
def boltzmann_equation(shares_in_time, rate, time):
    """Each share of `broadwell` changes at the speed that collisions give it.

    `shares_in_time(t)` gives the shares at a time t, which may be a series. The law checks the
    slope of each against `collision_change`, at the time given.
    """
    if not callable(shares_in_time):
        raise ChemError("give shares_in_time as a function of the time")
    _rate(rate)
    _says(time, "s", "the time")
    found = shares_in_time(_calculus.variables(time, order=1)[0])
    _by_velocity(found, broadwell, "the shares")
    ruled = collision_change(broadwell, {v: x.value for v, x in found.items()}, rate)
    return all(
        agrees(_calculus.derivative(x, 0).value, ruled[v], within=quantity("1e-9 s^-1"))
        for v, x in found.items()
    )


def _with_unit(slope, unit):
    """A slope of a share. A series that does not change leaves a plain 0, which gets the unit."""
    if isinstance(slope, Quantity):
        return slope
    if slope == 0:
        return 0 * unit
    raise ChemError("a share must change with place and time by amounts that have units")


def _slopes(shares_in_place_time, place, time):
    """For each velocity: its share, and the slopes of the share in time and in place."""
    if not callable(shares_in_place_time):
        raise ChemError("give the shares as a function of place and time")
    _says(place, "m", "the place")
    _says(time, "s", "the time")
    x, t = _calculus.variables(place, time, order=1)
    found = shares_in_place_time(x, t)
    _by_velocity(found, broadwell, "the shares")
    return {
        v: (
            s.value,
            _with_unit(_calculus.derivative(s, 1).value, _PER_SECOND),
            _with_unit(_calculus.derivative(s, 0).value, quantity("1 m^-1")),
        )
        for v, s in found.items()
    }


def _balance(slopes, rate, streaming, collisions):
    """How far each share is from d/dt + v d/dx = collisions, with a part left out if asked."""
    ruled = collision_change(broadwell, {v: s[0] for v, s in slopes.items()}, rate)
    return {
        v: in_time
        + (v[0] * _SPEED * in_place if streaming else 0 * in_time)
        - (ruled[v] if collisions else 0 * in_time)
        for v, (_, in_time, in_place) in slopes.items()
    }


def _balanced(slopes, rate, streaming, collisions):
    return all(
        agrees(x, 0 * _PER_SECOND, within=quantity("1e-9 s^-1"))
        for x in _balance(slopes, rate, streaming, collisions).values()
    )


@law
def boltzmann_equation_in_place(shares_in_place_time, rate, place, time):
    """The share of each velocity obeys d/dt + v d/dx = collisions, in `broadwell`, at a point.

    `shares_in_place_time(x, t)` gives the shares (molecules per metre) as series in place x and
    time t. A velocity step is one metre per second. Streaming is v times the slope in place;
    collisions are `collision_change`. Leaving out either part makes the equation false.
    """
    _rate(rate)
    return _balanced(_slopes(shares_in_place_time, place, time), rate, True, True)


def _where(x, unit, what):
    """Refuse x unless it is a quantity in the unit, or a series made from one."""
    if isinstance(x, Quantity):
        _says(x, unit, what)
    elif x is None or isinstance(x, str | bytes | bool | int | _Fraction) or callable(x):
        raise ChemError(f"give {what} as a quantity in {unit}, not {x!r}")


def traveling_shares(level, steepness, speed, x, t):
    """Shares of `broadwell` that grow with place as exp(steepness x), and keep each meeting even.

    East movers carry exp(steepness (x - speed t)), west movers exp(steepness (x + speed t)), and
    the two that stay carry exp(steepness x), all times `level`. East times west equals north times
    south at every place and time, so collisions change nothing, and streaming is what moves them.
    """
    _number(level, "the level", above_zero=True)
    _says(steepness, "m^-1", "the steepness")
    if steepness == 0 * _PER_METRE:
        raise ChemError("give a steepness other than zero, or the gas does not change with place")
    _says(speed, "m/s", "the speed", above_zero=True)
    _where(x, "m", "the place")
    _where(t, "s", "the time")
    grow = _calculus.exponential
    return {
        (1, 0): level * grow(steepness * (x - speed * t)),
        (-1, 0): level * grow(steepness * (x + speed * t)),
        (0, 1): level * grow(steepness * x),
        (0, -1): level * grow(steepness * x),
    }


def _row(row):
    """Refuse a row unless it is a list or tuple of places, each with a share for each velocity."""
    if not isinstance(row, list | tuple) or not row:
        raise ChemError("give a row as a tuple of places, each a dict of shares by velocity")
    for share in row:
        _by_velocity(share, broadwell, "each place")
        for x in share.values():
            _number(x, "each share")


def stream_row(row):
    """Move a row of places by one tick: east movers one place on, west movers one place back.

    `row` is a tuple of places, each a dict of shares by velocity. The row is a ring.
    """
    _row(row)
    n = len(row)
    return tuple(
        {
            (1, 0): row[i - 1][(1, 0)],
            (-1, 0): row[(i + 1) % n][(-1, 0)],
            (0, 1): row[i][(0, 1)],
            (0, -1): row[i][(0, -1)],
        }
        for i in range(n)
    )


def collide_row(row, kick):
    """Let each place collide for one tick. `kick` is the rate times the tick, a plain number."""
    _row(row)
    if not _plain(kick) or kick <= 0:
        raise ChemError(f"give the kick as a number above zero, not {kick!r}")
    out = []
    for share in row:
        change = collision_change(broadwell, share, kick)
        new = {v: share[v] + change[v] for v in broadwell.velocities}
        if any(x < 0 for x in new.values()):
            raise ChemError(f"a kick of {kick} is too large: a share would fall below zero")
        out.append(new)
    return tuple(out)


def row_totals(row):
    """Number, momentum along x, momentum along y and energy, summed over the whole row."""
    _row(row)
    sums = [0, 0, 0, 0]
    for share in row:
        for v, x in share.items():
            for i, weight in enumerate((1, v[0], v[1], _energy_of(v))):
                sums[i] += weight * x
    return tuple(sums)


def lopsidedness(rate, time):
    """The share of molecules that fly along x minus the share along y, if all began along x.

    It falls as exp(-2 rate time), by `lopsided_shares`.
    """
    shares = lopsided_shares(rate, exact(1), time)
    return 2 * (shares[(1, 0)] + shares[(-1, 0)]) - 1


def _dice(rate, time, seed):
    """Let 20000 molecules meet at random, two at a time, and say how lopsided they still are.

    Each flies east, west, north or south, and starts east or west. Each step picks two different
    molecules. If they fly opposite ways along a line, they turn to fly one each way along the other
    line. A step is 1 / 19999 of the time that `rate` stands for, so a pair meets at 2 rate / 20000.
    """
    _rate(rate)
    _says(time, "s", "the time")
    _time(time)
    if rate * time > 5:
        raise ChemError("the dice are run for rate times time up to 5, not more")
    count_ = 20000
    steps = (rate * time * (count_ - 1)).value
    draw = _Random(seed)
    ways = [i % 2 for i in range(count_)]
    for _ in range(steps.numerator // steps.denominator):
        i = draw.randrange(count_)
        j = draw.randrange(count_ - 1)
        j += j >= i
        if ways[i] // 2 == ways[j] // 2 and ways[i] != ways[j]:
            across, first = (0 if ways[i] >= 2 else 2), draw.randrange(2)
            ways[i], ways[j] = across + first, across + 1 - first
    return exact(2 * sum(1 for w in ways if w < 2) - count_) / count_ * _NO_UNIT


def _by_dice(rate, time):
    """Let 20000 molecules meet at random, two at a time, and say how lopsided they still are."""
    return _dice(rate, time, 7)


def _early_enough(rate, time):
    """The time is over a tenth and at most half of the time that `rate` stands for."""
    if not (
        isinstance(rate, Quantity)
        and rate.dimension == _PER_SECOND.dimension
        and isinstance(time, Quantity)
        and time.dimension == _SECOND.dimension
    ):
        return False
    return exact("1/10") < rate * time <= exact("1/2")


@reduction(
    of=_by_dice,
    when=_early_enough,
    tried=[
        (_PER_SECOND, _SECOND / 4),
        (3 * _PER_SECOND, _SECOND / 6),
        (2 * _PER_SECOND, _SECOND / 4),
        (_PER_SECOND, _SECOND / 2),
    ],
    within=exact("1/20"),
)
def lopsidedness_in_time(rate, time):
    """A gas of four velocities loses its lopsidedness as exp(-2 rate time).

    Approximate: the dice of 20000 molecules differ from it by under 2 in 100 at worst over 30
    seeds. Later than the range, what is left is as small as the dice's noise.
    """
    return lopsidedness(rate, time)


class Fluid:
    """A gas as measured: density, heat capacity, viscosity and heat conductivity at a temperature.

    `molar_mass` is an exact amount, such as `mass(Ar) * quantity("1 g/mol")`. The rest is measured.
    """

    def __init__(self, molar_mass, temperature, density, heat_capacity, viscosity, conductivity):
        """Hold the numbers of one gas at one temperature."""
        _says(molar_mass, "kg/mol", "the molar mass", above_zero=True)
        _says(temperature, "K", "the temperature", above_zero=True)
        _says(density, "kg/m^3", "the density", above_zero=True)
        _says(heat_capacity, "J g^-1 K^-1", "the heat capacity", above_zero=True)
        _says(viscosity, "Pa s", "the viscosity", above_zero=True)
        _says(conductivity, "W/m/K", "the heat conductivity", above_zero=True)
        self.molar_mass, self.temperature, self.density = molar_mass, temperature, density
        self.heat_capacity, self.viscosity, self.conductivity = (
            heat_capacity,
            viscosity,
            conductivity,
        )

    @property
    def molecule_mass(self):
        """The mass of one molecule."""
        return self.molar_mass / _constants.avogadro

    @property
    def prandtl(self):
        """Heat capacity times viscosity over heat conductivity, which has no unit."""
        return self.heat_capacity * self.viscosity / self.conductivity


def _fluid(fluid):
    if not isinstance(fluid, Fluid):
        raise ChemError("give a `Fluid`, such as `room_argon`")


def hard_sphere_viscosity(mass_, temperature, diameter):
    """The viscosity of a thin gas of hard balls (Chapman and Enskog, first step)."""
    _says(mass_, "kg", "the mass of a molecule", above_zero=True)
    _says(temperature, "K", "the temperature", above_zero=True)
    _says(diameter, "m", "the diameter", above_zero=True)
    return 5 * sqrt(pi * mass_ * _constants.boltzmann * temperature) / (16 * pi * diameter**2)


def effective_diameter(fluid):
    """The width of hard balls that gives this gas its viscosity, by `hard_sphere_viscosity`."""
    _fluid(fluid)
    root = sqrt(pi * fluid.molecule_mass * _constants.boltzmann * fluid.temperature)
    return sqrt(5 * root / (16 * pi * fluid.viscosity))


def thin(fluid):
    """The molecules are far apart: n d^3 is under 1/100, with d from viscosity."""
    _fluid(fluid)
    return fluid.density / fluid.molecule_mass * effective_diameter(fluid) ** 3 < exact("1/100")


def one_atom_and_thin(fluid):
    """The gas is thin, and its heat capacity per molecule is 5/2 k, to within 1/50."""
    if not isinstance(fluid, Fluid):
        return False
    heat = fluid.heat_capacity * fluid.molecule_mass / _constants.boltzmann
    return thin(fluid) and abs(heat - exact("5/2")) < exact("1/50")


@law(when=one_atom_and_thin)
def prandtl_two_thirds(fluid):
    """In a thin gas of single atoms, heat capacity times viscosity over heat conductivity is 2/3.

    Chapman and Enskog's first step from Boltzmann's equation. Approximate: argon is 0.664 to
    0.668 from 200 K to 400 K, and the bound on the numbers is 7.5% (see the note above the
    tables), so no gap is seen. Those numbers come from fitted correlations (Lemmon and
    Jacobsen), not from a direct reading of the ratio. It could not be read whether the
    correlation ties heat conductivity to viscosity by kinetic theory, which would give 2/3 by
    construction, so the match is not shown to be independent of the theory.
    """
    return agrees(fluid.prandtl, exact("2/3"))


_NIST = "NIST Chemistry WebBook fluid properties (Lemmon and Jacobsen 2004 transport equations), "
_AR, _N2 = mass(Ar) * quantity("1 g/mol"), 2 * mass(N) * quantity("1 g/mol")


def _gas(molar, kelvin, table, source):
    """Numbers from a table row: density, heat capacity, viscosity, heat conductivity."""
    rho, cp, mu, kappa = table
    return Fluid(
        molar,
        quantity(f"{kelvin} K"),
        measured(f"{rho} kg/m^3", _NIST + source),
        measured(f"{cp} J g^-1 K^-1", _NIST + source),
        measured(f"{mu} uPa s", _NIST + source),
        measured(f"{kappa} W/m/K", _NIST + source),
    )


# These numbers are from the equations of Lemmon and Jacobsen (2004), which were fitted to
# measurements: they are not direct readings. The paper says what bounds it claims, but no source
# that could be opened says what coverage they have (the paper is behind a paywall, and NIST's
# page for it is gone). So each published bound is written as ONE standard uncertainty in the
# brackets, and `measured` allows three times that: the widest reading, sound for any coverage
# factor up to 3. A table gives density and heat capacity to 5 digits, so (1). Bounds, rounded up:
# - argon at 1 atm, viscosity 0.5%: "for the dilute-gas viscosity ... generally within about 0.5%"
#   (Sotiriadou et al., Int. J. Thermophys. 46:133, 2025, quoting Lemmon and Jacobsen);
# - argon at 1 atm, conductivity 2%: "estimated the uncertainty of the correlated values of
#   lambda_Ar was 2%" (Garberoglio et al., arXiv 2304.14308, section on transport);
# - nitrogen, 2% for both, and argon at 100 MPa, 2% for both: "generally within 2% for nitrogen
#   and argon" (the abstract of Lemmon and Jacobsen, doi 10.1023/B:IJOT.0000022327.04529.f3).
_ONE_ATM = "1 atm isobar"
cold_argon = _gas(_AR, 200, ("2.4413(1)", "0.52369(1)", "15.998(80)", "0.012540(251)"), _ONE_ATM)
room_argon = _gas(_AR, 300, ("1.6238(1)", "0.52154(1)", "22.741(114)", "0.017837(357)"), _ONE_ATM)
hot_argon = _gas(_AR, 400, ("1.2171(1)", "0.52094(1)", "28.704(144)", "0.022516(451)"), _ONE_ATM)
room_nitrogen = _gas(_N2, 300, ("1.1382(1)", "1.0414(1)", "17.890(358)", "0.025969(520)"), _ONE_ATM)
crushed_argon = _gas(
    _AR,
    300,
    ("964.82(1)", "0.77613(1)", "75.589(1512)", "0.070570(1412)"),
    "300 K isotherm, 100 MPa",
)

_tame = {v: exact(n) for v, n in zip(nine.velocities, (1, 3, 2, 5, 4, 1, 2, 1, 1), strict=True)}
_tame = {v: x / sum(_tame.values()) for v, x in _tame.items()}
_four = {(1, 0): exact("3/10"), (-1, 0): exact("1/5"), (0, 1): exact("1/10"), (0, -1): exact("2/5")}
_cases = ((broadwell, _four), (nine, _tame))


@theorem
def collisions_keep_number_momentum_and_energy():
    """Meetings on both lattices keep all three, and rules that lose any one of them do not."""
    keeps = all(
        collisions_keep_what_they_must(collision_change(lat, s, _PER_SECOND)) for lat, s in _cases
    )

    def on_nine(**moves):
        return {v: moves.get(str(v), 0) * _PER_SECOND for v in nine.velocities}

    loses_molecules = {v: -x * _PER_SECOND for v, x in _four.items()}
    loses_momentum = on_nine(**{"(1, 0)": 1, "(-1, 0)": -1})
    loses_energy = on_nine(**{"(0, 0)": 2, "(1, 0)": -1, "(-1, 0)": -1})
    return keeps and not any(
        collisions_keep_what_they_must(c) for c in (loses_molecules, loses_momentum, loses_energy)
    )


@theorem
def collisions_move_a_lopsided_gas_and_never_raise_h():
    changes = [collision_change(lat, s, _PER_SECOND) for lat, s in _cases]
    moving = all(any(x != 0 * _PER_SECOND for x in c.values()) for c in changes)
    falling = all(h_never_rises(s, c) for (_, s), c in zip(_cases, changes, strict=True))
    reversed_ = all(
        not h_never_rises(s, {v: -x for v, x in c.items()})
        for (_, s), c in zip(_cases, changes, strict=True)
    )
    return moving and falling and reversed_


@theorem
def maxwell_distributions_do_not_change_and_others_do():
    shares = [
        discrete_maxwellian(a, b, c, d)
        for a, b, c, d in ((1, 2, 3, 5), (exact("1/7"), 1, exact("3/2"), exact("1/3")))
    ]
    quiet = all(maxwell_distribution_stays(collision_change(nine, s, _PER_SECOND)) for s in shares)
    return quiet and not maxwell_distribution_stays(collision_change(nine, _tame, _PER_SECOND))


@theorem
def maxwell_distributions_do_not_change_for_every_choice_of_their_numbers():
    a, b, c, d = (unknown(name, "", above=0) for name in "abcd")
    change = collision_change(nine, discrete_maxwellian(a, b, c, d), _PER_SECOND)
    return all(x == 0 * _PER_SECOND for x in change.values())


@theorem
def a_gas_with_the_weights_of_the_boltzmann_distribution_does_not_change():
    step = quantity("300 m/s")
    d = _statistical.boltzmann_ratio(room_argon.molecule_mass * step**2 / 2, room_argon.temperature)
    return maxwell_distribution_stays(
        collision_change(nine, discrete_maxwellian(1, 1, 1, d), _PER_SECOND)
    )


@theorem
def a_lopsided_gas_follows_boltzmanns_equation_and_a_wrong_rate_does_not():
    def right(t):
        return lopsided_shares(_PER_SECOND, exact("3/4"), t)

    def too_slow(t):
        return lopsided_shares(_PER_SECOND / 2, exact("3/4"), t)

    times = [n * _SECOND / 4 for n in (0, 1, 3)]
    return all(boltzmann_equation(right, _PER_SECOND, t) for t in times) and not boltzmann_equation(
        too_slow, _PER_SECOND, times[1]
    )


def _lopsided_in_place(x, t):
    return lopsided_shares(_PER_SECOND, exact("3/4"), t)


def _traveling(x, t):
    return traveling_shares(exact("1/2"), quantity("1 m^-1"), _SPEED, x, t)


@theorem
def streaming_and_collisions_both_belong_to_the_equation():
    """A gas that only collides needs the collisions, and one that only drifts needs streaming."""
    where, when = quantity("2 m"), _SECOND / 3
    drift = _slopes(_traveling, where, when)
    collide = _slopes(_lopsided_in_place, where, when)
    both = boltzmann_equation_in_place(_traveling, _PER_SECOND, where, when) and (
        boltzmann_equation_in_place(_lopsided_in_place, _PER_SECOND, where, when)
    )
    no_collisions = _balanced(drift, _PER_SECOND, True, False) and not _balanced(
        collide, _PER_SECOND, True, False
    )
    no_streaming = _balanced(collide, _PER_SECOND, False, True) and not _balanced(
        drift, _PER_SECOND, False, True
    )
    wrong_rate = not boltzmann_equation_in_place(_lopsided_in_place, _PER_SECOND / 2, where, when)
    return both and no_collisions and no_streaming and wrong_rate


@theorem
def a_wrong_speed_of_streaming_breaks_the_equation():
    """East movers that fly at twice the speed of the gas's own pattern do not obey it."""

    def fast(x, t):
        return traveling_shares(exact("1/2"), quantity("1 m^-1"), 2 * _SPEED, x, t)

    return not boltzmann_equation_in_place(fast, _PER_SECOND, quantity("2 m"), _SECOND / 3)


@theorem
def a_row_of_places_keeps_number_momentum_and_energy_and_moves_one_place_a_tick():
    """Over 9 ticks of meeting then flying on a ring of 7 places, the totals do not change."""
    start = tuple(
        {
            (1, 0): exact(a) / 10,
            (-1, 0): exact(b) / 10,
            (0, 1): exact(c) / 10,
            (0, -1): exact(d) / 10,
        }
        for a, b, c, d in (
            (5, 0, 1, 2), (0, 3, 0, 0), (1, 1, 4, 0), (0, 0, 0, 0), (2, 6, 1, 1), (0, 1, 0, 3),
            (3, 0, 0, 0),
        )
    )  # fmt: skip
    row, kept = start, True
    for _ in range(9):
        row = stream_row(collide_row(row, exact("1/10")))
        kept = kept and row_totals(row) == row_totals(start)
    alone = tuple(
        {v: exact(int(v == (1, 0) and i == 1)) for v in broadwell.velocities} for i in range(7)
    )
    hopped = alone
    for _ in range(3):
        hopped = stream_row(hopped)
    moved = hopped[4][(1, 0)] == 1 and sum(row_totals(hopped)) == sum(row_totals(alone))
    mixed = row[0] != start[0] and row_totals(row)[0] == row_totals(start)[0]
    counted = row_totals(
        ({(1, 0): exact(2), (-1, 0): exact(1), (0, 1): exact(3), (0, -1): exact(0)},)
    )
    # Meeting evens out a lopsided place: each east share loses 2/10 of its surplus in one tick.
    lopsided = {
        (1, 0): exact("3/8"),
        (-1, 0): exact("3/8"),
        (0, 1): exact("1/8"),
        (0, -1): exact("1/8"),
    }
    after = collide_row((lopsided,) * 3, exact("1/10"))
    evened = all(c[(1, 0)] == exact("1/4") + exact("1/8") * exact("4/5") for c in after)
    return kept and moved and mixed and counted == (6, 1, 3, 6) and evened


@theorem
def one_tick_of_flight_follows_the_exact_traveling_solution():
    """Sampling the exact solution on places 0 to 9 and flying one tick gives its next samples."""
    one = exact(1)

    def sample(t):
        return tuple(
            {
                (1, 0): 2 ** (i - t) * one,
                (-1, 0): 2 ** (i + t) * one,
                (0, 1): 2**i * one,
                (0, -1): 2**i * one,
            }
            for i in range(10)
        )

    now = sample(3)
    next_ = stream_row(collide_row(now, exact("1/10")))
    return all(next_[i] == sample(4)[i] for i in range(1, 9)) and next_[0] != sample(4)[0]


def _h(share):
    return sum((x * log(x) for x in share.values()), 0 * _NO_UNIT)


@theorem
def a_lopsided_gas_ends_up_even_and_h_falls_to_its_least_on_the_way():
    for along in (exact("3/4"), exact("1/10")):
        at = [lopsided_shares(_PER_SECOND, along, n * _SECOND) for n in (0, 1, 2, 12)]
        falls = all(_h(a) > _h(b) for a, b in _pairwise(at))
        even = abs(at[-1][(1, 0)] - exact("1/4")) < exact("1e-9") and abs(
            _h(at[-1]) + log(exact(4))
        ) < exact("1e-9")
        if not (falls and even):
            return False
    return True


@theorem
def lopsidedness_holds_on_both_sides_of_its_range():
    near = [(_PER_SECOND, n * _SECOND / 100) for n in (11, 12, 13, 48, 49, 50)]
    inside = [(_PER_SECOND, n * _SECOND / 8) for n in (2, 3)]
    outside = [(_PER_SECOND, n * _SECOND / 100) for n in (5, 200)]
    close = all(lopsidedness_in_time.gap(*c) < exact("1/20") for c in near + inside)
    return close and not any(lopsidedness_in_time.applies(*c) for c in outside)


@theorem
def argon_has_the_heat_to_viscosity_ratio_that_boltzmanns_equation_gives():
    """Tabulated argon at 1 atm has 2/3, to the bounds of the fitted correlations behind the table.

    The table is a correlation fitted to measured viscosity and conductivity, not a measurement of
    the ratio, and the correlation may contain the kinetic theory that gives 2/3: the match is
    consistent with the theory, and is not an independent test of it.
    """
    return all(prandtl_two_thirds(f) for f in (cold_argon, room_argon, hot_argon))


@theorem
def nitrogen_and_crushed_argon_are_outside_the_range_and_crushed_argon_misses_two_thirds():
    """Nitrogen is not single atoms, and 100 MPa argon is not thin: 25% off, past its bound."""
    gases = (room_nitrogen, crushed_argon)
    far_apart = thin(room_argon) and thin(room_nitrogen) and not thin(crushed_argon)
    outside = not any(prandtl_two_thirds.applies(g) for g in gases)
    return far_apart and outside and crushed_argon.prandtl.least > exact("2/3")


@theorem
def hard_ball_viscosity_is_five_pi_over_32_times_density_speed_and_free_path():
    """Chapman and Enskog's first step, 5 pi / 32 times density, mean speed and mean free path."""
    m, t, d = room_argon.molecule_mass, quantity("300 K"), quantity("3.6e-10 m")
    n = quantity("1e25 m^-3")
    speed = sqrt(8 * _constants.boltzmann * t / (pi * m))
    free_path = 1 / (sqrt(2) * pi * d**2 * n)
    return agrees(hard_sphere_viscosity(m, t, d), 5 * pi / 32 * n * m * speed * free_path)


@theorem
def hard_balls_miss_how_fast_argons_viscosity_grows_with_heat():
    """Balls that fit argon at 300 K give 26.3 uPa s at 400 K. It is given as 28.7 +- 0.43."""
    d = effective_diameter(room_argon)
    guess = hard_sphere_viscosity(room_argon.molecule_mass, hot_argon.temperature, d)
    return guess.most < hot_argon.viscosity.least


@theorem
def argon_at_one_atmosphere_is_as_thin_as_an_ideal_gas():
    volume = _gases.ideal_gas_volume(
        quantity("101325 Pa"), quantity("1 mol"), room_argon.temperature
    )
    return (
        abs(room_argon.molar_mass * quantity("1 mol") / volume - room_argon.density)
        < room_argon.density / 100
    )
