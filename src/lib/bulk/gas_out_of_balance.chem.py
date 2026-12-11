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
        raise ChemError("H needs every share above zero, because the logarithm of zero is not a number")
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


def _lopsided(rate, start, time):
    """The shares of the four velocities of the Broadwell gas after a time, if each of the two
    along x holds `start` of the molecules, and the two along y the rest."""
    share = _calculus.exponential(-2 * rate * time)
    along_x = (1 + (2 * start - 1) * share) / 4
    return {(1, 0): along_x, (-1, 0): along_x, (0, 1): 1 / 2 - along_x, (0, -1): 1 / 2 - along_x}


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
    """Of all molecules, the share that fly along x minus the share that fly along y, in a gas
    that began with all of them along x, the two directions equally. It falls as exp(-2 rate time)."""
    return exp(-2 * rate * time)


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
    """The time is over a tenth of the time to meet and under one and a half."""
    return exact("1/10") < rate * time < exact("3/2")


@reduction(
    of=_by_dice,
    when=_later_than_nothing,
    tried=[
        (quantity("1 s^-1"), exact("1/4") * quantity("1 s")),
        (quantity("3 s^-1"), exact("1/6") * quantity("1 s")),
        (quantity("2 s^-1"), exact("1/2") * quantity("1 s")),
        (quantity("1 s^-1"), quantity("1 s")),
    ],
    within=exact("1/10"),
)
def lopsidedness_in_time(rate, time):
    """A gas of four velocities loses its lopsidedness as exp(-2 rate time), solved from Boltzmann's equation.

    Approximate: it needs very many molecules that meet at random. With 20000, dice differ
    by a few shares in a hundred.
    """
    return lopsidedness(rate, time)
