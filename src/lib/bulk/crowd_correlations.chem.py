"""Why a crowd cannot be followed one particle at a time: the BBGKY hierarchy.

N particles on a line pull on each other in pairs. Follow the whole crowd, and you can ask how one
particle's average speed changes. The answer needs how likely any two are to be found together, and
that changes by something that needs three, and so on (Bogoliubov, Born, Green, Kirkwood and Yvon).
Dropping the pair correlations closes the chain, and is wrong by about one over N: the step that
leads to the Vlasov (mean-field) equation. A crowd here is a list of members, each a full state of all
the particles with a chance (an ensemble), followed with the `interacting_bodies` program.
"""

from itertools import product as _product
from math import factorial as _factorial

from chemlean import *

_bodies = use("interacting_bodies")
_mechanics = use("mechanics")
_plasma = use("plasma")
_probability = use("probability")
_constants = use("constants")

_M, _V = quantity("1 m"), quantity("1 m/s")


def stiffening_spring(stiffness):
    """The pull on a particle at `here` from one at `there`: stiffness times the distance cubed.

    It points to the other particle. A cube, because a straight spring has a pull that is linear in
    the places, and the average of a linear pull needs no pair distribution at all.
    """
    if not stiffness > 0 * stiffness:
        raise ChemError(f"a spring needs a stiffness above zero, not {stiffness}")
    return lambda here, there: stiffness * (there - here) ** 3


def crowd(chances, particles, total):
    """The ensemble of particles whose places add up to `total`, otherwise independent.

    `chances` is a pair of dictionaries from a place (in metres, a whole number) to its chance: one for
    the first particle and one for all the others. Each particle starts at the speed `place - 1`
    metres per second. A member is `(chance, ((place, speed), ...))`. Fixing the total (as a fixed
    centre of mass does) is what makes the particles depend on each other, by about 1 / N.
    """
    if particles < 2:
        raise ChemError("a crowd needs two particles or more")
    kinds = [chances[0 if i == 0 else 1] for i in range(particles)]
    members = []
    for places in _product(*(sorted(kind) for kind in kinds)):
        if sum(places) != total:
            continue
        chance = exact(1)
        for kind, place in zip(kinds, places, strict=True):
            chance *= kind[place]
        members.append((chance, tuple((place * _M, (place - 1) * _V) for place in places)))
    if not members:
        raise ChemError(f"no way to place {particles} particles with places adding to {total}")
    sure = sum(chance for chance, _ in members)
    return [(chance / sure, states) for chance, states in members]


def independent_crowd(first, others, particles):
    """Particle 0 takes one of the states `first`, and every other one of `others`, independently.

    A state is a place and a speed. The particles must differ, or the pulls on one cancel on average.
    """
    kinds = [first] + [others] * (particles - 1)
    count = len(first) * len(others) ** (particles - 1)
    return [(exact(1) / count, each) for each in _product(*kinds)]


def marginal(ensemble, who):
    """The distribution of the particles in `who` alone: a list of `(chance, their states)`.

    This is a reduced distribution: the rest of the crowd is summed over.
    """
    return [(chance, tuple(states[i] for i in who)) for chance, states in ensemble]


def distribution(ensemble, who):
    """The same, as a dictionary from their states, in plain numbers, to chances that are added up."""
    chances = {}
    for chance, states in marginal(ensemble, who):
        key = tuple((x.to("m"), v.to("m/s")) for x, v in states)
        chances[key] = chances.get(key, 0) + chance
    return chances


def pull_from_pairs(ensemble, force, mass_, skipping=()):
    """How fast the average speed of particle 0 changes, from the pair distributions alone.

    `skipping` lists particles whose pull is left out, to see how much each one gives.
    """
    total = quantity("0 m s^-2")
    for j in range(1, len(ensemble[0][1])):
        if j in skipping:
            continue
        for chance, ((here, _), (there, _)) in marginal(ensemble, (0, j)):
            total += chance * force(here, there) / mass_
    return total


def pull_with_correlations_dropped(ensemble, force, mass_):
    """The same, with each pair distribution replaced by the product of two single ones.

    The ensemble must be exact, so that equal states can be added up.
    """
    total = quantity("0 m s^-2")
    first = distribution(ensemble, (0,))
    for j in range(1, len(ensemble[0][1])):
        for ((x_here, _),), c_here in first.items():
            for ((x_there, _),), c_there in distribution(ensemble, (j,)).items():
                total += c_here * c_there * force(x_here * _M, x_there * _M) / mass_
    return total


def mean_speed(ensemble, who):
    """The average speed of particle `who`."""
    return sum(chance * states[who][1] for chance, states in ensemble)


def mean_product_of_speeds(ensemble, first, second):
    """The average of the speed of one particle times the speed of another."""
    return sum(chance * states[first][1] * states[second][1] for chance, states in ensemble)


def follow_crowd(ensemble, force, mass_, step):
    """Every member after one step of `step`, followed by `interacting_bodies` with this pair force."""

    def push(one, other):
        return [force(one.place[0], other.place[0])]

    after = []
    for chance, states in ensemble:
        bodies = [_bodies.body(mass_, [x], [v]) for x, v in states]
        later = next(_bodies.follow(bodies, push, step))
        after.append((chance, tuple((b.place[0], b.velocity[0]) for b in later)))
    return after


@law
def first_equation(speed_change, step, pull_before, pull_after):
    """The average speed of a particle changes by the pull on it, which needs only pairs.

    Each side is a number from a crowd: `speed_change` is the change of the average speed over one
    leapfrog step, which follows all N particles, and the pulls come from the pair distributions at
    the start and at the end. A leapfrog step changes a speed by half the step times the sum of the
    accelerations at both ends, so this is exact up to the 48 digits that are kept: it is held to 1e-30
    m/s, which a pull that left out one particle's share misses by far.
    """
    return abs(speed_change - step * (pull_before + pull_after) / 2) < quantity("1e-30 m/s")


@law
def second_equation(change, step, rate):
    """The average of the product of two speeds changes at a rate that needs three particles.

    `change` is the change over one step, and `rate` comes from the triples: the pull on the first
    particle from a third one times the second one's speed, and the other way round. Approximate: a
    change over a step is a first-order quotient, so it is held to a hundredth of the rate. The step
    of 1 ms used below is 0.1% off the rate there, and a rate without the third particle is 29% off.
    """
    return abs(change / step - rate) < abs(rate) / 100


def pair_rate(ensemble, force, mass_, triples):
    """How fast the average of `speed of 0 times speed of 1` changes, from the pairs and triples.

    With `triples` false, the third particles are left out, which is all that pairs can say.
    """
    total = quantity("0 m^2 s^-3")
    for chance, ((x0, v0), (x1, v1)) in marginal(ensemble, (0, 1)):
        total += chance * (force(x0, x1) * v1 + v0 * force(x1, x0)) / mass_
    if triples:
        for k in range(2, len(ensemble[0][1])):
            for chance, ((x0, v0), (x1, v1), (xk, _)) in marginal(ensemble, (0, 1, k)):
                total += chance * (force(x0, xk) * v1 + v0 * force(x1, xk)) / mass_
    return total


def _uncorrelated(ensemble, force, mass_):
    """Every pair of particles is distributed as the product of the two single ones."""
    n = len(ensemble[0][1])
    return all(
        distribution(ensemble, (i, j))
        == {
            (a, b): p * q
            for a, p in ((k[0], c) for k, c in distribution(ensemble, (i,)).items())
            for b, q in ((k[0], c) for k, c in distribution(ensemble, (j,)).items())
        }
        for i in range(n)
        for j in range(i + 1, n)
    )


@law(when=_uncorrelated)
def mean_field_closure(ensemble, force, mass_):
    """With no correlation between pairs, the pull on a particle needs only single distributions.

    This closes the hierarchy at its first level. It is the idea of Vlasov: each particle feels
    the average of the others. Outside its range, see `pull_with_correlations_dropped`.
    """
    return pull_from_pairs(ensemble, force, mass_) == pull_with_correlations_dropped(
        ensemble, force, mass_
    )


def _mean_field_pull(first, others, particles, stiffness, mass_):
    """The pull on particle 0 from `particles - 1` others, from single distributions alone."""
    force = stiffening_spring(stiffness)
    each = sum(force(here, there) for here, _ in first for there, _ in others)
    return (particles - 1) * each / (len(first) * len(others)) / mass_


def _short_and_loose(first, others, particles, stiffness, mass_, step):
    """The step is under a tenth of the time to cross the spread at the highest speed, and under
    a tenth of the time in which the pull swings a particle across it."""
    places = [x for x, _ in first + others]
    spread = max(places) - min(places)
    fastest = max(abs(v) for _, v in first + others)
    return (
        particles >= 2
        and spread > 0 * spread
        and stiffness > 0 * stiffness
        and 10 * step * fastest < spread
        and 100 * step**2 * (particles - 1) * stiffness * spread**2 < mass_
    )


def _let_the_crowd_move(first, others, particles, stiffness, mass_, step):
    """Follow every member of a crowd that starts independent, in 8 steps, and average one speed."""
    start = independent_crowd(first, others, particles)
    force = stiffening_spring(stiffness)
    later = start
    for _ in range(8):
        later = follow_crowd(later, force, mass_, step / 8)
    return mean_speed(later, 0) - mean_speed(start, 0)


def _state(place, speed):
    return (quantity(f"{place} m"), quantity(f"{speed} m/s"))


_FIRST = (_state(0, 1), _state(2, -1))
_OTHERS = (_state(1, 0), _state(3, 2))
_TRIED = [
    (_FIRST, _OTHERS, 2, quantity("1 N/m^3"), quantity("1 kg"), quantity("10 ms")),
    (_FIRST, _OTHERS, 3, quantity("1 N/m^3"), quantity("1 kg"), quantity("10 ms")),
    (_FIRST, _OTHERS, 4, quantity("1 N/m^3"), quantity("2 kg"), quantity("20 ms")),
]


@reduction(
    of=_let_the_crowd_move,
    tried=_TRIED,
    within=exact("0.05"),
    when=_short_and_loose,
)
def mean_field_speed_change(first, others, particles, stiffness, mass_, step):
    """The average speed of a particle in a crowd that starts independent changes by the pull of
    the single-particle distributions (Vlasov's closure), times the time."""
    return step * _mean_field_pull(first, others, particles, stiffness, mass_)


_C0 = {0: exact("1/2"), 1: exact("1/4"), 2: exact("1/4")}
_C1 = {0: exact("1/3"), 1: exact("1/3"), 2: exact("1/3")}
_K, _KG = quantity("1 N/m^3"), quantity("1 kg")
_PULL = stiffening_spring(_K)
_TICK = quantity("50 ms")


def _probe():
    e = crowd((_C0, _C1), 4, 4)
    after = follow_crowd(e, _PULL, _KG, _TICK)
    d = mean_speed(after, 0) - mean_speed(e, 0)
    print("first", first_equation(d, _TICK, pull_from_pairs(e, _PULL, _KG), pull_from_pairs(after, _PULL, _KG)))
    print("skip", first_equation(d, _TICK, pull_from_pairs(e, _PULL, _KG,(3,)), pull_from_pairs(after, _PULL, _KG,(3,))))
    for n in (4, 5, 6):
        e = crowd((_C0, _C1), n, n)
        a, b = pull_from_pairs(e, _PULL, _KG), pull_with_correlations_dropped(e, _PULL, _KG)
        print(n, len(e), (b - a) / a, n * (b - a) / a)
    S = ((0 * _M, _V), (1 * _M, 0 * _V), (3 * _M, -_V))
    A = independent_crowd(S, S, 3)
    print(len(A))
    pairs = {0: 1}
    for coef in ((1,1,2),):
        B=[]
        idx = list(_product(range(3), repeat=3))
        B = [(exact(1)/9, tuple(S[i] for i in t)) for t in idx if sum(a*i for a,i in zip(coef,t))%3==0]
        for who in [(0,),(1,),(2,),(0,1),(0,2),(1,2)]:
            print(who, distribution(A,who)==distribution(B,who))
        for e in (A,B):
            after = follow_crowd(e, _PULL, _KG, quantity("1 ms"))
            ch = mean_product_of_speeds(after,0,1)-mean_product_of_speeds(e,0,1)
            full, pairs_only = pair_rate(e,_PULL,_KG,True), pair_rate(e,_PULL,_KG,False)
            print(ch/quantity("1 ms"), full, pairs_only, second_equation(ch,quantity("1 ms"),full), second_equation(ch,quantity("1 ms"),pairs_only))
    n = _plasma.debye_number(quantity("4.1e19 m^-3"), quantity("14 keV")/_constants.boltzmann)
    print(n)


_probe()
