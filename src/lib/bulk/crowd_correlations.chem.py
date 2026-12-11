"""Why a crowd cannot be followed one particle at a time: the BBGKY hierarchy.

N particles on a line pull on each other in pairs. Follow the whole crowd, and you can ask how one
particle's average speed changes. The answer needs how likely any two are to be found together, and
that changes by something that needs three, and so on (Bogoliubov, Born, Green, Kirkwood and Yvon).
Dropping the pair correlations closes the chain, and is wrong by about one over N: the step that
leads to the Vlasov (mean-field) equation. A crowd here is a list of members, each a full state of all
the particles with a chance (an ensemble), followed with the `interacting_bodies` program.
"""

from itertools import product as _product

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
    of 0.1 ms used below is 0.2% off the rate there, and a rate without the third particle is 24% off.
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
    """The step is under a sixtieth of the time to cross the spread at the highest speed, and under
    a tenth of the time in which the pull swings a particle across it."""
    places = [x for x, _ in first + others]
    spread = max(places) - min(places)
    fastest = max(abs(v) for _, v in first + others)
    return (
        particles >= 2
        and spread > 0 * spread
        and stiffness > 0 * stiffness
        and 60 * step * fastest < spread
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
    within=exact("0.03"),
    when=_short_and_loose,
)
def mean_field_speed_change(first, others, particles, stiffness, mass_, step):
    """The average speed of a particle in a crowd that starts independent changes by the pull of
    the single-particle distributions (Vlasov's closure), times the time.

    Approximate: to 3% in its range, and at most 1.8% in 60 cases at its edges. It is a first-order
    step: the pull is taken at the start and the particles are not allowed to move. The step has to
    be short for that. The raw run follows all members in 8 sub-steps, and 4 times as many move
    the gaps at the edges by under 0.01%.
    """
    return step * _mean_field_pull(first, others, particles, stiffness, mass_)


_C0 = {0: exact("1/2"), 1: exact("1/4"), 2: exact("1/4")}
_C1 = {0: exact("1/3"), 1: exact("1/3"), 2: exact("1/3")}
_K, _KG = quantity("1 N/m^3"), quantity("1 kg")
_PULL = stiffening_spring(_K)
_TICK = quantity("50 ms")


_THREE = ((0 * _M, _V), (1 * _M, 0 * _V), (3 * _M, -_V))


def _labelled(weights):
    """Three particles that take the places in `_THREE` by number 0, 1, 2, where the numbers, each
    times its weight, add up to a multiple of 3. Each particle alone and each pair is uniform."""
    return [
        (exact(1) / 9, tuple(_THREE[i] for i in numbers))
        for numbers in _product(range(3), repeat=3)
        if sum(w * i for w, i in zip(weights, numbers, strict=True)) % 3 == 0
    ]


@theorem
def the_speed_of_one_particle_changes_by_pairs_alone_when_all_four_are_followed():
    """Four particles, 19 members, followed whole for 50 ms: the average speed of the first one
    changes by 0.164 m/s, which is the average of the pair pulls at the two ends of the step. Without
    the pull of the last particle it does not."""
    crowd_now = crowd((_C0, _C1), 4, 4)
    later = follow_crowd(crowd_now, _PULL, _KG, _TICK)
    change = mean_speed(later, 0) - mean_speed(crowd_now, 0)
    return (
        first_equation(
            change,
            _TICK,
            pull_from_pairs(crowd_now, _PULL, _KG),
            pull_from_pairs(later, _PULL, _KG),
        )
        and not first_equation(
            change,
            _TICK,
            pull_from_pairs(crowd_now, _PULL, _KG, (3,)),
            pull_from_pairs(later, _PULL, _KG, (3,)),
        )
        and change > quantity("0.16 m/s")
        and change < quantity("0.17 m/s")
    )


@theorem
def a_crowd_keeps_its_momentum_while_it_is_followed():
    """Pairs pull equally and oppositely, so the total momentum of every member stays the same."""
    crowd_now = crowd((_C0, _C1), 4, 4)
    later = follow_crowd(crowd_now, _PULL, _KG, _TICK)
    return all(
        _mechanics.momentum_is_conserved(
            [(_KG, v) for _, v in before], [(_KG, v) for _, v in after]
        )
        for (_, before), (_, after) in zip(crowd_now, later, strict=True)
    )


@theorem
def the_reduced_distributions_of_a_crowd_agree_with_each_other():
    """Summing the pair distribution over one particle gives the single one, and every one adds up
    to 1, for the 19 members of four particles."""
    crowd_now = crowd((_C0, _C1), 4, 4)
    pair, single = distribution(crowd_now, (0, 2)), distribution(crowd_now, (0,))
    summed = {}
    for ((here, _), _), chance in pair.items():
        summed[here] = summed.get(here, 0) + chance
    return (
        {here: chance for ((here, _),), chance in single.items()} == summed
        and _probability.chances_add_to_one(pair)
        and _probability.chances_add_to_one(single)
        and _probability.chances_add_to_one(distribution(crowd_now, (0, 1, 2)))
    )


@theorem
def dropping_correlations_is_exact_for_independent_particles_and_not_for_a_crowd():
    """If the particles start independent, pairs are products and the closure is exact. A crowd whose
    places add up to a fixed total is not in the range of `mean_field_closure`."""
    independent = independent_crowd(_FIRST, _OTHERS, 3)
    fixed_total = crowd((_C0, _C1), 4, 4)
    return (
        mean_field_closure(independent, _PULL, _KG)
        and not mean_field_closure.applies(fixed_total, _PULL, _KG)
        and pull_with_correlations_dropped(fixed_total, _PULL, _KG)
        != pull_from_pairs(fixed_total, _PULL, _KG)
    )


@theorem
def dropping_correlations_is_off_by_about_one_over_the_number_of_particles():
    """For 4, 5 and 6 particles whose places add up to the number of them, the closure is 8.3%,
    5.3% and 4.8% too small: N times the error is 0.33, 0.27 and 0.29, and the error falls.
    Seven particles give 3.9%, from a run that is too slow to repeat here. A closure that were
    right to the first order would leave an error that falls like 1 / N squared."""
    errors = []
    for n in (4, 5, 6):
        crowd_now = crowd((_C0, _C1), n, n)
        exact_pull = pull_from_pairs(crowd_now, _PULL, _KG)
        closed = pull_with_correlations_dropped(crowd_now, _PULL, _KG)
        errors.append((exact_pull - closed) / exact_pull)
    return (
        all(
            exact("1/4") < n * error < exact("2/5")
            for n, error in zip((4, 5, 6), errors, strict=True)
        )
        and errors[0] > errors[1] > errors[2] > 0
    )


@theorem
def the_second_equation_needs_the_third_particle():
    """Two crowds of three: one independent (27 members), one with its places tied by a rule that
    leaves every single and every pair distribution the same (9 members). Their pair distributions
    agree, and so does the part of the rate that pairs give. The crowds themselves move apart: the
    average of the product of two speeds changes by -14.2 and by -18.3 m2/s3 (a quarter more), and
    only the rate with triples says so. Left out, it is 24% off for the tied crowd."""
    free = independent_crowd(_THREE, _THREE, 3)
    tied = _labelled((1, 1, 2))
    short = quantity("0.1 ms")
    changes = [
        mean_product_of_speeds(follow_crowd(each, _PULL, _KG, short), 0, 1)
        - mean_product_of_speeds(each, 0, 1)
        for each in (free, tied)
    ]
    return (
        all(
            distribution(free, who) == distribution(tied, who)
            for who in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2))
        )
        and pair_rate(free, _PULL, _KG, False) == pair_rate(tied, _PULL, _KG, False)
        and second_equation(changes[0], short, pair_rate(free, _PULL, _KG, True))
        and second_equation(changes[1], short, pair_rate(tied, _PULL, _KG, True))
        and not second_equation(changes[1], short, pair_rate(tied, _PULL, _KG, False))
        and abs(changes[1] / changes[0]) > exact("1.25")
    )


_JET = "Keilhacker et al., JET-P(98)36, https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP98036.pdf"
# Table II, pulse 42976: the central electron density, 4.1e19 per m3, and the central electron
# temperature, 14 keV. The table gives no uncertainty, so one unit in the last digit.
_JET_DENSITY = measured("4.1(1)e19 m^-3", _JET)
_JET_TEMPERATURE = measured("14(1) keV", _JET)


def _edge(first, others, particles, stiffness, mass_):
    """The longest step in the range of `mean_field_speed_change`, found by halving."""
    low, high = quantity("0 s"), quantity("10 s")
    for _ in range(40):
        middle_ = (low + high) / 2
        if _short_and_loose(first, others, particles, stiffness, mass_, middle_):
            low = middle_
        else:
            high = middle_
    return low


@theorem
def the_mean_field_step_holds_inside_its_range_and_fails_outside():
    """Six cases at 99% of the longest step, with 2, 3 and 4 particles and two masses, are each
    off by under 3% (1.8% at most). At twice the longest step the range is False. Cases outside
    are off by 3.5% (4 particles, 0.4 s) or more: the first is further than `within`."""
    gaps = []
    for particles in (2, 3, 4):
        for mass_ in (quantity("1 kg"), quantity("3 kg")):
            args = (_FIRST, _OTHERS, particles, _K, mass_)
            edge = _edge(*args)
            gaps.append(mean_field_speed_change.gap(*args, edge * exact("0.99")))
            if not mean_field_speed_change.applies(*args, 2 * edge) and gaps[-1] < exact("0.03"):
                continue
            return False
    long_step = (_FIRST, _OTHERS, 4, _K, _KG, quantity("0.4 s"))
    return (
        not mean_field_speed_change.applies(*long_step)
        and mean_field_speed_change.gap(*long_step) > exact("0.03")
        and max(gaps) < exact("0.02")
    )


@theorem
def the_mean_field_formula_misses_a_particle_if_one_is_forgotten():
    """The formula counts one pull for each of the other particles. With one fewer it is 33% off
    for 4 particles, far from 3%, so it cannot pass by luck."""
    args = (_FIRST, _OTHERS, 4, _K, _KG, quantity("10 ms"))
    raw = mean_field_speed_change.raw(*args)
    forgotten = quantity("10 ms") * _mean_field_pull(_FIRST, _OTHERS, 3, _K, _KG)
    return abs(forgotten - raw) / abs(raw) > exact("0.3")


def electrons_in_a_debye_sphere(density, temperature):
    """How many electrons are in a sphere of the Debye length, written to keep the bounds small.

    It is `plasma.debye_number` written as n L^3 = (eps k T / e^2) L, so that the density appears
    once, which keeps the bounds that interval arithmetic gives from blowing up.
    """
    heat = _constants.vacuum_permittivity * _constants.boltzmann * temperature
    charge_squared = _constants.elementary_charge**2
    return 4 * pi / 3 * heat / charge_squared * sqrt(heat / (density * charge_squared))


@theorem
def the_debye_sphere_here_is_the_one_of_the_plasma_program():
    """At 1e19 electrons per m3 and 1e8 K both programs count the same electrons in the sphere."""
    density, temperature = quantity("1e19 m^-3"), quantity("1e8 K")
    return agrees(
        electrons_in_a_debye_sphere(density, temperature),
        _plasma.debye_number(density, temperature),
    )


@theorem
def a_debye_sphere_of_jet_holds_over_a_hundred_million_electrons_so_a_pair_is_hardly_correlated():
    """JET pulse 42976 (4.1e19 electrons per m3 at 14 keV, Table II of the paper): a Debye sphere
    holds 4.5e8 electrons at the middle values, and over 1e8 at the bounds of the measurement.
    If the correlation that the closure drops is of the order of one over the particles that feel
    each other, as it is in the crowd above, the mean-field (Vlasov) pull of a plasma like this is
    right to 1e-8. That scaling is taken from the crowd, and is not derived for the Coulomb force.
    """
    electrons = electrons_in_a_debye_sphere(_JET_DENSITY, _JET_TEMPERATURE / _constants.boltzmann)
    return electrons > exact("1e8") and 1 / electrons < exact("1e-8")
