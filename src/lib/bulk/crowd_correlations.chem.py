"""Why a crowd cannot be followed one particle at a time: the BBGKY hierarchy.

N particles on a line pull on each other in pairs. For any smooth quantity `q` of the places and
speeds of s of them, the average of `q` changes at a rate that the distribution of those s needs,
and also the distribution of s + 1: the pull of one more particle (Bogoliubov, Born, Green,
Kirkwood and Yvon). A crowd here is a list of members, each a full state of all the particles with a
chance. The left side is taken from the whole crowd, member by member, along the motion of all N
particles; the right side from reduced distributions only. For polynomials `q` and cubic springs
both sides are exact fractions, with no time step. Dropping the correlations of the extra
particle closes the chain (Vlasov) and is wrong in a crowd that has them.
"""

from itertools import product as _product

from chemlean import *

_bodies = use("interacting_bodies")
_mechanics = use("mechanics")
_probability = use("probability")

_M, _V, _ACC = quantity("1 m"), quantity("1 m/s"), quantity("1 m/s^2")


def stiffening_spring(stiffness):
    """The pull on a particle at `here` from one at `there`: stiffness times the distance cubed.

    A cube, because a linear pull averages to the pull of the average places, which needs no pairs.
    """
    if not isinstance(stiffness, Quantity) or not stiffness > 0 * stiffness:
        raise ChemError(f"a spring needs a stiffness above zero, in N/m^3, not {stiffness}")
    return lambda here, there: stiffness * (there - here) ** 3


def _count(n, what):
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ChemError(f"{what} must be a whole number of two or more, not {n!r}")


def crowd(chances, particles, total):
    """Particles whose places (whole metres) add up to `total`, but are otherwise independent.

    `chances` holds two dictionaries from a place to its chance: for particle 0, and for the others.
    A particle at place `p` starts at `p - 1` metres per second. A member is `(chance, states)`,
    with a place and a speed for each particle. A fixed total makes them depend on each other.
    """
    _count(particles, "the number of particles")
    if isinstance(total, bool) or not isinstance(total, int):
        raise ChemError(f"the total of the places must be a whole number, not {total!r}")
    if not isinstance(chances, (tuple, list)) or len(chances) != 2:
        raise ChemError("chances must be two dictionaries from a place to its chance")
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
    """Particle 0 takes one of the states `first` (a place and a speed), the others `others`.

    Every combination has the same chance. With `others` equal to `first` the particles are alike.
    """
    _count(particles, "the number of particles")
    for states in (first, others):
        if not isinstance(states, (tuple, list)) or not states:
            raise ChemError("each of `first` and `others` is a list of (place, speed) states")
    kinds = [tuple(first)] + [tuple(others)] * (particles - 1)
    count = len(first) * len(others) ** (particles - 1)
    return [(exact(1) / count, each) for each in _product(*kinds)]


def marginal(ensemble, who):
    """The reduced distribution of the particles in `who`: a list of `(chance, their states)`."""
    return [(chance, tuple(states[i] for i in who)) for chance, states in ensemble]


def distribution(ensemble, who):
    """The same as a dictionary of chances, with exact numbers as keys so that equal states add."""
    chances = {}
    for chance, states in marginal(ensemble, who):
        key = tuple((x.to("m"), v.to("m/s")) for x, v in states)
        chances[key] = chances.get(key, 0) + chance
    return chances


def mean_speed(ensemble, who):
    """The average speed of particle `who`."""
    return sum(chance * states[who][1] for chance, states in ensemble)


def follow_crowd(ensemble, force, mass_, step):
    """Every member after one step, followed by `interacting_bodies` with this pair force."""

    def push(one, other):
        return [force(one.place[0], other.place[0])]

    after = []
    for chance, states in ensemble:
        bodies = [_bodies.body(mass_, [x], [v]) for x, v in states]
        later = next(_bodies.follow(bodies, push, step))
        after.append((chance, tuple((b.place[0], b.velocity[0]) for b in later)))
    return after


def polynomial(*terms):
    """A quantity of the particles in `who`, as terms `(number, ((px, pv), ...))`.

    A term is the number times the product, over the particles, of place^px times speed^pv, with
    the place in metres and the speed in metres per second. `((1, ((0, 1), (0, 1))),)` is the
    speed of the first times the speed of the second.
    """
    out = []
    for term in terms:
        ok = isinstance(term, tuple) and len(term) == 2 and isinstance(term[1], tuple)
        ok = ok and all(
            isinstance(n, int) and not isinstance(n, bool) and n >= 0
            for powers in term[1]
            if isinstance(powers, tuple)
            for n in powers
        )
        ok = ok and all(isinstance(p, tuple) and len(p) == 2 for p in term[1])
        ok = ok and isinstance(term[0], int) and not isinstance(term[0], bool)
        if not ok:
            raise ChemError("a term is (number, ((px, pv), ...)) with whole powers of zero or more")
        out.append((term[0], term[1]))
    if not out or len({len(powers) for _, powers in out}) != 1:
        raise ChemError("a polynomial needs terms, each with powers for the same particles")
    return tuple(out)


def _value(q, states):
    """The polynomial at these `(place, speed)` states, a plain number."""
    total = 0
    for number, powers in q:
        term = exact(number)
        for (x, v), (px, pv) in zip(states, powers, strict=True):
            term = term * (x / _M) ** px * (v / _V) ** pv
        total += term
    return total


def _derivative(q, i, speed):
    """The polynomial's derivative by the speed (or the place) of its particle `i`."""
    out = []
    for number, powers in q:
        power = powers[i][1 if speed else 0]
        if power:
            moved = tuple(
                (px, pv - 1) if (j == i and speed) else (px - 1, pv) if j == i else (px, pv)
                for j, (px, pv) in enumerate(powers)
            )
            out.append((number * power, moved))
    return tuple(out)


def _change_of(q, states, pulls):
    """d q / dt for particles with these states and these pulls (accelerations, plain numbers)."""
    total = 0
    for i, ((_, v), pull) in enumerate(zip(states, pulls, strict=True)):
        by_place, by_speed = _derivative(q, i, False), _derivative(q, i, True)
        if by_place:
            total += v / _V * _value(by_place, states)
        if by_speed:
            total += pull * _value(by_speed, states)
    return total


def _with_units(key):
    """A key of `distribution` (numbers of metres and of metres per second) as quantities."""
    return [(x * _M, v * _V) for x, v in key]


def _pull_on(force, mass_, here, others):
    """The acceleration of a particle at `here` from particles at the places `others`."""
    return sum((force(here, there) for there in others), 0 * force(here, here)) / mass_ / _ACC


def _problem(ensemble, q, who, mass_):
    """What is wrong with the arguments of the hierarchy, or None."""
    try:
        n = len(ensemble[0][1])
        ok = all(len(states) == n for _, states in ensemble)
        ok = ok and isinstance(q, tuple) and len(q) > 0 and isinstance(who, tuple)
        ok = ok and len(who) == len(q[0][1]) and 0 < len(who) < n
        ok = ok and len(set(who)) == len(who)
        ok = ok and all(isinstance(i, int) and not isinstance(i, bool) and 0 <= i < n for i in who)
        ok = ok and isinstance(mass_, Quantity) and mass_ > 0 * mass_
        ok = ok and all(len(powers) == len(who) for _, powers in q)
    except (TypeError, IndexError, ValueError):
        ok = False
    if not ok:
        return (
            "give a crowd of members (chance, states), a polynomial of fewer than all the "
            "particles, which of them as a tuple of distinct numbers, and a mass above zero"
        )
    return None


def _checked(ensemble, q, who, mass_):
    message = _problem(ensemble, q, who, mass_)
    if message:
        raise ChemError(message)


def followed_rate(ensemble, q, who, force, mass_):
    """How fast the average of `q` changes, from the whole crowd followed in time.

    For each member the speeds, and the pull of ALL the other particles, move every particle; the
    rate of `q` along that motion is averaged. A plain number, per second.
    """
    _checked(ensemble, q, who, mass_)
    total = 0
    for chance, states in ensemble:
        places = [x for x, _ in states]
        pulls = [_pull_on(force, mass_, places[i], places[:i] + places[i + 1 :]) for i in who]
        total += chance * _change_of(q, [states[i] for i in who], pulls)
    return total


def followed_rate_in_steps(ensemble, q, who, force, mass_, step):
    """The same from `interacting_bodies`: the average of `q` a step later less a step earlier.

    Approximate: the leapfrog step is second order, so the difference over two steps is the rate to
    about the square of the step.
    """
    _checked(ensemble, q, who, mass_)

    def average(crowd_):
        return sum(chance * _value(q, [states[i] for i in who]) for chance, states in crowd_)

    after = follow_crowd(ensemble, force, mass_, step)
    before = follow_crowd(ensemble, force, mass_, -step)
    return (average(after) - average(before)) / (2 * step / quantity("1 s"))


def reduced_distributions(ensemble, who, nearby=True):
    """The only distributions that the equation for `who` may look at: `who`, and `who` with each
    other particle (the next level) unless `nearby` is False, and each other particle alone."""
    n = len(ensemble[0][1])
    out = {who: distribution(ensemble, who)}
    if nearby:
        for k in range(n):
            if k not in who:
                out[(k,)] = distribution(ensemble, (k,))
                out[(*who, k)] = distribution(ensemble, (*who, k))
    return out


def rate_from_reduced(reduced, q, who, n, force, mass_, next_level="given", alike=False):
    """How fast the average of `q` changes, from reduced distributions alone (the BBGKY equation).

    The sum of the speeds times the derivatives of `q` by the places, plus the pulls of the
    particles in `who` on each other times its derivatives by the speeds, both averaged over the
    distribution of `who`; plus the pull of each of the other `n - s` particles, averaged over the
    distribution of `who` with that particle. `reduced` comes from `reduced_distributions`.
    `next_level` is "given" for that last distribution, "product" to replace it by the product of
    the distribution of `who` and of that particle (the mean-field closure), or "left_out" to drop
    the term. With `alike` the particles are alike, and the term of the first other one counts
    `n - s` times.
    """
    if next_level not in ("given", "product", "left_out"):
        raise ChemError('next_level is "given", "product" or "left_out"')
    if who not in reduced:
        raise ChemError("the reduced distributions must hold the distribution of `who`")
    total = 0
    for key, chance in reduced[who].items():
        states = _with_units(key)
        places = [x for x, _ in states]
        pulls = [
            _pull_on(force, mass_, places[i], places[:i] + places[i + 1 :]) for i in range(len(who))
        ]
        total += chance * _change_of(q, states, pulls)
    if next_level == "left_out":
        return total
    others = [k for k in range(n) if k not in who]
    for k in others[:1] if alike else others:
        weight = (n - len(who)) if alike else 1
        if next_level == "given":
            joint = reduced.get((*who, k))
        else:
            joint = None
            if (k,) in reduced:
                joint = {
                    key + single: p * r
                    for key, p in reduced[who].items()
                    for single, r in reduced[(k,)].items()
                }
        if joint is None:
            raise ChemError(f"the reduced distributions lack the one with particle {k}")
        for key, chance in joint.items():
            *mine, (there, _) = _with_units(key)
            for i, (here, _) in enumerate(mine):
                by_speed = _derivative(q, i, True)
                if by_speed:
                    total += (
                        weight
                        * chance
                        * _pull_on(force, mass_, here, [there])
                        * _value(by_speed, mine)
                    )
    return total


@law
def bbgky_equation(ensemble, q, who, force, mass_, alike):
    """The average of any polynomial `q` of the particles in `who` changes as the equation says.

    The rate along the motion of the whole crowd equals the rate from the reduced distributions of
    `who` and of `who` with one more particle. `alike` says that all particles are alike, and the
    one-more term is then taken once and counted `n - s` times. Exact for polynomials and
    springs, with no step in time.
    """
    _checked(ensemble, q, who, mass_)
    n = len(ensemble[0][1])
    reduced = reduced_distributions(ensemble, who)
    return followed_rate(ensemble, q, who, force, mass_) == rate_from_reduced(
        reduced, q, who, n, force, mass_, "given", alike
    )


def _uncorrelated(ensemble, q, who, force, mass_, alike):
    """Every other particle is distributed as a product with the particles in `who`, so each
    distribution of `who` with one more is the product of the two."""
    if _problem(ensemble, q, who, mass_):
        return False
    n = len(ensemble[0][1])
    reduced = reduced_distributions(ensemble, who)
    return all(
        reduced[(*who, k)]
        == {
            key + single: p * r
            for key, p in reduced[who].items()
            for single, r in reduced[(k,)].items()
        }
        for k in range(n)
        if k not in who
    )


@law(when=_uncorrelated)
def mean_field_closure(ensemble, q, who, force, mass_, alike):
    """With no correlation of the other particles with `who`, the equation closes on `who` alone.

    The distribution of `who` with one more particle is the product of the two, so the rate needs
    only the distributions of `who` and of each particle alone: every particle feels the average
    of the others (Vlasov). Outside its range the closure is wrong: see `bbgky_equation`.
    """
    _checked(ensemble, q, who, mass_)
    n = len(ensemble[0][1])
    reduced = reduced_distributions(ensemble, who)
    return followed_rate(ensemble, q, who, force, mass_) == rate_from_reduced(
        reduced, q, who, n, force, mass_, "product", alike
    )


def _mean_field_pull(first, others, particles, stiffness, mass_):
    """The pull on particle 0 from `particles - 1` others, from single distributions alone."""
    force = stiffening_spring(stiffness)
    each = sum(force(here, there) for here, _ in first for there, _ in others)
    return (particles - 1) * each / (len(first) * len(others)) / mass_


def _short_and_loose(first, others, particles, stiffness, mass_, step):
    """The step is under a sixtieth of the time to cross the spread at the highest speed, and its
    square under a fiftieth of mass / (others * stiffness * spread^2), the square of the time
    in which the pull swings a particle across the spread."""
    places = [x for x, _ in first + others]
    spread = max(places) - min(places)
    fastest = max(abs(v) for _, v in first + others)
    return (
        particles >= 2
        and step > 0 * step
        and spread > 0 * spread
        and stiffness > 0 * stiffness
        and 60 * step * fastest < spread
        and 50 * step**2 * (particles - 1) * stiffness * spread**2 < mass_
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

    Approximate: to 3% in its range, and at most 2.4% in 60 cases at its edges. It is a first-order
    step: the pull is taken at the start and the particles are not allowed to move. The step has to
    be short for that. The raw run follows all members in 8 sub-steps, and 4 times as many move
    the gaps at the edges by under 0.01%.
    """
    return step * _mean_field_pull(first, others, particles, stiffness, mass_)


_C0 = {0: exact("1/2"), 1: exact("1/4"), 2: exact("1/4")}
_C1 = {0: exact("1/3"), 1: exact("1/3"), 2: exact("1/3")}
_K, _KG = quantity("1 N/m^3"), quantity("1 kg")
_PULL = stiffening_spring(_K)

_THREE = ((0 * _M, _V), (1 * _M, 0 * _V), (3 * _M, -_V))


def _labelled(weights):
    """Three particles that take the places in `_THREE` by number 0, 1, 2, where the numbers, each
    times its weight, add up to a multiple of 3. Each particle alone and each pair is uniform."""
    return [
        (exact(1) / 9, tuple(_THREE[i] for i in numbers))
        for numbers in _product(range(3), repeat=3)
        if sum(w * i for w, i in zip(weights, numbers, strict=True)) % 3 == 0
    ]


# Quantities that the equations are tried on. Each is a sum of terms (number, ((px, pv), ...)),
# with one pair of powers for each particle asked about.
_ONE = [
    polynomial((1, ((0, 1),))),  # v
    polynomial((1, ((1, 1),))),  # x v
    polynomial((1, ((0, 2),))),  # v^2
    polynomial((1, ((2, 1),))),  # x^2 v
    polynomial((3, ((1, 0),)), (-1, ((0, 2),)), (2, ((3, 1),))),  # 3 x - v^2 + 2 x^3 v
]
_TWO = [
    polynomial((1, ((0, 1), (0, 1)))),  # v0 v1
    polynomial((1, ((1, 0), (0, 1)))),  # x0 v1
    polynomial((1, ((1, 1), (1, 1)))),  # x0 v0 x1 v1
    polynomial((1, ((2, 0), (0, 1)))),  # x0^2 v1
    polynomial((1, ((0, 2), (0, 0))), (-2, ((0, 1), (0, 1))), (1, ((0, 0), (0, 2)))),  # (v0-v1)^2
]
_CROWDS = {
    "four particles whose places add to 4": (crowd((_C0, _C1), 4, 4), False),
    "four alike particles whose places add to 4": (crowd((_C1, _C1), 4, 4), True),
    "five particles whose places add to 5": (crowd((_C0, _C1), 5, 5), False),
    "three independent particles": (independent_crowd(_THREE[:2], _THREE[1:], 3), False),
    "three alike independent particles": (independent_crowd(_THREE, _THREE, 3), True),
    "three tied so that each pair is uniform": (_labelled((1, 1, 2)), False),
}


def _cases():
    """Every crowd, with each one particle and each pair of particles that it has, and each of the
    polynomials for that many: `(name, crowd, alike, who, q)`."""
    for name, (ensemble, alike) in _CROWDS.items():
        n = len(ensemble[0][1])
        choices = [(i,) for i in range(n)] + [(i, j) for i in range(n) for j in range(i + 1, n)]
        for who in choices:
            for q in _ONE if len(who) == 1 else _TWO:
                yield name, ensemble, alike, who, q


@theorem
def the_equation_holds_for_every_quantity_tried_in_every_crowd():
    """5 polynomials of one particle (v, x v, v^2, x^2 v, 3 x - v^2 + 2 x^3 v) and 5 of two (v0 v1,
    x0 v1, x0 v0 x1 v1, x0^2 v1, (v0 - v1)^2), in 6 crowds of 3, 4 and 5 particles (two of them
    of alike particles, which use the (N - s) form), for every one particle or pair that they fit:
    265 cases. In each the rate along the whole crowd equals the rate from the reduced
    distributions exactly, with no time step."""
    count = 0
    for _, ensemble, alike, who, q in _cases():
        if not bbgky_equation(ensemble, q, who, _PULL, _KG, alike):
            return False
        count += 1
    return count == 265


@theorem
def leaving_out_the_next_distribution_fails_for_each_crowd():
    """The same 265 cases with the term of the next distribution left out: in 188 of them the
    rate is then wrong, and in each of the 6 crowds and for each of one and of two particles at
    least one quantity is wrong. In the other 77 the pull of the others averages to nothing
    (for instance by symmetry), so that nothing is lost."""
    failed, wrong_in = 0, set()
    for name, ensemble, alike, who, q in _cases():
        n = len(ensemble[0][1])
        reduced = reduced_distributions(ensemble, who, nearby=False)
        closed_off = rate_from_reduced(reduced, q, who, n, _PULL, _KG, "left_out", alike)
        if closed_off != followed_rate(ensemble, q, who, _PULL, _KG):
            failed += 1
            wrong_in.add((name, len(who)))
    return failed == 188 and len(wrong_in) == 12
