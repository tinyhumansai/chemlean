"""Catalysts change how fast a reaction goes, and never where it ends.

A catalyst is on both sides of its reaction, so it balances as before, and it lowers the barrier
both ways, so the equilibrium stays. This program holds the formula of Michaelis and Menten for an
enzyme against all its steps followed in time, and the isotherm of Langmuir for a surface against
molecules landing and leaving by chance. It also compares measured enzymes with how fast molecules
can meet in water, and follows the Brusselator, a toy reaction that swings. The Brusselator is
only a model: no real mixture is claimed to follow it.
"""

from chemlean import *

_R = use("constants").gas_constant
_avogadro = use("constants").avogadro
_boltzmann = use("constants").boltzmann
_kinetics = use("kinetics")
_diffusion = use("diffusion")
_simulation = use("simulation")

_per_second = quantity("1 s^-1")
_none = quantity("0 mol/L")


# --- A catalyst never changes the balance --------------------------------------------------


@law
def catalyst_keeps_the_balance(plain, catalysed, catalyst):
    """A catalyst stands on both sides in the same amount, so the reaction balances as before.

    The catalyst comes out as it went in. If any of it were used up, the reaction would not be
    the same one.
    """
    return (
        amount(catalyst, catalysed.reactants) == amount(catalyst, catalysed.products)
        and amount(catalyst, catalysed.reactants) > 0
        and balanced(plain) == balanced(catalysed)
    )


def rate_constant(prefactor, barrier, temperature):
    """How fast one molecule crosses a barrier of this height per mole (Arrhenius)."""
    return prefactor * exp(-barrier / (_R * temperature))


@law
def catalyst_leaves_equilibrium(forward, back, forward_catalysed, back_catalysed):
    """The ratio of the two rate constants is the same with the catalyst as without it.

    The equilibrium constant is that ratio. A catalyst only lowers the pass between the two
    valleys, so it speeds up both ways by one factor and leaves the valleys where they were.
    """
    return agrees(forward_catalysed / back_catalysed, forward / back)


def _two_states(forward, back, hours):
    """Follow a substance that turns into another and back, in small steps, until it settles."""
    one = quantity("1 mol/L")
    total = forward + back
    steps = 160
    start = (one, quantity("0 mol/L"))

    def rule(state):
        here, there = state
        flow = forward * here - back * there
        return (-flow, flow)

    end = _simulation.follow(rule, start, hours / total / steps, steps)[-1]
    return end[1] / end[0]


# --- Michaelis and Menten ------------------------------------------------------------------


def michaelis_constant(binds, unbinds, turns_over):
    """The substrate concentration at which an enzyme works at half its top speed."""
    return (unbinds + turns_over) / binds


def top_speed(enzyme, turns_over):
    """The rate when every enzyme molecule is busy."""
    return turns_over * enzyme


def saturation(substrate, enzyme, turns_over, michaelis):
    """The rate of making product: it grows with the substrate, then levels off at the top."""
    return top_speed(enzyme, turns_over) * substrate / (michaelis + substrate)


def _let_the_enzyme_work(substrate, enzyme, binds, unbinds, turns_over):
    """Follow enzyme, substrate, the two bound together, and product, in small steps in time.

    Enzyme and substrate join, come apart, or the joined pair gives product and a free enzyme.
    After the pair has settled in time, the product made over the next stretch gives the rate.
    """

    def rule(state):
        free, left, joined, made = state
        join, split, turn = binds * free * left, unbinds * joined, turns_over * joined
        return (-join + split + turn, -join + split, join - split - turn, turn)

    quick = binds * (substrate + michaelis_constant(binds, unbinds, turns_over)) + unbinds
    step = 1 / (4 * (quick + turns_over))
    wait = 48
    path = _simulation.follow(rule, (enzyme, substrate, _none, _none), step, 2 * wait)
    return (path[2 * wait][3] - path[wait][3]) / (wait * step)


def _plenty(substrate, enzyme, binds, unbinds, turns_over):
    """There is at least a hundred times as much substrate as enzyme."""
    return substrate >= 100 * enzyme


@reduction(
    of=_let_the_enzyme_work,
    tried=[
        (
            quantity("1 mmol/L"),
            quantity("1 umol/L"),
            quantity("1000000 L/mol/s"),
            quantity("1000 s^-1"),
            quantity("100 s^-1"),
        ),
        (
            quantity("0.1 mmol/L"),
            quantity("1 umol/L"),
            quantity("1000000 L/mol/s"),
            quantity("1000 s^-1"),
            quantity("100 s^-1"),
        ),
        (
            quantity("10 mmol/L"),
            quantity("10 umol/L"),
            quantity("100000 L/mol/s"),
            quantity("50 s^-1"),
            quantity("10 s^-1"),
        ),
    ],
    within=exact("0.01"),
    when=_plenty,
)
def turnover_rate(substrate, enzyme, binds, unbinds, turns_over):
    """The rate of making product, from the formula of Michaelis and Menten.

    It takes the bound pair to hold steady, which needs far more substrate than enzyme.
    """
    michaelis = michaelis_constant(binds, unbinds, turns_over)
    return saturation(substrate, enzyme, turns_over, michaelis)


# --- Langmuir ------------------------------------------------------------------------------


def _share_held(sticking, leaving, pressures):
    """Let 200 sites catch and let go of gas molecules, one chance event at a time.

    An empty site takes a molecule of kind i at the rate of its sticking constant times that gas's
    pressure. A held molecule leaves at its own rate. Each event is drawn at random by those
    rates, and waits are taken at their means. After 3,000 events to settle, the share of sites
    that hold the first kind is averaged over the time that 17,000 more take.
    """
    dice, sites = _simulation.Dice(1), 200
    land = [(a * p / _per_second).value for a, p in zip(sticking, pressures, strict=True)]
    go = [(d / _per_second).value for d in leaving]
    held, waited, seen = [0] * len(land), 0, 0
    for event in range(20_000):
        free = sites - sum(held)
        chances = {}
        for kind, (on, off) in enumerate(zip(land, go, strict=True)):
            chances[(1, kind)] = free * on
            chances[(-1, kind)] = held[kind] * off
        if event >= 3_000:
            total = sum(chances.values())
            waited += 1 / total
            seen += held[0] / total
        change, kind = dice.one_of(chances)
        held[kind] += change
    return seen / waited / sites


def langmuir_constants(sticking, leaving):
    """How strongly each gas holds on: sticking over leaving, per unit of pressure."""
    return [a / d for a, d in zip(sticking, leaving, strict=True)]


def shares_covered(sticking, leaving, pressures):
    """The share of sites held by each gas when they compete (Langmuir)."""
    weights = [k * p for k, p in zip(langmuir_constants(sticking, leaving), pressures, strict=True)]
    return [w / (1 + sum(weights)) for w in weights]


@reduction(
    of=_share_held,
    tried=[
        ([quantity("2 bar^-1 s^-1")], [quantity("4 s^-1")], [quantity("1 bar")]),
        ([quantity("2 bar^-1 s^-1")], [quantity("4 s^-1")], [quantity("10 bar")]),
        (
            [quantity("2 bar^-1 s^-1"), quantity("6 bar^-1 s^-1")],
            [quantity("4 s^-1"), quantity("2 s^-1")],
            [quantity("1 bar"), quantity("1.5 bar")],
        ),
    ],
    within=exact("0.05"),
)
def share_covered(sticking, leaving, pressures):
    """The share of sites that the first gas holds, from the formula of Langmuir."""
    return shares_covered(sticking, leaving, pressures)[0]


@law
def langmuir_isotherm(covered, sticking, leaving, pressure):
    """One gas on a surface: the share of covered sites is K p / (1 + K p), with K = sticking / leaving.

    Approximate: each site holds one molecule, all sites are alike, and held molecules do not
    pull on each other. Real surfaces drift from it at high cover.
    """
    return agrees(covered, shares_covered([sticking], [leaving], [pressure])[0])


# --- A swinging reaction: the Brusselator --------------------------------------------------


def swing(a, b, steps=600):
    """The lowest and highest amount of X in the Brusselator, over the second half of a run.

    The model has `A -> X`, `2 X + Y -> 3 X`, `B + X -> Y + D`, and `X -> E`, with A and B held
    fixed. It is a toy made to show that mass action can swing, and no real mixture follows it.
    The run starts a little off the steady point, in steps of a tenth.
    """

    def rule(state):
        x, y = state
        return (a - (b + 1) * x + x * x * y, b * x - x * x * y)

    path = _simulation.follow(rule, (a, b / a + 1), exact("1/10"), steps)
    late = [x for x, _ in path[steps // 2 :]]
    return min(late), max(late)


def steady_point(a, b):
    """Where the Brusselator stands still: X at A, and Y at B over A."""
    return a, b / a


def _unstable(a, b, low, high):
    """B is above 1 plus A squared, so the steady point is unstable and a small push grows."""
    return b > 1 + a * a


@law(when=_unstable)
def sustained_swing(a, b, low, high):
    """The amount of X keeps swinging, and its highest value is over twice its lowest."""
    return high > 2 * low


@law
def stands_still(a, b, x, y):
    """At the steady point both rates of change are zero."""
    return a - (b + 1) * x + x * x * y == 0 and b * x - x * x * y == 0


# --- How fast molecules can meet: the limit of perfect enzymes -----------------------------

_water, _room = quantity("0.89 mPa s"), quantity("298.15 K")


def meeting_rate(viscosity, temperature, radius, other_radius):
    """The most molecules can react in a liquid if they react whenever they touch (Smoluchowski).

    Each moves by the spread of Einstein, and they react at the distance of their radii together.
    The rate is per mole of each, in water-like units: 4 pi (D + D') R times Avogadro.
    """
    spread = _diffusion.spread_rate(
        temperature, _diffusion.friction(viscosity, radius)
    ) + _diffusion.spread_rate(temperature, _diffusion.friction(viscosity, other_radius))
    return 4 * pi * spread * (radius + other_radius) * _avogadro


@law
def no_faster_than_meeting(specificity, limit):
    """An enzyme's kcat/Km is no more than the rate at which it and its substrate meet.

    Approximate: the limit takes both as plain spheres. An electric pull between them can raise
    the real limit above it.
    """
    return specificity < limit


def _near(specificity, floor):
    """The enzyme is within a hundred times of the slowest meeting rate."""
    return specificity > floor / 100


@law
def kinetically_perfect(specificity, floor):
    """The enzyme's kcat/Km is within a hundred times of the meeting rate for equal spheres.

    Such an enzyme turns over a substrate nearly every time they meet, so only the wait for
    them to meet is left to speed up.
    """
    return _near(specificity, floor)


# Measured: yeast triosephosphate isomerase with D-glyceraldehyde 3-phosphate, at pH 7.5 (30 mM
# triethanolamine), 25 C, ionic strength 0.10. Table 3 of Go, Amyes, Richard, Biochemistry 2010
# (PMC2890037), "Wildtype 7300 +- 400 s-1, 1.1 +- 0.2 mM, 6.6 x 10^6", standard errors from fits.
_source_tim = "Yeast TIM, pH 7.5, 25 C, Table 3 of PMC2890037, standard errors"
_tim_turns_over = measured("7.3(4)e3 s^-1", _source_tim)
_tim_michaelis = measured("1.1(2)e-3 mol/L", _source_tim)
# The same paper says glyceraldehyde 3-phosphate is 95% hydrate and 5% free carbonyl (the
# reactive form), quoted there for D2O at pD 7.9. The hydrate is also taken as 95% in water.
_reactive_share = exact("0.05")

# Measured: human carbonic anhydrase II, kcat/Km of CO2 hydration at 25 C, by exchange of 18O
# in the absence of buffer. "HCA II 120 +- 4 (M-1 us-1)" in Table 2 of PMC4353399.
_source_ca = "Human carbonic anhydrase II, CO2, 25 C, Table 2 of PMC4353399"
_ca_specificity = measured("1.20(4)e8 L/mol/s", _source_ca)

# Published: the average enzyme has kcat/Km of about 10^5 s-1 M-1, "much below the diffusion
# limit" (Bar-Even et al., Biochemistry 2011, 50, 4402, abstract; a median over thousands).
_average_specificity = quantity("100000 L/mol/s")

_floor = meeting_rate(_water, _room, quantity("1 nm"), quantity("1 nm"))
_limit = meeting_rate(_water, _room, quantity("2 nm"), quantity("0.4 nm"))


# --- Theorems ------------------------------------------------------------------------------


@theorem
def iodide_speeds_up_peroxide_and_is_not_used():
    """Iodide takes part in the breakdown of hydrogen peroxide and comes out whole."""
    plain = reaction(2 * hydrogen_peroxide >> 2 * water + oxygen)
    iodide = ion(I, -1)
    catalysed = reaction(plain.reactants + iodide >> plain.products + iodide)
    return catalyst_keeps_the_balance(plain, catalysed, iodide)


@theorem
def a_catalyst_that_is_used_up_is_refused():
    """With the iodide lost on the way, the sides are no longer the same amount of it."""
    iodide = ion(I, -1)
    plain = balance(hydrogen_peroxide >> water + oxygen)
    lost = hydrogen_peroxide + iodide >> water + oxygen
    return not catalyst_keeps_the_balance(plain, lost, iodide)


@theorem
def a_lower_barrier_both_ways_leaves_the_equilibrium():
    """A drop of 30 kJ/mol speeds each way over 100,000 times, and the ratio stays."""
    one, hot = quantity("1 s^-1"), quantity("298.15 K")
    prefactor, there, back, drop = (
        one * 10**13,
        quantity("80 kJ/mol"),
        quantity("60 kJ/mol"),
        quantity("30 kJ/mol"),
    )
    forward, reverse = rate_constant(prefactor, there, hot), rate_constant(prefactor, back, hot)
    quick = rate_constant(prefactor, there - drop, hot), rate_constant(prefactor, back - drop, hot)
    only_forward = quick[0], reverse
    return (
        catalyst_leaves_equilibrium(forward, reverse, *quick)
        and quick[0] / forward > 100_000
        and quick[1] / reverse > 100_000
        and not catalyst_leaves_equilibrium(forward, reverse, *only_forward)
    )


@theorem
def barrier_rates_follow_the_arrhenius_law_of_kinetics():
    """Warming from 298.15 K to 310 K changes a rate as `kinetics` says."""
    barrier, cold, warm = quantity("60 kJ/mol"), quantity("298.15 K"), quantity("310 K")
    here, one = quantity("1 s^-1"), quantity("1 s^-1")
    ratio = rate_constant(here, barrier, warm) / rate_constant(here, barrier, cold)
    return agrees(ratio, _kinetics.rate_constant_at(warm, cold, one, barrier) / one)


@theorem
def stepping_in_time_reaches_one_equilibrium_with_or_without_a_catalyst():
    """With rates a thousand times larger, the mixture settles at the same ratio, much sooner."""
    slow, fast = quantity("1 s^-1"), quantity("1000 s^-1")
    plain = _two_states(slow, slow / 4, quantity("20 s"))
    catalysed = _two_states(fast, fast / 4, quantity("0.02 s"))
    unfinished = _two_states(slow, slow / 4, quantity("0.02 s"))
    return (
        abs(plain - 4) < exact("0.001") and abs(catalysed - 4) < exact("0.001") and unfinished < 1
    )


@theorem
def an_enzyme_is_not_used_up_by_what_it_does():
    """Free enzyme plus enzyme bound to substrate stays the same amount while product forms."""

    def rule(state):
        free, left, joined, made = state
        join = quantity("1000000 L/mol/s") * free * left
        split, turn = quantity("1000 s^-1") * joined, quantity("100 s^-1") * joined
        return (-join + split + turn, -join + split, join - split - turn, turn)

    start = (quantity("1 umol/L"), quantity("1 mmol/L"), _none, _none)
    path = _simulation.follow(rule, start, quantity("0.2 ms"), 200)
    free, _, joined, made = path[-1]
    return agrees(free + joined, quantity("1 umol/L")) and made > quantity("1 umol/L")


@theorem
def michaelis_and_menten_agree_with_every_step_when_substrate_is_plentiful():
    """Inside its range the formula is within 1% of the steps. With equal amounts it is 33% off."""
    inside = (
        quantity("1 mmol/L"),
        quantity("1 umol/L"),
        quantity("1000000 L/mol/s"),
        quantity("1000 s^-1"),
        quantity("100 s^-1"),
    )
    equal = (
        quantity("1 mmol/L"),
        quantity("1 mmol/L"),
        quantity("1000000 L/mol/s"),
        quantity("1000 s^-1"),
        quantity("100 s^-1"),
    )
    return (
        turnover_rate.applies(*inside)
        and abs(turnover_rate.gap(*inside)) < exact("0.01")
        and not turnover_rate.applies(*equal)
        and abs(turnover_rate.gap(*equal)) > exact("0.3")
    )


@theorem
def an_enzyme_works_at_half_speed_at_its_michaelis_constant():
    """Measured: yeast TIM, with Km = 1.1 mM, makes product at half its top speed there."""
    enzyme = quantity("1 umol/L")
    half = saturation(_tim_michaelis, enzyme, _tim_turns_over, _tim_michaelis)
    return agrees(half, top_speed(enzyme, _tim_turns_over) / 2)


@theorem
def a_dilute_enzyme_follows_the_second_order_rate_law_of_kinetics():
    """Measured: yeast TIM far below its Km, where rate = (kcat/Km) [E] [S] as `kinetics` has it."""
    enzyme, little = quantity("1 nmol/L"), _tim_michaelis / 1000
    law_rate = _kinetics.rate(_tim_turns_over / _tim_michaelis, [enzyme, little], [1, 1])
    return abs(saturation(little, enzyme, _tim_turns_over, _tim_michaelis) / law_rate - 1) < exact(
        "0.01"
    )


@theorem
def one_gas_on_a_surface_follows_langmuir():
    """Half of the sites are held when K p is 1, and nine tenths when it is 9."""
    a, d = quantity("2 bar^-1 s^-1"), quantity("4 s^-1")
    return (
        langmuir_isotherm(exact("1/2"), a, d, quantity("2 bar"))
        and langmuir_isotherm(exact("9/10"), a, d, quantity("18 bar"))
        and not langmuir_isotherm(exact("1/3"), a, d, quantity("2 bar"))
    )


@theorem
def a_second_gas_crowds_out_the_first():
    """With K1 p1 = 1/2 and K2 p2 = 9/2, the first gas holds a twelfth, in both formula and dice."""
    case = (
        [quantity("2 bar^-1 s^-1"), quantity("6 bar^-1 s^-1")],
        [quantity("4 s^-1"), quantity("2 s^-1")],
    )
    both = [quantity("1 bar"), quantity("1.5 bar")]
    alone = [quantity("1 bar"), quantity("0 bar")]
    return (
        abs(share_covered(*case, both) - exact("1/12")) < exact("0.001")
        and abs(share_covered.raw(*case, both) / exact("1/12") - 1) < exact("0.05")
        and share_covered(*case, alone) == exact("1/3")
    )


@theorem
def the_brusselator_swings_above_its_threshold_and_settles_below_it():
    """With A = 1, B = 3 is above 1 + A^2 and X swings from 0.37 to 3.7. With B = 3/2 it settles."""
    one = exact(1)
    inside = swing(one, exact(3))
    outside = swing(one, exact("3/2"))
    return (
        sustained_swing.applies(one, exact(3), *inside)
        and sustained_swing(one, exact(3), *inside)
        and not sustained_swing(one, exact(3), one, one)
        and not sustained_swing.applies(one, exact("3/2"), *outside)
        and outside[1] - outside[0] < exact("0.01")
        and stands_still(
            *steady_point(one, exact(3)), *(lambda p: (p[0], p[1]))(steady_point(one, exact(3)))
        )
        and not stands_still(one, exact(3), 2, 3)
    )


@theorem
def the_meeting_rate_in_water_is_the_published_one_for_equal_spheres():
    """With equal sizes it is 8 kT / 3 eta, which is 7.4 x 10^9 L/mol/s in water at 0.89 mPa s."""
    published = quantity("7.42e9 L/mol/s")
    return agrees(_floor, published, within=published / 100) and agrees(
        _floor, 8 * _boltzmann * _room / (3 * _water) * _avogadro / _avogadro, within=_floor / 100
    )


@theorem
def two_measured_enzymes_are_perfect_and_the_average_one_is_not():
    """Measured: carbonic anhydrase II is. Yeast TIM is, once the hydrated substrate is set aside."""
    tim = _tim_turns_over / _tim_michaelis / _reactive_share
    return (
        kinetically_perfect(_ca_specificity, _floor)
        and kinetically_perfect(tim, _floor)
        and not kinetically_perfect(_average_specificity, _floor)
        and agrees(_tim_turns_over / _tim_michaelis, quantity("6.6e6 L/mol/s"))
    )


@theorem
def no_measured_enzyme_beats_meeting_and_a_made_up_one_is_refused():
    """The measured specificities are below the limit for a protein and a small molecule."""
    tim = _tim_turns_over / _tim_michaelis / _reactive_share
    return (
        no_faster_than_meeting(_ca_specificity, _limit)
        and no_faster_than_meeting(tim, _limit)
        and not no_faster_than_meeting(quantity("1e12 L/mol/s"), _limit)
        and _limit > _floor
    )
