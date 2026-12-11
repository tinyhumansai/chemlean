"""Why molecules glow from their lowest excited state, and when a crossing to a triplet is quick.

Kasha's rule: whichever excited state light lifts a molecule to, the glow comes from the lowest
excited state of its kind, because each step down is far quicker than any glow. Vavilov's rule
follows: the yield of the glow does not depend on the colour of the light. Both are rates in a race,
so they are held here against a molecule followed event by event. The known exception, a molecule
with a big gap between its two lowest excited states, is held against measured rates of
1,2-benzazulene, and Vavilov's rule is held against measured yields of quinine sulfate (it
obeys) and of a red naphthalenediimide dye (it does not). El-Sayed's rule: a spin flip comes with
a change of orbital, so crossing from singlet to triplet is quicker if the kind of orbital
changes, as (n,pi*) to (pi,pi*), than if it does not. The orbital part is shown exactly with the
matrices of `angular_momentum`; the rates are published calculations for one molecule, xanthone.
Not covered: why a gap makes a step slow (the energy gap law), Stokes shifts, the afterglow of a
triplet (phosphorescence), and a measured ladder of an ordinary molecule inside the range of
Kasha's rule: none was found with the glow of its upper state measured.
"""

from random import Random as _Random

from chemlean import *

_angular = use("angular_momentum")
_kinetics = use("kinetics")
_m = use("matrices")

_per_s = quantity("1 s^-1")
_one = exact(1)

# 1,2-benzazulene in toluene, from Awuku, Bradley, Ghiggino, Steer, Stevens, White, and Yeow,
# Chem. Phys. Lett. 784, 139114 (2021), accepted manuscript at
# https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/28555d85-820b-4ea2-a776-252b4832c308/content
# (Table 2 and text). The table states no errors, so one unit in the last digit is assumed.
_BENZAZULENE = "Awuku et al., Chem. Phys. Lett. 784, 139114 (2021), Table 2, toluene"
benzazulene_s2_glow = measured("3.0(1)e7 s^-1", _BENZAZULENE)
benzazulene_s2_other = measured("1.5(1)e10 s^-1", _BENZAZULENE)
benzazulene_s2_yield = measured("2.0(1)e-3", _BENZAZULENE)
# The text says "fS1 < 3 x 10^-7": an upper limit, not a value, so it is no `measured` number. Every
# claim below that uses it only gets truer for a smaller S1 yield (see `_benzazulene`).
benzazulene_s1_yield_limit = quantity("3e-7")
# The text calculates the S1 glow rate from the S2 glow and the absorption strengths, as 2.0e6 per
# s. It is a calculated number, as printed, with no `measured` mark.
benzazulene_s1_glow = quantity("2e6 s^-1")

# Pyrene, from the text of Majumdar et al., "Mechanism of the Non-Kasha Fluorescence in Pyrene"
# (https://www.osti.gov/pages/servlets/purl/2569984), appendix B, which quotes both numbers.
_PYRENE = "Majumdar et al., Non-Kasha fluorescence in pyrene, appendix B"
pyrene_s2_life = measured("85(1) fs", _PYRENE + ", transient absorption (Borrego-Varillas 2018)")
pyrene_s1_life = measured("354(1) ns", _PYRENE + ", degassed solvent (Crawford 2011)")

# Quinine sulfate in 0.05 mol/L H2SO4: NIST Special Publication 260-64 (Velapoldi and Mielenz,
# 1980), https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nbsspecialpublication260-64.pdf, section on
# photon yield as a function of excitation wavelength: "constant within experimental error (+-5%)"
# over 224 to 390 nm. The ratio of the yield at two colours in that range is then 1 within 0.05.
quinine_yield_ratio = measured("1.00(2)", "NIST SP 260-64, 224 to 390 nm, constant within +-5%")

# A red naphthalenediimide dye (rNDI, with amino and Br on the core) in acetonitrile: Yushchenko,
# Licari, Mosquera Vazquez, Sakai, Matile, and Vauthey, "Ultrafast Intersystem-Crossing Dynamics and
# Breakdown of the Kasha-Vavilov's Rule of Naphthalenediimides" (submitted version,
# https://access.archive-ouverte.unige.ch/access/metadata/076782b5-0271-401f-a7b8-e8a4927930d4/download).
# Yield 0.22 on exciting S1; "decreases by a factor of 1.9 upon S2<-S0 excitation"; S1 lives 5.5 ns
# at either colour. The paper gives no errors: one unit in the last digit is assumed.
_RNDI = "Yushchenko et al., rNDI in acetonitrile"
rndi_yield = measured("0.22(1)", _RNDI + ", S1 excitation")
rndi_yield_drop = measured("1.9(1)", _RNDI + ", yield at S1 over yield at S2 excitation")
rndi_s1_life = measured("5.5(1) ns", _RNDI + ", at 375 and 470 nm")

# Xanthone in the gas phase, crossings from the lowest singlet 1(n,pi*), from calculations (Fermi's
# golden rule) by Rai-Constapel, Etinski, and Marian, J. Phys. Chem. A 117, 3935 (2013). They were
# not read at the source: they are as quoted by Alias-Rodriguez, de Graaf, and Huix-Rotllant,
# "Ultrafast intersystem crossing in xanthone from wavepacket dynamics"
# (https://repositori.urv.cat/repositori/getDocument/imarina:9437730?ds=DocumentPrincipal&mime=application/pdf):
# 1(n,pi*) to 3(pi,pi*) in "0.13 ps" and 1(n,pi*) to 3(n,pi*) "estimated at ca. 330 ps". These are
# calculated times, as printed, and not measurements. The same paper's own dynamics give 2.0 ps for
# the first, and the paper says its experiments in ethanol give 10 to 100 times more than 0.13 ps.
xanthone_to_pipi_time = quantity("0.13 ps")
xanthone_to_npi_time = quantity("330 ps")


def _is_rate(rate):
    """Whether `rate` is a quantity per second."""
    return isinstance(rate, Quantity) and rate.dimension == _per_s.dimension


def _is_state(rung):
    """Whether `rung` is three rates per second, none negative, not all zero."""
    return (
        isinstance(rung, tuple)
        and len(rung) == 3
        and all(_is_rate(r) for r in rung)
        and all(r >= 0 * _per_s for r in rung)
        and rung[0] + rung[1] + rung[2] > 0 * _per_s
    )


def _valid(rungs):
    """Whether `rungs` is a ladder: states highest first, each above the lowest stepping down."""
    return (
        isinstance(rungs, list)
        and len(rungs) >= 2
        and all(_is_state(rung) for rung in rungs)
        and rungs[-1][0] == 0 * _per_s
        and all(rung[0] > 0 * _per_s for rung in rungs[:-1])
    )


def _checked(rungs, start):
    """Refuse what is not a ladder made by `ladder`, or a `start` that is not one of its states."""
    if not _valid(rungs):
        raise ChemError(
            "give a ladder made by ladder(...), a list of states with the highest first"
        )
    if isinstance(start, bool) or not isinstance(start, int) or not 0 <= start < len(rungs):
        raise ChemError(f"start is the place of a state in the ladder, from 0 to {len(rungs) - 1}")


def state(down, glow, other):
    """One excited state: its rates to the next state down, to light, and to everything else.

    Each is per second. The lowest state of a ladder has `down` zero, since nothing lies below it
    (it falls to the ground state, which is in `other`). A state that never decays is refused.
    """
    for rate in (down, glow, other):
        if not _is_rate(rate):
            raise ChemError(
                "give each rate as a quantity with the unit s^-1, such as 1e9 per second"
            )
        if rate < 0 * _per_s:
            raise ChemError("a rate cannot be negative: give each rate per second, from 0 up")
    if down + glow + other <= 0 * _per_s:
        raise ChemError("a state that never decays has no glow to follow: give it a rate")
    return (down, glow, other)


def ladder(*states):
    """Excited states of one kind, highest first. Only the last has no state below it."""
    if len(states) < 2:
        raise ChemError("a ladder needs at least two states: Kasha's rule is about steps down")
    if not all(_is_state(rung) for rung in states):
        raise ChemError("give each state as made by state(down, glow, other)")
    for above in states[:-1]:
        if above[0] <= 0 * _per_s:
            raise ChemError("each state above the lowest needs a rate down to the next state")
    if states[-1][0] != 0 * _per_s:
        raise ChemError("the lowest state has no state below it: give it a rate down of zero")
    return list(states)


def photons(rungs, start=0):
    """The chance that a molecule put in state `start` (0 is the highest) glows from each state.

    The molecule is in a state until it steps down, glows, or loses its energy otherwise, with
    chances in the ratio of the three rates. This is exact for rates that do not change in time.
    """
    _checked(rungs, start)
    reach, out = _one, []
    for down, glow, other in rungs[start:]:
        total = down + glow + other
        out.append(reach * glow / total)
        reach = reach * down / total
    return out


def share_from_lowest(rungs, start=0):
    """The share of all glow that comes from the lowest state, if the molecule starts at `start`."""
    chances = photons(rungs, start)  # refuses what is not a ladder, or a start outside it
    return chances[-1] / sum(chances[1:], chances[0])


def lowest_yield(rungs):
    """The share of molecules in the lowest state that glow."""
    _checked(rungs, 0)
    _, glow, other = rungs[-1]
    return glow / (glow + other)


def _steps_lost(rungs):
    """What can be lost at the steps: the sum over upper states of (glow + other) / down."""
    return sum(((g + o) / d for d, g, o in rungs[:-1]), exact(0))


def _glow_at_steps(rungs):
    """What the upper states can glow: the sum over them of glow / down."""
    return sum((g / d for d, g, _ in rungs[:-1]), exact(0))


def _steps_win(rungs):
    """Every step down is quick: at least half of the molecules reach the lowest state, and what
    the upper states can glow is at most 1/200 of what the lowest one does.

    This is enough for the rule, and not necessary: it is what makes 99% provable.
    """
    return (
        _valid(rungs)
        and _steps_lost(rungs) <= _one / 2
        and _glow_at_steps(rungs) * 200 <= lowest_yield(rungs)
    )


def _steps_win_by_far(rungs):
    """Every step down is quicker still: at most 1/200 of the molecules are lost at the steps, and
    what the upper states can glow is at most 1/200 of what the lowest one does."""
    return (
        _valid(rungs)
        and _steps_lost(rungs) * 200 <= _one
        and _glow_at_steps(rungs) * 200 <= lowest_yield(rungs)
    )


@law(when=_steps_win)
def kasha_rule(rungs):
    """At least 99% of the glow comes from the lowest excited state, whichever state was lifted to.

    The range makes it so: an upper state glows at most its glow rate over its rate down, as a share
    of those that reach it, and those that reach the lowest state are at least half. It is a rule
    with exceptions (azulene and its kin, where the gap below the second state is wide), and the
    range is what says when. The rates are taken as fixed; a state that is refilled from below, as
    in pyrene vapour, is not in this model.
    """
    return all(share_from_lowest(rungs, start) * 100 >= 99 for start in range(len(rungs)))


@law(when=_steps_win_by_far)
def vavilov_rule(rungs):
    """The yield of the glow, whichever state was lifted to, is that of the lowest state within 1%.

    The yield is photons out per molecule lifted. The range makes it so: at most 1/200 of the
    molecules are lost on the way down, and what the upper states glow is at most 1/200 of the
    lowest state's yield.
    """
    base = lowest_yield(rungs)
    return all(
        abs(sum(photons(rungs, start), exact(0)) - base) * 100 <= base
        for start in range(len(rungs))
    )


def _follow_molecules(rungs, start):
    """Follow 32000 molecules from state `start`, event by event, and count the glow of each state.

    At each event the three outcomes are drawn by their rates; with a seeded draw, every run is the
    same. The share from the lowest state is the photons from it over all photons.
    """
    draw = _Random(7)
    plain = [tuple(_rate(r) for r in rung) for rung in rungs[start:]]
    seen = [0] * len(plain)
    for _ in range(32000):
        place = 0
        while True:
            down, glow, other = plain[place]
            pick = draw.randrange(10**12) * (down + glow + other)
            if pick < down * 10**12:
                place += 1
            elif pick < (down + glow) * 10**12:
                seen[place] += 1
                break
            else:
                break
    return exact(seen[-1]) / sum(seen)


def _rate(rate):
    """A rate per second as a plain exact number, for rates that have no error."""
    plain = rate / _per_s
    if plain.error:
        raise ChemError("following molecules needs exact rates: a measured rate has a bound only")
    return plain.value


_toy = ladder(
    state(exact("1e13") * _per_s, exact("1e8") * _per_s, 0 * _per_s),
    state(exact("1e12") * _per_s, exact("1e8") * _per_s, exact("1e9") * _per_s),
    state(0 * _per_s, exact("1e8") * _per_s, exact("2e8") * _per_s),
)
_leaky = ladder(
    state(exact("3e9") * _per_s, exact("1e8") * _per_s, exact("1e9") * _per_s),
    state(exact("2e9") * _per_s, exact("2e8") * _per_s, exact("1e9") * _per_s),
    state(0 * _per_s, exact("1e8") * _per_s, exact("1e8") * _per_s),
)
_gappy = ladder(
    state(exact("1e9") * _per_s, exact("1e9") * _per_s, 0 * _per_s),
    state(0 * _per_s, exact("1e8") * _per_s, exact("1e8") * _per_s),
)


def _glows_often_enough(rungs, start):
    """At least a third of the molecules put in `start` glow from the lowest state."""
    if not _valid(rungs):
        return False
    if not isinstance(start, int) or isinstance(start, bool) or not 0 <= start < len(rungs):
        return False
    return photons(rungs, start)[-1] * 3 >= 1


_bright = ladder(
    state(exact("3e9") * _per_s, exact("1e8") * _per_s, exact("1e9") * _per_s),
    state(exact("2e9") * _per_s, exact("2e8") * _per_s, exact("1e9") * _per_s),
    state(0 * _per_s, exact("9e8") * _per_s, exact("1e8") * _per_s),
)
_bright_gappy = ladder(
    state(exact("1e9") * _per_s, exact("1e9") * _per_s, 0 * _per_s),
    state(0 * _per_s, exact("9e8") * _per_s, exact("1e8") * _per_s),
)
_bright_quick = ladder(
    state(exact("1e11") * _per_s, exact("1e8") * _per_s, 0 * _per_s),
    state(0 * _per_s, exact("9e8") * _per_s, exact("1e8") * _per_s),
)


@reduction(
    of=_follow_molecules,
    when=_glows_often_enough,
    tried=[(_bright, 0), (_bright, 1), (_bright_gappy, 0), (_bright_quick, 0)],
    within=exact("0.03"),
)
def share_from_lowest_state(rungs, start):
    """The share of glow from the lowest state, by chances at each step, not by following molecules.

    Approximate: to 3% of the share, when at least a third of the molecules put in `start` glow
    from the lowest state. The raw side counts 32000 molecules, so at least 10000 photons from the
    lowest state, and its own scatter in the share is about 1% (a third of the 3%). With less glow
    it has too few photons to show a share to 3%.
    """
    return share_from_lowest(rungs, start)


_i = amplitude(0, 1)
_zero, _unit = amplitude(0), amplitude(1)
# The three p orbitals as sums of the states m = +1, 0, -1 of one unit of orbital angular momentum
# (written in that order, and not scaled to a length of one, which changes no zero).
_p = {
    "x": _m.column(-_unit, _zero, _unit),
    "y": _m.column(_i, _zero, _i),
    "z": _m.column(_zero, _unit, _zero),
}
# A lone pair lies in the plane of the molecule, and pi and pi* orbitals stand out of it.
_orbital = {"n": _p["x"], "pi": _p["z"], "pi*": _p["z"]}


def orbital_element(a, b, axis):
    """What a turn about one axis (x, y, or z) does between two p orbitals: <a| L |b>."""
    parts = dict(zip("xyz", _angular.components(1), strict=True))
    if not isinstance(axis, str) or axis not in parts:
        raise ChemError("the axis is one of the letters x, y, or z")
    try:
        ((found,),) = (a.dagger @ parts[axis] @ b).rows
    except (AttributeError, TypeError, ValueError, ChemError):
        raise ChemError(
            "give two p orbitals as columns of 3 amplitudes, as `matrices.column` makes them"
        ) from None
    return found


def crossing_coupled(before, after):
    """Whether spin-orbit coupling joins two states of one open shell each, given as orbital kinds.

    A state is named by the kinds of its two singly held orbitals: ("n", "pi*"), ("pi", "pi*").
    The coupling is a sum of one-electron turns of an orbital times a flip of spin, so it needs
    exactly one orbital to change, and a turn about some axis to carry the old one into the new one.
    """
    for kinds in (before, after):
        if (
            not isinstance(kinds, (tuple, list))
            or len(kinds) != 2
            or any(not isinstance(kind, str) or kind not in _orbital for kind in kinds)
        ):
            raise ChemError(
                f"give two orbital kinds from n, pi, pi*, such as ('n', 'pi*'), not {kinds}"
            )
    left, right = list(before), list(after)
    for kind in before:
        if kind in right:
            right.remove(kind)
            left.remove(kind)
    if len(left) != 1:
        return False
    old, new = _orbital[left[0]], _orbital[right[0]]
    return any(not _m.is_zero(orbital_element(old, new, axis)) for axis in "xyz")


def crossing(before, after, rate):
    """A crossing from singlet to triplet: the kinds of orbital before and after, and its rate."""
    crossing_coupled(before, after)
    if not _is_rate(rate):
        raise ChemError("give the rate of a crossing as a quantity with the unit s^-1")
    if rate <= 0 * _per_s:
        raise ChemError("a rate is above zero, per second")
    return (before, after, rate)


def _one_changes_the_orbital(changed, same):
    """The first crossing changes the kind of orbital, and the second does not."""
    for each in (changed, same):
        if not isinstance(each, tuple) or len(each) != 3:
            return False
        if not _is_rate(each[2]) or _refuses(lambda each=each: crossing_coupled(*each[:2]), ""):
            return False
    return crossing_coupled(*changed[:2]) and not crossing_coupled(*same[:2])


@law(when=_one_changes_the_orbital)
def el_sayed_rule(changed, same):
    """Changing the kind of orbital makes a crossing at least 10 times quicker.

    Approximate: the rule says "much quicker", and reviews give 10 to 1000 times, so only the
    lowest factor is claimed. It has exceptions: a heavy atom lets any crossing in, and an orbital
    that mixes the kinds (as the lowest triplet of benzophenone is thought to) does too. Published
    calculations of one crossing of xanthone, 1(n,pi*) to 3(pi,pi*), differ by 15 times (0.13 ps
    and 2.0 ps), so a factor much above 10 would not be honest.
    """
    return changed[2] >= 10 * same[2]


def _refuses(call, words):
    """Whether `call()` raises a ChemError that says `words`."""
    try:
        call()
    except ChemError as problem:
        return words in str(problem)
    return False


def _benzazulene():
    """The ladder with the S1 yield at its upper limit. A lower yield only widens every gap used."""
    quick = benzazulene_s2_other
    return ladder(
        state(quick, benzazulene_s2_glow, 0 * _per_s),
        state(
            0 * _per_s,
            benzazulene_s1_glow,
            benzazulene_s1_glow * (1 / benzazulene_s1_yield_limit - 1),
        ),
    )


@theorem
def a_ladder_with_quick_steps_glows_from_its_lowest_state():
    """Made-up rates of the usual sizes (1e13, 1e12 down; 1e8 glow): 99% or more from the lowest."""
    return (
        kasha_rule(_toy)
        and share_from_lowest(_toy, 0) * 100 > 99
        and share_from_lowest(_toy, 2) == 1
        and vavilov_rule(_toy)
    )


@theorem
def the_range_of_kasha_is_true_at_its_edge_and_just_inside_it():
    """At the edge, 99.5% glows from the lowest state; six near it hold; one past it fails."""
    edge = ladder(
        state(200 * _per_s, 1 * _per_s, 99 * _per_s), state(0 * _per_s, 1 * _per_s, 0 * _per_s)
    )
    near = [
        ladder(state(d * _per_s, 1 * _per_s, o * _per_s), state(0 * _per_s, 1 * _per_s, 0 * _per_s))
        for d, o in ((201, 99), (200, 98), (210, 99), (250, 120), (1000, 400), (400, 150))
    ]
    outside = ladder(
        state(90 * _per_s, 1 * _per_s, 0 * _per_s), state(0 * _per_s, 1 * _per_s, 0 * _per_s)
    )
    return (
        not kasha_rule.applies(outside)
        and share_from_lowest(outside) * 100 < 99
        and kasha_rule(edge)
        and exact("0.994") < share_from_lowest(edge) < exact("0.996")
        and all(kasha_rule(rungs) for rungs in near)
    )


@theorem
def a_leaky_ladder_is_outside_kasha_and_is_refused():
    """Steps only a few times quicker than the glow lose molecules and let the upper states glow."""
    return (
        not kasha_rule.applies(_leaky)
        and not kasha_rule.applies(_gappy)
        and share_from_lowest(_leaky) < exact("0.9")
        and share_from_lowest(_gappy) < exact("0.8")
        and _refuses(lambda: kasha_rule(_leaky), "does not cover")
    )


@theorem
def the_counting_of_molecules_is_trusted_where_enough_of_them_glow_and_not_where_few_do():
    """Inside the range a third of the molecules glow from the lowest state; outside, fewer do."""
    return (
        share_from_lowest_state.applies(_bright, 0)
        and share_from_lowest_state.applies(_bright_quick, 0)
        and not share_from_lowest_state.applies(_leaky, 0)
        and not share_from_lowest_state.applies(_gappy, 0)
        and not share_from_lowest_state.applies(_bright, 3)
        and not share_from_lowest_state.applies(_bright, True)
    )


@theorem
def a_glowing_upper_state_or_a_lossy_step_lower_down_leaves_the_range_of_kasha():
    """Glow of 2% of the lowest state's from an upper state, or a heavy loss below it, is outside.

    Both ladders glow from the lowest state with less than 99% of the glow, so the range is right
    to leave them out. The lossy one glows 0.5% as much as the lowest state from its top state,
    which is inside the range alone, and then loses 95% of its molecules at the next step.
    """
    bright_top = ladder(
        state(exact("5e9") * _per_s, exact("1e8") * _per_s, 0 * _per_s),
        state(0 * _per_s, exact("1e8") * _per_s, 0 * _per_s),
    )
    lossy_below = ladder(
        state(exact("1e11") * _per_s, exact("5e8") * _per_s, 0 * _per_s),
        state(exact("1e9") * _per_s, 0 * _per_s, exact("19e9") * _per_s),
        state(0 * _per_s, exact("1e8") * _per_s, 0 * _per_s),
    )
    return (
        not kasha_rule.applies(bright_top)
        and share_from_lowest(bright_top) < exact("0.99")
        and not kasha_rule.applies(lossy_below)
        and share_from_lowest(lossy_below) < exact("0.95")
    )


@theorem
def the_range_of_vavilov_is_true_at_its_edge_and_just_inside_it_and_fails_past_it():
    """At the edge, a molecule lifted to the top glows 0.5% less than from the lowest state.

    The top state loses 1/200 of its molecules at the step. The rule says 1%, which has two times
    the room: the loss is at most 0.5%, and so is the glow of an upper state.
    """
    low = state(0 * _per_s, 1 * _per_s, 0 * _per_s)
    edge = ladder(state(200 * _per_s, 0 * _per_s, 1 * _per_s), low)
    near = [
        ladder(state(d * _per_s, 0 * _per_s, o * _per_s), low)
        for d, o in ((201, 1), (200, 0), (400, 1), (1000, 2), (210, 1), (500, 1))
    ]
    past = ladder(state(100 * _per_s, 0 * _per_s, 1 * _per_s), low)
    deficit = 1 - sum(photons(edge, 0), exact(0))
    return (
        vavilov_rule(edge)
        and all(vavilov_rule(rungs) for rungs in near)
        and exact("0.004") < deficit < exact("0.006")
        and not vavilov_rule.applies(past)
        and 1 - sum(photons(past, 0), exact(0)) > exact("0.009")
    )


@theorem
def a_dark_lowest_state_leaves_the_range():
    """If the lowest state barely glows, the glow of the upper ones is no longer small beside it."""
    dark = ladder(
        state(exact("1e13") * _per_s, exact("1e8") * _per_s, 0 * _per_s),
        state(0 * _per_s, 1 * _per_s, exact("1e12") * _per_s),
    )
    return not kasha_rule.applies(dark) and share_from_lowest(dark) < exact("0.001")


@theorem
def vavilov_yield_does_not_depend_on_the_starting_state():
    """Made-up rates: lifting to the top, the middle, or the bottom gives one yield within 1%."""
    ladder_ = ladder(
        state(exact("1e13") * _per_s, exact("1e8") * _per_s, 0 * _per_s),
        state(exact("1e12") * _per_s, exact("1e8") * _per_s, exact("1e8") * _per_s),
        state(0 * _per_s, exact("1e8") * _per_s, exact("2e8") * _per_s),
    )
    yields = [sum(photons(ladder_, s), exact(0)) for s in range(3)]
    return (
        vavilov_rule(ladder_)
        and abs(yields[0] - yields[2]) * 100 < yields[2]
        and yields[0] != yields[2]
        and not vavilov_rule.applies(_leaky)
    )


@theorem
def pyrene_steps_down_a_million_times_quicker_than_it_glows():
    """Measured: S2 lasts 85 fs, S1 354 ns. The step is 4.2e6 times quicker than all S1 does.

    This compares speeds only. Pyrene is itself reported to glow weakly from S2 (the cited paper is
    about that), and no S2 glow rate was found, so it does not test `kasha_rule`.
    """
    step, glow = 1 / pyrene_s2_life, 1 / pyrene_s1_life
    ratio = step / glow
    left_s2 = _kinetics.left_first_order(_one, step, quantity("1 ps"))
    left_s1 = _kinetics.left_first_order(_one, glow, quantity("1 ns"))
    return (
        ratio > 35 * 10**5
        and ratio < 5 * 10**6
        and left_s2 < exact("1e-4")
        and left_s1 > exact("0.99")
        and _kinetics.half_life_first_order(glow) > quantity("200 ns")
        and _kinetics.half_life_first_order(glow) < quantity("300 ns")
    )


@theorem
def benzazulene_glows_from_its_second_state_against_kasha():
    """Measured S2 rates give the measured S2 yield, and S1 yield is below 3e-7, outside Kasha's range."""
    rungs = _benzazulene()
    from_rates = benzazulene_s2_glow / (benzazulene_s2_glow + benzazulene_s2_other)
    return (
        agrees(from_rates, benzazulene_s2_yield, within=exact("0.0011"))
        and share_from_lowest(rungs) < exact("0.001")
        and not kasha_rule.applies(rungs)
        and _refuses(lambda: kasha_rule(rungs), "does not cover")
    )


@theorem
def benzazulene_breaks_vavilov_by_a_factor_of_a_thousand():
    """Lifting to S2 gives over 1000 times the glow that lifting to S1 does, from the same rates.

    Its S2 empties 780 (+- 240) times slower than pyrene's, at 1.5e10 against 1.2e13 per second.
    The S1 yield is only known to be below 3e-7, and each claim here holds for any smaller one.
    The reason (a wide gap below S2) is not tested here.
    """
    rungs = _benzazulene()
    slower = (1 / pyrene_s2_life) / benzazulene_s2_other
    return (
        slower > 400
        and slower < 1200
        and not vavilov_rule.applies(rungs)
        and sum(photons(rungs, 0), exact(0)) > 1000 * sum(photons(rungs, 1), exact(0))
    )


@theorem
def quinine_sulfate_glows_with_one_yield_at_every_colour_to_five_percent():
    """Measured: quinine sulfate glows with the same yield at colours from 224 to 390 nm, to 5%.

    Vavilov's rule, as far as 5% can tell: the rule's own 1% (in `vavilov_rule`) is finer than
    this measurement. The ratio of the yields is 1 within its bound.
    """
    return agrees(quinine_yield_ratio, exact(1), within=exact("0.07"))


@theorem
def a_red_naphthalenediimide_breaks_vavilov_by_a_factor_of_two_when_lifted_to_s2():
    """Measured: rNDI glows with yield 0.22 from S1, and 1.9 times less when lifted to S2.

    Its S1 lifetime is 5.5 ns at both colours, so the loss is at the S2 step: the authors give a
    fast crossing to a triplet there (under 200 fs) that competes with the step down. With the
    quinine ratio, this is the measured pair: a yield ratio of 1 and of 1.9, where `vavilov_rule`
    would say 1 within 1%.
    """
    return (
        rndi_yield_drop > exact("1.5")
        and rndi_yield_drop > quinine_yield_ratio + exact("0.4")
        and not agrees(rndi_yield_drop, exact(1), within=exact("0.5"))
        and rndi_yield > exact("0.15")
        and rndi_s1_life > quantity("5 ns")
    )


@theorem
def a_ladder_with_one_state_or_a_rate_below_zero_is_refused():
    """Each says what to change."""
    one = state(1 * _per_s, 1 * _per_s, 0 * _per_s)
    low = state(0 * _per_s, 1 * _per_s, 0 * _per_s)
    return (
        _refuses(lambda: ladder(low), "at least two states")
        and _refuses(lambda: ladder(low, one), "rate down to the next state")
        and _refuses(lambda: ladder(one, one), "rate down of zero")
        and _refuses(lambda: state(-1 * _per_s, 1 * _per_s, 0 * _per_s), "cannot be negative")
        and _refuses(lambda: state(0 * _per_s, 0 * _per_s, 0 * _per_s), "never decays")
        and _refuses(lambda: state(quantity("1 s"), 1 * _per_s, 0 * _per_s), "unit")
        and _refuses(lambda: state(None, 1 * _per_s, 0 * _per_s), "unit")
        and _refuses(lambda: ladder("text", low), "made by state")
        and _refuses(lambda: photons([one, low], True), "place of a state")
        and _refuses(lambda: photons(None), "made by ladder")
        and _refuses(lambda: share_from_lowest(ladder(one, low), 5), "place of a state")
        and _refuses(lambda: crossing(("n", "pi*"), ("pi", "pi*"), 3), "unit")
        and _refuses(lambda: crossing(None, ("pi", "pi*"), 1 * _per_s), "orbital kinds")
        and _refuses(lambda: orbital_element(_p["x"], _p["y"], "w"), "x, y, or z")
        and _refuses(lambda: orbital_element("text", _p["y"], "x"), "p orbitals")
    )


@theorem
def a_turn_about_the_axis_joins_in_plane_and_out_of_plane_orbitals_only():
    """<px|Lz|py> is not zero, <pz|Lz|pz> and <px|Lz|px> are, and <px|Ly|pz> is not."""
    element = orbital_element
    return (
        not _m.is_zero(element(_p["x"], _p["y"], "z"))
        and _m.is_zero(element(_p["z"], _p["z"], "z"))
        and _m.is_zero(element(_p["x"], _p["x"], "z"))
        and _m.is_zero(element(_p["z"], _p["z"], "x"))
        and not _m.is_zero(element(_p["x"], _p["z"], "y"))
        and _m.is_zero(element(_p["x"], _p["z"], "z"))
    )


@theorem
def spin_and_orbit_turn_together_so_that_their_total_is_kept():
    """For one unit of orbit and a half of spin, L.S commutes with Lz + Sz but not with Lz."""
    ls, ss = _angular.components(1), _angular.components(_one / 2)
    big, small = _m.identity(3), _m.identity(2)
    pair = sum(
        (_m.together(a, small) @ _m.together(big, b) for a, b in zip(ls, ss, strict=True)),
        _m.together(ls[0], small) @ _m.together(big, ss[0]) * 0,
    )
    orbit = _m.together(ls[2], small)
    total = orbit + _m.together(big, ss[2])
    nothing = _m.identity(6) * 0
    return _m.same(_m.commutator(total, pair), nothing) and not _m.same(
        _m.commutator(orbit, pair), nothing
    )


@theorem
def a_crossing_that_changes_the_orbital_is_coupled_and_one_that_does_not_is_not():
    """(n,pi*) to (pi,pi*) is coupled; (pi,pi*) to (pi,pi*) and (n,pi*) to (n,pi*) are not."""
    return (
        crossing_coupled(("n", "pi*"), ("pi", "pi*"))
        and crossing_coupled(("pi", "pi*"), ("n", "pi*"))
        and not crossing_coupled(("pi", "pi*"), ("pi", "pi*"))
        and not crossing_coupled(("n", "pi*"), ("n", "pi*"))
        and _refuses(lambda: crossing_coupled(("n", "sigma"), ("pi", "pi*")), "orbital kinds")
    )


@theorem
def xanthone_crosses_to_the_other_kind_of_orbital_quicker_in_published_calculations():
    """Calculated for gas-phase xanthone: 1(n,pi*) to 3(pi,pi*) in 0.13 ps, to 3(n,pi*) in 330 ps.

    One molecule, one state to start from, one method and one condition. The ratio is 2500. These
    are calculations as quoted by a second paper, so this holds the rule against theory, not
    against a measurement; the measured benzophenone crossing (5 ps) is not used, since the two
    triplets of benzophenone mix.
    """
    quick = crossing(("n", "pi*"), ("pi", "pi*"), 1 / xanthone_to_pipi_time)
    slow = crossing(("n", "pi*"), ("n", "pi*"), 1 / xanthone_to_npi_time)
    return el_sayed_rule(quick, slow) and exact(2000) < quick[2] / slow[2] < exact(3000)


@theorem
def el_sayed_is_false_for_the_wrong_way_round_and_refused_without_a_contrast():
    """Giving the orbital change the slower rate fails; two that both change it are outside."""
    fast = crossing(("n", "pi*"), ("pi", "pi*"), exact("2e11") * _per_s)
    slow = crossing(("pi", "pi*"), ("pi", "pi*"), exact("8e6") * _per_s)
    other = crossing(("pi", "pi*"), ("n", "pi*"), exact("1e9") * _per_s)
    backwards = crossing(("n", "pi*"), ("pi", "pi*"), exact("1e6") * _per_s)
    middling = crossing(("n", "pi*"), ("pi", "pi*"), exact("5e7") * _per_s)
    forwards = crossing(("pi", "pi*"), ("pi", "pi*"), exact("1e9") * _per_s)
    return (
        el_sayed_rule(fast, slow)
        and not el_sayed_rule(backwards, forwards)
        and not el_sayed_rule(middling, slow)
        and not el_sayed_rule.applies(fast, other)
        and not el_sayed_rule.applies(slow, slow)
        and _refuses(lambda: crossing(("n", "pi*"), ("pi", "pi*"), 0 * _per_s), "above zero")
    )
