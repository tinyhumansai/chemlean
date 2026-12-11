"""Why a molecule glows from its lowest excited state, and why crossing to a triplet is quick or slow.

Kasha's rule: whichever excited state light lifts a molecule to, the glow comes from the lowest
excited state of its kind, because each step down is far quicker than any glow. Vavilov's rule
follows: the yield of the glow does not depend on the colour of the light. Both are rates in a race,
so they are held here against a molecule followed event by event. The known exception, a molecule
with a big gap between its two lowest excited states, is held against measured rates of
1,2-benzazulene. El-Sayed's rule: a spin flip comes with a change of orbital, so crossing from
singlet to triplet is quick if the kind of orbital changes, as (n,pi*) to (pi,pi*), and slow if it
does not. The orbital part is shown exactly with the matrices of `angular_momentum`, and the rates
are measured. Not covered: why a gap makes a step slow (the energy gap law), Stokes shifts, and the
afterglow of a triplet (phosphorescence).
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
# "fS1 < 3 x 10^-7" is an upper limit, not a value. The (1) is ours: it only widens the limit.
benzazulene_s1_yield_limit = measured("3(1)e-7", _BENZAZULENE + ", upper limit")
benzazulene_s1_glow = measured("2.0(1)e6 s^-1", _BENZAZULENE + ", calculated from S2 and the absorptions")

# Pyrene, from the text of Majumdar et al., "Mechanism of the Non-Kasha Fluorescence in Pyrene"
# (https://www.osti.gov/pages/servlets/purl/2569984), appendix B, which quotes both numbers.
_PYRENE = "Majumdar et al., Non-Kasha fluorescence in pyrene, appendix B"
pyrene_s2_life = measured("85(1) fs", _PYRENE + ", transient absorption (Borrego-Varillas 2018)")
pyrene_s1_life = measured("354(1) ns", _PYRENE + ", degassed solvent (Crawford 2011)")

# Benzophenone, from the gas phase: 5 +- 0.5 ps, ascribed by its authors to the (pi,pi*) triplet
# T2 (https://pmc.ncbi.nlm.nih.gov/articles/PMC4761974). In solution 6.5 to 16 ps.
benzophenone_crossing_time = measured("5.0(5) ps", "PMC4761974, gas phase, S1 (n,pi*) to T2")

# Naphthalene (Nijegorodov et al., Spectrochim. Acta A 53, 1813, 1997, as quoted by
# https://pmc.ncbi.nlm.nih.gov/articles/PMC9744826): the singlet lives 96 ns, glows with
# yield 0.23, and loses 2.0e4 per s to internal conversion.
naphthalene_life = measured("96(1) ns", "Nijegorodov 1997, in PMC9744826")
naphthalene_yield = measured("0.23(1)", "Nijegorodov 1997, in PMC9744826")
naphthalene_conversion = measured("2.0(1)e4 s^-1", "Nijegorodov 1997, in PMC9744826")


def state(down, glow, other):
    """One excited state: its rates to the next state down, to light, and to everything else.

    Each is per second. The lowest state of a ladder has `down` zero, since nothing lies below it
    (it falls to the ground state, which is in `other`). A state that never decays is refused.
    """
    for rate in (down, glow, other):
        if rate < 0 * _per_s:
            raise ChemError("a rate cannot be negative: give each rate per second, from 0 up")
    if down + glow + other <= 0 * _per_s:
        raise ChemError("a state that never decays has no glow to follow: give it a rate")
    return (down, glow, other)


def ladder(*states):
    """Excited states of one kind, highest first. Only the last has no state below it."""
    if len(states) < 2:
        raise ChemError("a ladder needs at least two states: Kasha's rule is about steps down")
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
    reach, out = _one, []
    for down, glow, other in rungs[start:]:
        total = down + glow + other
        out.append(reach * glow / total)
        reach = reach * down / total
    return out


def share_from_lowest(rungs, start=0):
    """The share of all glow that comes from the lowest state, if the molecule starts at `start`."""
    chances = photons(rungs, start)
    return chances[-1] / sum(chances[1:], chances[0])


def lowest_yield(rungs):
    """The share of molecules in the lowest state that glow."""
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
    the upper states can glow is at most 1/200 of what the lowest one does."""
    return _steps_lost(rungs) <= _one / 2 and _glow_at_steps(rungs) * 200 <= lowest_yield(rungs)


def _steps_win_by_far(rungs):
    """Every step down is quicker still: at most 1/200 of the molecules are lost at the steps, and
    what the upper states can glow is at most 1/200 of what the lowest one does."""
    return _steps_lost(rungs) * 200 <= _one and _glow_at_steps(rungs) * 200 <= lowest_yield(rungs)


@law(when=_steps_win)
def kasha_rule(rungs):
    """At least 99% of the glow comes from the lowest excited state, whichever state was lifted to.

    The range makes it so: an upper state glows at most its glow rate over its rate down, as a share
    of those that reach it, and those that reach the lowest state are at least half. It is a rule
    with exceptions (azulene and its kin, where the gap below the second state is wide), and the
    range is what says when. The rates are taken as fixed; a state that is refilled from below, as in
    pyrene vapour, is not in this model.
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
        abs(sum(photons(rungs, start), exact(0)) - base) * 100 <= base for start in range(len(rungs))
    )


def _follow_molecules(rungs, start):
    """Follow 4000 molecules from state `start`, event by event, and count the glow from each state.

    At each event the three outcomes are drawn by their rates; with a seeded draw, every run is the
    same. The share from the lowest state is the photons from it over all photons.
    """
    draw, here = _Random(7), len(rungs)
    plain = [tuple(_rate(r) for r in rung) for rung in rungs[start:]]
    seen = [0] * len(plain)
    for _ in range(4000):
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
    del here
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


@reduction(
    of=_follow_molecules,
    tried=[(_leaky, 0), (_leaky, 1), (_gappy, 0), (_toy, 0)],
    within=exact("0.03"),
)
def share_from_lowest_state(rungs, start):
    """The share of glow from the lowest state, by chances at each step instead of following molecules.

    Approximate: to 3% for ladders where the lowest state gives at least a tenth of the glow. The raw
    side counts 4000 molecules, so its own scatter is about 1% when that share is near a half, and
    a share of one in a thousand cannot be seen in it at all.
    """
    return share_from_lowest(rungs, start)
