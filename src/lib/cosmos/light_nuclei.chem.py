"""How the first light nuclei were made, one reaction at a time.

When the universe was a few minutes old, it was cool enough for a neutron and a proton to stay
together, and still dense enough for what they made to meet again. `first_minutes` says how many
neutrons were left by then, and guesses that helium starts at one moment. Here nothing is guessed:
eleven reactions run forwards and backwards at once, at rates measured in laboratories, while space
grows and cools.

What comes out is the share of helium, and the traces of deuterium, helium-3, and lithium that were
left when everything was too thin to burn. The only number taken from the sky is how many nucleons
there are for each photon. The theorems hold the results against what telescopes see.

Steps in time have no bound on their error. Steps half as long move helium by a part in 10,000, and
the traces by 1%.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_c, _k = _constants.speed_of_light, _constants.boltzmann
_isotopes = use("isotopes")
_minutes = use("first_minutes")
_reactions = use("nuclear_reactions")
_statistical = use("statistical_mechanics")
_MEV, _SECOND, _CC = quantity("1 MeV"), quantity("1 s"), quantity("1 cm^3")
_neutron_life = _minutes.neutron_life

# Where the rates come from. They are fits to measured cross sections, for a gas of a given heat.
_SERPICO = "Serpico et al., JCAP 12 (2004) 010, arXiv:astro-ph/0408076, appendix C"
_COOKE = "Cooke, Pettini, and Steidel, ApJ 855, 102 (2018)"
_PITROU = "Pitrou et al., arXiv:1909.12046, table 2"

deuterium_seen = measured("2.527(30)e-5", _COOKE)

# Each nucleus with the number of states that its spin gives it, from the spins in `nuclides`.
_neutron, _proton = _isotopes.nucleus(0, 1), _isotopes.isotope(H, 1)
_deuteron, _triton = _isotopes.isotope(H, 2), _isotopes.isotope(H, 3)
_helion, _alpha = _isotopes.isotope(He, 3), _isotopes.isotope(He, 4)
_lithium, _beryllium = _isotopes.isotope(Li, 7), _isotopes.isotope(Be, 7)
nuclei = (_neutron, _proton, _deuteron, _triton, _helion, _alpha, _lithium, _beryllium)
_STATES = (2, 2, 3, 2, 2, 1, 4, 4)


def _sum(x, *factors):
    total = exact(0)
    for factor in reversed(factors):
        total = total * x + exact(factor)
    return total


def _charged(slope, *factors):
    """Two charges that tunnel together: T^(-2/3) exp(-slope / T^(1/3)) times a sum of thirds."""

    def rate(t, third, half):
        return exp(-exact(slope) / third) / third**2 * _sum(third, *factors)

    return rate


def _hydrogen_burns(t, third, half):
    wide = exp(-exact("1.34274") / third - exact("0.233098") * t**2) / third**2
    peak = exact("6.22657e8") * exp(-exact("0.567854") * log(t) - exact("0.497116") / t)
    return peak + wide * _sum(
        t,
        "-8.11449e7",
        "2.23153e9",
        "-2.94397e9",
        "1.87645e9",
        "-6.05116e8",
        "9.51966e7",
        "-5.29011e6",
    )


def _helion_burns(t, third, half):
    wide = exp(-exact("1.45406") / third - exact("0.00623408") * t**2) / third**2
    peak = exact("3.10384e8") * exp(-exact("0.121595") * log(t) - exact("1.6191") / t)
    return peak + wide * _sum(
        third,
        "-3.13359e7",
        "1.14185e8",
        "1.75002e8",
        "-6.20511e8",
        "-1.75134e9",
        "5.27922e9",
        "-1.87822e9",
        "-3.32382e9",
        "2.03463e9",
        "6.56428e8",
        "-4.95421e8",
        "-1.77029e8",
        "1.53089e8",
        "-2.51653e7",
    )


def _beryllium_catches(t, third, half):
    low = exact("2.28294e7") * exp(-exact("0.0503518") / t) / half**3
    return -low + _sum(
        half,
        "6.8423e9",
        "-1.4988e10",
        "1.76749e10",
        "-1.05769e10",
        "2.6622e9",
        "2.74476e8",
        "-3.35616e8",
        "7.64252e7",
        "-5.93091e6",
    )


def _helium_meets(fall, width, *factors):
    """Helium-4 that catches a light nucleus and sheds light."""

    def rate(t, third, half):
        return exp(-exact(fall) * t) / half / (1 + exact(width) * t) ** 3 * _sum(t, *factors)

    return rate


# What meets, what comes out, and how often, as N_A <cross section * speed> in cm^3/s. All are from
# the same paper, as functions of the temperature in billions of kelvin, and of its third and half
# power. The paper prints a plus in the exponent of deuterium with a proton. That is a misprint: with
# a minus the rate is in the middle of the bounds that the paper prints just below it.
_REACTIONS = (
    (
        (_neutron, _proton),
        (_deuteron,),
        lambda t, third, half: (
            44060
            * _sum(
                half,
                "1",
                "0.106597",
                "-2.75037",
                "4.62949",
                "-3.52204",
                "1.34596",
                "-0.209351",
            )
        ),
    ),
    (
        (_deuteron, _proton),
        (_helion,),
        _charged(
            "1.29043",
            "-15.7097",
            "126.821",
            "-206.509",
            "-721.914",
            "2120.73",
            "-369.613",
            "173.239",
            "127.838",
            "100.688",
            "-77.3717",
        ),
    ),
    (
        (_deuteron, _deuteron),
        (_neutron, _helion),
        _charged(
            "1",
            "-1.84664e6",
            "1.22986e7",
            "-1.3761e7",
            "-6.11628e7",
            "1.3329e8",
            "-1.24333e7",
            "-2.72404e7",
            "8.52947e6",
            "2.2519e6",
            "-2.31204e6",
            "-294342",
            "911550",
            "-252211",
        ),
    ),
    (
        (_deuteron, _deuteron),
        (_proton, _triton),
        _charged(
            "1.06765",
            "-5.85032e6",
            "5.23171e7",
            "-1.70199e8",
            "2.32242e8",
            "-1.18812e8",
            "5.28874e7",
            "-9.85542e6",
        ),
    ),
    ((_triton, _deuteron), (_neutron, _alpha), _hydrogen_burns),
    ((_helion, _deuteron), (_proton, _alpha), _helion_burns),
    (
        (_helion, _neutron),
        (_proton, _triton),
        lambda t, third, half: (
            10**8
            * _sum(
                half,
                "7.06494",
                "-4.92737",
                "6.73321",
                "-13.6597",
                "17.1812",
                "-6.62993",
                "-4.53677",
                "4.83495",
                "-1.22167",
            )
        ),
    ),
    ((_beryllium, _neutron), (_proton, _lithium), _beryllium_catches),
    (
        (_helion, _alpha),
        (_beryllium,),
        _helium_meets(
            "0.481029",
            "1.17918",
            "0.0000461656",
            "-0.000460361",
            "-0.0216009",
            "0.0696278",
            "7.34661",
            "-95.1232",
            "391.131",
            "-187.237",
            "86.1115",
            "-21.6302",
            "3.60069",
            "-0.343228",
            "0.0181067",
            "-0.000356815",
        ),
    ),
    (
        (_triton, _alpha),
        (_lithium,),
        _helium_meets(
            "8.4e-7",
            "1.78617",
            "0.0946142",
            "-4.92731",
            "99.359",
            "-989.812",
            "4368.45",
            "931.936",
            "-391.079",
            "159.231",
            "-34.4076",
            "3.3919",
            "0.0175562",
            "-0.0362534",
            "0.00311188",
            "-0.0000871447",
        ),
    ),
    (
        (_lithium, _proton),
        (_alpha, _alpha),
        _charged(
            "7.7339",
            "-8.96541e7",
            "3.86917e8",
            "4.97213e8",
            "-2.58516e8",
            "2.64448e7",
            "-1.29464e6",
            "-2.68313e7",
            "-1.09411e8",
            "9.98996e7",
        ),
    ),
)


def _prepared(before, after, rate):
    """What a reaction needs at every temperature: its energy, and how the states compare."""
    places = [tuple(nuclei.index(x) for x in side) for side in (before, after)]
    freed = middle(_reactions.energy_freed(before, after) / _MEV)
    states = exact(1)
    for side, way in zip(places, (1, -1), strict=True):
        for x in side:
            states *= exact(_STATES[x]) ** way
        # Two that are alike can be swapped without any change, so half as many pairs count.
        if len(side) == 2 and side[0] == side[1]:
            states /= exact(2) ** way
    if len(after) == 1:
        light = middle(before[0].mass * before[1].mass / after[0].mass)
        weight = None
    else:
        light = None
        ratio = before[0].mass * before[1].mass / (after[0].mass * after[1].mass)
        weight = middle(ratio * sqrt(ratio))
    return (*places, rate, freed, states, light, weight)


_prepared_reactions = [_prepared(*reaction) for reaction in _REACTIONS]
_avogadro = _constants.avogadro * quantity("1 mol")
_HOT, _COLD = exact("1/5"), exact("1/100")
_ROWS = 36
_STEP = log(_HOT / _COLD) / _ROWS
_tables = {}


def _table(families):
    """The plasma from 200 keV to 10 keV, in rows that are 9% apart, as logarithms."""
    if families not in _tables:
        rows = []
        for i in range(_ROWS + 1):
            t = middle(_HOT * exp(-_STEP * i)) if i < _ROWS else _COLD
            now = _minutes.conditions(t * _MEV, families)
            rows.append(
                tuple(
                    middle(log(x))
                    for x in (now.neutrinos / _MEV, now.growth * _SECOND, now.into_protons * _SECOND)
                )
            )
        _tables[families] = rows
    return _tables[families]


def _between(rows, cooled):
    """The plasma after the logarithm of the temperature fell by this, between two rows."""
    at = middle(cooled / _STEP)
    i = min(int(at), _ROWS - 1)
    part = at - i
    here, there = rows[i], rows[i + 1]
    neutrinos, growth, rate = (
        exp(a + part * (b - a)) for a, b in zip(here, there, strict=True)
    )
    # Space grows as the neutrinos cool. The light is warmed a little by the last electron pairs.
    return neutrinos, growth, rate, middle((here[0] - there[0]) / _STEP)


def _speeds(rows, cooled, ratio):
    """Every rate at one moment, in events for each unit of the logarithm of the temperature.

    For each reaction it gives what meets, what comes out, and the rates forwards and backwards.
    Backwards follows from the balance that both would reach: more energy freed makes it rarer.
    """
    t = _HOT * exp(-cooled)
    neutrinos, growth, weak, cooling = _between(rows, cooled)
    time = cooling / growth
    # The nucleons thin out with space, as the neutrinos do, and end at `ratio` for each photon. The
    # neutrinos then are cooler than the light by (4/11)^(1/3).
    photons = _photons_at_one_mev * neutrinos**3 * 11 / 4
    crowd = ratio * photons
    heat = t * _MEV / _k
    billions = heat / quantity("1e9 K")
    third, half = exp(log(billions) / 3), sqrt(billions)
    powers = []
    for before, after, rate, freed, states, light, weight in _prepared_reactions:
        meet = rate(billions, third, half) / _avogadro_number
        forwards = meet * crowd * time
        if light is None:
            backwards = forwards * states * weight * exp(-freed / t)
        else:
            parted = _statistical.parted(light, freed * _MEV, heat, states)
            backwards = meet * parted * _CC * time
        powers.append((before, after, forwards, backwards))
    decays = weak + _decay
    returns = weak * exp(-_gap / t)
    return powers, decays * time, returns * time


_photons_at_one_mev = middle(
    2 * _minutes.zeta_of_three / pi**2 * (_MEV / (_constants.reduced_planck * _c)) ** 3 * _CC
)
_avogadro_number = _avogadro
_decay = middle(_SECOND / _neutron_life)
_gap = middle(_minutes.mass_difference / _MEV)


def _changes(amounts, speeds):
    """How fast each amount changes, and how that depends on each of the others."""
    powers, decays, returns = speeds
    count = len(amounts)
    change = [exact(0)] * count
    slopes = [[exact(0)] * count for _ in range(count)]

    def flow(sources, targets, rate):
        # Two that are alike meet half as often as two that differ.
        if len(sources) == 2 and sources[0] == sources[1]:
            rate = rate / 2
        whole = rate
        for x in sources:
            whole = whole * amounts[x]
        by = {}
        for i, x in enumerate(sources):
            rest = rate
            for other in sources[:i] + sources[i + 1 :]:
                rest = rest * amounts[other]
            by[x] = by.get(x, 0) + rest
        for side, sign in ((sources, -1), (targets, 1)):
            for x in side:
                change[x] += sign * whole
                for y, slope in by.items():
                    slopes[x][y] += sign * slope

    for before, after, forwards, backwards in powers:
        flow(before, after, forwards)
        flow(after, before, backwards)
    flow((0,), (1,), decays)
    flow((1,), (0,), returns)
    return change, slopes


def _solved(rows):
    """Solve linear equations, each a list of factors and then the right side, by elimination.

    No rows are swapped. What leaves one nucleus arrives at others, so the largest number in each
    column is on the diagonal, or close to it, and the division is safe.
    """
    count = len(rows)
    for i in range(count):
        pivot = rows[i]
        for row in rows[i + 1 :]:
            if row[i] == 0:
                continue
            part = row[i] / pivot[i]
            for j in range(i + 1, count + 1):
                if pivot[j] != 0:
                    row[j] -= part * pivot[j]
    found = [exact(0)] * count
    for i in reversed(range(count)):
        rest = rows[i][count] - sum(rows[i][j] * found[j] for j in range(i + 1, count))
        found[i] = rest / rows[i][i]
    return found


# Reactions that race back and forth would upset a plain step in time. So each step asks for amounts
# that are right at its end, in two stages (Alexander, 1977), which is good to second order.
_EARLY = 1 - 1 / sqrt(2)


def _stage(start, guess, speeds, step):
    change, slopes = _changes(guess, speeds)
    count = len(start)
    rows = [
        [(1 if i == j else 0) - step * slopes[i][j] for j in range(count)]
        + [start[i] + step * change[i] - guess[i]]
        for i in range(count)
    ]
    return [middle(x + dx) for x, dx in zip(guess, _solved(rows), strict=True)]


def _nothing_negative(amounts):
    return all(x >= 0 for x in amounts)


def burn(families=3, ratio=None, until=None, careful="0.4"):
    """Follow the nuclei from 200 keV down to a temperature, and say how many of each are left.

    `ratio` is how many nucleons there are for each photon today, as measured if not given, and
    `until` is 10 keV if not given, when nearly all burning is over. A step ends before any of the
    four most common nuclei changes by about the share `careful`.

    Gives the amounts for each nucleon, by name, and the share of the mass that is helium-4.
    """
    ratio = _minutes.baryons_per_photon if ratio is None else ratio
    if not ratio > 0:
        raise ChemError(f"the nucleons for each photon must be above zero: there are {ratio}")
    until = _COLD * _MEV if until is None else until
    if not _COLD * _MEV <= until < _HOT * _MEV:
        raise ChemError(
            f"the nuclei are followed from 200 keV down to 10 keV, not to {until.show('keV')}"
        )
    careful, ratio = exact(careful), middle(ratio)
    rows = _table(families)
    neutrons = _minutes.neutron_share(_HOT * _MEV, families)
    amounts = [neutrons, 1 - neutrons] + [exact(0)] * 6
    end = middle(log(_HOT * _MEV / until))
    cooled, step, longest = exact(0), exact("1/100"), exact("1/10")
    steps = 0
    while cooled < end:
        step = min(step, end - cooled)
        early = middle(_EARLY * step)
        first = _stage(amounts, amounts, _speeds(rows, cooled + early, ratio), early)
        ahead = [
            middle(x + (y - x) * (1 - _EARLY) / _EARLY) for x, y in zip(amounts, first, strict=True)
        ]
        last = _stage(ahead, first, _speeds(rows, cooled + step, ratio), early)
        jump = max(
            abs(last[i] - amounts[i]) / (amounts[i] + exact("1e-5")) for i in (0, 2, 3, 4)
        )
        if jump > 2 * careful:
            step = middle(step * max(exact("0.3"), careful / jump))
            continue
        amounts, cooled, steps = last, middle(cooled + step), steps + 1
        wanted = 2 if jump * 2 < careful else careful / jump
        step = middle(min(longest, step * min(exact(2), exact("0.9") * wanted)))
    return thing(
        "first nuclei",
        neutrons=amounts[0],
        protons=amounts[1],
        deuterium=amounts[2],
        tritium=amounts[3],
        helium_3=amounts[4],
        helium_4=amounts[5],
        lithium=amounts[6],
        beryllium=amounts[7],
        helium_share=4 * amounts[5],
        steps=steps,
    )
