"""The first minutes: how neutrons and protons were sorted, and why a quarter ended up as helium.

For the first second, weak reactions turned neutrons into protons and back faster than space
grew, so the two stayed in the balance of a Boltzmann factor. Then the reactions fell behind
the expansion, and neutrons mostly decayed, until photons were too few to break deuterium
apart. Nearly every neutron left was then locked into helium-4. The steps in time follow
neutrons and protons against light, electron pairs, and neutrinos, and put no helium share in
by hand. They give about 5% more helium than is seen, as `helium_share` says.
"""

from chemlean import *
from chemlean.units import middle

_beta = use("beta_spectrum")
_binding = use("binding")
_constants = use("constants")
_decay = use("decay")
_expansion = use("expansion")
_isotopes = use("isotopes")
_nuclides = use("nuclides")
_particles = use("particles")

_c, _MEV, _SECOND = _constants.speed_of_light, quantity("1 MeV"), quantity("1 s")
_PDG = "Particle Data Group, Review of Particle Physics 2024"
_BBN = _PDG + ", review 24 'Big Bang Nucleosynthesis', rpp2024-rev-bbang-nucleosynthesis.pdf"

# Inside, energies are in MeV and times in seconds, as plain numbers.
_neutron_atom, _hydrogen, _deuterium = (
    _isotopes.nucleus(0, 1),
    _isotopes.isotope(H, 1),
    _isotopes.isotope(H, 2),
)
_rest = _particles.electron.mass * _c**2
_ME = _rest / _MEV
_Q = (_decay.beta_energy(_neutron_atom) + _rest) / _MEV
_dalton_energy = _constants.dalton * _c**2
_B = (_neutron_atom.daltons + _hydrogen.daltons - _deuterium.daltons) * _dalton_energy / _MEV
_NUCLEON = (_particles.neutron.mass + _particles.proton.mass) * _c**2 / 2 / _MEV
_TAU = _beta.neutron_mean_life / _SECOND
_HBAR = _constants.reduced_planck / (_MEV * _SECOND)
_PLANCK_MASS = sqrt(_constants.reduced_planck * _c / _constants.gravitational) * _c**2 / _MEV
# The weak strength, fixed by how fast a free neutron decays (Fermi's rule, as in `beta_spectrum`).
_STRENGTH = 1 / (_TAU * _beta.phase_space(_beta.neutron_limit) * _ME**5)
_SEVEN_120 = 7 * pi**4 / 120


def _zeta_three():
    """Apery's series, 25 terms. Each adds about 4 times less than the one before."""
    total, binomial = exact(0), exact(1)
    for n in range(1, 26):
        binomial = binomial * (2 * n) * (2 * n - 1) / (n * n)
        total += exact((-1) ** (n + 1)) / (n**3 * binomial)
    return Quantity.bounded(5 * total / 2, pi.dimension, exact("1e-14"))


_ZETA3 = _zeta_three()

observed_helium = measured("0.245(3)", _BBN + ", eq. 24.3")
baryons_per_photon = measured("6.143(190)e-10", _BBN + ", p. 1")
mass_difference = measured(
    "1.29333236(46) MeV", _PDG + ", listing for n, rpp2024-list-n.pdf, from CODATA 2018"
)
# Lithium-7 per hydrogen atom: seen in old stars, and what the other abundances lead to.
lithium_seen = measured("1.6(3)e-10", _BBN + ", eq. 24.4")
lithium_expected = measured("4.72(70)e-10", _BBN + ", sec. 24.5")


_STEPS, _REACH = 36, 24
_SPACING = exact(_REACH) / _STEPS
_GRID = [i * _SPACING for i in range(_STEPS + 1)]


def _simpson(values):
    odd, even = sum(values[1:-1:2]), sum(values[2:-1:2])
    return _SPACING / 3 * (values[0] + values[-1] + 4 * odd + 2 * even)


def _fermi(x):
    return 1 / (exp(x) + 1)


def _plasma(t):
    """Electron pairs and neutrinos at a temperature of `t` MeV, worked out momentum by momentum.

    Returns the energy of the pairs as a share of what massless ones would hold, the temperature
    of the neutrinos, and how fast a neutron turns into a proton. The pairs are a gas of
    fermions. The neutrinos stopped meeting the rest, so their temperature follows from the
    entropy that the pairs gave to the light. A neutron meets a neutrino or a positron, and an
    electron or neutrino that would come out is blocked if one is already there.
    """
    z = _ME / t
    energy = [sqrt(p * p + z * z) for p in _GRID]
    seen = [_fermi(e) for e in energy]
    share = _simpson([p * p * e * f for p, e, f in zip(_GRID, energy, seen, strict=True)])
    heat = _simpson(
        [
            p * p * (4 * e * e - z * z) / (3 * e) * f
            for p, e, f in zip(_GRID, energy, seen, strict=True)
        ]
    )
    entropy = 3 * heat / (4 * _SEVEN_120)
    neutrinos = t * exp(log((2 + exact("3.5") * entropy) / exact("5.5")) / 3)
    absorbed = []
    for u in _GRID:
        out = neutrinos * u + _Q
        slot = 1 - _fermi(out / t)
        absorbed.append(out * sqrt(out * out - _ME**2) * (neutrinos * u) ** 2 * _fermi(u) * slot)
    meeting = []
    for p, e, f in zip(_GRID, energy, seen, strict=True):
        out = t * e + _Q
        meeting.append(p * p * out**2 * f * (1 - _fermi(out / neutrinos)))
    rate = neutrinos * _simpson(absorbed) + t**3 * _simpson(meeting)
    return share / _SEVEN_120, neutrinos, _STRENGTH * rate


def _growth(t, pairs, neutrinos, families):
    """The rate of expansion in 1/s from the energy density, for the numbers of `_plasma`."""
    density = pi**2 / 30 * (
        (2 + exact("3.5") * pairs) * t**4 + exact("1.75") * families * neutrinos**4
    )
    return sqrt(8 * pi * density / 3) / (_PLANCK_MASS * _HBAR)


def _every_mode_rate(temperature, families):
    """Add up the energy of every mode of light, electron pairs, and neutrinos.

    The pairs are summed over momenta with their mass, and the neutrinos have the temperature
    that entropy leaves them. Then ask how fast space grows.
    """
    t = temperature / _MEV
    pairs, neutrinos, _ = _plasma(t)
    return _growth(t, pairs, neutrinos, families) / _SECOND


def _pairs_are_all_or_nothing(temperature, families):
    """Electron pairs are either all still there or all gone: above 1.5 MeV or below 60 keV."""
    return temperature > 3 * _rest or temperature < _rest / 8


@reduction(
    of=_every_mode_rate,
    when=_pairs_are_all_or_nothing,
    tried=[
        (quantity("3 MeV"), 3),
        (quantity("2 MeV"), 4),
        (quantity("50 keV"), 3),
        (quantity("30 keV"), 2),
    ],
    within=exact("0.01"),
)
def radiation_rate(temperature, families):
    """How fast space grows when light, neutrinos, and electron pairs fill it (Friedmann).

    It counts 2 states of light, 2 for each neutrino family weighted by 7/8, and 4 for the
    electron pairs while they are as light as the rest. Once they are gone, the neutrinos are
    cooler than the light by (4/11)^(1/3).
    """
    hot = temperature > _rest
    pairs = exact("7/2") if hot else 0
    cool = 1 if hot else exp(4 * log(exact("4/11")) / 3)
    count = 2 + pairs + exact("7/4") * families * cool
    t = temperature / _MEV
    return sqrt(8 * pi**3 * count / 90) * t**2 / (_PLANCK_MASS * _HBAR) / _SECOND


def _every_neutrino_and_positron(temperature):
    """Count every neutrino and positron that a neutron can meet, with blocking and with
    electron mass, and add up the rate momentum by momentum.
    """
    t = temperature / _MEV
    return _plasma(t)[2] / _SECOND


def _heavy_electrons_do_not_matter(temperature):
    """The temperature is at least 1 MeV, twice the electron's mass, so electrons are light."""
    return temperature >= _MEV


@reduction(
    of=_every_neutrino_and_positron,
    when=_heavy_electrons_do_not_matter,
    tried=[(quantity("1 MeV"),), (quantity("2 MeV"),), (quantity("4 MeV"),)],
    within=exact("0.09"),
)
def weak_rate(temperature):
    """How fast one neutron turns into a proton by meeting neutrinos and positrons.

    With electrons counted as light: 4 K T^3 (12 T^2 + 6 Q T + Q^2), where Q is the mass
    difference of neutron and proton and K the weak strength. The decay of the neutron itself
    is not in it. Approximate: to 9%, for the electron mass and for neutrinos and electrons that
    block each other, which this leaves out.
    """
    t = temperature / _MEV
    return 4 * _STRENGTH * t**3 * (12 * t**2 + 6 * _Q * t + _Q**2) / _SECOND


_START, _FLOOR, _COUNT = 5, exact("1/20"), 60
_COOLING = exp(-log(_START / _FLOOR) / _COUNT)
_table = []


def _nodes():
    """The plasma at 61 temperatures from 5 MeV down to 50 keV, each a little cooler."""
    if not _table:
        t = exact(_START)
        for _ in range(_COUNT + 1):
            _table.append((t, *_plasma(t)))
            t = t * _COOLING
    return _table


def _march(families, stop):
    """Follow neutrons and protons from 5 MeV down to `stop` MeV. Returns share and seconds.

    Each step takes the time that the expansion needs to cool the neutrinos by one step, and
    works out how far a neutron share moves toward its balance, if the weak rates stay at the
    average of the two ends. A neutron decays too.
    """
    nodes = _nodes()
    t, pairs, neutrinos, rate = nodes[0]
    share = 1 / (1 + exp(_Q / t))
    seconds = 1 / (2 * _growth(t, pairs, neutrinos, families))
    here = nodes[0]
    for there in [*nodes[1:], None]:
        if there is None or middle(there[0]) < stop:
            there = (stop, *_plasma(stop))
            last = True
        else:
            last = False
        (t1, p1, n1, w1), (t2, p2, n2, w2) = here, there
        slow = 1 / _growth(t1, p1, n1, families) + 1 / _growth(t2, p2, n2, families)
        seconds += log(n1 / n2) * slow / 2
        out = (w1 + w2) / 2 + 1 / _TAU
        back = (w1 * exp(-_Q / t1) + w2 * exp(-_Q / t2)) / 2
        target = back / (out + back)
        share = target + (share - target) * exp(-(out + back) * log(n1 / n2) * slow / 2)
        if last:
            return share, seconds
        here = there
    return share, seconds


def neutron_share(temperature, families):
    """The share of baryons that are neutrons when the plasma has cooled to this temperature.

    Starts from the balance at 5 MeV and follows weak reactions, neutron decay, and expansion
    in 60 steps in time, with `families` kinds of neutrino. It is a plain number, because steps
    in time have no bound on their error.
    """
    return middle(_march(families, middle(temperature / _MEV))[0])


def age_at(temperature, families):
    """The seconds since the start that it takes to cool to this temperature."""
    return middle(_march(families, middle(temperature / _MEV))[1]) * _SECOND


def photons_above_threshold(temperature, ratio):
    """How many photons per baryon are energetic enough to split a deuteron.

    Light in balance has 2 zeta(3) / pi^2 photons in each (kT / hbar c) cubed, and the share
    above energy B is (x^2 + 2 x + 2) e^-x of a cubed temperature over pi^2, for x = B / kT.
    `ratio` is baryons per photon.
    """
    return _tail(_B * _MEV / temperature, ratio)


def _tail(x, ratio):
    return (x * x + 2 * x + 2) * exp(-x) / (2 * _ZETA3 * ratio)


def bottleneck_temperature(ratio):
    """The temperature where photons that can split a deuteron fall to one per baryon."""
    low, high = exact(10), exact(40)
    for _ in range(40):
        x = (low + high) / 2
        low, high = (x, high) if _tail(x, ratio) > 1 else (low, x)
    return _B * _MEV / low


def helium_share(families, ratio):
    """The share of baryons in helium-4 once deuterium can survive, as 2 n / (n + p).

    Neutrons follow `neutron_share` down to the bottleneck temperature, and each pairs with a
    proton. Approximate: about 5% above the helium that is seen (see the theorems), which is
    more than the many small corrections that careful codes add can explain.
    """
    return 2 * neutron_share(bottleneck_temperature(ratio), families)


def freeze_out_temperature(families):
    """The temperature where the weak rate of the steps in time falls to the expansion rate."""
    nodes = _nodes()

    def margin(node):
        t, pairs, neutrinos, rate = node
        return middle(log(rate / _growth(t, pairs, neutrinos, families)))

    for here, there in zip(nodes, nodes[1:], strict=False):
        a, b = margin(here), margin(there)
        if b < 0:
            return here[0] * exp(log(there[0] / here[0]) * a / (a - b)) * _MEV
    raise ChemError("the weak rate never fell behind the expansion in the table")


def deuterium_per_neutron(temperature, ratio, protons):
    """How many deuterons there are for each neutron if deuterium were in balance (Saha).

    `protons` is the share of baryons that are protons, and `ratio` is baryons per photon.
    Neutron, proton, and deuteron share one chemical balance, which weighs spin states (3 for
    the deuteron, 2 each for the others) and the energy B that binds it, against the room
    that free ones have.
    """
    t = temperature / _MEV
    room = 4 * pi / (_NUCLEON * t)
    baryons = ratio * 2 * _ZETA3 / pi**2 * t**3
    return protons * baryons * exact("3/4") * room * sqrt(room) * exp(_B / t)


def _in_touch(ratio, temperature, families):
    """The weak reactions are at least 20 times faster than the expansion.

    Only asked where both of their formulas hold: above 2 MeV, with the electron pairs all there.
    """
    return (
        radiation_rate.applies(temperature, families)
        and weak_rate.applies(temperature)
        and weak_rate(temperature) > 20 * radiation_rate(temperature, families)
    )


@law(when=_in_touch)
def balance_of_neutrons_and_protons(ratio, temperature, families):
    """While weak reactions win over the expansion, neutrons per proton is e^(-Q / kT) (Boltzmann).

    Q is the mass difference of the neutron and proton. Approximate: to 3% where the weak rate
    is 20 times the expansion, and worse closer to freeze-out, as the ratio then lags behind.
    """
    expected = exp(-mass_difference / temperature)
    return abs(ratio - expected) < expected * 3 / 100


def _nucleons_are_slow(deuterons, temperature, ratio):
    """The temperature is under a tenth of the rest energy of a nucleon."""
    return temperature * 10 < _NUCLEON * _MEV


@law(when=_nucleons_are_slow)
def photons_hold_deuterium_back(deuterons, temperature, ratio):
    """While a photon per baryon can split a deuteron, it has under a hundredth as many as neutrons.

    `deuterons` is the number per neutron that `deuterium_per_neutron` gives for the
    temperature and baryons per photon in `ratio`.
    """
    return photons_above_threshold(temperature, ratio) < 1 or deuterons < exact("1/100")


def _deuterium_survives(helium, neutrons_per_proton, temperature, ratio):
    """Fewer than one photon per baryon can split a deuteron."""
    return photons_above_threshold(temperature, ratio) < 1


@law(when=_deuterium_survives)
def neutrons_end_up_in_helium(helium, neutrons_per_proton, temperature, ratio):
    """Nearly every neutron ends in helium-4, so its share of baryons is 2 n / (n + p).

    Left over are deuterium, helium-3, and lithium, together a few parts in 100,000 by number
    of baryons. The mass fraction is a little less than this baryon fraction, by the binding.
    """
    return agrees(helium, 2 * neutrons_per_proton / (1 + neutrons_per_proton), within=exact("0.01"))
