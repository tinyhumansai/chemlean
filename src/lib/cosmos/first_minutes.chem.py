"""The first minutes: how neutrons and protons were sorted, and why a quarter ended up as helium.

For the first second, weak reactions turned neutrons into protons and back faster than space
grew, so the two stayed in the balance of a Boltzmann factor. Then the reactions fell behind
the expansion, and free neutrons only decayed, until photons were too few to break deuterium
apart. Nearly every neutron left was then locked into helium-4. Everything here is worked out
from the masses of the neutron, proton, and deuteron, the neutron's life, and the number of
photons per baryon. The steps in time follow neutrons, protons, light, electrons, and
neutrinos with no helium share put in by hand.
"""

from chemlean import *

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
_BBN = _PDG + ", review 24 (Big Bang Nucleosynthesis), https://pdg.lbl.gov/2024/reviews/"

# Everything below is in MeV and seconds, as plain numbers.
_neutron_atom, _hydrogen, _deuterium = (
    _isotopes.nucleus(0, 1),
    _isotopes.isotope(H, 1),
    _isotopes.isotope(H, 2),
)
_rest = _particles.electron.mass * _c**2
_ME = _rest / _MEV
_Q = (_decay.beta_energy(_neutron_atom) + _rest) / _MEV
_B = (
    (_neutron_atom.daltons + _hydrogen.daltons - _deuterium.daltons)
    * _constants.dalton
    * _c**2
    / _MEV
)
_NUCLEON = (_particles.neutron.mass + _particles.proton.mass) * _c**2 / 2 / _MEV
_TAU = _beta.neutron_mean_life / _SECOND
_HBAR = _constants.reduced_planck / (_MEV * _SECOND)
_PLANCK_MASS = sqrt(_constants.reduced_planck * _c / _constants.gravitational) * _c**2 / _MEV
# The weak strength, set by how fast a free neutron decays (Fermi's rule, as in `beta_spectrum`).
_STRENGTH = 1 / (_TAU * _beta.phase_space(_beta.neutron_limit) * _ME**5)
_SEVEN_120 = 7 * pi**4 / 120

# Photon and neutrino counting: 2 photon states, 4 electron and positron states, and 2 for
# each neutrino family, the last two weighted 7/8 for being fermions.
_FERMIONS = exact("7/8")


def _zeta_three():
    """Apery's series for zeta(3), 25 terms. Each adds about 4 times less than the last."""
    total, binomial = exact(0), exact(1)
    for n in range(1, 26):
        binomial = binomial * (2 * n) * (2 * n - 1) / (n * n)
        total += exact((-1) ** (n + 1)) / (n**3 * binomial)
    return Quantity.bounded(5 * total / 2, pi.dimension, exact("1e-14"))


_ZETA3 = _zeta_three()

# Neutron and proton numbers, and the measured helium, from the sources named beside each.
observed_helium = measured("0.245(3)", _BBN + "rpp2024-rev-bbang-nucleosynthesis.pdf, eq. 24.3")
baryons_per_photon = measured("6.143(190)e-10", _BBN + "rpp2024-rev-bbang-nucleosynthesis.pdf, p. 1")
mass_difference = measured(
    "1.29333236(46) MeV", _PDG + ", listing for n, https://pdg.lbl.gov/2024/listings/rpp2024-list-n.pdf"
)
# Lithium-7 per hydrogen: seen in old stars, and expected from the other abundances.
lithium_seen = measured("1.6(3)e-10", _BBN + "rpp2024-rev-bbang-nucleosynthesis.pdf, eq. 24.4")
lithium_expected = measured("4.72(70)e-10", _BBN + "rpp2024-rev-bbang-nucleosynthesis.pdf, sec. 24.5")


def weak_rate(temperature):
    """How fast neutrons turn into protons by meeting neutrinos and positrons, per neutron.

    Both counted with electrons light, as in the usual textbook formula: 4 K T^3 (12 T^2 + 6 Q T
    + Q^2), where Q is the mass difference of neutron and proton, and K the weak strength. The
    decay of the neutron itself is not counted.
    """
    t = temperature / _MEV
    return 4 * _STRENGTH * t**3 * (12 * t**2 + 6 * _Q * t + _Q**2) / _SECOND


def radiation_rate(temperature, families):
    """How fast space grows when light, neutrinos, and electron pairs fill it (Friedmann).

    Counts photons, the neutrinos of each family, and electrons with positrons while they are as
    light as the rest. After they have gone, the neutrinos are cooler than the light by (4/11)^(1/3).
    """
    hot = temperature > _rest / 1
    count = (2 + 7 * exact(1) / 2 if hot else 2) + exact("7/4") * families * (
        1 if hot else exp(4 * log(exact("4/11")) / 3)
    )
    t = temperature / _MEV
    return sqrt(8 * pi**3 * count / 90) * t**2 / (_PLANCK_MASS * _HBAR) / _SECOND


def _simpson(values, step):
    return step / 3 * (values[0] + values[-1] + 4 * sum(values[1:-1:2]) + 2 * sum(values[2:-1:2]))


_STEPS, _REACH = 36, 24
_SPACING = exact(_REACH) / _STEPS
_GRID = [i * _SPACING for i in range(_STEPS + 1)]


def _fermi(x):
    return 1 / (exp(x) + 1)


def _plasma(t):
    """Light, electrons, and neutrinos at a temperature of `t` MeV, worked out mode by mode.

    Returns the energy of the electron pairs as a share of what massless ones would hold, the
    temperature of the neutrinos, and how fast neutrons turn into protons.

    The pairs are a Fermi-Dirac gas, summed over momenta. Neutrinos cooled apart from the light,
    so their temperature follows from the entropy of what the pairs gave to the light. Weak
    reactions count each neutrino and positron, and block electrons and neutrinos that are
    already there.
    """
    z = _ME / t
    energy = [sqrt(p * p + z * z) for p in _GRID]
    seen = [_fermi(e) for e in energy]
    hot = _simpson([p * p * e * f for p, e, f in zip(_GRID, energy, seen, strict=True)], _SPACING)
    heat = _simpson(
        [
            p * p * (4 * e * e - z * z) / (3 * e) * f
            for p, e, f in zip(_GRID, energy, seen, strict=True)
        ],
        _SPACING,
    )
    neutrinos = t * exp(log((2 + 7 * heat / (2 * _SEVEN_120) * 1) / exact("5.5")) / 3)
    # Neutrinos absorbed by neutrons, and positrons.
    hit = []
    for u in _GRID:
        out = neutrinos * u + _Q
        hit.append(
            out * sqrt(out * out - _ME**2) * (neutrinos * u) ** 2 * _fermi(u) * (1 - _fermi(out / t))
        )
    caught = []
    for p, e, f in zip(_GRID, energy, seen, strict=True):
        out = t * e + _Q
        caught.append(p * p * out**2 * f * (1 - _fermi(out / neutrinos)))
    rate = neutrinos * _simpson(hit, _SPACING) + t**3 * _simpson(caught, _SPACING)
    return hot / _SEVEN_120, neutrinos, _STRENGTH * rate


def _plasma_rate(temperature, families):
    """Add up every mode of light, electron pairs, and neutrinos, and ask how fast space grows.

    The energy density of each is a sum over momenta, with the electron mass counted. Neutrinos
    are cooler than light once the pairs have given their entropy to it.
    """
    t = temperature / _MEV
    pairs, neutrinos, _ = _plasma(t)
    return _expansion_from(t, pairs, neutrinos, families) / _SECOND


def _expansion_from(t, pairs, neutrinos, families):
    energy = pi**2 / 30 * ((2 + exact("3.5") * pairs) * t**4 + exact("1.75") * families * neutrinos**4)
    return sqrt(8 * pi * energy / 3) / (_PLANCK_MASS * _HBAR)


def _first_gap(temperature, families):
    """Quarters of the rate here and from the formula are compared by the reduction below."""
    return _plasma_rate(temperature, families)


def _free_of_pairs(temperature, families):
    """Electron pairs are either all still there or all gone: above 1.5 MeV or below 60 keV."""
    return temperature > 3 * _rest or temperature < _rest / 8


def _free_weak(temperature):
    """The temperature is at least 1 MeV, so that the electron mass can be left out."""
    return temperature >= _MEV
