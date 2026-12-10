"""How stars burn: nuclei that meet in a hot gas, tunnel through what keeps them apart, and fuse.

Two protons in the middle of the Sun push each other away long before they touch. Some are faster
than most, and waves leak through walls, so now and then a pair fuses. Here the fast ones and the
leaks are added up. That tells how much power a gas gives off, why stars do not blow up, and how
many neutrinos the Sun sends us.

Two ways lead from hydrogen to helium. In the first, protons meet protons. In the second, protons
meet carbon and nitrogen, which come back unharmed.
"""

from chemlean import *

_constants = use("constants")
_k = _constants.boltzmann
_interiors = use("star_interiors")
_isotopes = use("isotopes")
_nuclear = use("nuclear_reactions")
_orbits = use("orbits")
_oscillation = use("neutrino_oscillation")
_simulation = use("simulation")
_stars = use("stars")
_statistical = use("statistical_mechanics")

_proton = _isotopes.isotope(H, 1)
_helium = _isotopes.isotope(He, 3)
_nitrogen = _isotopes.isotope(N, 14)

_barn = quantity("1e-28 m^2")
_keV = quantity("1 keV")
_SFII = "Adelberger et al., Rev. Mod. Phys. 83, 195 (2011), table I"


def _pair(name, a, b, at_rest, slope, spread):
    """Two nuclei that can fuse, and how readily they do once they touch (the S-factor).

    That is an energy times an area, and nearly steady. It is known at rest, with its slope. The
    published error is the one for the energies in the Sun, so it covers both.
    """
    return thing(
        name,
        a=a,
        b=b,
        strength=measured(spread, _SFII) * exact(at_rest) * _keV * _barn,
        slope=exact(slope) / exact(at_rest) / _keV,
    )


protons = _pair("two protons", _proton, _proton, "4.01e-22", "4.49e-24", "1.000(7)")
"""p + p gives deuterium, a positron, and a neutrino. It needs the weak force, so it is rare."""
heliums = _pair("two nuclei of helium-3", _helium, _helium, "5.21e3", "-4.9", "1.000(43)")
"""He-3 + He-3 gives helium-4 and two protons. This ends the chain."""
nitrogen = _pair("nitrogen and a proton", _nitrogen, _proton, "1.66", "-3.3e-3", "1.000(72)")
"""N-14 + p gives oxygen-15. It is the slowest step of the carbon cycle, so it sets the pace."""


def target_size(pair, energy):
    """How large each nucleus looks to the other, as an area, for a strength of 1.

    A slow particle is a long wave, which makes it 1 / energy. Getting through the wall makes it
    far smaller.
    """
    leak = exp(-sqrt(_nuclear.gamow_energy(pair.a, pair.b) / energy))
    return (1 + pair.slope * energy) / energy * leak


def _add_up_all_speeds(pair, temperature):
    """Let pairs of nuclei in a hot gas meet at every speed, and add up how often they fuse."""
    weight = _simulation.middle(_nuclear.reduced_mass(pair.a, pair.b))
    usual = _simulation.middle(_statistical.likeliest_speed(weight, temperature))
    step = usual / 16
    total = 0
    for i in range(1, 16 * 9):
        speed = i * step
        energy = weight * speed**2 / 2
        share = _statistical.speed_density(speed, weight, temperature) * step
        total += _simulation.middle(share * speed * target_size(pair, energy))
    return total


def _hard_to_meet(pair, temperature):
    """The energy at which most pairs fuse is from 3.5 to 40 times kT."""
    ratio = _nuclear.burning_energy(pair.a, pair.b, temperature) / (_k * temperature)
    return exact("3.5") < ratio < 40


@reduction(
    of=_add_up_all_speeds,
    tried=[
        (protons, quantity("15.7e6 K")),
        (heliums, quantity("15.7e6 K")),
        (nitrogen, quantity("15.7e6 K")),
        (protons, quantity("30e6 K")),
    ],
    within=exact("0.005"),
    when=_hard_to_meet,
)
def tunnelling_rate(pair, temperature):
    """The size of the target times the speed, averaged over the gas, for a strength of 1.

    Nearly all of it happens close to one energy, where there are still enough fast nuclei and the
    wall is already thin (Gamow, 1928).
    """
    heat = _k * temperature
    best = _nuclear.burning_energy(pair.a, pair.b, temperature)
    width = 4 * sqrt(best * heat / 3)
    weight = _nuclear.reduced_mass(pair.a, pair.b)
    shape = 1 + 5 * heat / (36 * best)
    # The peak leans to higher energies, so the strength is taken a little above it.
    size = 1 + pair.slope * (best + exact("35/36") * heat)
    return sqrt(2 * heat / weight) * width / heat**2 * size * shape * exp(-3 * best / heat)


def fusion_rate(pair, temperature):
    """How often two nuclei fuse, as a volume per time.

    Multiply by the number of each per volume, and by a half if both are of one kind.
    """
    return pair.strength * tunnelling_rate(pair, temperature)


def steepness(pair, temperature):
    """The power of the temperature with which the rate grows, if it is nearly steady."""
    return _nuclear.burning_energy(pair.a, pair.b, temperature) / (_k * temperature) - exact("2/3")


def helped_by_electrons(pair, density, temperature, hydrogen):
    """How much more often nuclei fuse because electrons gather around them (Salpeter, 1954).

    The electrons hide a part of the charge. For a gas of hydrogen and helium, if the help is weak.
    """
    helium = 1 - hydrogen
    charges = density / _constants.dalton * (2 * hydrogen + helium * exact("3/2"))
    push = _constants.elementary_charge**2 / _constants.vacuum_permittivity
    reach = sqrt(_k * temperature / (push * charges))
    gained = pair.a.protons * pair.b.protons * push / (4 * pi * reach * _k * temperature)
    if gained > exact("1/2"):
        raise ChemError("the electrons change too much here: the gas is too dense or too cool")
    return exp(gained)


_lost_per_neutrino = quantity("0.2668 MeV")
"""What a neutrino of the first step carries off on average (Bahcall, PRC 65, 025801, table I)."""


def power_of_protons(density, temperature, hydrogen):
    """The power per mass when protons meet protons. `hydrogen` is its share of the mass.

    Each time, half a helium follows in the end, as two must each give a helium-3. So this holds
    after the gas has burned for a while.
    """
    _check(density, temperature, hydrogen)
    per_mass = hydrogen / _proton.mass
    freed = _stars.fusion_energy() / 2 - _lost_per_neutrino
    help_ = helped_by_electrons(protons, density, temperature, hydrogen)
    return density * per_mass**2 / 2 * fusion_rate(protons, temperature) * help_ * freed


def power_of_carbon(density, temperature, hydrogen, helpers):
    """The power per mass when hydrogen burns with the help of carbon and nitrogen.

    `helpers` is how many nuclei of both there are, for each dalton of the gas. Nearly all are
    nitrogen-14 once the cycle runs, since that takes longest to catch a proton.
    """
    _check(density, temperature, hydrogen)
    pairs = density * hydrogen / _proton.mass * helpers / _constants.dalton
    help_ = helped_by_electrons(nitrogen, density, temperature, hydrogen)
    lost = quantity("0.706 MeV") + quantity("0.996 MeV")  # Both neutrinos, from the same table.
    return pairs * fusion_rate(nitrogen, temperature) * help_ * (_stars.fusion_energy() - lost)


def _check(density, temperature, hydrogen):
    if not (density > 0 * density and temperature > 0 * temperature and 0 < hydrogen <= 1):
        raise ChemError("a star needs a density, a temperature, and a share of hydrogen up to 1")


def neutrinos_at(power, distance):
    """How many neutrinos arrive per area and time from a star that burns hydrogen.

    Each helium takes two. What they carry off themselves is left out, about 2%.
    """
    return 2 * _stars.brightness_at(power, distance) / _stars.fusion_energy()


# The middle of the Sun, from a model that its trembling confirms.
_BP = "Bahcall, Pinsonneault, and Basu, ApJ 555, 990 (2001), table 5"
sun_middle = thing(
    "the middle of the Sun",
    temperature=quantity("15.696e6 K"),
    density=quantity("152.7e3 kg/m^3"),
    hydrogen=1 - exact("0.6405") - exact("0.0198"),
    # Grevesse and Sauval (1998): log(C/H) + 12 = 8.52 and log(N/H) + 12 = 7.92, at 71% hydrogen.
    helpers=exact("0.71") * (exact("3.31e-4") + exact("0.83e-4")),
)
