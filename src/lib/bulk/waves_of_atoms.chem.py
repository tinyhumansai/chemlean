"""Waves along atoms joined by springs, and the heat that they carry.

Atoms in a crystal are bound to their neighbours, so a push at one place runs on as a wave.
Waves of every length can exist, and each is a swing that takes up energy in quanta. This is
where the speed of sound, the gap between two kinds of atoms, the heat capacity of a solid
(Debye), and thermal expansion come from. Atoms are followed in time on a ring of masses and
springs; sums over their waves and a bond that is not symmetric are held against the formulas.
"""

from chemlean import *

_constants = use("constants")
_R, _k, _hbar = _constants.gas_constant, _constants.boltzmann, _constants.reduced_planck
_avogadro = _constants.avogadro
_matter = use("matter")
_bodies = use("interacting_bodies")
_oscillations = use("oscillations")
_solids = use("solids")

_metre, _kelvin = quantity("1 m"), quantity("1 K")


# Waves on a chain of equal atoms.


def chain_frequency(mass_, stiffness, spacing, wavenumber):
    """The angular frequency of a wave of this wavenumber on a chain of equal masses (rad/s).

    Each atom feels a spring to each neighbour, so the pull on it follows the difference between
    its neighbours' displacements. The result is twice the swing of one atom on one spring,
    times the sine of half the phase shift between neighbours.
    """
    return 2 * sqrt(stiffness / mass_) * abs(sin(wavenumber * spacing / 2))


def _first_zone(frequency, mass_, stiffness, spacing, wavenumber):
    """The wave is longer than two spacings: the wavenumber is at most pi over the spacing."""
    return abs(wavenumber) * spacing <= pi


@law(when=_first_zone)
def dispersion(frequency, mass_, stiffness, spacing, wavenumber):
    """The frequency of a wave on a chain depends on its wavelength, and not as a straight line.

    Waves shorter than two spacings repeat one of the longer ones, so only the first zone is new.
    """
    return agrees(frequency, chain_frequency(mass_, stiffness, spacing, wavenumber))


def _long_wave(frequency, wavenumber, speed, spacing):
    """The wave is more than 60 spacings long: the wavenumber times the spacing is below 1/10."""
    return abs(wavenumber) * spacing < exact("1/10")


@law(when=_long_wave)
def sound_speed(frequency, wavenumber, speed, spacing):
    """Long waves all travel at one speed, the speed of sound: frequency over wavenumber.

    Approximate: the true speed is lower by (wavenumber times spacing) squared over 24, which
    is 0.04% at the edge of the range.
    """
    return abs(frequency / (speed * wavenumber) - 1) < exact("5e-4")


def chain_speed_of_sound(mass_, stiffness, spacing):
    """The slow limit of the dispersion: the spacing times the square root of spring over mass."""
    return spacing * sqrt(stiffness / mass_)


# Two kinds of atoms.


def diatomic_frequency(light, heavy, stiffness, cell, wavenumber, optical):
    """The angular frequency of a wave on a chain of alternating atoms joined by equal springs.

    `cell` is the length that holds one of each. The acoustic branch starts at zero and the
    optical one above it. The acoustic one is found from the product of the two roots, so
    that nothing is subtracted from nearly itself.
    """
    together = stiffness * (1 / light + 1 / heavy)
    shared = 4 * stiffness**2 * sin(wavenumber * cell / 2) ** 2 / (light * heavy)
    top = sqrt(together + sqrt(together**2 - shared))
    if optical:
        return top
    return sqrt(shared) / top


def _unequal(top_of_acoustic, bottom_of_optical, light, heavy, stiffness):
    """The two masses differ."""
    return light < heavy


@law(when=_unequal)
def gap_between_branches(top_of_acoustic, bottom_of_optical, light, heavy, stiffness):
    """With two kinds of atoms, waves have a gap: none has a frequency between two limits.

    The acoustic branch ends at the root of 2 springs over the heavy mass, where only the heavy
    atoms move. The optical branch starts above that, at 2 springs over the light mass.
    """
    return (
        agrees(top_of_acoustic, sqrt(2 * stiffness / heavy))
        and agrees(bottom_of_optical, sqrt(2 * stiffness / light))
        and top_of_acoustic < bottom_of_optical
    )


# Raw physics: a ring of masses and springs, followed step by step.


def _ring_spring(stiffness, bond, ring):
    """The pull between two atoms of a ring of length `ring`, felt only by neighbours."""

    def pull(one, other):
        away = other.place[0] - one.place[0]
        if away > ring / 2:
            away -= ring
        if away < -ring / 2:
            away += ring
        if away > bond * 3 / 2 or away < -bond * 3 / 2:
            return [0 * stiffness * bond]
        return [stiffness * (away - bond if away > 0 * away else away + bond)]

    return pull


def _swing_of_a_ring(masses, stiffness, bond, shifts):
    """Shift atoms of a ring from their places, let go, and time a quarter swing of the first one.

    The pattern of `shifts` must be a pure standing wave, so that every atom swings alike. The
    answer is the angular frequency.
    """
    ring = bond * len(masses)
    atoms = [
        _bodies.body(m, (i * bond + u,), (quantity("0 m/s"),))
        for i, (m, u) in enumerate(zip(masses, shifts, strict=True))
    ]
    watched = next(i for i, u in enumerate(shifts) if u > 0 * u)
    start = atoms[watched].place[0]
    step = sqrt(min(masses) / stiffness) / 60
    path = _bodies.follow(atoms, _ring_spring(stiffness, bond, ring), step)
    for passed, state in enumerate(path, start=1):
        off = state[watched].place[0] - watched * bond
        if off < 0 * off:
            over = off / state[watched].velocity[0]
            return pi / 2 / (passed * step - over)
    raise ChemError("unreachable")


def _follow_a_standing_wave(mass_, stiffness, spacing, atoms, mode):
    """Put `atoms` equal masses on a ring, shift them as a standing wave, and follow them.

    Atom `j` is shifted by a tenth of the spacing times cos(2 pi mode j / atoms).
    """
    shifts = [spacing / 10 * cos(2 * pi * mode * j / atoms) for j in range(atoms)]
    return _swing_of_a_ring([mass_] * atoms, stiffness, spacing, shifts)


def _whole_waves(mass_, stiffness, spacing, atoms, mode):
    """The wave number is at least 1 and at most half the number of atoms (the first zone)."""
    return 1 <= mode and 2 * mode <= atoms


@reduction(
    of=_follow_a_standing_wave,
    when=_whole_waves,
    tried=[
        (quantity("1 g"), quantity("10 N/m"), quantity("1 m"), 8, 1),
        (quantity("4 g"), quantity("3 N/m"), quantity("2 m"), 8, 2),
        (quantity("1 g"), quantity("10 N/m"), quantity("1 m"), 8, 4),
    ],
    within=exact("1e-3"),
)
def standing_wave_frequency(mass_, stiffness, spacing, atoms, mode):
    """The frequency of one standing wave on a ring of atoms, from the dispersion of a chain.

    Following every atom is the raw way. The dispersion gives the same number in one line.
    """
    return chain_frequency(mass_, stiffness, spacing, 2 * pi * mode / (atoms * spacing))


def _follow_a_band_edge(light, heavy, stiffness, edge):
    """Make a ring of eight alternating atoms swing as one pure wave, and follow it.

    `edge` is 0 where only heavy atoms swing, 1 where only light ones do, and 2 where all do
    with the centre of mass at rest.
    """
    bond, a = quantity("1 m"), quantity("0.1 m")
    masses = [light, heavy] * 4
    if edge == 0:
        shifts = [0 * a if i % 2 == 0 else a * (-1) ** (i // 2) for i in range(8)]
    elif edge == 1:
        shifts = [a * (-1) ** (i // 2) if i % 2 == 0 else 0 * a for i in range(8)]
    else:
        shifts = [a * heavy / light if i % 2 == 0 else -a for i in range(8)]
    return _swing_of_a_ring(masses, stiffness, bond, shifts)


@reduction(
    of=_follow_a_band_edge,
    tried=[
        (quantity("1 g"), quantity("4 g"), quantity("10 N/m"), 0),
        (quantity("1 g"), quantity("4 g"), quantity("10 N/m"), 1),
        (quantity("1 g"), quantity("4 g"), quantity("10 N/m"), 2),
        (quantity("3 g"), quantity("5 g"), quantity("2 N/m"), 1),
    ],
    within=exact("1e-3"),
)
def band_edge(light, heavy, stiffness, edge):
    """The three special frequencies of two kinds of atoms, from the formula for two branches.

    Edge 0 is the top of the acoustic branch, edge 1 the bottom of the optical branch, and
    edge 2 the top of the optical branch, where a swing is as in a molecule of two atoms.
    """
    cell = quantity("2 m")
    if edge == 2:
        return diatomic_frequency(light, heavy, stiffness, cell, 0 * pi / cell, True)
    return diatomic_frequency(light, heavy, stiffness, cell, pi / cell, edge == 1)


# Heat held by waves.


def _debye_integral(x):
    """The integral of t^4 e^t / (e^t - 1)^2 from 0 to x, by Simpson's rule, 8 steps per unit.

    Beyond 60 the integrand is below 1e-20 a unit, so the integral stops there.
    """
    top = x if x < 60 else exact(60)
    count = 2 * max(8, int(8 * top.value / 1) // 2 + 1)
    width = top / count
    total = exact(0)
    for i in range(1, count + 1):
        t = i * width
        weight = 1 if i == count else (4 if i % 2 else 2)
        total += weight * t**4 * exp(t) / (exp(t) - 1) ** 2
    return total * width / 3


def debye_heat_capacity(temperature, debye_temperature):
    """The heat capacity of a mole of atoms in a solid, with all its waves up to a cutoff (Debye).

    Sound waves of every length add quanta, up to the shortest that the atoms allow, which sets
    the Debye temperature. Its coefficient is 9R, from three directions of swing.
    """
    ratio = debye_temperature / temperature
    return 9 * _R / ratio**3 * _debye_integral(ratio)


def mean_speed_of_sound(along, across):
    """The speed that stands for one push along and two across, as Debye averaged them.

    It is the cube root of 3 over (1 / along^3 + 2 / across^3).
    """
    unit = quantity("1 m/s")
    return exp(log(3 / (unit**3 / along**3 + 2 * unit**3 / across**3)) / 3) * unit


def debye_temperature(speed, atoms_per_volume):
    """The temperature at which the shortest wave that atoms allow takes up a quantum."""
    wave = exp(log(6 * pi**2 * atoms_per_volume * quantity("1 m^3")) / 3) / quantity("1 m")
    return _hbar * speed * wave / _k


def _lattice_temperature(mass_, stiffness, spacing):
    """The Debye temperature of a cubic crystal of atoms on springs."""
    return debye_temperature(chain_speed_of_sound(mass_, stiffness, spacing), 1 / (spacing**3))


def _add_up_the_waves(mass_, stiffness, spacing, temperature):
    """Add up the quanta of every standing wave of a cubic crystal of 8 atoms a side.

    Each wave has the frequency of a chain, with the squares added over three directions, and
    swings in three ways. It gives the heat capacity of a mole of atoms.
    """
    size = 8
    total = exact(0)
    for i in range(size // 2 + 1):
        for j in range(size // 2 + 1):
            for l in range(size // 2 + 1):
                if i == j == l == 0:
                    continue
                count = 1
                for q in (i, j, l):
                    count *= 1 if q in (0, size // 2) else 2
                omega = sqrt(
                    sum(
                        chain_frequency(mass_, stiffness, spacing, 2 * pi * q / (size * spacing))
                        ** 2
                        for q in (i, j, l)
                    )
                )
                x = _hbar * omega / (_k * temperature)
                total += count * x**2 * exp(x) / (exp(x) - 1) ** 2
    return 3 * _R * total / size**3


def _warm(mass_, stiffness, spacing, temperature):
    """The temperature is at least half the Debye temperature of the crystal."""
    return temperature * 2 >= _lattice_temperature(mass_, stiffness, spacing)


@reduction(
    of=_add_up_the_waves,
    when=_warm,
    tried=[
        (
            quantity("63.5 g/mol") / _avogadro,
            quantity("14 N/m"),
            quantity("255 pm"),
            quantity("172 K"),
        ),
        (
            quantity("63.5 g/mol") / _avogadro,
            quantity("14 N/m"),
            quantity("255 pm"),
            quantity("350 K"),
        ),
        (
            quantity("63.5 g/mol") / _avogadro,
            quantity("14 N/m"),
            quantity("255 pm"),
            quantity("700 K"),
        ),
    ],
    within=exact("0.07"),
)
def crystal_heat_capacity(mass_, stiffness, spacing, temperature):
    """The heat capacity of a cubic crystal of atoms on springs, from Debye's formula.

    The Debye temperature follows from the speed of sound and the density. Debye cuts off the
    waves at a sphere in place of the cube of the real ones. That is off by 6% at half the
    Debye temperature and by less than 2% above it.
    """
    return debye_heat_capacity(temperature, _lattice_temperature(mass_, stiffness, spacing))
