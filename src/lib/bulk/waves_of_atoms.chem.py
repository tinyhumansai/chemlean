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
    phase = abs(wavenumber) * spacing
    return phase < pi or agrees(phase, pi)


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
        for wrap in (0 * ring, ring, -ring):
            away = other.place[0] - one.place[0] + wrap
            if abs(away) < bond * 3 / 2:
                return [stiffness * (away - bond if away > 0 * away else away + bond)]
        return [0 * stiffness * bond]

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
    return mode >= 1 and 2 * mode <= atoms


@reduction(
    of=_follow_a_standing_wave,
    when=_whole_waves,
    tried=[
        (quantity("1 g"), quantity("10 N/m"), quantity("1 m"), 8, 1),
        (quantity("4 g"), quantity("3 N/m"), quantity("2 m"), 8, 2),
        (quantity("1 g"), quantity("10 N/m"), quantity("1 m"), 8, 4),
    ],
    within=exact("2e-4"),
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
    bond, a = quantity("1 m"), quantity("0.01 m")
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
    within=exact("1e-4"),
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
            for m in range(size // 2 + 1):
                if i == j == m == 0:
                    continue
                count = 1
                for q in (i, j, m):
                    count *= 1 if q in (0, size // 2) else 2
                omega = sqrt(
                    sum(
                        chain_frequency(mass_, stiffness, spacing, 2 * pi * q / (size * spacing))
                        ** 2
                        for q in (i, j, m)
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
    within=exact("0.065"),
)
def crystal_heat_capacity(mass_, stiffness, spacing, temperature):
    """The heat capacity of a cubic crystal of atoms on springs, from Debye's formula.

    The Debye temperature follows from the speed of sound and the density. Debye cuts off the
    waves at a sphere in place of the cube of the real ones. That is off by 6% at half the
    Debye temperature and by less than 2% above it.
    """
    return debye_heat_capacity(temperature, _lattice_temperature(mass_, stiffness, spacing))


def cold_heat_capacity(temperature, debye_temperature_):
    """The heat capacity of a mole of atoms in a solid far below its Debye temperature.

    It grows as the cube of the temperature: 12 pi^4 R / 5 times (T / Debye temperature)^3.
    """
    return 12 * pi**4 * _R / 5 * (temperature / debye_temperature_) ** 3


def _very_cold(capacity, temperature, debye_temperature_):
    """The temperature is below a fortieth of the Debye temperature."""
    return temperature * 40 < debye_temperature_


@law(when=_very_cold)
def cold_solid(capacity, temperature, debye_temperature_):
    """Far below its Debye temperature, an insulating solid holds heat as the cube of T.

    Only long sound waves take up energy then. Approximate: measured diamond lies 2% to 7%
    above it between 20 K and 50 K. Metals add the heat of their electrons, which is not here.
    """
    return abs(capacity / cold_heat_capacity(temperature, debye_temperature_) - 1) < exact("0.08")


def _not_too_cold(capacity, temperature, debye_temperature_):
    """The temperature is at least a quarter of the Debye temperature."""
    return temperature * 4 >= debye_temperature_


@law(when=_not_too_cold)
def debye(capacity, temperature, debye_temperature_):
    """Debye's curve gives the heat capacity of a simple solid, from one number.

    Approximate: to 10% for copper and aluminium from 100 K up. Below a quarter of the Debye
    temperature real solids hold more heat than the curve, by 11% to 28% in the cases here.
    It is for the heat at constant volume; at constant pressure solids hold up to 5% more.
    """
    return abs(capacity / debye_heat_capacity(temperature, debye_temperature_) - 1) < exact("0.1")


def gruneisen_parameter(expansion, bulk_modulus, volume, heat):
    """How strongly the frequencies of a solid fall as it expands, from how it expands.

    `expansion` is the linear coefficient, `volume` and `heat` are per mole, at constant volume.
    A chain of symmetric springs has 0, because its waves do not care how far apart atoms are.
    """
    return 3 * expansion * bulk_modulus * volume / heat


def _follow_a_lopsided_bond(mass_, stiffness, cubic, release):
    """Two atoms joined by a bond that pushes back harder than it pulls, followed for a half swing.

    The energy of the bond is half the stiffness times the stretch squared, less a third of
    `cubic` times the stretch cubed. The atoms start still, `release` beyond their rest length,
    and the answer is the stretch averaged over time between the two turning points. A swing
    is the same on the way back, so a half swing is enough.
    """
    bond = quantity("1 m")
    pair = [
        _bodies.body(mass_, (0 * bond,), (quantity("0 m/s"),)),
        _bodies.body(mass_, (bond + release,), (quantity("0 m/s"),)),
    ]

    def pull(one, other):
        stretch = other.place[0] - one.place[0] - bond
        return [stiffness * stretch - cubic * stretch**2]

    step = sqrt(mass_ / (2 * stiffness)) / 150
    path = _bodies.follow(pair, pull, step)
    before, speed_before, total = release, quantity("0 m/s"), quantity("0 m s")
    for passed, (one, other) in enumerate(path, start=1):
        stretch = other.place[0] - one.place[0] - bond
        speed = other.velocity[0] - one.velocity[0]
        if speed >= 0 * speed:
            turn = -speed_before / (speed - speed_before) * step
            total += (before + before + speed_before * turn / 2) / 2 * turn
            return total / ((passed - 1) * step + turn)
        total += (before + stretch) / 2 * step
        before, speed_before = stretch, speed


def _gentle(mass_, stiffness, cubic, release):
    """The lopsided part of the pull at the release point is under a tenth of the spring's."""
    return cubic * release * 10 <= stiffness


@reduction(
    of=_follow_a_lopsided_bond,
    when=_gentle,
    tried=[
        (quantity("1 g"), quantity("10 N/m"), quantity("1 N/m^2"), quantity("0.2 m")),
        (quantity("1 g"), quantity("10 N/m"), quantity("5 N/m^2"), quantity("0.15 m")),
        (quantity("2 g"), quantity("3 N/m"), quantity("2 N/m^2"), quantity("0.14 m")),
    ],
    within=exact("0.015"),
)
def lopsided_stretch(mass_, stiffness, cubic, release):
    """A bond that is not symmetric lengthens on average, in proportion to its energy.

    The average stretch is `cubic` times the energy over the stiffness squared. A symmetric bond
    swings equally to both sides and does not lengthen. This is where thermal expansion starts:
    the warmer a solid, the more energy each bond holds. Approximate: 1% low at the edge of the
    range, and 8% low when the lopsided pull is a third of the spring's.
    """
    energy = stiffness * release**2 / 2 - cubic * release**3 / 3
    return cubic * energy / stiffness**2


# Numbers from tables, and what they say.

_room = quantity("300 K")
_diamond = quantity("2230 K")  # Wikipedia, "Debye model", table of Debye temperatures (Kittel).
_cu_debye, _al_debye = quantity("343 K"), quantity("428 K")  # the same table
_NBS = "Corruccini and Gniewek, NBS Monograph 21 (1960), table 4"


def _molar(cp, element):
    """A heat capacity per gram, as measured, made molar."""
    return quantity(cp) * _matter.molar_mass(element)


@theorem
def a_swing_of_a_ring_follows_the_dispersion_curve():
    """Waves of 1, 2, and 4 out of 8 atoms, followed in time, sit on the curve (first zone)."""
    spacing, mass_, stiffness, atoms = quantity("1 m"), quantity("1 g"), quantity("10 N/m"), 8
    return all(
        dispersion(
            standing_wave_frequency(mass_, stiffness, spacing, atoms, n),
            mass_,
            stiffness,
            spacing,
            2 * pi * n / (atoms * spacing),
        )
        for n in (1, 2, 4)
    )


@theorem
def the_curve_is_not_a_straight_line_and_has_a_top():
    """At the zone edge a straight line would give pi over 2 times too much."""
    mass_, stiffness, spacing = quantity("1 g"), quantity("10 N/m"), quantity("1 m")
    edge = pi / spacing
    top = chain_frequency(mass_, stiffness, spacing, edge)
    line = chain_speed_of_sound(mass_, stiffness, spacing) * edge
    return (
        not dispersion(line, mass_, stiffness, spacing, edge)
        and abs(line / top - pi / 2) < exact("1e-9")
        and not dispersion.applies(top, mass_, stiffness, spacing, 2 * edge)
    )


@theorem
def long_waves_travel_at_the_speed_of_sound():
    mass_, stiffness, spacing = quantity("1 g"), quantity("10 N/m"), quantity("1 m")
    speed = chain_speed_of_sound(mass_, stiffness, spacing)
    k = exact("0.05") / spacing
    frequency = chain_frequency(mass_, stiffness, spacing, k)
    return (
        sound_speed(frequency, k, speed, spacing)
        and not sound_speed(frequency, k, speed * exact("1.01"), spacing)
        and not sound_speed.applies(frequency, 5 * k, speed, spacing)
    )


@theorem
def two_kinds_of_atoms_leave_a_gap():
    """The edges come from following 8 atoms in time, and they are 1 g and 4 g on 10 N/m."""
    light, heavy, stiffness = quantity("1 g"), quantity("4 g"), quantity("10 N/m")
    below = band_edge(light, heavy, stiffness, 0)
    above = band_edge(light, heavy, stiffness, 1)
    return (
        gap_between_branches(below, above, light, heavy, stiffness)
        and not gap_between_branches(above, below, light, heavy, stiffness)
        and not gap_between_branches.applies(below, below, light, light, stiffness)
        and band_edge(light, heavy, stiffness, 2) > above
    )


@theorem
def the_top_of_the_optical_branch_is_a_molecule_swinging():
    """With nothing but a swing of light against heavy, each bond is a spring of 2 K."""
    light, heavy, stiffness = quantity("1 g"), quantity("4 g"), quantity("10 N/m")
    period = _oscillations.vibration_period(light, heavy, 2 * stiffness)
    return agrees(2 * pi / period, band_edge(light, heavy, stiffness, 2))


@theorem
def the_zone_edge_of_equal_atoms_is_a_swing_against_two_springs():
    mass_, stiffness, spacing = quantity("1 g"), quantity("10 N/m"), quantity("1 m")
    period = _oscillations.vibration_period(mass_, mass_, 2 * stiffness)
    return agrees(2 * pi / period, chain_frequency(mass_, stiffness, spacing, pi / spacing))


@theorem
def sound_speeds_give_the_debye_temperature_of_copper():
    """Polycrystal copper, density 8924 kg/m3, 4664(32) m/s along and 2356(6) m/s across.

    Wikipedia, "Speed of sound", table of longitudinal and shear speeds. The Debye temperature
    is 343 K, from heat capacity (Wikipedia, "Debye model"), so the two do not share data.
    The sound gives 345 K. The table gives its spreads without saying what they are, and
    they are taken as standard uncertainties here.
    """
    along = measured("4664(32) m/s", "Wikipedia, Speed of sound, copper")
    across = measured("2356(6) m/s", "Wikipedia, Speed of sound, copper")
    atoms = quantity("8924 kg m^-3") * _avogadro / _matter.molar_mass(Cu)
    found = debye_temperature(mean_speed_of_sound(along, across), atoms)
    return abs(found - _cu_debye) < _cu_debye * exact("0.02")


@theorem
def sound_speeds_give_aluminium_a_debye_temperature_5_percent_low():
    """Aluminium 1100, density 2693 kg/m3, 6313(32) m/s along and 3115(3) m/s across.

    Wikipedia, "Speed of sound". It is a 99% alloy in many crystals, which may be why the sound
    gives 408 K, and the heat capacity 428 K. The gap is 4.7%, and a 3% bound would fail.
    """
    along = measured("6313(32) m/s", "Wikipedia, Speed of sound, aluminium 1100")
    across = measured("3115(3) m/s", "Wikipedia, Speed of sound, aluminium 1100")
    atoms = quantity("2693 kg m^-3") * _avogadro / _matter.molar_mass(Al)
    found = debye_temperature(mean_speed_of_sound(along, across), atoms)
    return abs(found - _al_debye) < _al_debye * exact("0.06") and not abs(found - _al_debye) < (
        _al_debye * exact("0.03")
    )


@theorem
def debye_holds_for_copper_and_aluminium_from_100_K_up():
    """Measured specific heats in J/(g K), from NBS Monograph 21, table 4 (a 1960 compilation).

    Copper: 0.254 at 100 K, 0.356 at 200 K, 0.386 at 300 K. Aluminium: 0.481 at 100 K, 0.797 at
    200 K, 0.902 at 300 K. These are at constant pressure, 3% above constant volume for copper.
    """
    copper = [("0.254", "100 K"), ("0.356", "200 K"), ("0.386", "300 K")]
    aluminium = [("0.797", "200 K"), ("0.902", "300 K")]
    return all(
        debye(_molar(f"{c} J g^-1 K^-1", Cu), quantity(t), _cu_debye) for c, t in copper
    ) and all(debye(_molar(f"{c} J g^-1 K^-1", Al), quantity(t), _al_debye) for c, t in aluminium)


@theorem
def debye_is_refused_when_it_is_cold_and_wrong_by_a_tenth_there():
    """Aluminium at 100 K (0.481 J/(g K), NBS) and copper at 50 K (0.099) are below a quarter."""
    hundred, fifty = quantity("100 K"), quantity("50 K")
    cold_al, cold_cu = _molar("0.481 J g^-1 K^-1", Al), _molar("0.099 J g^-1 K^-1", Cu)
    model_al = debye_heat_capacity(hundred, _al_debye)
    model_cu = debye_heat_capacity(fifty, _cu_debye)
    return (
        not debye.applies(cold_al, hundred, _al_debye)
        and not debye.applies(cold_cu, fifty, _cu_debye)
        and cold_al / model_al > exact("1.1")
        and cold_cu / model_cu > exact("1.2")
    )


@theorem
def debye_with_the_wrong_temperature_fails():
    capacity = _molar("0.356 J g^-1 K^-1", Cu)
    return not debye(capacity, quantity("200 K"), 2 * _cu_debye) and not debye(
        capacity, quantity("200 K"), _cu_debye / 2
    )


@theorem
def cold_diamond_holds_heat_as_the_cube_of_temperature():
    """Measured specific heat of diamond in J/(g K), NBS Monograph 21, table 4.

    20 K: 0.000 122. 30 K: 0.000 404. 40 K: 0.000 979. 50 K: 0.001 95. Their source fitted
    2200 K, and the Debye temperature used here is the table 2230 K from Wikipedia, "Debye model".
    """
    data = [("20 K", "0.000122"), ("30 K", "0.000404"), ("40 K", "0.000979"), ("50 K", "0.00195")]
    return all(
        cold_solid(_molar(f"{c} J g^-1 K^-1", C), quantity(t), _diamond) for t, c in data
    ) and not cold_solid(_molar("0.00195 J g^-1 K^-1", C) / 2, quantity("50 K"), _diamond)


@theorem
def diamond_leaves_the_cube_law_by_100_K():
    """Measured 0.0204 J/(g K) at 100 K (NBS). The curve with 2230 K holds a quarter less."""
    capacity = _molar("0.0204 J g^-1 K^-1", C)
    hundred = quantity("100 K")
    return (
        not cold_solid.applies(capacity, hundred, _diamond)
        and capacity / cold_heat_capacity(hundred, _diamond) > exact("1.3")
        and capacity / debye_heat_capacity(hundred, _diamond) > exact("1.3")
    )


@theorem
def a_room_is_cold_for_diamond_and_einstein_does_better():
    """Measured 0.518 J/(g K) at 300 K (NBS). Debye gives 4.1 J/(mol K), a third too little.

    Einstein with 1310 K (from `solids`) gives 6.2. Diamond has stiff bonds and two atoms per
    cell, and its high-frequency swings are better told by one frequency.
    """
    capacity = _molar("0.518 J g^-1 K^-1", C)
    debye_value = debye_heat_capacity(_room, _diamond)
    einstein = _solids.heat_capacity(_room, quantity("1310 K"))
    return (
        not debye.applies(capacity, _room, _diamond)
        and debye_value / capacity < exact("0.7")
        and abs(einstein / capacity - 1) < exact("0.03")
    )


@theorem
def the_debye_curve_reaches_both_limits():
    """The cube law at a fiftieth of the Debye temperature, and 3R at 20 times it."""
    theta = quantity("300 K")
    cold = debye_heat_capacity(theta / 50, theta) / cold_heat_capacity(theta / 50, theta)
    warm = debye_heat_capacity(20 * theta, theta) / (3 * _R)
    whole = _debye_integral(exact(60)) / (4 * pi**4 / 15)
    return (
        abs(cold - 1) < exact("1e-5")
        and abs(warm - 1) < exact("5e-4")
        and abs(whole - 1) < exact("1e-6")
        and cold_solid.applies(cold_heat_capacity(theta / 50, theta), theta / 50, theta)
        and not cold_solid.applies(_R, theta / 10, theta)
    )


@theorem
def a_symmetric_bond_does_not_expand_and_a_lopsided_one_does():
    """Gruneisen's parameter for copper and aluminium is about 2, from measurements.

    Expansion 17 and 23.1 per million per K (Wikipedia, "Thermal expansion"), bulk modulus
    140 and 76 GPa (Wikipedia, "Elastic properties of the elements"), heat at constant volume
    taken as the Debye value at 300 K, and the volume from the density. It is derived from the
    expansion, so it shows only the size of the effect: a symmetric chain gives 0.
    """
    cu = gruneisen_parameter(
        quantity("17e-6 K^-1"),
        quantity("140 GPa"),
        _matter.molar_mass(Cu) / quantity("8960 kg m^-3"),
        debye_heat_capacity(_room, _cu_debye),
    )
    al = gruneisen_parameter(
        quantity("23.1e-6 K^-1"),
        quantity("76 GPa"),
        _matter.molar_mass(Al) / quantity("2699 kg m^-3"),
        debye_heat_capacity(_room, _al_debye),
    )
    mass_, stiffness = quantity("1 g"), quantity("10 N/m")
    flat = lopsided_stretch(mass_, stiffness, quantity("0 N/m^2"), quantity("0.1 m"))
    bent = lopsided_stretch(mass_, stiffness, quantity("2 N/m^2"), quantity("0.1 m"))
    return (
        exact("1.5") < cu < exact("2.5")
        and exact("1.5") < al < exact("2.5")
        and flat == 0 * flat
        and bent > quantity("1e-4 m")
        and not lopsided_stretch.applies(mass_, stiffness, quantity("50 N/m^2"), quantity("0.1 m"))
    )
