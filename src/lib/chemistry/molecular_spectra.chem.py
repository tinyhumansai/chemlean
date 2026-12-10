"""How small molecules turn and swing, and what that says about light that they take in.

A diatomic molecule turns as a rigid rotor and swings along its bond, and each has levels that
light can join. The levels set where the lines are: rotational lines, the two branches of a
swing-and-turn band with a gap in the middle, which line is strongest at a temperature, the shift
of lines when an atom is replaced by an isotope, and where a Morse curve says the bond breaks.
Selection rules come from `angular_momentum`, swings from `oscillations`, and the shift of a
proton in a magnet from `magnetic_moments`.

Wavenumbers are in waves per length, as spectroscopists write them. The constants of CO, HCl, and
DCl are measured; their bounds are an assumption (one unit in the last digit given), since the
table states none. Not covered here: Raman line strengths, colour, and the wavelengths of solutions
measured in a lab.
"""

from chemlean import *

_angular = use("angular_momentum")
_constants = use("constants")
_isotopes = use("isotopes")
_moments = use("magnetic_moments")
_nuclei = use("moving_nuclei")
_oscillations = use("oscillations")
_statistical = use("statistical_mechanics")
_h, _c, _k = _constants.planck, _constants.speed_of_light, _constants.boltzmann
_per_cm = quantity("1 cm^-1")

_CO = "Huber and Herzberg (1979), https://webbook.nist.gov/cgi/cbook.cgi?ID=C630080&Mask=1000"
_HCL = "Huber and Herzberg (1979), https://webbook.nist.gov/cgi/cbook.cgi?ID=C7647010&Mask=1000"
_DCL = "Huber and Herzberg (1979), https://webbook.nist.gov/cgi/cbook.cgi?ID=C7698057&Mask=1000"

# Constants of the ground state, in waves per centimetre: swing (we, wexe), turn (Be, ae, De).
co_swing = measured("2169.81358(1) cm^-1", _CO)
co_anharmonic = measured("13.28831(1) cm^-1", _CO)
co_turn = measured("1.93128087(1) cm^-1", _CO)
co_turn_loss = measured("0.01750441(1) cm^-1", _CO)
co_stretch = measured("6.12147e-6(1) cm^-1", _CO)
co_length = measured("1.128323(1)e-10 m", _CO)
hcl_swing = measured("2990.946(1) cm^-1", _HCL)
hcl_anharmonic = measured("52.8186(1) cm^-1", _HCL)
hcl_turn = measured("10.59341(1) cm^-1", _HCL)
hcl_turn_loss = measured("0.30718(1) cm^-1", _HCL)
dcl_swing = measured("2145.163(1) cm^-1", _DCL)
dcl_turn = measured("5.448794(1) cm^-1", _DCL)

# Energy to pull the atoms apart from the lowest level, from heats of formation at 0 K of the
# molecule and its atoms: NIST-JANAF tables, https://janaf.nist.gov/tables/C-093.txt, C-003, O-001,
# H-001, Cl-001, Cl-026. The tables give no error, so 0.5 kJ/mol is assumed.
_JANAF = "NIST-JANAF, 0 K heats of formation of the atoms and the molecule, summed"
co_dissociation = measured("1071.78(17) kJ/mol", _JANAF)
hcl_dissociation = measured("427.78(17) kJ/mol", _JANAF)

# Pure rotation lines of CO, J = 1-0 to 4-3, in MHz: JPL catalogue entry 28001, measured by
# Winnewisser et al., J. Mol. Spectrosc. 184 (1997). https://spec.jpl.nasa.gov/ftp/pub/catalog/c028001.cat
_JPL = "JPL catalogue 28001 (Winnewisser et al. 1997), https://spec.jpl.nasa.gov/ftp/pub/catalog/c028001.cat"
co_lines = [
    measured("115271.2018(5) MHz", _JPL),
    measured("230538.0000(5) MHz", _JPL),
    measured("345795.9899(5) MHz", _JPL),
    measured("461040.7682(5) MHz", _JPL),
]

# Shifts of protons in CDCl3, in ppm from tetramethylsilane (0): Fulmer et al., Organometallics 29,
# 2176 (2010), Table 1, https://chemistry.mcmaster.ca/people/faculty/emslie/Assets/Common%20Impurities%202010.pdf
_FULMER = "Fulmer et al. (2010), Table 1, CDCl3 column"
shifts = {
    "chloroform": measured("7.26(1)", _FULMER),
    "benzene": measured("7.36(1)", _FULMER),
    "dichloromethane": measured("5.30(1)", _FULMER),
    "methanol": measured("3.49(1)", _FULMER),
    "acetone": measured("2.17(1)", _FULMER),
    "cyclohexane": measured("1.43(1)", _FULMER),
}

# Atoms of the molecules above, as (element, mass number).
_CARBON, _OXYGEN, _HYDROGEN, _DEUTERIUM, _CHLORINE = (C, 12), (O, 16), (H, 1), (H, 2), (Cl, 35)


def atom_mass(atom):
    """The mass of one atom, given as (element, mass number)."""
    return _isotopes.isotope(*atom).mass


def reduced_mass(first, second):
    """The mass of a body that turns or swings alike when the two atoms are held apart."""
    return first * second / (first + second)


def rotational_constant(mu, length):
    """B, in waves per length: h / (8 pi^2 c mu r^2), for two masses held a length apart."""
    return _h / (8 * pi**2 * _c * mu * length**2)


def length_from_constant(mu, constant):
    """The bond length that a rotational constant says."""
    return sqrt(_h / (8 * pi**2 * _c * mu * constant))


def level_constant(turn, turn_loss, v=0):
    """B in the level v: the molecule is longer when it swings higher, so B falls by ae each step."""
    return turn - turn_loss * (v + exact("1/2"))


def rotor_level(constant, stretch, j):
    """The energy of turning with J, in waves per length: B J (J + 1) minus centrifugal stretch."""
    return constant * j * (j + 1) - stretch * (j * (j + 1)) ** 2


def rotation_line(constant, stretch, j):
    """Where the line from J to J + 1 lies: the gap between the two levels."""
    return rotor_level(constant, stretch, j + 1) - rotor_level(constant, stretch, j)


@law
def rotation_lines_are_two_b_apart(line, constant, stretch, j):
    """The line from J to J + 1 lies at 2 B (J + 1) less 4 D (J + 1)^3, so lines are 2 B apart."""
    return agrees(line, 2 * constant * (j + 1) - 4 * stretch * (j + 1) ** 3)


def band_lines(origin, turn_up, turn_low, j):
    """R(J) and P(J + 1) in a swing-and-turn band: the swing from v = 0 to 1 with a turn from J."""
    up = turn_up + turn_low
    gap = turn_up - turn_low
    return origin + up * (j + 1) + gap * (j + 1) ** 2, origin - up * (j + 1) + gap * (j + 1) ** 2


@law
def band_has_no_middle_line(origin, r_zero, p_one, turn_up, turn_low):
    """R(0) and P(1) lie 2 (B' + B'') apart, with the band origin between: that line is missing."""
    return agrees(r_zero - p_one, 2 * (turn_up + turn_low)) and p_one < origin < r_zero


def infrared_allowed(dipole, j, j_after):
    """A turn or swing takes in light only if the dipole moment changes, and J changes by one."""
    sign = (-1) ** j, (-1) ** j_after
    return dipole != 0 and _angular.dipole_allowed((j, 0, sign[0]), (j_after, 0, sign[1]))


def raman_allowed(j, j_after):
    """Scattering gives a shifted line if the turn changes by two, as a rank two tensor adds."""
    same_side = (-1) ** j == (-1) ** j_after
    return same_side and j_after != j and j_after in _angular.possible_totals(j, 2)


@law
def raman_stokes_shift(shift, constant, j):
    """The turn from J to J + 2 shifts scattered light by B (4 J + 6), ignoring centrifugal stretch."""
    return agrees(shift, constant * (4 * j + 6))


def _hot(constant, temperature):
    """The thermal energy is at least ten times the gap hcB, so many levels are filled."""
    return _k * temperature >= 10 * _h * _c * constant


def _fill_the_levels(constant, temperature):
    """Give each J its Boltzmann weight with 2J + 1 states, up to J = 60, and name the likeliest."""
    levels = {j: (_h * _c * rotor_level(constant, 0 * constant, j), 2 * j + 1) for j in range(61)}
    chances = _statistical.populations(levels, temperature)
    return max(chances, key=lambda j: chances[j])


@reduction(
    of=_fill_the_levels,
    when=_hot,
    tried=[
        (co_turn - co_turn_loss / 2, quantity("300 K")),
        (co_turn - co_turn_loss / 2, quantity("1000 K")),
        (hcl_turn - hcl_turn_loss / 2, quantity("1000 K")),
    ],
    within=exact("0.05"),
)
def strongest_line(constant, temperature):
    """The likeliest J is where more states (2J + 1) balance a falling weight: sqrt(kT / 2hcB) - 1/2.

    Approximate: it is a real number, and the real J is the nearest whole one.
    """
    return sqrt(_k * temperature / (2 * _h * _c * constant)) - exact("1/2")


def swing_level(wave, anharmonic, v):
    """The Morse level v, from the bottom of the well: we (v + 1/2) - wexe (v + 1/2)^2."""
    return wave * (v + exact("1/2")) - anharmonic * (v + exact("1/2")) ** 2


def well_depth(wave, anharmonic):
    """The depth of the Morse well, from the bottom: we^2 / (4 wexe)."""
    return wave**2 / (4 * anharmonic)


def morse_dissociation(wave, anharmonic):
    """The energy from the lowest level to the break, in joules per mole."""
    low = swing_level(wave, anharmonic, 0)
    return (well_depth(wave, anharmonic) - low) * _h * _c * _constants.avogadro


def _nearly_harmonic(level, wave, anharmonic, v):
    """The anharmonic term is under one percent of the swing: wexe (v + 1/2) < we / 100."""
    return anharmonic * (v + exact("1/2")) * 100 < wave


@law(when=_nearly_harmonic)
def swing_is_harmonic(level, wave, anharmonic, v):
    """The level is we (v + 1/2), to within the anharmonic term, which grows with v."""
    return abs(level - wave * (v + exact("1/2"))) <= anharmonic * (v + exact("1/2")) ** 2


@law
def isotopes_scale_with_mass(wave_a, turn_a, mu_a, wave_b, turn_b, mu_b):
    """With one electron cloud, the swing goes as 1 / sqrt(mu) and the turn as 1 / mu (to 0.2%)."""
    return agrees(wave_b / wave_a, sqrt(mu_a / mu_b), within=exact("0.002")) and agrees(
        turn_b / turn_a, mu_a / mu_b, within=exact("0.002")
    )


def shift_in_ppm(frequency, reference):
    """How far a frequency is from the reference, as a share in millionths."""
    return (frequency - reference) / reference * 10**6


@law
def shift_follows_shielding(shift, shielded, bare, field_ratio):
    """Electrons shield a nucleus, so it feels (1 - s) of the field: the shift is (s0 - s) / (1 - s0)."""
    return agrees(shift, (bare - shielded) / (1 - bare) * 10**6) and field_ratio > 0


def beer_lambert(absorptivity, concentration, length):
    """The share of light that gets through: 10 to the power of minus (e c l)."""
    return exp(-absorptivity * concentration * length * log(10))


def _dilute(share, absorptivity, concentration, length):
    """The solution holds under 0.01 mol/L, a common rule of thumb for where molecules keep apart."""
    return concentration < quantity("0.01 mol/L")


@law(when=_dilute)
def light_fades_by_tens(share, absorptivity, concentration, length):
    """Each decade of absorbance takes a tenth of the light, as the absorber adds up with length."""
    return agrees(share, beer_lambert(absorptivity, concentration, length))


# --- Theorems against measured values.

_B0 = level_constant(co_turn, co_turn_loss)


@theorem
def carbon_monoxide_turns_at_the_measured_microwave_lines():
    """J = 1-0 to 4-3, with the turn of the lowest level and the stretch of the bond."""
    return all(
        agrees(
            rotation_line(_B0 * _c, co_stretch * _c, j).to("MHz") * quantity("1 MHz"),
            line,
            within=quantity("1 MHz"),
        )
        for j, line in enumerate(co_lines)
    )
