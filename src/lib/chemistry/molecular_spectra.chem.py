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
co_stretch = measured("6.12147(1)e-6 cm^-1", _CO)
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
    """The line from J to J + 1 lies at 2 B (J + 1) less 4 D (J + 1)^3, to a millionth."""
    expected = 2 * constant * (j + 1) - 4 * stretch * (j + 1) ** 3
    return abs(line - expected) < expected / 10**6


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
    within=exact("0.06"),
)
def strongest_line(constant, temperature):
    """The likeliest J is where more states (2J + 1) balance a falling weight: sqrt(kT / 2hcB) - 1/2.

    Approximate: to 6%, since J is whole and the formula gives a real number.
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
    """The level is we (v + 1/2), to within twice the anharmonic term, which grows with v."""
    return abs(level - wave * (v + exact("1/2"))) < 2 * anharmonic * (v + exact("1/2")) ** 2


@law
def isotopes_scale_with_mass(wave_a, turn_a, mu_a, wave_b, turn_b, mu_b):
    """With one electron cloud, the swing goes as 1 / sqrt(mu) and the turn as 1 / mu (to 0.1%)."""
    swing, turn = sqrt(mu_a / mu_b), mu_a / mu_b
    return abs(wave_b / wave_a - swing) < swing / 1000 and abs(turn_b / turn_a - turn) < turn / 1000


def shift_in_ppm(frequency, reference):
    """How far a frequency is from the reference, as a share in millionths."""
    return (frequency - reference) / reference * 10**6


@law
def shift_follows_shielding(shift, shielded, bare):
    """Electrons shield a nucleus, so it feels (1 - s) of the field: the shift is (s0 - s) / (1 - s0)."""
    return agrees(shift, (bare - shielded) / (1 - bare) * 10**6)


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


# --- Theorems.

_mu_co = reduced_mass(atom_mass(_CARBON), atom_mass(_OXYGEN))
_mu_hcl = reduced_mass(atom_mass(_HYDROGEN), atom_mass(_CHLORINE))
_mu_dcl = reduced_mass(atom_mass(_DEUTERIUM), atom_mass(_CHLORINE))
_B0 = level_constant(co_turn, co_turn_loss)
_hcl_B0 = level_constant(hcl_turn, hcl_turn_loss)
_hcl_B1 = level_constant(hcl_turn, hcl_turn_loss, 1)


@theorem
def carbon_monoxide_turns_at_the_measured_microwave_lines():
    """The four measured lines, J = 1-0 to 4-3, are 2 B (J + 1) less the stretch, to a millionth."""
    return all(
        rotation_lines_are_two_b_apart(line / _c, _B0, co_stretch, j)
        for j, line in enumerate(co_lines)
    )


@theorem
def leaving_out_the_stretch_or_a_factor_of_two_is_caught():
    """Without 4 D (J + 1)^3 the first line is 6 parts per million off; B alone is off by half."""
    line = co_lines[0] / _c
    return not rotation_lines_are_two_b_apart(line, _B0, 0 * co_stretch, 0) and (
        not rotation_lines_are_two_b_apart(line, _B0 / 2, co_stretch, 0)
    )


@theorem
def the_turn_of_carbon_monoxide_gives_its_bond_length():
    """The length from B is 112.8323 pm. The table's length was worked out from B, so this checks
    the masses and constants and not the molecule."""
    return agrees(length_from_constant(_mu_co, co_turn), co_length)


@theorem
def hydrogen_and_deuterium_chloride_have_one_bond_length():
    """Two measured constants give lengths within 0.003% of each other, so the electrons decide."""
    one = length_from_constant(_mu_hcl, hcl_turn)
    other = length_from_constant(_mu_dcl, dcl_turn)
    return abs(one - other) < one / 10**4


@theorem
def heavier_hydrogen_swings_and_turns_slower_as_mass_says():
    """DCl against HCl: the swing is 0.71722 as large, and the turn 0.51436 as large."""
    args = hcl_swing, hcl_turn, _mu_hcl, dcl_swing, dcl_turn, _mu_dcl
    swapped = dcl_swing, dcl_turn, _mu_dcl, hcl_swing, hcl_turn, _mu_hcl
    return isotopes_scale_with_mass(*args) and isotopes_scale_with_mass(*swapped)


@theorem
def the_scaling_refuses_the_wrong_powers():
    """A turn that went as 1 / sqrt(mu), or a swing as 1 / mu, would not fit."""
    return not isotopes_scale_with_mass(
        hcl_swing, hcl_turn, _mu_hcl, dcl_swing * _mu_dcl / _mu_hcl, dcl_turn, _mu_dcl
    ) and not isotopes_scale_with_mass(
        hcl_swing, hcl_turn, _mu_hcl, dcl_swing, hcl_turn * sqrt(_mu_hcl / _mu_dcl), _mu_dcl
    )


@theorem
def a_photon_joins_turn_levels_that_differ_by_one():
    """The rule for J = 0 to 5 comes from adding spin 1 to J, with parity, in angular_momentum."""
    return all(
        infrared_allowed(1, j, j2) == (abs(j - j2) == 1) for j in range(6) for j2 in range(6)
    )


@theorem
def a_molecule_without_a_dipole_takes_in_no_pure_turn_or_swing():
    """Nitrogen has no dipole moment, so no line, but its turn still shifts scattered light by two."""
    return not infrared_allowed(0, 0, 1) and raman_allowed(0, 2) and not raman_allowed(0, 1)


@theorem
def scattered_light_shifts_by_two_steps_of_turn():
    """Raman: J to J + 2 and J + 2 to J, never J + 1 and never an unshifted one (that is Rayleigh)."""
    return all(raman_allowed(j, j2) == (abs(j - j2) == 2) for j in range(6) for j2 in range(6))


@theorem
def raman_stokes_shifts_are_b_times_four_j_plus_six():
    """From the levels: J = 0 gives 6 B, and each next line is 4 B further."""
    return all(
        raman_stokes_shift(rotor_level(_B0, 0 * _B0, j + 2) - rotor_level(_B0, 0 * _B0, j), _B0, j)
        for j in range(8)
    ) and not raman_stokes_shift(4 * _B0, _B0, 0)


@theorem
def hydrogen_chloride_lacks_a_line_in_the_middle_of_its_band():
    """The band origin is we - 2 wexe. R(0) and P(1) lie 41 waves per centimetre apart."""
    origin = hcl_swing - 2 * hcl_anharmonic
    r_zero, p_one = band_lines(origin, _hcl_B1, _hcl_B0, 0)
    gap = r_zero - p_one
    return (
        band_has_no_middle_line(origin, r_zero, p_one, _hcl_B1, _hcl_B0)
        and exact("40") * _per_cm < gap < exact("42") * _per_cm
        and not band_has_no_middle_line(origin, r_zero, p_one + _per_cm, _hcl_B1, _hcl_B0)
    )


@theorem
def carbon_monoxide_is_strongest_at_seven_and_hydrogen_chloride_at_three():
    """Room temperature, from raw Boltzmann weights of 61 levels; the formula says 6.8 and 2.6."""
    room = quantity("300 K")
    co, hcl = strongest_line(_B0, room), strongest_line(_hcl_B0, room)
    return (
        strongest_line.raw(_B0, room) == 7
        and strongest_line.raw(_hcl_B0, room) == 3
        and exact("6.5") < co < exact("7.2")
        and exact("2.4") < hcl < exact("3")
    )


@theorem
def the_strongest_line_formula_refuses_cold_gas():
    """At 100 K only a few levels are filled, and the formula is 30% off, so it is not offered."""
    cold = quantity("100 K")
    return not strongest_line.applies(_hcl_B0, cold) and strongest_line.gap(_hcl_B0, cold) > exact(
        "0.2"
    )


@theorem
def the_morse_curve_gets_carbon_monoxide_to_two_percent_and_hydrogen_chloride_to_fourteen():
    """Dissociation from we and wexe, against heats of formation. The Morse curve is too deep for
    HCl by 14%, because H-X bonds are not Morse curves far from their minimum."""
    co = morse_dissociation(co_swing, co_anharmonic) / co_dissociation
    hcl = morse_dissociation(hcl_swing, hcl_anharmonic) / hcl_dissociation
    return exact("0.97") < co < exact("0.98") and exact("1.13") < hcl < exact("1.15")


@theorem
def levels_are_harmonic_only_near_the_bottom():
    """CO and HCl in the lowest level, where the law applies; HCl higher up it is refused."""
    low = swing_level(co_swing, co_anharmonic, 0)
    high = swing_level(hcl_swing, hcl_anharmonic, 2)
    return (
        swing_is_harmonic(low, co_swing, co_anharmonic, 0)
        and not swing_is_harmonic(2 * low, co_swing, co_anharmonic, 0)
        and not swing_is_harmonic.applies(high, hcl_swing, hcl_anharmonic, 2)
    )


@theorem
def a_swing_is_a_spring_with_the_stiffness_that_the_wavenumber_gives():
    """CO: k = mu (2 pi c we)^2 is about 1900 N/m, and oscillations then gives the same wavenumber."""
    stiffness = _mu_co * (2 * pi * _c * co_swing) ** 2
    period = _oscillations.vibration_period(atom_mass(_CARBON), atom_mass(_OXYGEN), stiffness)
    return agrees(period * _c * co_swing, 1) and quantity("1800 N/m") < stiffness < quantity(
        "2000 N/m"
    )


@theorem
def a_bond_made_of_two_sizes_is_close_to_the_turn_of_carbon_monoxide():
    """moving_nuclei adds the sizes of C and O in a triple bond: 113 pm, which is 0.15% long."""
    guess = _nuclei.bond_length(C, O, 3)
    return abs(guess - co_length) < co_length / 100


@theorem
def shifts_are_shares_that_stay_the_same_in_a_bigger_magnet():
    """Each proton is shielded by its own electrons. The offset in hertz doubles with the field.

    The magnets are 4.7 T and 9.4 T, where protons turn near 200 and 400 MHz (magnetic_moments).
    """
    reference, offsets = exact("1/100000"), []
    for tesla, megahertz in (("4.7 T", "200 MHz"), ("9.4 T", "400 MHz")):
        field = quantity(tesla)
        base = _moments.resonance(_moments.proton_g, _moments.nuclear_magneton, field)
        if not abs(base - quantity(megahertz)) < quantity("1 MHz"):
            return False
        base, found = quantity(megahertz), []
        for shift in shifts.values():
            shielded = reference - shift.value * (1 - reference) / 10**6
            found.append(agrees(shift_in_ppm(base * (1 - shielded), base * (1 - reference)), shift))
            found.append(shift_follows_shielding(shift, shielded, reference))
        if not all(found):
            return False
        offsets.append(base * (reference - shifts["chloroform"].value * (1 - reference) / 10**6))
    return agrees(offsets[1] / offsets[0], 2)


@theorem
def a_wrong_sign_or_a_wrong_share_is_refused():
    """Chloroform seen as shielded rather than bare, or as 7.26 percent, fails the law."""
    reference = exact("1/100000")
    shift = shifts["chloroform"]
    shielded = reference - shift.value * (1 - reference) / 10**6
    return not shift_follows_shielding(-shift, shielded, reference) and (
        not shift_follows_shielding(shift * 10**4, shielded, reference)
    )


@theorem
def nuclei_next_to_electronegative_atoms_are_shifted_downfield():
    """Measured protons: ring and chloro-carbons high, methyl and ring hydrogens of alkanes low."""
    s = shifts
    return (
        s["benzene"] > s["chloroform"] > s["dichloromethane"] > s["methanol"]
        and s["methanol"] > s["acetone"] > s["cyclohexane"]
    )


@theorem
def a_decade_of_absorbance_takes_nine_tenths_of_the_light():
    """Absorbance 1 leaves a tenth, and twice the path leaves a hundredth. This is arithmetic."""
    eps, c1, cell = quantity("200 L mol^-1 cm^-1"), quantity("0.005 mol/L"), quantity("1 cm")
    one = beer_lambert(eps, c1, cell)
    strong = quantity("0.05 mol/L")
    return (
        agrees(one, exact("1/10"))
        and agrees(beer_lambert(eps, c1, 2 * cell), one**2)
        and light_fades_by_tens(one, eps, c1, cell)
        and not light_fades_by_tens(exp(-exact(1)), eps, c1, cell)
        and not light_fades_by_tens.applies(one, eps / 10, strong, cell)
    )
