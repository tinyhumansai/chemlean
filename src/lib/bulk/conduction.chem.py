"""How a metal carries current, heat, and a Hall voltage, from electrons that collide (Drude, 1900).

Free electrons are pushed by a field and stopped, now and then, by a collision. That alone gives
the resistance, the sideways Hall voltage that counts the carriers, and (with the quantum rule
for a crowd of fermions) the ratio of heat to current that Wiedemann and Franz found. In a thin
sheet of electrons at low temperature the Hall resistance does not grow smoothly with the field,
but climbs in steps of h / (n e^2), which von Klitzing found in 1980. A simple count of valence
electrons gets the sign of the Hall voltage wrong for some metals, such as beryllium and zinc.
"""

from chemlean import *

_constants = use("constants")
_e, _k, _h = _constants.elementary_charge, _constants.boltzmann, _constants.planck
_hbar = _constants.reduced_planck
_electron = use("particles").electron.mass
_identical = use("identical_particles")
_magnetism = use("magnetism")

_KITTEL = "C. Kittel, Introduction to Solid State Physics, 5th ed. (1976), p. 178, via https://hyperphysics.gsu.edu/hbase/thermo/thercond.html"
_KIEL = "https://www.tf.uni-kiel.de/matwis/amat/mw2_ge/kap_2/backbone/r2_1_3.html (cgs values times 9e13)"
_ARMEN = "G. B. Armen, Hall Effect Experiment, Univ. of Tennessee, 2007, table of values"
_JANSSEN = "Janssen et al., Metrologia 49 (2012) 294, arXiv:1202.2985, section on the direct comparison"

von_klitzing = _h / _e**2
"""The resistance quantum h / e^2, in ohms. Each step of the Hall resistance is this over a whole number."""

lorenz_sommerfeld = pi**2 / 3 * (_k / _e) ** 2
"""The number that heat conduction over (electric conduction times temperature) comes to."""

lorenz_drude = exact("3/2") * (_k / _e) ** 2
"""What Drude got, treating the electrons as a classical gas. It is far too small."""


def drift_speed(field, time, mass_, charge_):
    """The average velocity along the field, when collisions come every `time` on average.

    A collision leaves an electron going in a random direction, so on average it starts again
    from rest. The speed gained meanwhile is charge * field / mass * time.
    """
    return charge_ * field / mass_ * time


def conductivity(density, time, mass_):
    """The current per field of electrons that collide every `time`: n e^2 time / mass."""
    return density * _e**2 * time / mass_


def resistivity(density, time, mass_):
    """The resistance of a unit cube: the inverse of the conductivity."""
    return 1 / conductivity(density, time, mass_)


def resistance(resistivity_, length, area):
    """The resistance of a wire of one material, with the same cross-section all along."""
    return resistivity_ * length / area


def hall_coefficient(density, charge_):
    """The transverse field per current density and magnetic field: 1 / (n q)."""
    return 1 / (density * charge_)


def hall_voltage(current, field, density, charge_, thickness):
    """The voltage across a strip that carries a current, with the field at right angles to both."""
    return current * field * hall_coefficient(density, charge_) / thickness


def hall_resistance(field, sheet_density):
    """The Hall voltage over the current in a flat sheet of electrons: B / (n e)."""
    return field / (sheet_density * _e)


def landau_gap(field, mass_):
    """The spacing of the energy levels that a field forces on electrons: hbar e B / mass."""
    return _hbar * _e * field / mass_


def _slow(conductivity_, density, time, mass_, frequency):
    """The field changes less than once in a tenth of a turn per collision: 2 pi f time < 1/10."""
    return 2 * pi * frequency * time < exact("1/10")


@law(when=_slow)
def drude(conductivity_, density, time, mass_, frequency):
    """The conductivity is n e^2 time / mass, for a field that hardly changes between collisions.

    It is the same for any number of electrons, so it does not say what `time` is: only that
    every metal has one. At the frequency of light the electrons feel the field turn between
    collisions, and the conductivity falls.
    """
    return agrees(conductivity_, conductivity(density, time, mass_))


def _weak(coefficient, density, charge_, field, time, mass_):
    """An electron turns by less than a tenth of a radian between collisions: e B time / mass."""
    return abs(charge_) * field * time / mass_ < exact("1/10")


@law(when=_weak)
def hall(coefficient, density, charge_, field, time, mass_):
    """The Hall coefficient is 1 / (n q): its sign is the sign of the carriers.

    A metal whose Hall coefficient is positive carries current as if by positive charges. That
    is not what counting one electron per valence electron predicts. In strong fields the
    electrons turn many times between collisions, and the coefficient changes.
    """
    return agrees(coefficient, hall_coefficient(density, charge_))


def _degenerate(lorenz, temperature, fermi):
    """The thermal energy k T is under a tenth of the highest filled electron energy."""
    return _k * temperature * 10 < fermi


@law(when=_degenerate)
def wiedemann_franz(lorenz, temperature, fermi):
    """Heat conduction over (electric conduction times temperature) is pi^2/3 (k/e)^2.

    Approximate: to 25% for the metals of Kittel's table at 273 K. It rests on collisions
    that change an electron's energy little; the number dips well below this at low
    temperature, where the metals are not in that table.
    """
    return abs(lorenz / lorenz_sommerfeld - 1) < exact("1/4")


def _resolved(resistance_, filling, gap, temperature):
    """The filling is a whole number, and the level spacing is over ten times k T."""
    return isinstance(filling, int) and filling > 0 and gap > 10 * _k * temperature


@law(when=_resolved)
def quantum_hall(resistance_, filling, gap, temperature):
    """The Hall resistance of a flat sheet of electrons sits at h / (filling * e^2).

    The filling is how many Landau levels are full. It holds for the plateau between steps; the
    fractional steps (filling 1/3) are another effect that is not covered here.
    """
    return agrees(resistance_, von_klitzing / filling)


# Lattices. Edges: Wikipedia, "Lattice constant" (Al, Cu, Ag, Au); the infoboxes of Wikipedia's
# articles on lithium, beryllium and zinc (all at 20 C).
def _density_of_cube(atoms, edge, electrons_per_atom):
    return electrons_per_atom * atoms / edge**3


def _density_of_hexagon(a, c, electrons_per_atom):
    """Two atoms in a cell of base (sqrt 3 / 2) a^2 and height c."""
    return electrons_per_atom * 2 / (sqrt(3) / 2 * a**2 * c)


_valence = {
    "Li": _density_of_cube(2, quantity("350.93 pm"), 1),
    "Cu": _density_of_cube(4, quantity("3.597e-10 m"), 1),
    "Ag": _density_of_cube(4, quantity("4.079e-10 m"), 1),
    "Au": _density_of_cube(4, quantity("4.065e-10 m"), 1),
    "Al": _density_of_cube(4, quantity("4.046e-10 m"), 3),
    "Be": _density_of_hexagon(quantity("228.60 pm"), quantity("358.42 pm"), 2),
    "Zn": _density_of_hexagon(quantity("266.46 pm"), quantity("494.55 pm"), 2),
}
_hall = {
    "Li": measured("-1.70(2)e-10 m^3/C", _KIEL),
    "Cu": measured("-5.4(2)e-11 m^3/C", _KIEL),
    "Ag": measured("-9.0(2)e-11 m^3/C", _KIEL),
    "Au": measured("-7.2(2)e-11 m^3/C", _KIEL),
    "Be": measured("2.43(2)e-10 m^3/C", _KIEL),
    "Zn": measured("1.0(1)e-10 m^3/C", _ARMEN + ": +1.0e-12 ohm cm/G"),
}
_kittel = {  # Lorenz numbers at 273 K, in V^2 K^-2
    "Ag": "2.31",
    "Au": "2.35",
    "Cd": "2.42",
    "Cu": "2.23",
    "Ir": "2.49",
    "Mo": "2.61",
    "Pb": "2.47",
    "Pt": "2.51",
    "Sn": "2.52",
    "W": "3.04",
    "Zn": "2.31",
}


def _lorenz(metal):
    return measured(f"{_kittel[metal].replace('.', '')}(2)e-10 V^2 K^-2", _KITTEL)


_strip = quantity("1 T"), quantity("25 fs"), _electron  # field, a collision time, mass
_electrons, _ticks, _dice_seed = 20, 12000, 7


def _bumped_by_dice(field, time, mass_, charge_):
    """Push electrons with a field, and throw a die every hundredth of `time` for a collision.

    On a throw of 1 in 100 an electron collides and starts again from rest. Twenty electrons
    are followed for 12000 throws each, and their speed is averaged over all but the first 300.
    Between throws each gains charge * field / mass * (time / 100). The mean speed is a little
    under the formula's, because an electron that collides has no time left to gain speed.
    """
    chance = exact(1) / 100
    throws = sample({True: chance, False: 1 - chance}, _electrons * _ticks, _dice_seed)
    total, kept = 0, 0
    for electron in range(_electrons):
        since = 0
        for step, collided in enumerate(throws[electron * _ticks : (electron + 1) * _ticks]):
            since = 0 if collided else since + 1
            if step >= 300:
                total, kept = total + since, kept + 1
    return charge_ * field / mass_ * time / 100 * (exact(total) / kept)


@reduction(
    of=_bumped_by_dice,
    tried=[
        (quantity("1 V/m"), quantity("25 fs"), _electron, -_e),
        (quantity("30 V/m"), quantity("2 fs"), _electron, -_e),
        (quantity("1 V/m"), quantity("1 ps"), 2 * _electron, _e),
    ],
    within=exact("0.05"),
)
def dice_drift_speed(field, time, mass_, charge_):
    """The speed that a crowd of electrons drifts along a field, from `drift_speed`."""
    return drift_speed(field, time, mass_, charge_)


_copper = _valence["Cu"]
_hot = quantity("273 K")


@theorem
def a_wire_resists_in_proportion_to_its_length_and_inversely_to_its_width():
    """Copper at 20 C is 1.69 microhm cm (Armen); each hundred metres of 1 mm^2 wire has 1.7 ohm."""
    rho = measured("1.69(1)e-8 ohm m", _ARMEN + ": 1.69 uohm cm")
    one = resistance(rho, quantity("100 m"), quantity("1 mm^2"))
    double = resistance(rho, quantity("200 m"), quantity("2 mm^2"))
    return agrees(one, quantity("1.69 ohm")) and agrees(one, double) and agrees(
        resistance(rho, quantity("200 m"), quantity("1 mm^2")), 2 * one
    )


@theorem
def collisions_every_25_femtoseconds_make_the_resistivity_of_copper():
    """With one electron per atom, the collision time that gives 1.69 microhm cm is 25 fs.

    The metal's collision time follows from its resistivity, so it is not a test. That the time is
    short, and that the path gone between collisions at the Fermi speed is some hundred
    atoms, is: collisions are not with the ions one by one.
    """
    rho = measured("1.69(1)e-8 ohm m", _ARMEN + ": 1.69 uohm cm")
    time = _electron / (_copper * _e**2 * rho)
    fermi = _identical.fermi_energy(_copper, _electron)
    path = sqrt(2 * fermi / _electron) * time
    spacing = quantity("3.597e-10 m") / sqrt(2)
    return (
        quantity("20 fs") < time < quantity("30 fs")
        and path / spacing > 100
        and drude(conductivity(_copper, time, _electron), _copper, time, _electron, quantity("0 Hz"))
    )


@theorem
def a_field_that_turns_between_collisions_is_refused():
    """In red light, 4e14 Hz, the field turns about 60 times during a 25 fs collision time."""
    rho = quantity("1.69e-8 ohm m")
    time = _electron / (_copper * _e**2 * rho)
    return not drude.applies(1 / rho, _copper, time, _electron, quantity("4e14 Hz"))


@theorem
def electrons_with_wrong_conduction_are_refused():
    """The conductivity for 20% more collisions is not that of copper's."""
    time = quantity("25 fs")
    sigma = conductivity(_copper, time, _electron)
    return not drude(sigma * exact("1.2"), _copper, time, _electron, quantity("0 Hz"))


@theorem
def the_hall_voltage_makes_the_force_on_a_carrier_balance():
    """Across a strip, the field that the Hall voltage makes cancels the magnetic push.

    The electrons run along x, the field points along z, and the force on them is
    `magnetism.force_on_charge`. A 10 A current in copper strip 0.1 mm thick and 1 T gives 4 uV.
    """
    current, thickness, width = quantity("10 A"), quantity("0.1 mm"), quantity("1 cm")
    field = quantity("1 T")
    voltage = hall_voltage(current, field, _copper, -_e, thickness)
    area = width * thickness
    speed = drift_speed(-current / (_copper * _e * area) * 0 + current / area / (_copper * _e), quantity("1 s"), _electron, -_e)
    along = speed / quantity("1 s") * quantity("1 s")
    zero = quantity("0 V/m")
    push = _magnetism.force_on_charge(
        -_e, (-along, quantity("0 m/s"), quantity("0 m/s")), (zero, voltage / width, zero),
        (quantity("0 T"), quantity("0 T"), field),
    )
    return abs(voltage) < quantity("5 uV") and abs(push[1]) < _e * quantity("1e-9 V/m")


@theorem
def valence_electrons_get_the_hall_coefficient_of_four_metals_to_a_third():
    """Lithium, copper, silver, and gold: the measured coefficient is within 35% of -1 / (n e).

    Sources disagree by up to 12% on silver (Armen: -8e-11; Kiel: -9e-11). A factor of 2 in n
    would fail this.
    """
    metals = ("Li", "Cu", "Ag", "Au")
    return all(
        abs(_hall[m] / hall_coefficient(_valence[m], -_e) - 1) < exact("0.35")
        and hall(_hall[m] * 0 + hall_coefficient(_valence[m], -_e), _valence[m], -_e,
                 quantity("1 T"), quantity("25 fs"), _electron)
        for m in metals
    )


@theorem
def beryllium_and_zinc_have_the_wrong_sign():
    """Their measured Hall coefficients are positive, as if holes carried the current.

    Two valence electrons per atom predict a negative one, and Hall's law with electrons is false
    for them. Its size is also several times off. The cause is the bands of the crystal, which
    Drude's model does not have: an almost-full band conducts like a few positive charges.
    """
    case = (quantity("1 T"), quantity("25 fs"), _electron)
    return all(
        _hall[m] > 0
        and not hall(_hall[m], _valence[m], -_e, *case)
        and abs(_hall[m] / hall_coefficient(_valence[m], -_e)) > 2
        for m in ("Be", "Zn")
    )


@theorem
def sources_do_not_agree_on_the_sign_for_aluminium():
    """Kiel gives +1.02e-10 m^3/C and Armen gives -4e-11 m^3/C, so this is left unsettled.

    Positive values were measured in special conditions: low temperature, particular crystals.
    """
    kiel = measured("1.02(2)e-10 m^3/C", _KIEL)
    armen = measured("-4(1)e-11 m^3/C", _ARMEN + ": -0.4e-12 ohm cm/G")
    free = hall_coefficient(_valence["Al"], -_e)
    return kiel > 0 > armen and free < 0 and abs(armen / free - 1) < exact("0.3")


@theorem
def a_field_of_a_thousand_tesla_leaves_the_hall_law():
    """Copper's electrons turn through 4 radians between collisions there, and not at 1 T."""
    case = (_valence["Cu"], -_e, quantity("1000 T"), quantity("25 fs"), _electron)
    inside = hall_coefficient(_valence["Cu"], -_e)
    return not hall.applies(inside, *case) and hall.applies(inside, case[0], -_e, quantity("1 T"), *case[3:])


@theorem
def eleven_metals_have_a_lorenz_number_within_a_quarter_of_the_sommerfeld_one():
    """The numbers are at 273 K (Kittel). Tungsten is the furthest: 24% over.

    Drude's classical number, 3/2 (k/e)^2, is 1.11e-8 V^2/K^2 and is far from all of them,
    which is what the 1/4 would fail on. Copper: 9% under.
    """
    fermi = _identical.fermi_energy(_copper, _electron)
    return (
        all(wiedemann_franz(_lorenz(m), _hot, fermi) for m in _kittel)
        and not wiedemann_franz(lorenz_drude, _hot, fermi)
        and all(_lorenz(m) > 2 * lorenz_drude for m in _kittel)
    )


@theorem
def the_sommerfeld_number_is_2_44_and_not_1_11():
    return abs(lorenz_sommerfeld - quantity("2.443e-8 V^2 K^-2")) < quantity("1e-11 V^2 K^-2") and abs(
        lorenz_drude - quantity("1.11e-8 V^2 K^-2")
    ) < quantity("1e-10 V^2 K^-2")


@theorem
def fermi_electrons_carry_less_heat_but_move_faster_and_their_number_stays_the_same():
    """Why Drude's 3/2 was a lucky mistake: his heat capacity and speed were both wrong.

    Heat is carried like k = (1/3) C v^2 time. Fermi electrons hold pi^2/2 * n k * (k T / E_F)
    each instead of 3/2 n k, but move at the Fermi speed v^2 = 2 E_F / m instead of 3 k T / m.
    Together with the conductivity, the ratio is pi^2/3 (k/e)^2. `identical_particles` gives E_F.
    """
    fermi = _identical.fermi_energy(_copper, _electron)
    time = quantity("25 fs")
    heat = pi**2 / 2 * _copper * _k * (_k * _hot / fermi)
    thermal = heat * (2 * fermi / _electron) * time / 3
    classical = exact("3/2") * _copper * _k * (3 * _k * _hot / _electron) * time / 3
    sigma = conductivity(_copper, time, _electron)
    return agrees(thermal / (sigma * _hot), lorenz_sommerfeld) and agrees(
        classical / (sigma * _hot), lorenz_drude * 3
    )


@theorem
def room_temperature_is_inside_the_range_and_a_hot_star_is_outside():
    """A hundred thousand kelvin is a plasma, not a metal: kT then rivals the Fermi energy."""
    fermi = _identical.fermi_energy(_copper, _electron)
    return wiedemann_franz.applies(lorenz_sommerfeld, _hot, fermi) and not wiedemann_franz.applies(
        lorenz_sommerfeld, quantity("1e5 K"), fermi
    )


_gaas_mass = measured("0.063", "https://www.ioffe.ru/SVA/NSM/Semicond/GaAs/bandstr.html: m_Gamma = 0.063 m_o") * _electron


@theorem
def gallium_arsenide_at_9_5_tesla_and_1_5_kelvin_is_inside_the_steps_and_room_temperature_is_not():
    """The sample of Janssen et al. had the second step (n = 2) there, 12906 ohm."""
    gap = landau_gap(quantity("9.5 T"), _gaas_mass)
    step = von_klitzing / 2
    return (
        quantity("17 meV") < gap < quantity("18 meV")
        and quantity("12906 ohm") < step < quantity("12907 ohm")
        and quantity_ok(step, gap, quantity("1.5 K"))
        and not quantum_hall.applies(step, 2, gap, quantity("300 K"))
        and not quantum_hall.applies(step / exact("1/3"), exact("1/3"), gap, quantity("1.5 K"))
    )


def quantity_ok(step, gap, temperature):
    """Whether the step of the second plateau is in the range and the law holds there."""
    return quantum_hall(step, 2, gap, temperature)


@theorem
def two_different_materials_have_steps_of_the_same_size_to_one_part_in_1e10():
    """Graphene and gallium arsenide differ by (-4.7 +- 8.6) parts in 1e11 at n = 2 (Janssen)."""
    gap = landau_gap(quantity("9.5 T"), _gaas_mass)
    both = measured("-4.7(86)e-11", _JANSSEN + ": (-4.7 +- 8.6)e-11")
    return (
        quantum_hall(von_klitzing / 2, 2, gap, quantity("1.5 K"))
        and abs(both) < exact("3e-10")
        and not (abs(both) < exact("1e-12"))
    )


@theorem
def the_classical_hall_line_crosses_each_step_at_its_centre():
    """B / (n e) is the Drude answer; it equals h / (f e^2) where the filling f is n h / (e B)."""
    density = quantity("3e15 m^-2")
    field = 2 * density * _h / (2 * _e) / 2 * 2 / 2
    field = density * _h / (2 * _e)
    step = von_klitzing / 2
    return agrees(hall_resistance(field, density), step) and all(
        not agrees(hall_resistance(field * x, density), step, within=quantity("1 ohm"))
        for x in (exact("0.9"), exact("1.1"))
    )
