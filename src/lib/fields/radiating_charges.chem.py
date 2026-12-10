"""A charge that speeds up, slows down, or turns sheds energy as light.

The power goes as the charge squared and the acceleration squared (Larmor). Fast charges
radiate far more (Lienard), which is why electron rings lose so much energy. This program has
the power, the pattern on the sky, antennas, the collapse that a classical atom would suffer,
the loss in a synchrotron, and the scattering of light by a free electron (Thomson).
"""

from chemlean import *

_constants = use("constants")
_c, _eps, _mu = (
    _constants.speed_of_light,
    _constants.vacuum_permittivity,
    _constants.vacuum_permeability,
)
_e = _constants.elementary_charge
_calculus = use("calculus")
_electromagnetism = use("electromagnetism")
_electrodynamics = use("quantum_electrodynamics")
_hydrogen = use("hydrogen")
_particles = use("particles")
_photon_scattering = use("photon_scattering")
_spacetime = use("spacetime")
_electron = _particles.electron.mass

_CODATA = "CODATA 2022, https://physics.nist.gov/cuu/Constants"

classical_electron_radius = _e**2 / (4 * pi * _eps * _electron * _c**2)
impedance_of_space = sqrt(_mu / _eps)


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def _cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def larmor_power(charge_, acceleration):
    """The power that a slow charge radiates while it accelerates (Larmor)."""
    return charge_**2 * acceleration**2 / (6 * pi * _eps * _c**3)


def _slow(power, charge_, acceleration, speed):
    """The charge moves at under a tenth of the speed of light."""
    return speed * 10 < _c


@law(when=_slow)
def larmor(power, charge_, acceleration, speed):
    """A slow charge radiates the power q^2 a^2 / (6 pi eps0 c^3), whichever way it is pushed."""
    return agrees(power, larmor_power(charge_, acceleration))


def lienard_power(charge_, velocity, acceleration):
    """The power of a charge at any speed, from its velocity and acceleration as (x, y, z).

    Pushing along the motion radiates gamma^6 times Larmor, and pushing across it gamma^4 times.
    """
    speed = sqrt(_dot(velocity, velocity))
    stretch = _spacetime.gamma(speed)
    across = _cross(velocity, acceleration)
    return (
        charge_**2
        * stretch**6
        / (6 * pi * _eps * _c**3)
        * (_dot(acceleration, acceleration) - _dot(across, across) / _c**2)
    )


@law
def lienard(power, charge_, velocity, acceleration):
    """The power is q^2 gamma^6 (a^2 - (v x a)^2 / c^2) / (6 pi eps0 c^3), at any speed below c."""
    return agrees(power, lienard_power(charge_, velocity, acceleration))


def pattern(charge_, acceleration, angle):
    """The power sent into each steradian, at an angle from the line of the acceleration."""
    return charge_**2 * acceleration**2 * sin(angle) ** 2 / (16 * pi**2 * _eps * _c**3)


def _add_up_the_flow(charge_, acceleration):
    """Fly 1 km out and add up the flow of energy through 128 patches of equal area of a sphere.

    Each patch has the radiation field of an accelerating charge, E = q n x (n x a) / (4 pi eps0
    c^2 r), and the magnetic field B = n x E / c. The energy flows at E x B / mu0. The sum never
    uses the formula of Larmor, nor the pattern.
    """
    radius, rings, around = quantity("1 km"), 16, 8
    push = (0 * acceleration, 0 * acceleration, acceleration)
    scale = charge_ / (4 * pi * _eps * _c**2 * radius)
    patch = 4 * pi * radius**2 / (rings * around)
    total = quantity("0 W")
    for i in range(rings):
        height = exact(2 * i + 1) / rings - 1
        width = sqrt(1 - height**2)
        for j in range(around):
            turn = 2 * pi * j / around
            n = (width * cos(turn), width * sin(turn), height)
            electric = tuple(scale * x for x in _cross(n, _cross(n, push)))
            magnetic = tuple(x / _c for x in _cross(n, electric))
            flow = tuple(x / _mu for x in _cross(electric, magnetic))
            total += _dot(flow, n) * patch
    return total


@reduction(
    of=_add_up_the_flow,
    tried=[(_e, quantity("1e20 m/s^2")), (-3 * _e, quantity("5e18 m/s^2"))],
    within=exact("0.005"),
)
def power_of_acceleration(charge_, acceleration):
    """The energy that leaves in all directions is Larmor's power, for a slow charge."""
    return larmor_power(charge_, acceleration)


def _spiral_in(radius):
    """Follow a classical hydrogen electron as it radiates, until it is a hundredth as far out.

    At each step the electron circles at the radius where the Coulomb pull gives it the speed
    that Newton demands. It has the energy of that orbit, and the acceleration of Larmor's
    formula sends out power. It loses 1/200 of its energy in the time that takes, and settles in
    the closer orbit that has the energy it still has. The times add up.
    """
    pull = _constants.coulomb * _e**2
    energy = -pull / (2 * radius)
    stop = radius / 100
    time = quantity("0 s")
    while radius > stop:
        acceleration = pull / (_electron * radius**2)
        power = larmor_power(_e, acceleration)
        time -= energy / power / 200
        energy += energy / 200
        radius = -pull / (2 * energy)
    return time


def _wide(radius):
    """The orbit is over 100 classical electron radii wide, so the electron moves under 0.1 c."""
    return radius > 100 * classical_electron_radius


@reduction(
    of=_spiral_in,
    when=_wide,
    tried=[_hydrogen.bohr_radius, 3 * _hydrogen.bohr_radius],
    within=exact("0.02"),
)
def fall_time(radius):
    """The time for a classical electron to spiral into the nucleus is r^3 / (4 r_e^2 c)."""
    return radius**3 / (4 * classical_electron_radius**2 * _c)


def radiation_resistance(length, wavelength, shape, pieces=20, angles=40):
    """The resistance that a thin straight antenna shows for the power that it radiates.

    The antenna is cut into `pieces` short wires. `shape` gives the current in each, as a share
    of the peak current, for a place from -1 (one tip) to 1 (the other). Each short wire has the
    radiation field of a current element, and the fields add up in the far field with the delay
    of each wire. The energy that crosses a sphere, taken over `angles` rings, is half of the
    resistance times the peak current squared. So the sum needs neither Larmor's formula nor
    any formula for an antenna. It is a sum, and good to about a percent.
    """
    k = 2 * pi / wavelength
    strength = impedance_of_space * k / (4 * pi)
    total = quantity("0 V^2")
    for j in range(angles):
        angle = pi * (2 * j + 1) / (2 * angles)
        added = sum(
            shape(u) * cos(k * length / 2 * u * cos(angle))
            for u in (exact(2 * i + 1) / pieces - 1 for i in range(pieces))
        )
        far = strength * sin(angle) * added * length / pieces * quantity("1 A")
        total += far**2 * sin(angle) * pi / angles
    return 2 * pi * total / impedance_of_space / quantity("1 A") ** 2


def _short(length, wavelength):
    """The antenna is at most a tenth of a wavelength long."""
    return length * 10 <= wavelength


def _add_up_a_short_wire(length, wavelength):
    """Add up a wire whose current falls in a straight line from the feed point to each tip."""
    return radiation_resistance(length, wavelength, lambda u: 1 - abs(u))


@reduction(
    of=_add_up_a_short_wire,
    when=_short,
    tried=[(quantity("10 cm"), quantity("1 m")), (quantity("3 cm"), quantity("10 m"))],
    within=exact("0.01"),
)
def short_dipole_resistance(length, wavelength):
    """A short antenna, fed in the middle, has the resistance 20 pi^2 (length / wavelength)^2."""
    return impedance_of_space * pi / 6 * (length / wavelength) ** 2


def dipole_power(moment, turning):
    """The mean power of an electric dipole that swings with peak moment `moment` and `turning`."""
    return moment**2 * turning**4 / (12 * pi * _eps * _c**3)


def thomson_area_from_radiation(field, wavelength):
    """The area within which a free electron scatters light, found from Larmor's formula.

    Light shakes the electron with the push e E cos(w t). The electron radiates half of the peak
    Larmor power on average. The area is that power over the intensity of the light.
    """
    shake = _e * field / _electron
    light = _electromagnetism.plane_wave(field, wavelength)
    return larmor_power(_e, shake) / 2 / _electromagnetism.intensity(light)


def energy_lost_per_turn(charge_, energy, mass_, radius):
    """The energy that a particle in a ring of this radius radiates in one turn (synchrotron).

    The push across the motion is v^2 / radius, which radiates gamma^4 times Larmor's power. A
    turn takes 2 pi radius / v. The `energy` is the total energy, with the rest energy.
    """
    stretch = energy / (mass_ * _c**2)
    speed = _c * sqrt(1 - 1 / stretch**2)
    return charge_**2 * stretch**4 * speed / (3 * _eps * radius * _c)


_GEV = quantity("1 GeV")
_push = quantity("1e20 m/s^2")
_none, _no_push = quantity("0 m/s"), quantity("0 m/s^2")
_ring = quantity("3026 m")  # The effective bending radius of LEP, from CERN-PH-EP/2004-030.


@theorem
def only_a_slow_charge_obeys_larmor():
    """At 0.6 c a push across the path radiates (5/4)^4 times Larmor's power, along it (5/4)^6."""
    slow = larmor_power(_e, _push)
    quick = _c * exact("3/5")
    across = lienard_power(_e, (quick, _none, _none), (_no_push, _push, _no_push))
    along = lienard_power(_e, (quick, _none, _none), (_push, _no_push, _no_push))
    return (
        larmor(slow, _e, _push, quantity("1 m/s"))
        and not larmor(2 * slow, _e, _push, quantity("1 m/s"))
        and not larmor.applies(across, _e, _push, quick)
        and agrees(across / slow, exact("625/256"))
        and agrees(along / slow, exact("15625/4096"))
        and not lienard(slow, _e, (quick, _none, _none), (_no_push, _push, _no_push))
    )


@theorem
def a_charge_radiates_what_it_would_at_rest_with_its_proper_acceleration():
    """In the frame that moves with the charge, Larmor's formula holds. Power is the same in all.

    The acceleration in that frame is found from gamma^4 a^2 + gamma^6 (v . a)^2 / c^2.
    """
    velocity = (_c * exact("3/5"), _c * exact("1/5"), _none)
    push = (quantity("3e19 m/s^2"), quantity("4e19 m/s^2"), _no_push)
    stretch = _spacetime.gamma(sqrt(_dot(velocity, velocity)))
    along = _dot(velocity, push)
    proper = sqrt(stretch**4 * _dot(push, push) + stretch**6 * along**2 / _c**2)
    return agrees(lienard_power(_e, velocity, push), larmor_power(_e, proper))


@theorem
def the_pattern_adds_up_to_larmors_power():
    """Nothing goes along the push, and most goes across it, in a doughnut around it."""
    wedge = _calculus.integral(lambda x: _calculus.sine(x) ** 3, exact(0), pi)
    total = 2 * pi * wedge * pattern(_e, _push, pi / 2)
    return (
        agrees(wedge, exact("4/3"))
        and agrees(total, larmor_power(_e, _push))
        and agrees(pattern(_e, _push, exact(0)), quantity("0 W"))
        and pattern(_e, _push, pi / 4) < pattern(_e, _push, pi / 2)
    )


@theorem
def a_sum_over_a_sphere_gives_larmors_power():
    """The raw sum is within 0.5% of the formula, which a wrong factor would miss by far more."""
    raw = power_of_acceleration.raw(_e, _push)
    return abs(raw / larmor_power(_e, _push) - 1) < exact("0.005") and not abs(
        raw / (2 * larmor_power(_e, _push)) - 1
    ) < exact("0.4")


@theorem
def the_far_field_of_a_swinging_dipole_is_a_light_wave():
    """At right angles and 1 m away, the pattern gives the intensity of a plane wave."""
    moment, wavelength, far = _e * quantity("1 nm"), quantity("500 nm"), quantity("1 m")
    turning = 2 * pi * _c / wavelength
    shake = turning**2 * quantity("1 nm")
    field = _e * shake / (4 * pi * _eps * _c**2 * far)
    wave = _electromagnetism.plane_wave(field, wavelength)
    return agrees(
        pattern(_e, shake, pi / 2) / 2 / far**2, _electromagnetism.intensity(wave)
    ) and agrees(dipole_power(moment, turning), larmor_power(_e, shake) / 2)


@theorem
def a_short_antenna_is_a_swinging_dipole():
    """Its current is half the peak on average, and a current I over a time makes a charge."""
    length, wavelength, current = quantity("10 cm"), quantity("1 m"), quantity("1 A")
    turning = 2 * pi * _c / wavelength
    moment = current / 2 * length / turning
    made = 2 * dipole_power(moment, turning) / current**2
    return agrees(made, short_dipole_resistance(length, wavelength)) and not (
        short_dipole_resistance.applies(length * 5, wavelength)
    )


@theorem
def a_half_wave_antenna_has_73_ohms():
    """Wikipedia, Dipole antenna: 73.1 ohms, from the integral Cin(2 pi) with a cosine current.

    The sum is done without it. The short-antenna formula fails here: it would give 49 ohms.
    """
    wavelength = quantity("1 m")
    summed = radiation_resistance(wavelength / 2, wavelength, lambda u: cos(pi * u / 2))
    short = impedance_of_space * pi / 6 / 4
    return (
        abs(summed - quantity("73.1 ohm")) < quantity("0.3 ohm")
        and abs(short - quantity("49 ohm")) < quantity("0.5 ohm")
        and not short_dipole_resistance.applies(wavelength / 2, wavelength)
        and abs(short_dipole_resistance.gap(quantity("10 cm"), wavelength)) < exact("0.01")
    )


@theorem
def a_classical_atom_falls_in_16_picoseconds():
    """Olsen and McDonald, Classical Lifetime of a Bohr Atom, eq. 8: 1.6e-11 s for hydrogen.

    Nature disagrees. Hydrogen lasts, so the electron is not a charge that circles and radiates.
    """
    radius = _hydrogen.bohr_radius
    fall = fall_time(radius)
    period = 2 * pi * radius / (_c * sqrt(classical_electron_radius / radius))
    return (
        abs(fall - quantity("1.6e-11 s")) < quantity("0.05e-11 s")
        and fall / period > 50000
        and not fall_time.applies(10 * classical_electron_radius)
        and fall_time(3 * radius) / fall > 26
        and fall_time(3 * radius) / fall < 28
    )


@theorem
def a_ring_of_electrons_radiates_2_9_gev_a_turn_at_100_gev():
    """CERN-PH-EP/2004-030, section 2.1: LEP lost 2.9 GeV a turn at 100 GeV, in a ring of 3026 m.

    That number was worked out with this same formula, and is not a measured loss. The check
    here is that Lienard's power over one turn gives the same loss as the closed form.
    """
    electron_ = _particles.electron.mass
    lost = energy_lost_per_turn(_e, 100 * _GEV, electron_, _ring)
    speed = _c * sqrt(1 - (electron_ * _c**2 / (100 * _GEV)) ** 2)
    power = lienard_power(_e, (speed, _none, _none), (_no_push, speed**2 / _ring, _no_push))
    return agrees(lost, power * 2 * pi * _ring / speed) and abs(lost - quantity("2.9 GeV")) < (
        quantity("0.05 GeV")
    )


@theorem
def the_loss_grows_as_the_fourth_power_of_the_energy_and_falls_as_the_fourth_of_the_mass():
    """A muon of the same energy loses about a billionth of an electron's energy."""
    electron_, muon = _particles.electron.mass, _particles.muon.mass
    lost = [energy_lost_per_turn(_e, x * _GEV, electron_, _ring) for x in (50, 100)]
    muon_lost = energy_lost_per_turn(_e, 100 * _GEV, muon, _ring)
    # The muon is slightly slower than light at this energy, which is why the share is not 1.
    share = muon_lost / lost[1] * (muon / electron_) ** 4
    return agrees(lost[1] / lost[0], 16) and abs(share - 1) < exact("1e-5")


@theorem
def a_shaken_electron_scatters_the_thomson_area():
    """CODATA 2022 lists 6.6524587051(62)e-29 m^2, which it works out from the electron radius.

    Light of any colour and strength gives the same area. For hard light it is too large:
    `photon_scattering` has the smaller area of Klein and Nishina.
    """
    here = thomson_area_from_radiation(quantity("100 V/m"), quantity("500 nm"))
    other = thomson_area_from_radiation(quantity("3 V/m"), quantity("2 um"))
    published = measured("6.6524587051(62)e-29 m^2", _CODATA)
    soft = _photon_scattering.scattering_area(quantity("6 keV")) / here
    hard = _photon_scattering.scattering_area(quantity("10 MeV")) / here
    return (
        agrees(here, other)
        and agrees(here, published)
        and agrees(here, _electrodynamics.thomson_area)
        and exact("0.97") < soft < exact("0.98")
        and hard < exact("0.08")
    )
