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
    """A slow charge radiates the power q^2 a^2 / (6 pi eps0 c^3), in whichever direction it is pushed."""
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


@reduction(of=_spiral_in, when=_wide, tried=[_hydrogen.bohr_radius, 3 * _hydrogen.bohr_radius], within=exact("0.02"))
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
    """A short antenna, fed in the middle, radiates like a resistance of 20 pi^2 (l / wavelength)^2."""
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
_across = quantity("0 m/s")
_LEP_RADIUS = quantity("3026 m")  # Effective bending radius, CERN-PH-EP/2004-030, section 2.1.


@theorem
def a_slow_charge_obeys_larmor_and_a_fast_one_does_not():
    """The same push on a 0.6 c charge radiates 4 times as much when it pushes across its path."""
    slow = larmor_power(_e, quantity("1e20 m/s^2"))
    quick = _c * exact("3/5")
    across = lienard_power(_e, (quick, _across, _across), (_across / quantity("1 s"),) * 0 + (
        quantity("0 m/s^2"), quantity("1e20 m/s^2"), quantity("0 m/s^2")))
    return (
        larmor(slow, _e, quantity("1e20 m/s^2"), quantity("1 m/s"))
        and not larmor(2 * slow, _e, quantity("1e20 m/s^2"), quantity("1 m/s"))
        and not larmor.applies(across, _e, quantity("1e20 m/s^2"), quick)
        and agrees(across / slow, exact("625/256"))
    )
