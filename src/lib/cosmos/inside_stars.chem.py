"""The inside of a star: weight held up by pressure, from the Sun's core to a neutron star.

A star stays round because the pressure below pushes up as hard as the weight above pulls down.
That balance gives a floor under the central pressure and the virial theorem. Added to the
pressure law of a gas it gives the Lane-Emden equation, solved here by small steps and checked
against its exact cases. The Eddington limit says how bright a star can be, and for a star of
constant density the full relativistic balance (Tolman, Oppenheimer, Volkoff) can be solved
exactly. Stars are only roughly polytropes: the Sun's core is twice as dense as the n = 3 model.
"""

from dataclasses import dataclass as _dataclass
from fractions import Fraction as _Fraction
from functools import cache as _cache

from chemlean import *

_constants = use("constants")
_c, _gravitational = _constants.speed_of_light, _constants.gravitational
_isotopes = use("isotopes")
_particles = use("particles")
_scattering = use("photon_scattering")
_qed = use("quantum_electrodynamics")
_stars = use("stars")

sun = _stars.sun
solar_mass = _stars.solar_mass
hydrogen_gas = _isotopes.isotope(H, 1).mass
helium_gas = _isotopes.isotope(He, 4).mass / 2
_electron_rest = _particles.electron.mass * _c**2
_m, _kg, _pull, _rho = (quantity(x) for x in ("1 m", "1 kg", "1 m^3 s^-2", "1 kg m^-3"))


def _need_positive(unit, **named):
    """Refuse a mass, length, pull, or density that is zero or negative, or in the wrong unit."""
    for name, value in named.items():
        if not value > 0 * unit:
            raise ChemError(f"the {name.replace('_', ' ')} must be above zero: it is {value}")


# What a star must give: pressure that grows inward fast enough to carry the weight above.


def _weak(gradient, pull_inside, density, radius):
    """The pull, density, and radius are above zero, and the star is over 100 times larger than
    pull / c^2, so gravity is weak."""
    return (
        pull_inside > 0 * _pull
        and density > 0 * _rho
        and radius > 0 * _m
        and pull_inside * 100 < radius * _c**2
    )


@law(when=_weak)
def hydrostatic_balance(gradient, pull_inside, density, radius):
    """Pressure falls outward as fast as the mass inside pulls on a layer: dP/dr = -G m rho / r^2.

    Approximate: to 3%. Newton's form. General relativity multiplies the right side by about
    1 + 2 G m / (r c^2), which is 2% at the edge of the range, where the radius is 100 G m / c^2.
    Closer than that, as at a neutron star, the pressure itself weighs, and the range ends. The
    pressure also weighs a little inside the range: for a star of constant density that is 100
    times larger than pull / c^2, the Newtonian form is 2.04% off at every depth (both effects
    included), under the 3%. A star with more pressure than its weight needs is not covered.
    """
    newton = -pull_inside * density / radius**2
    return abs(gradient - newton) < exact("0.03") * abs(newton)


@law
def central_pressure_floor(central, star_mass, radius):
    """The pressure at the centre of any star in balance exceeds G M^2 / (8 pi R^4).

    It follows from the balance alone, with no equation for the gas. The floor is far below
    real stars, but no star is below it.
    """
    _need_positive(_kg, star_mass=star_mass)
    _need_positive(_m, radius=radius)
    return central > _gravitational * star_mass**2 / (8 * pi * radius**4)


# Gas and gravity together: a polytrope has pressure proportional to density^(1 + 1/n).
# Lane-Emden: theta'' + 2 theta' / xi + theta^n = 0, with theta = 1 and theta' = 0 at the centre.

_GRID = 10**30
_STEPPER = exact("0.00000001")  # the stepper is within 1e-9 of every exact star: see the theorems


def _snap(x):
    return _Fraction(round(x * _GRID), _GRID)


def _slope(n, xi, y):
    theta, phi, _, _ = y
    power = theta**n
    return (phi, -power - 2 * phi / xi, -(xi**3) * phi * power, xi**2 * theta * power)


def _step(n, xi, y, s):
    k1 = _slope(n, xi, y)
    k2 = _slope(n, xi + s / 2, tuple(a + s / 2 * b for a, b in zip(y, k1, strict=True)))
    k3 = _slope(n, xi + s / 2, tuple(a + s / 2 * b for a, b in zip(y, k2, strict=True)))
    k4 = _slope(n, xi + s, tuple(a + s * b for a, b in zip(y, k3, strict=True)))
    return tuple(
        _snap(a + s * (b + 2 * c + 2 * d + e) / 6)
        for a, b, c, d, e in zip(y, k1, k2, k3, k4, strict=True)
    )


_H = _Fraction(1, 100)


def _march(n):
    """Fourth-order steps of 1/100 from the centre outward, as (xi, (theta, theta', I, J))."""
    xi = _H
    y = (
        1 - xi**2 / 6 + n * xi**4 / 120,
        -xi / 3 + n * xi**3 / 30,
        xi**5 / 15,
        xi**3 / 3 - (n + 1) * xi**5 / 30,
    )
    while True:
        yield xi, y
        y = _step(n, xi, y, _H)
        xi += _H


def follow(n, xi):
    """Theta and its slope at xi, a multiple of 1/100, by small steps from the centre.

    An estimate with no bound: the error shrinks as the fourth power of the step. The exact
    cases n = 0, 1, 5 show how big it is. `xi` must be a positive multiple of 1/100, and `n` a
    whole number from 0 up.
    """
    _need_index(n)
    if not (isinstance(xi, (int, _Fraction)) and xi > 0 and (xi * 100).denominator == 1):
        raise ChemError(f"xi must be a positive multiple of 1/100, as 3: it is {xi!r}")
    for here, y in _march(n):
        if here == xi:
            return y[0], y[1]


def _is_index(n):
    return isinstance(n, (int, _Fraction)) and not isinstance(n, bool) and n >= 0 and n % 1 == 0


def _need_index(n):
    if not _is_index(n):
        raise ChemError(
            f"the index of a polytrope must be a whole number from 0 up, as 3: it is {n!r}"
        )


@_dataclass(frozen=True)
class Polytrope:
    """A star with pressure proportional to density^(1 + 1/n), worked out by small steps."""

    index: int
    edge: object  # xi where the density ends
    mass_integral: object  # -xi^2 theta' there; the mass in the natural unit
    binding: object  # minus the gravitational energy, in units of G M^2 / R
    work: object  # the pressure integrated over the volume, in the same unit

    @property
    def density_ratio(self):
        """Density at the centre over the mean density."""
        return self.edge**3 / (3 * self.mass_integral)


@_cache
def polytrope(n):
    """Step the Lane-Emden equation out to the surface, where the density ends. Needs n < 5.

    Past n = 5 the star has no end. Each of the numbers is an estimate without a bound.
    """
    _need_index(n)
    if not n < 5:
        raise ChemError("a polytrope has a surface only for an index from 0 up to but not 5")
    previous = None
    for xi, y in _march(n):
        if y[0] <= 0:
            break
        previous = xi, y
    xi, y = previous
    for _ in range(5):
        s = -y[0] / y[1]
        y = _step(n, xi, y, s)
        xi += s
    mass_integral = -(xi**2) * y[1]
    return Polytrope(
        n,
        xi,
        mass_integral,
        xi * y[2] / mass_integral**2,
        xi * y[3] / ((n + 1) * mass_integral**2),
    )


def central_pressure_scale(n):
    """Central pressure over G M^2 / R^4 for a polytrope of index n."""
    star = polytrope(n)
    return star.edge**4 / (4 * pi * (n + 1) * star.mass_integral**2)


@law
def lane_emden(n, xi, theta, slope, curvature):
    """The density profile of a star in balance obeys theta'' + 2 theta' / xi + theta^n = 0.

    Theta is the density over its central value, to the power 1/n. It uses the pressure law of
    a polytrope, so a real star only follows it roughly.
    """
    return agrees(curvature + 2 * slope / xi, -(theta**n))


@law
def virial_theorem(pressure_work, gravitational_energy):
    """Three times the pressure times the volume, added up, equals minus the gravitational energy.

    A star holds still only if heat pushes outward as hard as gravity pulls in. For a gas of slow
    particles, twice their motion equals the binding energy. Both are in units of G M^2 / R.
    Approximate: to 1e-8 of that unit, which is how far the stepped stars of this program are
    from the exact ones (under 1e-9). Exact numbers are held to equality up to that error.
    """
    return abs(3 * pressure_work + gravitational_energy) < _STEPPER


def _under_five(n):
    """The index is a whole number from 0 up to 4, so the polytrope has a surface and a mass."""
    return _is_index(n) and n < 5


def _shell_by_shell(n):
    """Add up the gravity energy of each shell of the stepped polytrope, with no formula."""
    return exact(polytrope(n).binding)


@reduction(of=_shell_by_shell, when=_under_five, tried=[0, 1, 2, 3, 4], within=exact("0.0000001"))
def binding_energy(n):
    """A polytrope of index n holds 3 / (5 - n) times G M^2 / R of gravitational energy."""
    return exact(3) / (5 - n)


# Why light cannot push a star apart without limit.


def _soft(power, pull, temperature, gas):
    """The inputs are above zero, and the light is soft: a photon carries under a hundredth of
    the electron's rest energy."""
    return (
        power > 0 * _kg * _m**2 / quantity("1 s^3")
        and pull > 0 * _pull
        and gas > 0 * _kg
        and temperature > 0 * quantity("1 K")
        and _constants.boltzmann * temperature * 100 < _electron_rest
    )


def eddington_luminosity(pull, gas):
    """The power where light pushes as hard as gravity pulls, 4 pi G M m c / sigma.

    `gas` is the mass of gas per electron. Electrons scatter the light and drag the nuclei along.
    """
    _need_positive(_pull, pull=pull)
    _need_positive(_kg, gas=gas)
    return 4 * pi * pull * _c * gas / _qed.thomson_area


@law(when=_soft)
def eddington_limit(power, pull, temperature, gas):
    """A steady star shines with less power than light would need to blow its own gas away.

    Only for scattering off electrons by soft light. It does not stop a star from losing mass in
    winds or explosions, which carry the excess away.
    """
    return power < eddington_luminosity(pull, gas)


_TORRES = "Torres, Andersen, Gimenez 2010, A&ARv 18, 67, table 2"
_FACTOR = 2


def _star(light, solar_masses):
    """A star of the table: log10 of its power in suns, and its mass, both as `measured`."""
    return measured(light, _TORRES), measured(solar_masses, _TORRES) * solar_mass


def _within_factor(light, star_mass, exponent):
    """Whether the power in suns is within a factor of 2 of the mass in suns to this power.

    `light` is log10 of the power in suns, so a factor of 2 is log10(2) in it. The bounds of the
    measured numbers must settle it, as always.
    """
    expected = exponent * log(star_mass / solar_mass) / log(10)
    return abs(light - expected) < log(_FACTOR) / log(10)


def _middle_stars(light, star_mass):
    """The star has between 0.8 and 6 solar masses."""
    return exact("0.8") * solar_mass < star_mass < 6 * solar_mass


@law(when=_middle_stars)
def mass_luminosity(light, star_mass):
    """A star on the main sequence shines about as its mass to the fourth, in suns.

    Approximate: within a factor of 2, for 0.8 to 6 solar masses. `light` is log10 of the power
    in suns. This is an observed tendency, with scatter from age and composition, not a law of
    the gas. The range is where the table of Torres et al. decides the factor of 2 with its error
    bounds: YY Gem (0.6 suns) and QX Car (9.25 suns) are 1.8 and 1.4 off at their central values,
    but their bounds do not show a factor of 2, so they are left out. It fails far above: at 100
    suns it passes the Eddington limit.
    """
    return _within_factor(light, star_mass, 4)


# A body so dense that gravity bends space: constant density, solved without approximation.


def _later_pressure(p, y):
    return -(1 + p) * (1 + 3 * p) / (2 * (1 - 2 * y))


def _follow_pressure(gravity_density, central_ratio):
    """Step the relativistic balance outward from the centre until the pressure is gone.

    With y = 4 pi G rho r^2 / (3 c^2) and p = P / (rho c^2) it reads dp/dy = -(1 + p)(1 + 3p) /
    (2 (1 - 2y)). Gravity itself is made of pressure and energy here, so the pressure weighs.
    `gravity_density` is G times the density, which is known better than either.
    """
    p = _Fraction(central_ratio)
    y, step = _Fraction(0), _Fraction(1, 1000)
    while True:
        k1 = _later_pressure(p, y)
        k2 = _later_pressure(p + step / 2 * k1, y + step / 2)
        k3 = _later_pressure(p + step / 2 * k2, y + step / 2)
        k4 = _later_pressure(p + step * k3, y + step)
        after = _snap(p + step * (k1 + 2 * k2 + 2 * k3 + k4) / 6)
        if after <= 0:
            break
        p, y = after, y + step
    for _ in range(5):
        s = -p / _later_pressure(p, y)
        p = _snap(p + s * _later_pressure(p + s / 2 * _later_pressure(p, y), y + s / 2))
        y += s
    return _c * sqrt(3 * exact(y) / (4 * pi * gravity_density))


def _positive(gravity_density, central_ratio):
    """The density and central pressure are above zero, and the pressure is under 100 rho c^2."""
    return gravity_density > 0 * quantity("1 s^-2") and 0 < central_ratio < 100


@reduction(
    of=_follow_pressure,
    when=_positive,
    tried=[
        (quantity("3.3e7 s^-2"), exact("1/1000")),
        (quantity("3.3e7 s^-2"), exact("1/10")),
        (quantity("3.3e7 s^-2"), exact("1/3")),
        (quantity("1.3e7 s^-2"), exact(2)),
        (quantity("1.3e7 s^-2"), exact(50)),
        (quantity("1.3e7 s^-2"), exact(99)),
    ],
    within=exact("0.000001"),
)
def radius_for_central_pressure(gravity_density, central_ratio):
    """A star of constant density ends at the radius that its central pressure sets.

    From the central pressure over rho c^2, called p, the compactness 2 G M / (R c^2) is 1 - s^2
    with s = (1 + p) / (1 + 3p), which is exact.
    """
    s = (1 + central_ratio) / (1 + 3 * central_ratio)
    return _c * sqrt(3 * (1 - s**2) / (8 * pi * gravity_density))


def compactness(central_ratio):
    """How much 2 G M / (R c^2) a constant-density star has, from its pressure over rho c^2."""
    s = (1 + central_ratio) / (1 + 3 * central_ratio)
    return 1 - s**2


@law
def buchdahl_limit(pull, radius):
    """No static ball of fluid is smaller than 9/4 of G M / c^2.

    Smaller, and the pressure at the centre would have to be infinite (Buchdahl 1959). Density
    that does not grow outward is assumed.
    """
    _need_positive(_pull, pull=pull)
    _need_positive(_m, radius=radius)
    return radius * 4 * _c**2 > 9 * pull


# Numbers that were measured, and what the polytropes say about them.
# Solar model: Bahcall, Pinsonneault, Basu 2001, ApJ 555, 990, table 5, Standard model.
# Polytrope constants: Tohline, LSU ASTR 7741 Polytropes, table of x1, -x^2 dQ/dx, rho_c/rho_mean.

_RILEY = "Riley et al. 2021, ApJL 918 L27"
_FONSECA = "Fonseca et al. 2021, ApJL 915 L12"
_KUULKERS = "Kuulkers et al. 2003, A&A 399, 663"
_core_density = quantity("152.7 g/cm^3")
# Both are output of a solar model (calculated, not measured), so `quantity` is right.
_core_pressure = quantity("2.342e16 Pa")  # BP 2001 give 2.342e17 erg/cm^3; 1 erg/cm^3 is 0.1 Pa
_tiny = exact("0.00001")  # the published tables have 5 or 6 digits


@theorem
def the_stepper_finds_the_exact_edge_of_n_0_and_n_1():
    """The exact stars have surfaces at sqrt(6) for n = 0 and at pi for n = 1 (Lane-Emden)."""
    flat, wave = polytrope(0), polytrope(1)
    return (
        abs(flat.edge - sqrt(exact(6))) < _STEPPER
        and abs(flat.mass_integral - 2 * sqrt(exact(6))) < _STEPPER
        and abs(wave.edge - pi) < _STEPPER
        and abs(wave.mass_integral - pi) < _STEPPER
    )


@theorem
def the_exact_stars_obey_the_equation_and_a_wrong_one_does_not():
    """n = 0 at xi = 2, n = 1 at pi/2, n = 5 at xi = 3 (where theta is 1/2), and a mismatch."""
    return (
        lane_emden(0, exact(2), exact("1/3"), exact("-2/3"), exact("-1/3"))
        and lane_emden(1, pi / 2, 2 / pi, -4 / pi**2, -2 / pi + 16 / pi**3)
        and lane_emden(5, exact(3), exact("1/2"), exact("-1/8"), exact("5/96"))
        and not lane_emden(1, exact(2), exact("1/3"), exact("-2/3"), exact("-1/3"))
    )


@theorem
def the_stepper_reaches_the_exact_star_of_n_5():
    """It has no surface. At xi = 3 theta is 1/2 and its slope is -1/8, to 8 digits."""
    theta, slope = follow(5, exact(3))
    return abs(theta - exact("1/2")) < _STEPPER and abs(slope + exact("1/8")) < _STEPPER


@theorem
def the_n_3_star_matches_the_published_constants():
    """Tohline's table: xi_1 = 6.89685, -xi^2 theta' = 2.01824, density ratio 54.1825."""
    star = polytrope(3)
    return (
        abs(star.edge - exact("6.89685")) < _tiny
        and abs(star.mass_integral - exact("2.01824")) < _tiny
        and abs(star.density_ratio - exact("54.1825")) < exact("0.0001")
    )


@theorem
def the_pressure_work_equals_the_gravitational_energy_of_a_stepped_star():
    """The virial theorem on the stepped stars, in units of G M^2 / R, and on a uniform star.

    For a uniform star the pressure work is G M^2 / (5 R) by integrating P = (2 pi / 3) G rho^2
    (R^2 - r^2), and the gravitational energy is -3 G M^2 / (5 R), with no stepping at all.
    """
    one, three = polytrope(1), polytrope(3)
    return (
        all(virial_theorem(s.work, -s.binding) for s in (one, three, polytrope(0), polytrope(4)))
        and virial_theorem(exact("1/5"), exact("-3/5"))
        and not virial_theorem(exact("1/4"), exact("-3/5"))
        and abs(three.binding - exact("3/2")) < _STEPPER
        and not virial_theorem(three.work / 2, -three.binding)
    )


@theorem
def the_binding_formula_stops_at_n_5():
    """Beyond n = 5 there is no star to be bound, and the range stays closed."""
    return (
        binding_energy(3) == exact("3/2")
        and not binding_energy.applies(5)
        and not radius_for_central_pressure.applies(quantity("1e7 s^-2"), 200)
        and not radius_for_central_pressure.applies(quantity("1e7 s^-2"), 100)
        and radius_for_central_pressure.applies(quantity("1e7 s^-2"), exact("99.99"))
        and not radius_for_central_pressure.applies(-quantity("1e7 s^-2"), 1)
        and not binding_energy.applies(exact("9/2"))
        and binding_energy.applies(4)
        and not binding_energy.applies(-1)
    )


@theorem
def a_uniform_sun_has_three_times_the_floor_and_the_real_one_far_more():
    """A uniform Sun has 3 G M^2 / (8 pi R^4), three times the floor. The standard solar model's
    centre is 500 times above it."""
    uniform = 3 * _gravitational * solar_mass**2 / (8 * pi * sun.radius**4)
    return (
        _core_pressure > 100 * uniform
        and central_pressure_floor(uniform, solar_mass, sun.radius)
        and central_pressure_floor(_core_pressure, solar_mass, sun.radius)
        and not central_pressure_floor(quantity("1e13 Pa"), solar_mass, sun.radius)
    )


@theorem
def a_uniform_star_holds_its_weight_at_every_depth():
    """P = (2 pi / 3) G rho^2 (R^2 - r^2) has dP/dr = -(4 pi / 3) G rho^2 r, and the mass inside
    r is 4 pi rho r^3 / 3. Closer than 100 pull / c^2 the law is refused, as at a neutron star."""
    density, radius = quantity("1410 kg/m^3"), sun.radius / 2
    inside = _gravitational * 4 * pi * density * radius**3 / 3
    gradient = -4 * pi / 3 * _gravitational * density**2 * radius
    pull = exact("1.4") * sun.pull
    return (
        hydrostatic_balance(gradient, inside, density, radius)
        and not hydrostatic_balance(gradient / 2, inside, density, radius)
        and not hydrostatic_balance.applies(0, pull, quantity("5e17 kg/m^3"), quantity("12 km"))
        and not hydrostatic_balance.applies(0, -inside, density, radius)
        and not hydrostatic_balance.applies(0, inside, density, -radius)
    )


@theorem
def a_polytrope_of_n_3_has_a_core_half_as_dense_as_the_sun():
    """The Sun is not an n = 3 star: its centre is about twice as dense.

    Standard solar model of Bahcall, Pinsonneault, Basu: 152.7 g/cm^3 and 2.342e17 erg/cm^3.
    The n = 3 values are 54.18 times the mean density, and 11.05 times G M^2 / R^4. Heat
    transport makes the real Sun's core more peaked than a polytrope.
    """
    mean = solar_mass / (4 * pi * sun.radius**3 / 3)
    density = polytrope(3).density_ratio * mean
    pressure = central_pressure_scale(3) * _gravitational * solar_mass**2 / sun.radius**4
    return quantity("1.8") < _core_density / density < quantity("2.2") and quantity(
        "1.8"
    ) < _core_pressure / pressure < quantity("2.2")


@theorem
def the_white_dwarf_limit_of_stars_is_the_n_3_polytrope():
    """The 2.018236 in `stars.white_dwarf_limit` is -xi^2 theta' of n = 3, as stepped here."""
    limit = _stars.white_dwarf_limit() / solar_mass
    return abs(polytrope(3).mass_integral - exact("2.018236")) < exact("0.00001") and (
        abs(limit - exact("1.43")) < exact("0.01")
    )


@theorem
def a_light_gas_can_hold_a_star_up_but_not_without_a_limit():
    """Helium at 1.4 suns has an Eddington power of 3.5e31 W, close to what bursts reach.

    Kuulkers et al. 2003 found X-ray bursts on neutron stars peak at 3.79 +- 0.15 e38 erg/s,
    which is 3.79e31 W, and called them hydrogen-poor. Here it is 8% above the limit for 1.4
    suns, which fits a star of 1.5 suns, and twice what hydrogen could carry.
    """
    seen = measured("3.79(15)e31 W", _KUULKERS)
    pull = exact("1.4") * sun.pull
    heat = quantity("2.5e3 eV") / _constants.boltzmann
    return (
        agrees(seen, eddington_luminosity(pull, helium_gas), within=quantity("0.5e31 W"))
        and not eddington_limit(seen, pull, heat, hydrogen_gas)
        and not agrees(seen, eddington_luminosity(pull, hydrogen_gas), within=quantity("0.5e31 W"))
        and eddington_limit(sun.brightness, sun.pull, quantity("1e7 K"), hydrogen_gas)
        and not eddington_limit.applies(seen, pull, -heat, hydrogen_gas)
        and not eddington_limit.applies(-seen, pull, heat, hydrogen_gas)
    )


@theorem
def hotter_light_scatters_less_than_thomson_says():
    """Klein and Nishina's area is within 2% of Thomson's at the edge, and 23% less at 1e9 K.

    So past the edge the Eddington limit is higher than the formula gives, and the law is refused.
    """
    edge, hot = exact("1.0001") * _electron_rest / 100, quantity("1e9 K")
    thomson = _qed.thomson_area
    return (
        _scattering.scattering_area(edge) > thomson * exact("0.98")
        and _scattering.scattering_area(_constants.boltzmann * hot) < thomson * exact("0.8")
        and not eddington_limit.applies(sun.brightness, sun.pull, hot, hydrogen_gas)
    )


@theorem
def main_sequence_stars_follow_the_fourth_power_of_their_mass():
    """Five stars of Torres et al., from 0.9 to 5.3 suns, within a factor of 2 of M^4.

    These come from eclipsing binaries, so masses and sizes are measured, and the power follows
    from the size and temperature. At their central values the gaps are 1.14 (HS Aur), 1.04
    (alpha Cen A), 1.32 (V1143 Cyg A), 1.14 (EK Cep A) and 1.03 (U Oph A). The heaviest alone
    rules out a cube and a fifth power. The two stars outside the range are not decided: YY Gem A
    (0.6 suns) is a factor 1.8 below M^4 at its centre and QX Car A (9.25 suns) 1.4, but the
    bounds of both reach past 2, so the law is refused for them and neither is claimed.
    """
    inside = [
        _star("-0.130(32)", "0.898(19)"),  # HS Aur A
        _star("0.190(8)", "1.105(7)"),  # alpha Cen A
        _star("0.450(31)", "1.388(16)"),  # V1143 Cyg A
        _star("1.167(39)", "2.025(23)"),  # EK Cep A
        _star("2.901(27)", "5.273(91)"),  # U Oph A
    ]
    light_yy, mass_yy = _star("-1.135(46)", "0.5992(47)")  # YY Gem A
    light_qx, mass_qx = _star("3.725(41)", "9.25(12)")  # QX Car A
    return (
        all(mass_luminosity(light, size) for light, size in inside)
        and not _within_factor(*inside[-1], 3)
        and not _within_factor(*inside[-1], 5)
        and not mass_luminosity.applies(light_yy, mass_yy)
        and not mass_luminosity.applies(light_qx, mass_qx)
        and not mass_luminosity.applies(0, exact("0.799") * solar_mass)
        and mass_luminosity.applies(0, exact("0.801") * solar_mass)
        and mass_luminosity.applies(0, exact("5.999") * solar_mass)
        and not mass_luminosity.applies(0, exact("6.001") * solar_mass)
        and not mass_luminosity.applies(0, -solar_mass)
    )


@theorem
def the_fourth_power_would_pass_the_eddington_limit_at_100_suns():
    """100 suns would shine 1e8 suns by M^4, over the 3.2e6 that electrons can carry."""
    reach = 100**4 * sun.brightness
    return not mass_luminosity.applies(exact(8), 100 * solar_mass) and not eddington_limit(
        reach, 100 * sun.pull, quantity("1e5 K"), hydrogen_gas
    )


@theorem
def a_neutron_star_of_two_suns_is_no_white_dwarf_but_fits_inside_its_radius():
    """PSR J0740+6620: 2.08 +- 0.07 suns (Fonseca 2021) and 12.39 km (Riley 2021, NICER).

    Its mass, even three standard errors lower, is over the white-dwarf limit, so it is a neutron
    star. PSR J0348+0432 (Antoniadis 2013) is 2.01 +- 0.04. The best fit leaves 2 G M / (R c^2) at
    0.5, under Buchdahl's 8/9, so constant density works. The best fits are above 2 suns, but
    their bounds reach below 2, so the program claims only the white-dwarf limit.
    """
    big = measured("2.08(7)", _FONSECA)
    heavy = measured("2.01(4)", "Antoniadis et al. 2013, Science 340, 1233232")
    radius = measured("12.39(130) km", _RILEY)
    limit = _stars.white_dwarf_limit() / solar_mass
    return (
        big > limit
        and heavy > limit
        and buchdahl_limit(big * sun.pull, radius)
        and not hydrostatic_balance.applies(0, big * sun.pull, quantity("5e17 kg/m^3"), radius)
    )


@theorem
def the_pressure_of_a_dense_star_runs_away_at_buchdahl_limit():
    """The central pressure of a constant-density star runs away as 2GM/(Rc^2) nears 8/9."""
    near = compactness(10**6)
    return (
        abs(near - exact("8/9")) < exact("0.00001")
        and compactness(exact("1/3")) < exact("8/9")
        and not buchdahl_limit(sun.pull, 2 * sun.pull / _c**2)
        and buchdahl_limit(sun.pull, exact("2.3") * sun.pull / _c**2)
        and not buchdahl_limit(sun.pull, exact("2.2") * sun.pull / _c**2)
        and buchdahl_limit(sun.pull, sun.radius)
    )


@theorem
def a_constant_density_star_of_a_neutron_star_radius_has_a_quarter_of_rho_c_squared():
    """At 2.08 suns and 12.39 km, p = P / (rho c^2) is 0.257 for constant density, which is allowed.

    A real neutron star is denser inside than at its surface, so this is only a model.
    """
    pull = exact("2.08") * sun.pull
    s = sqrt(1 - 2 * pull / (exact("12.39") * quantity("1 km") * _c**2))
    p = (1 - s) / (3 * s - 1)
    return quantity("0.25") < p < quantity("0.26")
