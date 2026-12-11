"""Charges that feel only the smooth field of all the others (Vlasov), and the waves they carry.

In a hot, thin plasma a charge is not hit by its neighbours one by one. It is pushed by the field of
the whole crowd, so its density in phase space (place and speed) is carried along its path, and
nothing is lost. The linear waves that follow are held against raw physics twice: sheets of charge
in a box, whose number, momentum, and energy are counted, and the linear Vlasov equation written as
an integral over the past (a Volterra equation) and stepped in time. It gives Bohm and Gross's
waves for long waves and Landau's damping for short ones.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_k, _e, _eps = (_constants.boltzmann, _constants.elementary_charge, _constants.vacuum_permittivity)
_m_e = use("particles").electron.mass
_plasma, _electrostatics = use("plasma"), use("electrostatics")

# Contour dynamics paper for the one-dimensional Vlasov-Poisson plasma, arXiv 2102.00866: "From the
# linear theory, real and imaginary parts of the eigenfrequency for k = 0.5 are evaluated as
# omega_r = 1.4156 and gamma = -0.1533" (k in units of 1 / Debye length, omega in plasma
# frequencies). It is worked out from the dispersion relation, so it is not a measurement.
_PUBLISHED_FREQUENCY, _PUBLISHED_DAMPING = exact("1.4156"), exact("0.1533")

_FINE = 2**50


def _need(unit, **values):
    """Refuse a value that is not a quantity in `unit` (or of its kind), or not above zero."""
    for name, x in values.items():
        if not (isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension):
            raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind: {x!r}")
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _fine(x):
    """Round to a multiple of 2^-50, which keeps fractions small in a long sum."""
    return round(x * _FINE) / _FINE


# --- The equation ----------------------------------------------------------------------------


@law
def vlasov_equation(rate, slope_in_place, slope_in_speed, speed, acceleration):
    """The density f of charges in place and speed is carried along their paths:
    df/dt + v df/dx + a df/dv = 0, where a is the smooth field of all, over the mass.

    It says that f does not change for a charge that moves with speed v and acceleration a. It
    holds without collisions, where the field is the average over many charges.
    """
    return rate + speed * slope_in_place + acceleration * slope_in_speed == 0 * rate


# --- Sheets of charge in a box ----------------------------------------------------------------
# Units: the box is 1 long, the plasma frequency 1, the mass 1. Each sheet is a charge in a plane,
# and feels the field that the others and a fixed background of opposite charge make. Sheets pass
# through each other.


def sheet_pushes(places):
    """The acceleration of each sheet of electrons, in a box of length 1 with the same charge of
    ions spread evenly. Gauss's law gives a field that grows by one sheet's share at each sheet
    and falls along the ions, and that has zero mean, so that the potential matches round the box.
    """
    n = len(places)
    mean = sum(places) / n
    pushes = [0] * n
    for rank, i in enumerate(sorted(range(n), key=lambda i: places[i])):
        pushes[i] = exact(2 * rank + 1) / (2 * n) - exact("1/2") - (places[i] - mean)
    return pushes


def sheet_energy(places, speeds):
    """The energy of motion plus (n / 2) times the integral of the field squared over the box,
    which is the work that moving the sheets takes against `sheet_pushes`."""
    n, c = len(places), sum(places) / len(places) - exact("1/2")
    edges, field = [0] + sorted(places) + [1], 0
    for j in range(n + 1):
        low, high = j / n - edges[j] + c, j / n - edges[j + 1] + c
        field += (low * low + low * high + high * high) * (edges[j + 1] - edges[j]) / 3
    return sum(v * v for v in speeds) / 2 + n * field / 2


def follow_sheets(places, speeds, step, steps):
    """Let the sheets move for `steps` steps of `step` (kick, drift, kick), and give the state
    after each one as (places, speeds). Places are kept in the box and rounded to 2^-50: the
    speeds are not rounded, so that their sum stays what it was."""
    places, speeds, states = list(places), list(speeds), []
    pushes = sheet_pushes(places)
    for _ in range(steps):
        speeds = [v + step * a / 2 for v, a in zip(speeds, pushes, strict=True)]
        places = [_fine((x + step * v) % 1) for x, v in zip(places, speeds, strict=True)]
        pushes = sheet_pushes(places)
        speeds = [v + step * a / 2 for v, a in zip(speeds, pushes, strict=True)]
        states.append((places, speeds))
    return states


# --- Waves ------------------------------------------------------------------------------------


def _zero(before, now, slope_before, slope_now, step):
    """Where a smooth curve with these two values and slopes, a `step` apart, crosses zero (a
    cubic through them, found by three Newton steps from the straight line), and its slope there."""
    x = before / (before - now)

    def value(x):
        return (
            (2 * x**3 - 3 * x**2 + 1) * before
            + (x**3 - 2 * x**2 + x) * step * slope_before
            + (-2 * x**3 + 3 * x**2) * now
            + (x**3 - x**2) * step * slope_now
        )

    def slope(x):
        return (
            (6 * x**2 - 6 * x) * before
            + (3 * x**2 - 4 * x + 1) * step * slope_before
            + (-6 * x**2 + 6 * x) * now
            + (3 * x**2 - 2 * x) * step * slope_now
        ) / step

    for _ in range(3):
        x -= value(x) / slope(x)
    return x, slope(x)


def langmuir_wave(reach):
    """Frequency and damping of a wave, in plasma frequencies, with `reach` = wavenumber times the
    Debye length, from the linear Vlasov equation for electrons with Maxwell's speeds.

    A small density ripple u(t) obeys u(t) = exp(-r^2 t^2 / 2) - integral from 0 to t of
    (t - s) exp(-r^2 (t - s)^2 / 2) u(s) ds, which each charge's free flight and Poisson's law
    give (time in units of one over the plasma frequency). It is stepped by the trapezoid rule,
    1/20 of a time unit at a time. The wave is read off the 3rd and 5th zero of u: the frequency
    from the time between them, and the damping from how much the slope there fell. The first
    zeros are skipped because solutions that die faster still show in them. It is an estimate
    with no bound: at reach 1/2 it gives 1.41562 and 0.15332, against 1.41566 and 0.15336 of
    the dispersion relation, and twice the step moves them by 2e-4 and 3e-4. It refuses what
    has not five zeros in 40 time units.
    """
    if isinstance(reach, Quantity):
        reach = middle(reach).value
    if isinstance(reach, bool) or not isinstance(reach, int | type(exact(1))) or reach <= 0:
        raise ChemError(f"the reach must be a plain number above zero: it is {reach!r}")
    step, rate = exact("1/20"), reach * reach / 2
    kernel, ripple, zeros, slopes, pending = [0], [exact(1)], [], [], None
    while len(zeros) < 5:
        n = len(ripple)
        if n > 800:
            raise ChemError(f"no wave: the ripple at reach {reach} does not swing 5 times in 40")
        time = n * step
        free = _fine(middle(exp(-rate * time * time)).value)
        kernel.append(_fine(time * free))
        past = kernel[n] * ripple[0] / 2 + sum(kernel[n - j] * ripple[j] for j in range(1, n))
        ripple.append(_fine(free - step * past))
        if pending is not None:  # the slopes at both ends of the step need the value after it
            m, pending = pending, None
            low = (
                (ripple[m] - ripple[m - 2]) / (2 * step)
                if m > 1
                else (ripple[m] - ripple[0]) / step
            )
            high = (ripple[m + 1] - ripple[m - 1]) / (2 * step)
            x, slope = _zero(ripple[m - 1], ripple[m], low, high, step)
            zeros.append((m - 1 + x) * step)
            slopes.append(abs(slope))
        if (ripple[n - 1] > 0) != (ripple[n] > 0):
            pending = n
    period = zeros[4] - zeros[2]
    return 2 * pi / period, log(slopes[2] / slopes[4]) / period


def _swing(density, temperature, wavenumber):
    """Raw: the frequency of a wave in a plasma of electrons at rest on average, from the
    linear Vlasov equation (`langmuir_wave`), where the time unit is the plasma frequency."""
    reach = wavenumber * _plasma.debye_length(density, temperature)
    return langmuir_wave(reach)[0] * _plasma.plasma_frequency(density)


def _below_a_quarter(density, temperature, wavenumber):
    """The wave is long: its wavenumber times the Debye length is at most 1/5."""
    if not all(x > 0 * x for x in (density, temperature, wavenumber)):
        return False
    return middle(wavenumber * _plasma.debye_length(density, temperature)) <= exact("1/5")


@reduction(
    of=_swing,
    when=_below_a_quarter,
    tried=[
        (quantity("1e16 m^-3"), quantity("1e5 K"), quantity("8e2 m^-1")),
        (quantity("1e16 m^-3"), quantity("1e5 K"), quantity("3e2 m^-1")),
        (quantity("1e18 m^-3"), quantity("1e6 K"), quantity("2e3 m^-1")),
        (quantity("1e18 m^-3"), quantity("1e6 K"), quantity("2.8e3 m^-1")),
    ],
    within=exact("0.01"),
)
def bohm_gross_frequency(density, temperature, wavenumber):
    """The frequency of an electron wave is the root of (plasma frequency)^2 + 3 k^2 k_B T / m
    (Bohm and Gross), for the wavenumber k.

    Approximate: it is the first terms of an expansion in k times the Debye length. Against the
    linear Vlasov equation it is 0.4% high at 0.2 and 1.5% low at 1/4, and 3% low at 0.3. It has no
    damping, which Landau's is 0.1533 at 0.5 and exponentially small below.
    """
    _need("m^-3", density=density)
    _need("K", temperature=temperature)
    _need("m^-1", wavenumber=wavenumber)
    return sqrt(
        _plasma.plasma_frequency(density) ** 2 + 3 * wavenumber**2 * _k * temperature / _m_e
    )


# --- Theorems ---------------------------------------------------------------------------------


@theorem
def a_density_is_carried_along_every_path_in_a_steady_field():
    """In a field that gives every charge the acceleration a, the numbers s1 = x - v t + a t^2 / 2
    and s2 = v - a t do not change along any path, whatever x, v, t, and a are (shown for every
    case). So any density that depends on them alone is carried, which is what `vlasov_equation`
    says. Taking twice the acceleration along the path breaks it: refused, with a case.

    For f = 1 / (1 + s1^2 + s2^2) at x = 1/3, v = 1/2, t = 2, a = 1/5 (plain numbers, with the
    slopes worked out by hand) the law holds for a, and fails for 2 a.
    """
    x, v, t = unknown("x", "m"), unknown("v", "m/s"), unknown("t", "s")
    a = unknown("a", "m s^-2")
    first, second = x - v * t + a * t**2 / 2, v - a * t
    carried = show(change(first, [(x, v), (v, a), (t, 1)]) == 0) and show(
        change(second, [(x, v), (v, a), (t, 1)]) == 0
    )
    try:
        show(change(first, [(x, v), (v, 2 * a), (t, 1)]) == 0)
        refused = False
    except ChemError as error:
        refused = "does not hold in every case" in str(error)

    # f = 1 / D with D = 1 + s1^2 + s2^2, so each slope of f is minus that of D over D^2.
    place, speed, time, push = exact("1/3"), exact("1/2"), exact(2), exact("1/5")
    s1 = place - speed * time + push * time**2 / 2
    s2 = speed - push * time
    down = -1 / (1 + s1**2 + s2**2) ** 2
    # (s1 and s2 change with time by -v + a t and -a, with place by 1 and 0, with speed by -t and 1)
    slopes = (
        down * 2 * (s1 * (-speed + push * time) + s2 * -push),
        down * 2 * s1,
        down * 2 * (s1 * -time + s2),
    )
    rate, in_place, in_speed = slopes
    return (
        carried
        and refused
        and vlasov_equation(rate, in_place, in_speed, exact("1/2"), exact("1/5"))
        and not vlasov_equation(rate, in_place, in_speed, exact("1/2"), exact("2/5"))
    )
