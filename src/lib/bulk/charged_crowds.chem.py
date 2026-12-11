"""Charges that feel only the smooth field of all the others (Vlasov), and the waves they carry.

In a hot, thin plasma a charge is not hit by its neighbours one by one. It is pushed by the field of
the whole crowd, so its density in phase space (place and speed) is carried along its path, and
nothing is lost. The linear waves that follow are held against raw physics twice: sheets of charge
in a box, whose number, momentum, and energy are counted, and the linear Vlasov equation written as
an integral over the past (a Volterra equation) and stepped in time. It gives Bohm and Gross's
waves for long waves and Landau's damping for short ones.
"""

from functools import cache as _cache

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


_PLAIN = int | type(exact(1))


def _numbers(name, values, low=None, high=None):
    """Refuse values that are not a non-empty list of plain numbers (in [low, high) if given)."""
    if not isinstance(values, list | tuple) or not values:
        raise ChemError(f"the {name} must be a list of numbers, one for each sheet: {values!r}")
    for x in values:
        if isinstance(x, bool) or not isinstance(x, _PLAIN):
            raise ChemError(f"each of the {name} must be a plain number: {x!r}")
        if low is not None and not low <= x < high:
            raise ChemError(f"each of the {name} must be in the box, from 0 up to 1: {x}")


def _sheets(places, speeds):
    """Refuse places that are not in the box, and speeds that do not match them."""
    _numbers("places", places, 0, 1)
    _numbers("speeds", speeds)
    if len(speeds) != len(places):
        raise ChemError("there must be one speed for each place")


def _fine(x):
    """Round to a multiple of 2^-50, which keeps fractions small in a long sum."""
    return round(x * _FINE) / _FINE


# --- The equation ----------------------------------------------------------------------------


def _smooth_and_short(
    rate, slope_in_place, slope_in_speed, speed, acceleration, density, temperature, duration
):
    """At least ten electrons in the Debye sphere, and a duration of at most a tenth of the Debye
    number over the plasma frequency (a measure of the time between collisions)."""
    terms = (rate, slope_in_place, slope_in_speed, speed, acceleration)
    if any(x is None or isinstance(x, bool | str) for x in terms):  # they may be `unknown`
        return False
    if not all(isinstance(x, Quantity) and x > 0 * x for x in (density, temperature, duration)):
        return False
    if any(
        x.dimension != quantity(f"1 {u}").dimension
        for x, u in ((density, "m^-3"), (temperature, "K"), (duration, "s"))
    ):
        return False
    number = middle(_plasma.debye_number(density, temperature))
    return number >= 10 and middle(duration * _plasma.plasma_frequency(density)) <= number / 10


@law(when=_smooth_and_short)
def vlasov_equation(
    rate, slope_in_place, slope_in_speed, speed, acceleration, density, temperature, duration
):
    """The density f of charges in place and speed is carried along their paths:
    df/dt + v df/dx + a df/dv = 0, where a is the smooth field of all the charges (the one they
    make themselves, from their own density) over the mass.

    It holds without collisions: with at least ten electrons in the Debye sphere, so that the
    field is the average over many, and for a `duration` of at most a tenth of the Debye number
    over the plasma frequency, a measure of the time between collisions (an estimate of the
    order, not a bound). The equation as algebra is true for any f carried in any smooth field;
    what the range adds is that the field is the crowd's own mean one. Outside it, collisions
    add a term on the right that this law leaves out.
    """
    return bool(rate + speed * slope_in_place + acceleration * slope_in_speed == 0 * rate)


# --- Sheets of charge in a box ----------------------------------------------------------------
# Units: the box is 1 long, the plasma frequency 1, the mass 1. Each sheet is a charge in a plane,
# and feels the field that the others and a fixed background of opposite charge make. Sheets pass
# through each other.


def sheet_pushes(places):
    """The acceleration of each sheet of electrons, in a box of length 1 with the same charge of
    ions spread evenly. Gauss's law gives a field that grows by one sheet's share at each sheet
    and falls along the ions, and that has zero mean, so that the potential matches round the box.
    """
    _numbers("places", places, 0, 1)
    n = len(places)
    mean = sum(places) / n
    pushes = [0] * n
    for rank, i in enumerate(sorted(range(n), key=lambda i: places[i])):
        pushes[i] = exact(2 * rank + 1) / (2 * n) - exact("1/2") - (places[i] - mean)
    return pushes


def sheet_energy(places, speeds):
    """The energy of motion plus (n / 2) times the integral of the field squared over the box,
    which is the work that moving the sheets takes against `sheet_pushes`."""
    _sheets(places, speeds)
    n, c = len(places), sum(places) / len(places) - exact("1/2")
    edges, field = [0, *sorted(places), 1], 0
    for j in range(n + 1):
        low, high = j / n - edges[j] + c, j / n - edges[j + 1] + c
        field += (low * low + low * high + high * high) * (edges[j + 1] - edges[j]) / 3
    return sum(v * v for v in speeds) / 2 + n * field / 2


def follow_sheets(places, speeds, step, steps):
    """Let the sheets move for `steps` steps of `step` (kick, drift, kick), and give the state
    after each one as (places, speeds). Places are kept in the box and rounded to 2^-50: the
    speeds are not rounded, so that their sum stays what it was."""
    _sheets(places, speeds)
    if isinstance(step, bool) or not isinstance(step, _PLAIN) or step <= 0:
        raise ChemError(f"the step must be a plain number above zero: {step!r}")
    if isinstance(steps, bool) or not isinstance(steps, int) or steps < 0:
        raise ChemError(f"the steps must be a whole number, zero or more: {steps!r}")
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
    the dispersion relation, and twice and four times the step move each by under 1e-4. It refuses a
    reach above 1/2, where it was not compared with anything, and a ripple with no five zeros in
    40 time units.
    """
    if isinstance(reach, Quantity) and reach.dimension == pi.dimension:
        reach = middle(reach).value
    if isinstance(reach, bool) or not isinstance(reach, int | type(exact(1))) or reach <= 0:
        raise ChemError(f"the reach must be a plain number above zero: it is {reach!r}")
    if reach > exact("1/2"):
        raise ChemError(
            f"the reach {reach} is above 1/2, where the wave dies within a swing or two and "
            "zeros of the ripple are not a wave: ask for 1/2 or less"
        )
    return _read_wave(_fine(reach))


@_cache
def _read_wave(reach, /):
    """`langmuir_wave` for a reach rounded to 2^-50, which it remembers (arguments by place)."""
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


def _below_a_fifth(density, temperature, wavenumber):
    """The wave is long: its wavenumber times the Debye length is at most 1/5."""
    for x, unit in ((density, "m^-3"), (temperature, "K"), (wavenumber, "m^-1")):
        if not isinstance(x, Quantity) or x.dimension != quantity(f"1 {unit}").dimension:
            return False
        if not x > 0 * x:
            return False
    return middle(wavenumber * _plasma.debye_length(density, temperature)) <= exact("1/5")


@reduction(
    of=_swing,
    when=_below_a_fifth,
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
    linear Vlasov equation it is 0.4% low at 0.2, 1.5% low at 1/4, and 3% low at 0.3. It has no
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
    crowd = (quantity("1e18 m^-3"), quantity("1e6 K"), quantity("1 ns"))
    return (
        carried
        and refused
        and vlasov_equation(rate, in_place, in_speed, exact("1/2"), exact("1/5"), *crowd)
        and not vlasov_equation(rate, in_place, in_speed, exact("1/2"), exact("2/5"), *crowd)
    )


@theorem
def a_crowd_that_makes_its_own_field_swings_at_the_plasma_frequency_with_any_speeds():
    """Shown for every case, for the field that the crowd makes itself. Electrons spread evenly
    with any distribution of speeds f0(v) feel no field from their density, but their mean speed u
    is a current: E changes as q n u / eps (Ampere, as the ions are still), and each electron
    accelerates at -q E / m. So f(x, v, t) = f0(v - u(t)) has df/dt = -u' f0', no slope in place,
    and `vlasov_equation` holds for every f0', E, and speed, at every density, temperature
    and duration where it applies. The same two rules give E'' = -(q^2 n / eps m) E, whatever
    the speeds: the wave swings at the plasma frequency (checked against `plasma`, which has
    the same formula) with no thermal term, as Bohm and Gross has none at a wavenumber of zero.

    A field twice that of the current gives E'' = -2 w^2 E: refused with a case. A push of twice
    -q E / m against the same drift fails the equation, and so does a crowd with under ten
    electrons in its Debye sphere or one watched for far longer than it has between collisions
    (the range, `applies`, is False).
    """
    n, slope = unknown("n", "m^-3", above=0), unknown("f0'", "s m^-1")
    charge, eps = unknown("q", "C", above=0), unknown("eps", "kg^-1 m^-3 s^4 A^2", above=0)
    mass, speed = unknown("m", "kg", above=0), unknown("v", "m/s")
    field, mean = unknown("E", "V/m"), unknown("u", "m/s")
    pull = -charge * field / mass
    rates = [(field, charge * n * mean / eps), (mean, pull)]
    drift = change(mean, rates)
    none = 0 * quantity("1 m^-1")
    crowd = (quantity("1e18 m^-3"), quantity("1e6 K"), quantity("1 ns"))
    carried = vlasov_equation(-drift * slope, none, slope, speed, pull, *crowd)
    swing = show(change(change(field, rates), rates) == -(charge**2 * n / (eps * mass)) * field)
    doubled = [(field, 2 * charge * n * mean / eps), (mean, pull)]
    try:
        show(change(change(field, doubled), doubled) == -(charge**2 * n / (eps * mass)) * field)
        refused = False
    except ChemError as error:
        refused = "does not hold in every case" in str(error)
    try:
        wrong = bool(vlasov_equation(-drift * slope, none, slope, speed, 2 * pull, *crowd))
    except ChemError as error:
        wrong = "does not hold in every case" not in str(error)
    omega = _plasma.plasma_frequency(crowd[0])
    return (
        carried
        and swing
        and refused
        and not wrong
        and agrees(_e**2 * crowd[0] / (_eps * _m_e), omega**2)
        and not vlasov_equation.applies(
            0, 0, 0, 0, 0, quantity("1e30 m^-3"), quantity("1e3 K"), quantity("1 ns")
        )
        and not vlasov_equation.applies(0, 0, 0, 0, 0, *crowd[:2], quantity("1 s"))
        and vlasov_equation.applies(0, 0, 0, 0, 0, *crowd)
    )


@theorem
def a_step_of_kick_and_drift_keeps_the_phase_area_for_every_case():
    """Shown for every case. A kick (v' = v + h a(x)) followed by a drift (x' = x + h v'), in a
    field whose acceleration has any slope g, with any step h, maps a small patch of place and
    speed to one of the same area: the Jacobian determinant is 1. `follow_sheets` takes a half
    kick, a drift, and a half kick, each of which is a shear of area 1 in the same way. Phase
    area is what f is carried over, so the number of charges, its integral, stays. A step that
    took the kick twice does not: refused, with a case.
    """
    h, g = unknown("h", "s", above=0), unknown("g", "s^-2")
    # Drift after a kick: x' = x + h (v + h a(x)), v' = v + h a(x), and a(x) has the slope g.
    area = show((1 + h * h * g) * 1 - h * (h * g) == 1)
    try:
        show((1 + h * h * g) * 1 - 2 * h * (h * g) == 1)
        refused = False
    except ChemError as error:
        refused = "does not hold in every case" in str(error)
    return area and refused


_OFFSETS = [exact(t) for t in ("1/40", "-1/30", "1/50", "-1/20", "1/25", "0", "-1/40", "1/60")]
_SPEEDS = [exact(t) for t in ("1/10", "-1/5", "3/10", "0", "-1/10", "1/5", "1/20", "-3/20")]
_START = [exact(2 * i + 1) / 16 + offset for i, offset in enumerate(_OFFSETS)]


def _drift(places, speeds, step, steps):
    """The most that the energy differs from its start, as a share, and whether the sheets
    ever passed each other, and whether the sum of the speeds was exactly the start's."""
    start, momentum = sheet_energy(places, speeds), sum(speeds)
    states = follow_sheets(places, speeds, step, steps)
    order = sorted(range(len(places)), key=lambda i: places[i])
    passed = any(sorted(range(len(x)), key=lambda i: x[i]) != order for x, _ in states)
    most = max(abs(sheet_energy(x, v) / start - 1) for x, v in states)
    kept = all(sum(v) == momentum and len(x) == len(places) for x, v in states)
    return most, passed, kept and all(0 <= q < 1 for x, _ in states for q in x)


@theorem
def eight_sheets_keep_their_number_their_momentum_and_their_energy():
    """Eight sheets in a box, 64 steps of 1/16 (4 in time units of 1 over the plasma frequency).
    Slow sheets that never pass each other: the sum of their speeds is exactly what it was, they all
    stay in the box, and the energy `sheet_energy` moves by under 4e-5 of itself at the start
    (3.9e-5 here), a quarter of that at half the step, because the force is smooth.

    Fast sheets that pass each other (10 times those speeds): the sum is still exact, but the
    force jumps when two meet, so the energy moves by 2.4%, 1.7%, and 0.81% at steps of 1/16, 1/32,
    and 1/64, and (in longer runs outside this check) 0.19% at 1/128 and 0.024% at 1/1024. It falls
    with the step, though not smoothly, so it is a stepping error that shrinks and not a loss
    of energy by the equation. This run shows nothing about the size of the error at other speeds.
    """
    slow = [v / 10 for v in _SPEEDS]
    near = [exact(2 * i + 1) / 16 + offset / 2 for i, offset in enumerate(_OFFSETS)]
    one, half, quarter = (_drift(near, slow, exact("1/16") / 2**i, 64 * 2**i) for i in range(3))
    fast = [_drift(_START, _SPEEDS, exact("1/16") / 2**i, 64 * 2**i) for i in range(3)]
    return (
        one[0] < exact("4e-5")
        and half[0] < one[0] / 3
        and quarter[0] < half[0] / 3
        and not any(run[1] for run in (one, half, quarter))
        and all(run[2] for run in (one, half, quarter))
        and all(run[2] for run in fast)
        and all(run[1] for run in fast)
        and fast[1][0] < fast[0][0]
        and fast[2][0] < fast[1][0] / 2
        and fast[2][0] < exact("0.01")
    )


@theorem
def sheets_push_apart_like_the_charges_that_electrostatics_has_but_not_less_with_the_gap():
    """Two electrons repel (`electrostatics`), so two sheets that are close do. A sheet makes the
    same field at any distance (Gauss), so the push on the right sheet minus that on the left one
    is the share of one sheet in the box, 1/2 for two, less the gap: 0.49 at a gap of 1/100 and
    0.499 at 1/1000, while the Coulomb push of two charges grows 100 times as the gap shrinks 10
    times. That goes with the field of two point charges, which the sheets do not have.
    """
    gaps = (exact("1/100"), exact("1/1000"))
    pairs = [sheet_pushes([exact("1/2") - gap / 2, exact("1/2") + gap / 2]) for gap in gaps]
    relative = [right - left for left, right in pairs]
    push = [_electrostatics.force(-_e, -_e, gap * quantity("1 m")) for gap in gaps]
    return (
        all(r > 0 for r in relative)
        and all(p > 0 * p for p in push)
        and relative[0] == exact("1/2") - gaps[0]
        and relative[1] == exact("1/2") - gaps[1]
        and agrees(push[1] / push[0], 100)
        and relative[1] / relative[0] < exact("1.03")
        and sheet_pushes([exact("1/6"), exact("1/2"), exact("5/6")]) == [0, 0, 0]
    )


def _case(reach, density, temperature):
    """The wavenumber that gives `reach` Debye lengths in this plasma."""
    return density, temperature, reach / _plasma.debye_length(density, temperature)


@theorem
def waves_up_to_a_fifth_of_a_debye_length_swing_within_half_a_percent_of_bohm_and_gross():
    """The formula `bohm_gross_frequency` against the linear Vlasov equation (`langmuir_wave`).

    Four plasmas from 1e10 to 1e24 electrons per cubic metre and 1e3 to 1e8 K, at 0.05, 0.1, 0.15,
    and 0.199 of a Debye length, where the formula is 0.04%, 0.17%, 0.15%, and 0.42% low (the
    equation itself is about 0.1% off the root of the dispersion relation, which is why the gap
    does not grow smoothly). Different plasmas at one reach give the same gap, so this checks the
    units of the formula; the reach is what checks its physics. Just outside, at 0.25 and 0.3
    (where `applies` is False, and the formula refuses to run) it is 1.5% and 2.9% low, and at 0.5
    it is 6.6% low. The wave with a 1 in place of the 3 is 4% low at 0.2: it would fail.

    The dispersion relation, worked out apart in a scratch run (roots of 1 + (1 + z Z(z)) / k^2 = 0
    with the plasma dispersion function Z, which this program does not have), gives 1.0640 plasma
    frequencies at 0.2 and a damping of 5.5e-5. The equation here has 1.0629 there, 0.1% low, so
    Bohm and Gross (1.0583) is 0.54% low, as a formula cut after the first term should be. It is a
    computed value, not a measurement.
    """
    plasmas = [
        (quantity(f"{n} m^-3"), quantity(f"{t} K"), exact(r))
        for n, t, r in (
            ("1e10", "1e3", "1/20"),
            ("1e14", "1e4", "1/10"),
            ("1e18", "1e6", "3/20"),
            ("1e24", "1e8", "199/1000"),
        )
    ]
    cases = [_case(r, n, t) for n, t, r in plasmas]
    outside = [_case(r, *plasmas[2][:2]) for r in (exact("1/4"), exact("3/10"), exact("1/2"))]
    density, temperature, wavenumber = cases[3]
    one_for_three = sqrt(
        _plasma.plasma_frequency(density) ** 2 + wavenumber**2 * _k * temperature / _m_e
    )
    apart = exact("1.0640")  # the root at 0.2 of the dispersion relation, from a scratch run
    at_a_fifth = _case(exact("1/5"), *plasmas[2][:2])
    swing = bohm_gross_frequency.raw(*at_a_fifth) / _plasma.plasma_frequency(at_a_fifth[0])
    return (
        all(bohm_gross_frequency.applies(*case) for case in cases)
        and all(bohm_gross_frequency.gap(*case) < exact("0.0045") for case in cases)
        and exact("0.004") < bohm_gross_frequency.gap(*cases[3])
        and not any(bohm_gross_frequency.applies(*case) for case in outside)
        and exact("0.013") < bohm_gross_frequency.gap(*outside[0]) < exact("0.016")
        and exact("0.027") < bohm_gross_frequency.gap(*outside[1]) < exact("0.031")
        and exact("0.06") < bohm_gross_frequency.gap(*outside[2]) < exact("0.07")
        and abs(one_for_three / bohm_gross_frequency.raw(*cases[3]) - 1) > exact("0.03")
        and abs(swing / apart - 1) < exact("0.002")
    )


@theorem
def waves_of_many_debye_lengths_swing_at_the_plasma_frequency_and_barely_fade():
    """Cold plasma, from the equation: at 1/50 of a Debye length the wave swings at 1.0007 plasma
    frequencies (within 0.2% of 1) and is not damped (under 1e-3). `plasma_frequency` of
    `plasma` gives the formula that `bohm_gross_frequency` has at a wavenumber near zero, to a
    part in a million.
    """
    frequency, damping = langmuir_wave(exact("1/50"))
    density, temperature = quantity("1e18 m^-3"), quantity("1e6 K")
    cold = bohm_gross_frequency(density, temperature, quantity("1 m^-1"))
    return (
        abs(frequency - 1) < exact("0.002")
        and abs(damping) < exact("0.001")
        and abs(cold / _plasma.plasma_frequency(density) - 1) < exact("1e-6")
    )


@theorem
def a_wave_of_half_a_debye_length_loses_15_percent_of_its_size_per_radian_as_landau_found():
    """The root of the linear theory is 1.4156 plasma frequencies and a damping of 0.1533 for a
    wavenumber of 1/2 over the Debye length (a contour dynamics paper, arXiv 2102.00866, which
    takes it from the linear theory: it is worked out and not measured). The equation here
    (`langmuir_wave`), which does not use that root, gives 1.41562 and 0.15332: within 5e-4 and
    1e-3. Twice and four times the step move each by under 1e-4.

    The cold plasma has no damping, and Bohm and Gross' formula is 6.6% low in the frequency
    there and out of range: neither says that the wave falls to 1/e in 6.5 time units with no
    collisions. At 0.3 the damping is 0.0128, a twelfth of that, since few charges move at the
    speed of the wave.

    There is no measurement here. Malmberg and Wharton (1964) measured this damping for waves on
    a plasma, but the paper could not be opened, so its numbers are left out.
    """
    frequency, damping = langmuir_wave(exact("1/2"))
    _, weaker = langmuir_wave(exact("3/10"))
    return (
        abs(frequency - _PUBLISHED_FREQUENCY) < exact("5e-4")
        and abs(damping - _PUBLISHED_DAMPING) < exact("1e-3")
        and exact("0.012") < weaker < exact("0.014")
        and damping > 10 * weaker
    )


@theorem
def a_wave_that_is_not_there_or_a_plasma_that_is_not_is_refused():
    """A reach of zero or below, a word in place of a number, a wave with a density of zero, and a
    temperature or wavenumber below zero are refused with what to change; the range is False for
    them, and does not raise. A reach of 2 is refused: the method is not tried beyond 1/2.
    So are sheets outside the box, speeds that do not match them, and a step of zero."""
    density, temperature, wavenumber = (
        quantity("1e18 m^-3"),
        quantity("1e6 K"),
        quantity("1e3 m^-1"),
    )
    refused = []
    for call in (
        lambda: langmuir_wave(0),
        lambda: langmuir_wave("a"),
        lambda: langmuir_wave(exact(2)),
        lambda: bohm_gross_frequency.raw(density, temperature, 0 * wavenumber),
        lambda: bohm_gross_frequency.raw(-density, temperature, wavenumber),
        lambda: bohm_gross_frequency.raw(density, temperature, 5),
        lambda: sheet_pushes([exact(2)]),
        lambda: sheet_pushes(None),
        lambda: follow_sheets([exact("1/2")], [0, 0], exact("1/10"), 3),
        lambda: follow_sheets([exact("1/2")], [0], 0, 3),
        lambda: follow_sheets([exact("1/2")], [True], exact("1/10"), 3),
    ):
        try:
            call()
            refused.append(False)
        except ChemError:
            refused.append(True)
    return (
        all(refused)
        and not bohm_gross_frequency.applies(0 * density, temperature, wavenumber)
        and not bohm_gross_frequency.applies(density, -temperature, wavenumber)
        and not bohm_gross_frequency.applies(density, temperature, 0 * wavenumber)
    )
