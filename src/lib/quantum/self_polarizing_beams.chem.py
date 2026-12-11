"""Electrons in a storage ring turn their spins against the field, all by themselves.

Each time a fast electron bends in a magnet it sheds light, and a very few of those photons flip its
spin. Flipping against the field is a little likelier than flipping back, so a beam polarizes by up
to 8 / (5 sqrt 3) = 92.4%, in a time that falls as the fifth power of the energy (Sokolov and Ternov,
1964). Positrons settle along the field. The two flip rates are taken from their paper, not derived:
that needs the Dirac equation in a magnetic field. What follows from them is held here: the limit,
the build-up, the average over a ring that is not all magnet, and the rings of the world.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck
_dipoles = use("radiating_charges")
_moments = use("magnetic_moments")
_particles = use("particles")
_simulation = use("simulation")
_electron = _particles.electron.mass
_r_e = _dipoles.classical_electron_radius

# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))
_root_3 = sqrt(3)
_GEV, _KM, _HOUR = quantity("1 GeV"), quantity("1 km"), quantity("1 h")

polarization_limit = 8 / (5 * _root_3)
"""The most that flips alone can reach: (toward - away) / (toward + away) of the two rates."""


def _like(value, unit):
    """Whether `value` is a quantity in this unit, or in a unit of its kind."""
    return isinstance(value, Quantity) and value.dimension == quantity(f"1 {unit}").dimension


def _stretch(energy):
    """The Lorentz factor: the total energy, with the rest energy, over m c^2."""
    return energy / (_electron * _c**2)


def _scale(energy, radius):
    """The rate r_e hbar gamma^5 / (m rho^3), of which both flip rates are a share."""
    if not _like(energy, "J"):
        raise ChemError(f"the energy must be a quantity in J, such as 45 GeV: {energy!r}")
    if not _like(radius, "m"):
        raise ChemError(f"the bending radius must be a quantity in m: {radius!r}")
    if not radius > 0 * radius:
        raise ChemError(f"the bending radius must be above zero: it is {radius}")
    if not _stretch(energy) > 1:
        raise ChemError(
            f"the energy is the total energy, with the rest energy, and must be above "
            f"m c^2 = 0.511 MeV: it is {energy}"
        )
    return _r_e * _hbar * _stretch(energy) ** 5 / (_electron * radius**3)


def flip_rates(energy, radius):
    """The two spin-flip rates of an electron in a bend, as (toward, away).

    `toward` flips into the direction that the beam settles in, `away` out of it. They are
    (5 sqrt 3 / 16) r_e hbar gamma^5 / (m rho^3) times 1 + 8 / (5 sqrt 3) and 1 - 8 / (5 sqrt 3),
    as Sokolov and Ternov found. They are taken from the paper, not derived.
    """
    k = _scale(energy, radius)
    return k * (5 * _root_3 / 16 + exact("1/2")), k * (5 * _root_3 / 16 - exact("1/2"))


def build_up_time(energy, radius):
    """The time constant of the build-up in a ring that is all magnet, of one bending radius."""
    return polarization_limit / _scale(energy, radius)


def ring_build_up_time(energy, radius, circumference):
    """The same for a ring of which only part bends, at `radius` in the magnets.

    The rate goes as 1 / rho^3, averaged around the ring. The magnets bend the beam through one
    turn, 2 pi rho of length, so the time grows by circumference / (2 pi rho).
    """
    if not _like(circumference, "m"):
        raise ChemError(f"the circumference must be a quantity in m: {circumference!r}")
    if not circumference >= 2 * pi * radius:
        raise ChemError(
            f"a ring that bends the beam through a full turn at radius {radius} is at least "
            f"2 pi rho long: the circumference {circumference} is too short"
        )
    return build_up_time(energy, radius) * circumference / (2 * pi * radius)


def polarization_after(energy, radius, time):
    """The polarization in the direction it settles in, a time after the beam is unpolarized."""
    if not _like(time, "s") or time < 0 * time:
        raise ChemError(f"the time must be a quantity in s, not below zero: {time!r}")
    return polarization_limit * (1 - exp(-time / build_up_time(energy, radius)))


def settles_along_field(charge_):
    """+1 if a beam of this charge polarizes along the field, -1 if against it."""
    if charge_ == 0:
        raise ChemError("a particle with no charge does not radiate in a field: no polarization")
    return 1 if charge_ > 0 else -1


def _in_range(energy, radius):
    """Never raises: the electron has gamma above 100, and a photon takes under 1% of its energy."""
    if not (_like(energy, "J") and _like(radius, "m") and radius > 0 * radius):
        return False
    stretch = _stretch(energy)
    return stretch > 100 and 3 * _hbar * stretch**2 / (2 * _electron * _c * radius) < exact("1/100")


def _classical_beam(limit, time, energy, radius):
    """The electron has a Lorentz factor above 100, and a photon takes under 1% of its energy."""
    return _in_range(energy, radius)


@law(when=_classical_beam)
def sokolov_ternov(limit, time, energy, radius):
    """A beam in a bend polarizes to 8 / (5 sqrt 3) in 8 m rho^3 / (5 sqrt 3 r_e hbar g^5).

    Holds for a flat ring with no spin rotators and no depolarization, which lower the limit
    and change the time. Where a photon takes more than 1% of the energy the rates are no longer
    these, and nothing here says by how much.
    """
    closed = 8 * _electron * radius**3 / (5 * _root_3 * _r_e * _hbar * _stretch(energy) ** 5)
    return agrees(limit, 8 / (5 * _root_3)) and agrees(time, closed)


def _ring_beam(limit, time, energy, radius, circumference):
    """The same beam, in a ring at least 2 pi rho long."""
    return (
        _in_range(energy, radius) and _like(circumference, "m") and circumference >= 2 * pi * radius
    )


@law(when=_ring_beam)
def ring_average(limit, time, energy, radius, circumference):
    """In a flat ring bent at one radius over part of its length, the limit stays and the time grows.

    The time is multiplied by circumference / (2 pi rho).
    """
    stretched = build_up_time(energy, radius) * circumference / (2 * pi * radius)
    return agrees(limit, polarization_limit) and agrees(time, stretched)


@law
def against_or_along(direction, charge_):
    """Electrons polarize against the field (-1), positrons along it (+1)."""
    return direction == settles_along_field(charge_)


def _follow_the_rates(energy, radius, time):
    """Change the polarization by the two flip rates, in 400 steps with a midpoint rule.

    In a step it changes by toward * (1 - P) - away * (1 + P), for half of 1 - P and 1 + P of
    the beam in each state. No formula for the limit or the time is used. The bounds do not cover
    the steps: with 800 steps the answer moves by under 0.0001% in the range.
    """
    toward, away = flip_rates(energy, radius)
    step = time / 400
    p = 0 * _ROUND
    for _ in range(400):
        slope = toward * (1 - p) - away * (1 + p)
        guess = p + slope * step
        p += (slope + toward * (1 - guess) - away * (1 + guess)) / 2 * step
    return p


def _within_five_times(energy, radius, time):
    """The beam is in range, and the time is from 0 to 5 times the build-up time."""
    return (
        _in_range(energy, radius)
        and _like(time, "s")
        and 0 * time <= time <= 5 * build_up_time(energy, radius)
    )


_flat = (45 * _GEV, 3 * _KM)


@reduction(
    of=_follow_the_rates,
    when=_within_five_times,
    tried=[
        (*_flat, _HOUR),
        (*_flat, 4 * _HOUR),
        (100 * _GEV, 3 * _KM, quantity("5 min")),
        (5 * _GEV, quantity("30 m"), _HOUR),
    ],
    within=exact("0.002"),
)
def polarization_by_formula(energy, radius, time):
    """The polarization is 8 / (5 sqrt 3) times 1 - exp(-t / tau), with the time constant tau."""
    return polarization_after(energy, radius, time)


def _toss_electrons(energy, radius, time):
    """Give 2000 electrons a die each, and flip each with the chance of its rate in a step.

    Half start in each state. In each of 50 steps an electron flips with the chance rate times
    step, from its own state. The polarization is how many more are settled than not. Chance
    scatters it by up to 3.5% of its value in the range, and the die is the same every time. With
    100 and 200 steps the largest gap in the range is 2.2% and 3.5%: chance, not steps.
    """
    toward, away = flip_rates(energy, radius)
    step = time / 50
    chance_in, chance_out = middle(toward * step).value, middle(away * step).value
    dice, count = _simulation.Dice(7), 2000
    settled, others = count // 2, count - count // 2
    for _ in range(50):
        gone_in = sum(dice.happens(chance_in) for _ in range(others))
        gone_out = sum(dice.happens(chance_out) for _ in range(settled))
        settled, others = settled + gone_in - gone_out, others - gone_in + gone_out
    return exact(settled - others) / count


def _worth_throwing(energy, radius, time):
    """The beam is in range, and the time is from 1 to 2 times the build-up time."""
    return (
        _in_range(energy, radius)
        and _like(time, "s")
        and build_up_time(energy, radius) <= time <= 2 * build_up_time(energy, radius)
    )


@reduction(
    of=_toss_electrons,
    when=_worth_throwing,
    tried=[
        (*_flat, 5 * _HOUR),
        (*_flat, 7 * _HOUR),
        (100 * _GEV, 3 * _KM, quantity("5 min")),
    ],
    within=exact("0.05"),
)
def polarization_of_a_bunch(energy, radius, time):
    """The polarization of a bunch of electrons that flip by chance is the same exponential."""
    return polarization_after(energy, radius, time)


_ring = (45 * _GEV, quantity("3100 m"), quantity("27 km"))


def _refused(call, *words):
    """Whether the call raises a ChemError that says all of the words."""
    try:
        call()
    except ChemError as error:
        return all(word in str(error) for word in words)
    return False


@theorem
def the_rates_make_the_limit_and_the_time():
    """The rates give 92.4%, and 1 over their sum is the closed form. 100% or half the time fail."""
    energy, radius = _ring[:2]
    toward, away = flip_rates(energy, radius)
    limit, time = (toward - away) / (toward + away), 1 / (toward + away)
    return (
        abs(limit - exact("0.9238")) < exact("0.0001")
        and sokolov_ternov(limit, time, energy, radius)
        and not sokolov_ternov(exact(1), time, energy, radius)
        and not sokolov_ternov(limit, time / 2, energy, radius)
        and sokolov_ternov.applies(limit, time, energy, radius)
        and not sokolov_ternov.applies(limit, time, quantity("20 MeV"), radius)
        and not sokolov_ternov.applies(limit, time, energy, quantity("1 pm"))
    )


@theorem
def the_coefficient_matches_the_published_one():
    """tau = 98.66 rho^3 / E^5, in seconds, metres and GeV (Mane, arXiv:1406.0561, equation 1).

    The formula gives 98.6598. A missing 8 / (5 sqrt 3) would give 91.1.
    """
    each = build_up_time(_GEV, quantity("1 m"))
    return abs(each - quantity("98.66 s")) < quantity("0.01 s") and not (
        abs(each * exact("0.924") - quantity("98.66 s")) < quantity("1 s")
    )


@theorem
def the_time_falls_as_the_fifth_power_of_the_energy():
    """Twice the energy is 32 times as fast, and twice the radius is 8 times as slow."""
    energy, radius = _ring[:2]
    base = build_up_time(energy, radius)
    return agrees(base / build_up_time(2 * energy, radius), exact(32)) and agrees(
        build_up_time(energy, 2 * radius) / base, exact(8)
    )


@theorem
def lep_would_take_about_six_hours():
    """Koratzinos (arXiv:1511.01021, table 2) gives 5.8 h for LEP at 45 GeV, 27 km and 3.1 km.

    Blondel et al. (CERN, PAC 1997) give 360 min at 44.74 GeV, for 'a ring like LEP'. Both are
    published calculations, not measurements. With these rounded inputs the formula gives 6.1 h
    and 6.4 h: 5.7% and 6.3% above, which rounding of 27 km (2%), 3.1 km (3.2% in tau) and
    45 GeV (0.5%) can account for. This pins the ring average, and not the coefficient.
    """
    energy, radius, ring = _ring
    here = ring_build_up_time(energy, radius, ring)
    blondel = ring_build_up_time(quantity("44.74 GeV"), radius, ring)
    return (
        abs(here / (exact("5.8") * _HOUR) - 1) < exact("0.06")
        and abs(blondel / quantity("360 min") - 1) < exact("0.07")
        and ring_average(polarization_limit, here, energy, radius, ring)
        and not ring_average(
            polarization_limit, build_up_time(energy, radius), energy, radius, ring
        )
    )


@theorem
def the_spin_tune_fixes_the_energy_at_lep():
    """LEP polarized at a spin tune a gamma = 101.5, which Blondel et al. call 44.7 GeV.

    The anomaly a is (g - 2) / 2 from the measured g of the electron, in `magnetic_moments`.
    """
    anomaly = (abs(_moments.electron_g) - 2) / 2
    energy = exact("101.5") / anomaly * _electron * _c**2
    return abs(energy - quantity("44.7 GeV")) < quantity("0.1 GeV")


@theorem
def vepp_2_saw_a_beam_polarize_about_as_far_as_the_limit_allows():
    """After two time constants the limit gives 0.80; Derbenev et al. expected 0.66 with losses.

    They measured 0.52 +- 0.13 at 638.8 MeV (hep-ph/0611201, equation 30): 2.2 sigma under 0.80,
    so it cannot tell the two apart. It was the first proof that radiative polarization exists.
    """
    after = polarization_limit * (1 - exp(-2))
    seen = measured("0.52(13)", "Derbenev et al., quoted in hep-ph/0611201, equation 30")
    return (
        abs(after - exact("0.80")) < exact("0.005")
        and agrees(seen, exact("0.66"), within=exact("0.4"))
        and agrees(seen, after, within=exact("0.4"))
        and seen > 0
    )


_HERA = "Gharibyan and Schueler, hep-ex/0310045, table 2 (1996/97 rise-time fits)"
_hera_fits = [
    "1255(55)", "1637(42)", "1328(31)", "1392(61)", "1342(47)", "1367(30)", "1396(49)",
    "1374(25)", "1136(65)", "1251(57)", "1254(90)", "873(37)", "1172(53)", "1362(49)",
    "1388(53)", "1265(49)", "1391(37)", "1463(36)",
]  # fmt: skip


@theorem
def every_measured_rise_time_at_hera_is_shorter_than_the_calculated_one():
    """At 27.5 GeV all 18 fitted rise times are 24% to 60% under the calculated 36.0 min.

    The 36.0 min is the paper's table 1, for the ring with spin rotators. Depolarization competes
    with the flips and shortens the time, as tau / tau_ST = P / P_ST says there. That is all
    this shows. It does not check the time, since HERA bends at more than one radius.
    """
    time_st = exact("36.0") * quantity("1 min")
    fits = [measured(f"{fit} s", _HERA) for fit in _hera_fits]
    return (
        len(fits) == 18
        and all(fit < time_st for fit in fits)
        and all(fit > time_st * exact("0.35") for fit in fits)
    )


@theorem
def lep_polarized_to_57_percent_which_is_well_below_the_limit():
    """Blondel et al. (PAC 1997, section 7) measured (57 +- 3)% at 44.7 GeV after spin matching.

    Depolarization, which these laws do not model, takes the rest of the 92.4%.
    """
    seen = measured("0.57(3)", "Blondel et al., PAC 1997, section 7 (CERN)")
    return seen < polarization_limit and polarization_limit - seen > exact("0.2")


@theorem
def electrons_go_against_the_field_and_positrons_along_it():
    """Derbenev et al. (hep-ph/0611201) and Barber (physics/9901038, after equation 25)."""
    return (
        against_or_along(-1, _particles.electron.charge)
        and against_or_along(1, _particles.positron.charge)
        and not against_or_along(1, _particles.electron.charge)
        and _refused(lambda: settles_along_field(0), "no polarization")
    )


@theorem
def a_spin_flips_far_less_often_than_the_beam_loses_energy():
    """Flips over fractional energy loss, per second, is (15 sqrt 3 / 16) hbar gamma^2 / (m c rho).

    The energy loss is from `radiating_charges`, which knows nothing of spin.
    """

    def ratio(energy, radius):
        turn = _dipoles.energy_lost_per_turn(
            -_constants.elementary_charge, energy, _electron, radius
        )
        toward, away = flip_rates(energy, radius)
        return (toward + away) / (turn * _c / (2 * pi * radius) / energy)

    def expected(energy, radius):
        return 15 * _root_3 / 16 * _hbar * _stretch(energy) ** 2 / (_electron * _c * radius)

    cases = [(45 * _GEV, quantity("3100 m")), (3 * _GEV, quantity("10 m"))]
    return all(abs(ratio(*case) / expected(*case) - 1) < exact("1e-6") for case in cases) and (
        ratio(*cases[0]) < exact("1e-5")
    )


@theorem
def a_ring_polarizes_what_a_laboratory_magnet_cannot():
    """At 1 T and 300 K heat gives a surplus of 0.2% (`magnetic_moments`). A ring gives 92%.

    The limit has no field, energy or temperature in it: it is the same in a 30 m ring at 5 GeV
    and in one of 3 km at 45 GeV, long enough after the start.
    """
    heat = _moments.imbalance(
        _moments.electron_g, _moments.bohr_magneton, quantity("1 T"), quantity("300 K")
    )
    day = quantity("1 day")
    small, large = (
        polarization_after(5 * _GEV, quantity("30 m"), day),
        polarization_after(*_flat, 100 * day),
    )
    return (
        heat < exact("0.003")
        and polarization_limit > 300 * heat
        and abs(small - polarization_limit) < exact("0.001")
        and abs(large - polarization_limit) < exact("0.001")
    )


@theorem
def things_that_make_no_ring_are_refused():
    """A negative radius, a bare number, an energy below rest, a ring too short, a negative time."""
    return (
        _refused(lambda: build_up_time(_GEV, quantity("-3 m")), "above zero")
        and _refused(lambda: build_up_time(_GEV, 3), "bending radius must be a quantity")
        and _refused(lambda: build_up_time(quantity("0.1 MeV"), quantity("3 m")), "0.511 MeV")
        and _refused(lambda: build_up_time(quantity("3 m"), quantity("3 m")), "quantity in J")
        and _refused(lambda: ring_build_up_time(_GEV, quantity("30 m"), quantity("100 m")), "short")
        and _refused(lambda: polarization_after(_GEV, quantity("30 m"), -_HOUR), "not below zero")
    )
