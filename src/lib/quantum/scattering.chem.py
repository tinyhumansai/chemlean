"""Waves that bounce off a force: partial waves, phase shifts, and the rates that follow.

A slow particle meets a force and leaves as a spherical wave, shifted in phase by the force. Each
orbital l turns by its own phase shift. Here they are found for a hard ball and a square well by
stepping the radial equation outward, and then written as formulas. The same shifts give the area
4 pi a^2 at low energy, the optical theorem, the Born approximation, Rutherford's area from a
screened charge, and the golden rule, which is held against a state that leaks into many.

Lengths are in metres, and a phase shift is given as its tangent. The raw steps are exact
arithmetic cut into steps, so their bounds do not cover the size of the steps.
"""

from chemlean import *

_constants = use("constants")
_hbar = _constants.reduced_planck
_particles = use("particles")
_matter_waves = use("matter_waves")
_perturbation = use("perturbation")
_electrostatics = use("electrostatics")
_neutron, _proton = _particles.neutron, _particles.proton

_NIST = "NIST CODATA 2022, https://physics.nist.gov/cgi-bin/cuu/Value?"
_NP = "Determination of Low-Energy Parameters of Neutron-Proton Scattering, arXiv:0704.1024, Table 2, Houk row"
_SCALE = 10**30
_barn = quantity("1e-28 m^2")
_third, _half = exact("1/3"), exact("1/2")


def _round(x):
    """Keep exact numbers small: round to 30 places. The error is far below every bound used."""
    return exact(round(x * _SCALE)) / _SCALE


def _riccati(l, x):
    """The two free radial waves of orbital l at x = k r: x j_l(x) and x n_l(x), from sin and cos."""
    s, c = sin(x), cos(x)
    j, n = [s, s / x - c], [-c, -c / x - s]
    for m in range(1, l):
        j.append((2 * m + 1) / x * j[m] - j[m - 1])
        n.append((2 * m + 1) / x * n[m] - n[m - 1])
    return j[l], n[l]


def _tan_from_waves(l, x_before, x_at, u_before, u_at):
    """The shift that makes a free wave j - tan(delta) n pass through two values of u."""
    jb, nb = _riccati(l, x_before)
    ja, na = _riccati(l, x_at)
    return (u_before * ja - u_at * jb) / (u_before * na - u_at * nb)


def _march(bend, x, step, first, second, count):
    """Step u'' = bend(x) u outward (Numerov), from two values. Gives every value, count + 1 of them."""
    k = step * step / 12
    values = [first, second]
    before, here = bend(x), bend(x + step)
    for n in range(2, count + 1):
        ahead = bend(x + n * step)
        values.append(
            _round(
                ((2 + 10 * k * here) * values[-1] - (1 - k * before) * values[-2]) / (1 - k * ahead)
            )
        )
        before, here = here, ahead
    return values


def _slide(u, slope, g, h):
    """Where u'' = -g u takes a wave one step on, from its value and slope (a series to h^7)."""
    g1, g2, g3 = g * h * h, (g * h * h) ** 2, (g * h * h) ** 3
    return u * (1 - g1 / 2 + g2 / 24 - g3 / 720) + slope * h * (1 - g1 / 6 + g2 / 120 - g3 / 5040)


def _follow_hard_ball(l, k, a):
    """Start at the surface of a hard ball, where the wave is zero, and step the radial equation out.

    In units of 1 / k, u'' = (l (l + 1) / x^2 - 1) u. After six radians the wave is compared with
    the free waves at its last two points, which gives tan(delta).
    """
    x0, count = (k * a).value, 300
    h = exact(6) / count
    pull = exact(l * (l + 1))
    bend = lambda x: _round(pull / x**2 - 1)
    first = _round(h + bend(x0) * h**3 / 6 - 2 * pull / x0**3 * h**4 / 12)
    u = _march(bend, x0, h, exact(0), first, count)
    return _tan_from_waves(l, x0 + (count - 1) * h, x0 + count * h, u[-2], u[-1])


@reduction(
    of=_follow_hard_ball,
    tried=[
        (0, quantity("1 nm^-1"), quantity("1 nm")),
        (1, quantity("1 nm^-1"), quantity("3/2 nm")),
        (2, quantity("1 nm^-1"), quantity("2 nm")),
    ],
    within=exact("1e-5"),
)
def hard_ball_tan_shift(l, k, a):
    """A wave of orbital l and wavenumber k that meets a hard ball of radius a turns by delta.

    The wave must vanish at the surface, so tan(delta) = j_l(ka) / n_l(ka). For l = 0 this is
    delta = -ka. The free waves are the standard spherical ones, written with sin and cos.
    """
    return _riccati(l, k * a)[0] / _riccati(l, k * a)[1]


def well_wavenumber(reduced_mass, depth):
    """The wavenumber k0 in the well, where the energy is zero: sqrt(2 m V) / hbar."""
    return sqrt(2 * reduced_mass * depth) / _hbar


def _follow_well(k, k0, a):
    """Step the radial equation of an s-wave through a square well, and then out of it.

    The wave starts at the centre as zero with slope 1. Inside, u'' = -(1 + (k0/k)^2) u; at the edge
    its slope is found from the last five points, and outside u'' = -u.
    """
    edge, inside, outside = (k * a).value, 100, 300
    deep = 1 + ((k0 / k) ** 2).value
    h = edge / inside
    u = _march(lambda x: -deep, exact(0), h, exact(0), _round(_slide(0, 1, deep, h)), inside)
    last = u[-5:][::-1]
    slope = _round(
        (25 * last[0] - 48 * last[1] + 36 * last[2] - 16 * last[3] + 3 * last[4]) / (12 * h)
    )
    far = exact(6) / outside
    v = _march(lambda x: -1, edge, far, u[-1], _round(_slide(u[-1], slope, 1, far)), outside)
    return _tan_from_waves(0, edge + (outside - 1) * far, edge + outside * far, v[-2], v[-1])


@reduction(
    of=_follow_well,
    tried=[
        (quantity("1 nm^-1"), quantity("1 nm^-1"), quantity("1 nm")),
        (quantity("1 nm^-1"), quantity("3/2 nm^-1"), quantity("2 nm")),
        (quantity("1/20 nm^-1"), quantity("1 nm^-1"), quantity("1 nm")),
    ],
    within=exact("1e-5"),
)
def square_well_tan_shift(k, k0, a):
    """An s-wave of wavenumber k, in a square well of radius a and inside wavenumber sqrt(k^2 + k0^2).

    Inside the wave is sin(K r) and outside sin(k r + delta). Their slopes must meet at the edge.
    """
    big = sqrt(k**2 + k0**2)
    inner, outer = sin(big * a) / cos(big * a), sin(k * a) / cos(k * a)
    return (k * inner - big * outer) / (big + k * inner * outer)


def scattering_length(k0, a):
    """Minus the slope of the s-wave shift at zero energy: a (1 - tan(k0 a) / (k0 a))."""
    return a * (1 - sin(k0 * a) / cos(k0 * a) / (k0 * a))


def area_of_partial_waves(shifts, k):
    """The total area (4 pi / k^2) times the sum of (2 l + 1) sin^2(delta), from each tan(delta)."""
    return 4 * pi / k**2 * sum((2 * l + 1) * t**2 / (1 + t**2) for l, t in enumerate(shifts))


def _legendre(l, x):
    p = [exact(1), x]
    for m in range(1, l):
        p.append(((2 * m + 1) * x * p[m] - m * p[m - 1]) / (m + 1))
    return p[l]


def forward_amplitude_part(shifts, k, direction=1):
    """Im f(0) = (1 / k) times the sum of (2 l + 1) sin^2(delta): the part of the forward wave in step."""
    return sum((2 * l + 1) * t**2 / (1 + t**2) for l, t in enumerate(shifts)) / k


def area_by_angle(shifts, k, slices=60):
    """Add up |f|^2 over all directions, by Simpson's rule in cos(theta), with f from the shifts."""

    def size(x):
        re = sum((2 * l + 1) * _legendre(l, x) * t / (1 + t**2) for l, t in enumerate(shifts))
        im = sum((2 * l + 1) * _legendre(l, x) * t**2 / (1 + t**2) for l, t in enumerate(shifts))
        return (re**2 + im**2) / k**2

    weights = [1 if i in (0, slices) else 4 if i % 2 else 2 for i in range(slices + 1)]
    total = sum(w * size(-1 + exact(2 * i) / slices) for i, w in enumerate(weights))
    return 2 * pi * total * exact(2) / (3 * slices)


def _slow_and_short(area, k, scattering_length_, reach):
    """The wavelength is more than ten times the scattering length and the reach of the force."""
    return k * abs(scattering_length_) < _third / 3 * exact("0.9") and k * reach < exact("1/10")


@law(when=_slow_and_short)
def low_energy_area(area, k, scattering_length_, reach):
    """At low energy only the s-wave is scattered, and the area is 4 pi a^2 (to 2%).

    A hard ball of radius a has scattering length a, and so area four times its shadow.
    """
    return abs(area - 4 * pi * scattering_length_**2) < area / 50


def optical_area(area, k, forward):
    """The area is 4 pi / k times the part of the forward wave in step with the beam."""
    return agrees(area, 4 * pi / k * forward, within=area / 10**4)


@law
def optical_theorem(area, k, forward):
    """The total area is (4 pi / k) Im f(0): what is taken out of the beam is what the forward wave shows."""
    return abs(area - 4 * pi / k * forward) < area / 10**4


def born_tan_shift(k, k0, a):
    """The first-order shift of a shallow square well: (k0^2 / k) (a / 2 - sin(2 k a) / (4 k))."""
    return k0**2 / k * (a / 2 - sin(2 * k * a) / (4 * k))


def _shallow(shift, k, k0, a):
    """The well is shallow: k0 a is below 1/2, so a wave would not bend by even a tenth in it."""
    return k0 * a < _half


@law(when=_shallow)
def born_shift(shift, k, k0, a):
    """For a shallow well the shift is the first-order sum over the unperturbed wave (to 15%)."""
    return abs(shift - born_tan_shift(k, k0, a)) < abs(shift) * exact("0.15")


def screened_charge_area(coupling, energy, reduced_mass, angle, screening):
    """Born's area per solid angle for a charge screened over a length: (2 m C / hbar^2)^2 / (q^2 + 1/L^2)^2.

    `coupling` is C = Z1 Z2 e^2 / (4 pi eps0), and q = 2 k sin(angle / 2) is how much the wave is bent.
    """
    k = sqrt(2 * reduced_mass * energy) / _hbar
    q = 2 * k * sin(angle / 2)
    return (2 * reduced_mass * coupling / _hbar**2) ** 2 / (q**2 + 1 / screening**2) ** 2


def rutherford_area(coupling, energy, angle):
    """Rutherford's area per solid angle: (C / (4 E))^2 / sin^4(angle / 2)."""
    return (coupling / (4 * energy)) ** 2 / sin(angle / 2) ** 4


def _far_and_weak(area, coupling, energy, reduced_mass, angle, screening):
    """The screen reaches ten wavelengths of the bend (q L above 20), and Born holds (C / hbar v below 1/10)."""
    k = sqrt(2 * reduced_mass * energy) / _hbar
    sommerfeld = coupling * sqrt(reduced_mass / (2 * energy)) / _hbar
    return 2 * k * sin(angle / 2) * screening > 20 and sommerfeld < exact("1/10")


@law(when=_far_and_weak)
def rutherford(area, coupling, energy, reduced_mass, angle, screening):
    """A screened charge, seen from well inside its screen, scatters as 1 / sin^4(angle / 2) (to 1%)."""
    return abs(area / rutherford_area(coupling, energy, angle) - 1) < exact("1/100")


def _watch_the_decay(link, spacing, states):
    """Follow one state linked to many by Schroedinger's equation, until it has mostly gone.

    The crowd is evenly spaced states around zero energy, each linked to the one by `link`.
    Amplitudes are whole numbers over 10^30, stepped by 1/50 of hbar / spacing in three parts
    (half a step of the real part, a step of the imaginary, half again). The rate is the slope of
    the log of the chance that the state is still there, between 70% and 20%.
    """
    full, half, count = _SCALE // 50, _SCALE // 100, states
    v = round((link / spacing).value * _SCALE)
    levels = [round(exact(2 * j + 2 - count) / 2 * _SCALE) for j in range(count)]

    def push(top, rest):
        return v * sum(rest) // _SCALE, [
            (e * x + v * top) // _SCALE for e, x in zip(levels, rest, strict=True)
        ]

    a0, b0, a, b = _SCALE, 0, [0] * count, [0] * count
    seen = []
    for n in range(1, 1001):
        d0, d = push(b0, b)
        a0, a = (
            a0 + half * d0 // _SCALE,
            [x + half * y // _SCALE for x, y in zip(a, d, strict=True)],
        )
        d0, d = push(a0, a)
        b0, b = (
            b0 - full * d0 // _SCALE,
            [x - full * y // _SCALE for x, y in zip(b, d, strict=True)],
        )
        d0, d = push(b0, b)
        a0, a = (
            a0 + half * d0 // _SCALE,
            [x + half * y // _SCALE for x, y in zip(a, d, strict=True)],
        )
        chance = (a0 * a0 + b0 * b0) // _SCALE
        if not seen and chance < _SCALE * 7 // 10:
            seen.append((n, chance))
        if chance < _SCALE // 5:
            seen.append((n, chance))
            break
    if len(seen) < 2:
        raise ChemError(
            "the state did not fade within 20 time units of hbar / spacing; the link is too weak"
        )
    (n1, p1), (n2, p2) = seen
    return log(exact(p1) / p2) / (exact(n2 - n1) / 50) * spacing / _hbar


def _crowd(link, spacing, states):
    """The width 2 pi link^2 / spacing is at least half a spacing and at most a thirtieth of the band."""
    width = 2 * pi * link**2 / spacing
    return spacing / 2 <= width and width * 30 <= states * spacing


@reduction(
    of=_watch_the_decay,
    when=_crowd,
    tried=[
        (quantity("3/10 meV"), quantity("1 meV"), 61),
        (quantity("11/20 meV"), quantity("1 meV"), 61),
    ],
    within=exact("0.03"),
)
def golden_rate(link, spacing, states):
    """A state linked weakly to a crowd of states, evenly spaced, decays at 2 pi link^2 / (hbar spacing).

    This is Fermi's golden rule, 2 pi / hbar |V|^2 times the states per energy, 1 / spacing. It needs
    the decay to be quicker than the time 2 pi hbar / spacing after which the crowd gives it back.
    """
    return 2 * pi * link**2 / (_hbar * spacing)


def deuteron_binding(triplet_length, triplet_range, reduced_mass):
    """The binding energy that the triplet scattering length and effective range imply.

    The effective-range expansion k cot(delta) = -1/a + r k^2 / 2 has a pole at k = i kappa, so that
    kappa = (1 - sqrt(1 - 2 r / a)) / r, and the binding energy is hbar^2 kappa^2 / (2 m).
    """
    kappa = (1 - sqrt(1 - 2 * triplet_range / triplet_length)) / triplet_range
    return (_hbar * kappa) ** 2 / (2 * reduced_mass)


def spin_averaged_area(triplet_length, singlet_length):
    """A neutron and proton at rest scatter in a triplet three times in four: pi (3 a_t^2 + a_s^2)."""
    return pi * (3 * triplet_length**2 + singlet_length**2)


def slow_neutron_wavenumber(energy):
    """The relative wavenumber for a neutron of this energy hitting a proton at rest."""
    wavelength = _matter_waves.wavelength_at_energy(_neutron.mass, energy)
    return 2 * pi / wavelength * _proton.mass / (_proton.mass + _neutron.mass)


_triplet = measured("5.405(6) fm", _NP)
_singlet = measured("-23.728(13) fm", _NP)
_triplet_range = measured("1.738(7) fm", _NP)
_np_area = measured("20.436(23)", _NP) * _barn
_nm = quantity("1 nm")


@theorem
def a_hard_ball_turns_an_s_wave_back_by_ka():
    """delta = -ka, so tan(delta) = -tan(ka), and a ball of twice the size turns it twice as far."""
    k = quantity("1 nm^-1")
    small, big = hard_ball_tan_shift(0, k, _nm / 4), hard_ball_tan_shift(0, k, _nm / 2)
    return agrees(small, -sin(exact("1/4")) / cos(exact("1/4"))) and agrees(
        big, -sin(exact("1/2")) / cos(exact("1/2"))
    )


@theorem
def the_centrifugal_barrier_keeps_high_orbitals_out():
    """At ka = 1/2, tan(delta_l) falls by about (ka)^2 for each step of l, as -(ka)^(2l+1) / ((2l+1)!! (2l-1)!!)."""
    k = quantity("1 nm^-1")
    t = [hard_ball_tan_shift(l, k, _nm / 2) for l in range(3)]
    return (
        abs(t[0]) > abs(t[1]) * 6
        and abs(t[1]) > abs(t[2]) * 10
        and abs(t[1] + exact("1/8") / 3) < exact("1/100")
        and abs(t[2] + exact("1/32") / 15 / 3 * 3 / 5) < exact("1/1000")
    )


@theorem
def only_the_right_phase_shift_fits_a_hard_ball():
    """The law accepts the shift and refuses one from a ball of another size."""
    k, a = quantity("1 nm^-1"), _nm * exact("3/2")
    right = hard_ball_tan_shift(1, k, a)
    wrong = hard_ball_tan_shift(1, k, a * 2)
    return abs(right - hard_ball_tan_shift(1, k, a)) < exact("1e-9") and not abs(
        right - wrong
    ) < exact("1/10")


@theorem
def a_well_turns_the_wave_forward_and_a_ball_backward():
    """An attractive well pulls the wave in (delta above 0); a hard ball pushes it out (below 0)."""
    k, k0 = quantity("1 nm^-1"), quantity("1/2 nm^-1")
    return square_well_tan_shift(k, k0, _nm) > 0 and hard_ball_tan_shift(0, k, _nm) < 0


@theorem
def the_scattering_length_changes_sign_when_the_well_binds():
    """Shallow, a is below 0. Past k0 a = pi/2 the well holds a bound state, and a is above 0."""
    shallow = scattering_length(1 / _nm, _nm)
    deep = scattering_length(2 / _nm, _nm)
    return shallow < 0 * _nm < deep and agrees(
        deep, _nm * (1 - 2 * sin(exact(2)) / cos(exact(2)) / 4 * 2)
    )


@theorem
def a_slow_wave_sees_the_area_four_pi_a_squared():
    """A hard ball at ka = 1/50 and a well at k a = 1/50 (k0 a = 1) both give 4 pi a^2 to 2%."""
    k, reach = quantity("1/50 nm^-1"), _nm
    ball = area_of_partial_waves([hard_ball_tan_shift(0, k, _nm)], k)
    t = square_well_tan_shift(k, 1 / _nm, _nm)
    well = area_of_partial_waves([t], k)
    return (
        low_energy_area(ball, k, _nm, reach)
        and low_energy_area(well, k, scattering_length(1 / _nm, _nm), reach)
        and low_energy_area.applies(ball, k, _nm, reach)
    )


@theorem
def faster_waves_are_not_given_four_pi_a_squared():
    """At ka = 2 the s-wave area is far from 4 pi a^2, and the law is refused there."""
    k = 2 / _nm
    ball = area_of_partial_waves([hard_ball_tan_shift(0, k, _nm)], k)
    return (
        not low_energy_area.applies(ball, k, _nm, _nm)
        and not abs(ball - 4 * pi * _nm**2) < ball / 2
    )


@theorem
def the_optical_theorem_ties_the_area_to_the_forward_wave():
    """Adding |f|^2 over every direction gives (4 pi / k) Im f(0). A factor 2 is refused."""
    k = quantity("1 nm^-1")
    shifts = [hard_ball_tan_shift(l, k, _nm) for l in range(4)]
    shifts = [t.value for t in shifts]
    area = area_by_angle(shifts, k)
    forward = forward_amplitude_part(shifts, k)
    return (
        optical_theorem(area, k, forward)
        and not optical_theorem(area, k, forward * 2)
        and optical_theorem(area_of_partial_waves(shifts, k), k, forward)
    )


@theorem
def born_follows_a_shallow_well_and_fails_a_deep_one():
    k = quantity("3/10 nm^-1")
    shallow, deep = quantity("2/5 nm^-1"), quantity("2 nm^-1")
    exact_shallow = square_well_tan_shift(k, shallow, _nm)
    exact_deep = square_well_tan_shift(k, deep, _nm)
    return (
        born_shift(exact_shallow, k, shallow, _nm)
        and born_shift.applies(exact_shallow, k, shallow, _nm)
        and not born_shift.applies(exact_deep, k, deep, _nm)
        and not abs(exact_deep - born_tan_shift(k, deep, _nm)) < abs(exact_deep) / 2
    )


@theorem
def a_screened_proton_pair_scatters_as_rutherford_far_inside_its_screen():
    """Two protons at 2.5 MeV with a screen 100 times wider than the bend: 1/sin^4 to 1%."""
    coupling = (
        _electrostatics.potential_energy(
            _particles.proton.charge * _constants.elementary_charge,
            _particles.proton.charge * _constants.elementary_charge,
            _nm,
        )
        * _nm
    )
    energy, reduced = quantity("2.5 MeV"), _proton.mass / 2
    k = sqrt(2 * reduced * energy) / _hbar
    screen = 100 / k
    case = lambda angle, L: (
        screened_charge_area(coupling, energy, reduced, angle, L),
        coupling,
        energy,
        reduced,
        angle,
        L,
    )
    sixty, hundred_twenty = case(pi / 3, screen), case(2 * pi / 3, screen)
    close = case(pi / 3, 1 / k)
    ratio = sixty[0] / hundred_twenty[0]
    return (
        rutherford(*sixty)
        and rutherford(*hundred_twenty)
        and agrees(ratio, 9, within=exact("0.1"))
        and not rutherford.applies(*close)
        and not abs(close[0] / rutherford_area(coupling, energy, pi / 3) - 1) < exact("1/100")
    )


@theorem
def rutherford_head_on_is_a_sixteenth_of_the_closest_approach_squared():
    """At 180 degrees the area is (d / 4)^2, where d = C / E is how near the charges come."""
    charge = _proton.charge * _constants.elementary_charge
    energy = quantity("2.5 MeV")
    coupling = _electrostatics.potential_energy(charge, charge, _nm) * _nm
    closest = _electrostatics.closest_approach(charge, charge, energy)
    return agrees(rutherford_area(coupling, energy, pi), (closest / 4) ** 2)


@theorem
def a_state_in_a_crowd_decays_at_fermis_golden_rate():
    """The rate from `perturbation` is the one that the raw stepping gives, and a weaker link is refused."""
    link, spacing = quantity("2/5 meV"), quantity("1 meV")
    steady = _perturbation.golden_rule(link, 1 / spacing)
    return (
        agrees(golden_rate(link, spacing, 61), steady)
        and agrees(golden_rate.raw(link, spacing, 61), steady, within=steady * exact("0.03"))
        and not golden_rate.applies(quantity("1/10 meV"), spacing, 61)
        and not golden_rate.applies(quantity("2 meV"), spacing, 61)
    )


@theorem
def a_link_outside_the_range_is_seen_to_decay_at_the_wrong_rate():
    """With link = spacing the stepping gives a rate a few percent above 2 pi link^2 / (hbar spacing)."""
    link, spacing = quantity("1 meV"), quantity("1 meV")
    ratio = golden_rate.raw(link, spacing, 61) / golden_rate(link, spacing, 61)
    return ratio > exact("1.04")


@theorem
def neutron_proton_scattering_at_rest_gives_20_4_barns():
    """pi (3 a_t^2 + a_s^2) from the lengths agrees with the cross section measured for zero energy.

    The singlet length was fitted partly to that cross section, so the two are not independent.
    """
    area = spin_averaged_area(_triplet, _singlet)
    equal_weights = pi * 2 * (_triplet**2 + _singlet**2)
    return (
        agrees(area, _np_area)
        and not agrees(equal_weights, _np_area)
        and agrees(area / _barn, exact("20.4"), within=exact("0.1"))
    )


@theorem
def thermal_neutrons_see_the_low_energy_area_but_fast_ones_do_not():
    """At 0.0253 eV, k a_s is 6e-4. At 10 MeV it is about 8, and 4 pi a^2 would be wrong."""
    thermal = slow_neutron_wavenumber(quantity("0.0253 eV"))
    fast = slow_neutron_wavenumber(quantity("10 MeV"))
    area = spin_averaged_area(_triplet, _singlet)
    effective = sqrt(area / (4 * pi))
    return (
        low_energy_area.applies(area, thermal, _singlet, _triplet_range)
        and not (low_energy_area.applies(area, fast, _singlet, _triplet_range))
        and agrees(4 * pi * effective**2, area)
    )


@theorem
def the_triplet_length_and_range_give_the_deuteron_binding_energy():
    """kappa from a_t and r_t gives 2.22 MeV. The range was fitted with the deuteron, so a check of form.

    The measured binding energy is m_p + m_n - m_d, from CODATA 2022.
    """
    proton = measured("938.27208943(29) MeV", _NIST + "mpc2mev")
    neutron = measured("939.56542194(48) MeV", _NIST + "mnc2mev")
    deuteron = measured("1875.61294500(58) MeV", _NIST + "mdc2mev")
    binding = proton + neutron - deuteron
    reduced = _proton.mass * _neutron.mass / (_proton.mass + _neutron.mass)
    implied = deuteron_binding(_triplet, _triplet_range, reduced)
    wrong_mass = deuteron_binding(_triplet, _triplet_range, reduced * 2)
    return agrees(implied, binding, within=quantity("0.01 MeV")) and not agrees(wrong_mass, binding)


@theorem
def the_singlet_has_no_bound_state_and_the_triplet_has_one():
    """A negative scattering length means no bound state: the singlet is virtual. The triplet is the deuteron."""
    return _singlet < 0 * _nm < _triplet
