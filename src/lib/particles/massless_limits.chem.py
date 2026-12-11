"""What a massless particle can carry: the theorem of Weinberg and Witten (1980).

In a theory with a Lorentz-covariant conserved current, no massless particle of helicity above
1/2 has charge. With a covariant conserved stress tensor, none has helicity above 1. The proof
is about theories and not about nature, and it sits on turns. For two massless momenta that
point opposite ways, a turn by t about their axis multiplies the matrix element by e^(2iht), yet
a vector only holds the turns 0 and +-1, and a symmetric tensor 0, +-1 and +-2. Here the turns are
found from exact matrices. What the theorem forbids is a composite graviton, or a composite
gluon with a covariant color current.

Weinberg and Witten, "Limits on massless particles", Physics Letters B 96, 59 (1980). Only its
abstract was read for this program (from INSPIRE); the proof here follows the sketch on Wikipedia.
The step from a vanishing element at opposite momenta to the charge in the forward limit is not
computed for a general current. It is computed for the one case where nothing vanishes, a
massless spin-1/2 particle, and the limit is shown to fail for a spin-1 current built from
polarization vectors, which is not gauge invariant.

The table of particles below has two flags for each, `covariant_current` and
`covariant_stress_tensor`. They are assumptions about a theory, written in by hand with a reason
beside each. The laws read them, and do not derive them.
"""

from numbers import Rational as _Rational

from chemlean import *

_m = use("matrices")
_momenta = use("angular_momentum")
_space = use("spacetime")
_particles = use("particles")
_c = use("constants").speed_of_light

_STEPS = 12  # turns are sampled at twelfths of a whole turn
_half = exact("1/2")
_zero, _one = exact(0), exact(1)


def _rotation(k):
    """The turn by k twelfths about the z axis, on a 4-vector (t, x, y, z)."""
    around = turn(exact(k) / _STEPS)
    cos, sin = around.re, around.im
    return _m.Matrix(
        [
            [_one, _zero, _zero, _zero],
            [_zero, cos, -sin, _zero],
            [_zero, sin, cos, _zero],
            [_zero, _zero, _zero, _one],
        ]
    )


def _swap():
    """The matrix that exchanges the two indices of a tensor with two indices."""
    return _m.Matrix(
        [_one if i == (j % 4) * 4 + j // 4 else _zero for j in range(16)] for i in range(16)
    )


_SYMMETRIC = (_m.identity(16) + _swap()) / 2


def _character(rank, k):
    """The trace of a turn: the sum of its eigenvalues, e^(imt) for each weight m."""
    check_rank(rank)
    turned = _rotation(k)
    if rank == 1:
        return turned.trace
    return (_SYMMETRIC @ _m.together(turned, turned)).trace


def check_rank(rank):
    """Refuse a rank that is not the whole number 1 (a current) or 2 (a stress tensor)."""
    if type(rank) is not int or rank not in (1, 2):
        raise ChemError(f"a current has rank 1 and a stress tensor rank 2, not {rank}")


def _count(rank):
    """How many times each turn m (from -5 to 5) is held, from the traces of twelve turns."""
    traces = [_character(rank, k) for k in range(_STEPS)]
    held = {}
    for m in range(-5, 6):
        share = sum(t * turn(-exact(m * k) / _STEPS) for k, t in enumerate(traces)) / _STEPS
        times = [n for n in range(11) if share == n]
        if not times:
            raise ChemError(f"turn {m} is held a number of times that is not whole: {share}")
        held[m] = times[0]
    return held


_HELD = {1: _count(1), 2: _count(2)}


def turns_held(rank):
    """How many times a tensor of this rank holds each turn m, found from exact matrices.

    Rank 1 is a vector, such as a current. Rank 2 is a symmetric tensor, such as a stress tensor.
    """
    check_rank(rank)
    return {m: n for m, n in _HELD[rank].items() if n}


def survives(rank, helicity):
    """Whether a matrix element of the tensor can be nonzero between states of this helicity.

    Turning by t multiplies it by e^(2iht), so it needs a turn 2h that the tensor holds.
    """
    if isinstance(helicity, bool) or not isinstance(helicity, _Rational) or (2 * helicity) % 1:
        raise ChemError(f"a helicity is 0, 1/2, 1, 3/2, ... (exact), not {helicity!r}")
    return abs(2 * helicity) in turns_held(rank)


def _raw_top_helicity(rank):
    """The largest helicity that a tensor of this rank allows, from the turns its matrices hold."""
    return max(turns_held(rank)) * _half


def is_a_current_or_a_stress_tensor(rank):
    """The tensor has rank 1, a current, or rank 2, a stress tensor, which the matrices cover."""
    return type(rank) is int and rank in (1, 2)


@reduction(
    of=_raw_top_helicity,
    tried=[1, 2],
    within=exact("0.001"),
    when=is_a_current_or_a_stress_tensor,
)
def top_helicity(rank):
    """Each index of the tensor turns at most once, so the largest helicity is half its rank."""
    return rank * _half


def _is_thing(particle):
    return hasattr(particle, "properties") and "spin" in particle.properties


def _is_exactly_massless(mass):
    """A mass that is zero kilograms with no error. A limit below some mass is not a zero."""
    return (
        isinstance(mass, Quantity)
        and mass.dimension == quantity("1 kg").dimension
        and mass.error == 0
        and mass.value == 0
    )


def _massless_with(particle, covariant):
    return (
        _is_thing(particle)
        and "mass" in particle.properties
        and covariant in particle.properties
        and _is_exactly_massless(particle.mass)
        and bool(particle.properties[covariant])
    )


def has_a_covariant_current(particle):
    """The particle has no mass, and its charge is that of a current that is Lorentz covariant.

    A current is covariant if it is a true vector and does not change with a choice of gauge.
    That is a flag in the table, put there by hand: this range reads it and does not derive it.
    """
    return _massless_with(particle, "covariant_current")


def has_a_covariant_stress_tensor(particle):
    """The particle has no mass, and the theory has a stress tensor that is Lorentz covariant.

    The tensor must be a true tensor, and must not change with a choice of gauge. That is a
    flag in the table, put there by hand: this range reads it and does not derive it.
    """
    return _massless_with(particle, "covariant_stress_tensor")


@law(when=has_a_covariant_current)
def charge_needs_helicity_up_to_half(particle):
    """A massless particle with charge has helicity at most 1/2, if its current is covariant.

    The charge is the one of the current. This is a claim about theories, and says nothing
    of a particle that has mass, or a current that changes with a choice of gauge. Whether the
    current is covariant is assumed, in the table, and is not found out here. A particle whose
    mass is only known to lie below a limit is outside the range.
    """
    return particle.charge == 0 or survives(1, particle.spin)


@law(when=has_a_covariant_stress_tensor)
def energy_needs_helicity_up_to_one(particle):
    """A massless particle has helicity at most 1, if the theory has a covariant stress tensor.

    Every particle carries energy, so the charge is never zero. It says nothing of a stress
    tensor that changes with a choice of gauge. Whether the stress tensor is covariant is
    assumed, in the table, and is not found out here.
    """
    return survives(2, particle.spin)


def _with(base, **more):
    return thing(base.name, **{**base.properties, **more})


# Every flag below is an assumption about the theory, written by hand, and not worked out.
_none = quantity("0 kg")
# Electromagnetism has a covariant current (gauge invariant: the photon itself is neutral) and
# a covariant, gauge invariant stress tensor.
photon = _with(_particles.photon, covariant_current=True, covariant_stress_tensor=True)
# A gluon carries color, which `particles` does not list, so `charge=1` only says "nonzero". The
# color current is not gauge invariant (color does not commute with the local symmetry), so it is
# not covariant in the sense of the theorem. The stress tensor of Yang-Mills theory is both.
gluon = _with(_particles.gluon, charge=1, covariant_current=False, covariant_stress_tensor=True)
w_boson = _with(_particles.w_boson, covariant_current=True, covariant_stress_tensor=True)
electron = _with(_particles.electron, covariant_current=True, covariant_stress_tensor=True)
# Gravity has no local stress tensor that is gauge invariant. A graviton has no charge, so the
# flag for its current changes nothing.
graviton = thing("graviton", mass=_none, charge=0, spin=2, covariant_current=True)
graviton = _with(graviton, covariant_stress_tensor=False)
# What the theorem forbids: made of other things in a theory that has a covariant stress tensor.
composite_graviton = _with(graviton, covariant_stress_tensor=True)
charged_massless_photon = _with(photon, charge=1)
massless_w_boson = _with(w_boson, mass=_none)


_i = turn(exact(1) / 4)
_sigma = (_m.identity(2), *_m.pauli)  # the four matrices of a spin-1/2 current, t then x, y, z
_up, _down = _m.column(_one, _zero), _m.column(_zero, _one)


def _spinor_turn(k):
    """The turn by k twelfths about the z axis, on the two states of a spin 1/2."""
    return _m.diagonal(turn(-exact(k) / (2 * _STEPS)), turn(exact(k) / (2 * _STEPS)))


def _current_element(out, into):
    """The four parts of the current of a massless spin-1/2 particle, between two states."""
    return [(out.dagger @ _sigma[mu] @ into).rows[0][0] for mu in range(4)]


def _dot(a, b):
    """The product of two 4-vectors, with the time part positive."""
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


@theorem
def a_vector_holds_the_turns_0_and_plus_or_minus_1():
    """The time and the z parts do not turn, and the x and y parts turn once either way."""
    return turns_held(1) == {-1: 1, 0: 2, 1: 1}


@theorem
def a_symmetric_tensor_holds_the_turns_up_to_2():
    """Ten parts: the turn 2 once each way, 1 twice each way, and 0 four times."""
    return turns_held(2) == {-2: 1, -1: 2, 0: 4, 1: 2, 2: 1}


@theorem
def these_turns_are_all_that_the_matrices_hold():
    """The counts add up to the size of the matrix, so no turn from -5 to 5 is hiding."""
    return sum(_HELD[1].values()) == 4 and sum(_HELD[2].values()) == 10


@theorem
def turns_agree_with_the_angular_momentum_of_the_parts():
    """A vector is spin 1 and spin 0, and a symmetric tensor is spin 2, 1, and two of spin 0."""

    def counts(spins):
        held = {}
        for j in spins:
            for m in _momenta.directions(j):
                held[int(m)] = held.get(int(m), 0) + 1
        return held

    zero, one, two = exact(0), exact(1), exact(2)
    return turns_held(1) == counts([one, zero]) and turns_held(2) == counts([two, one, zero, zero])


@theorem
def a_current_joins_helicity_up_to_a_half_and_a_stress_tensor_up_to_1():
    """Tried for helicities 0 to 2 in halves, and for each sense of the turn."""
    steps = [sign * k * _half for k in range(5) for sign in (1, -1)]
    return [h for h in steps if survives(1, h)] == [0, 0, _half, -_half] and [
        h for h in steps if survives(2, h)
    ] == [0, 0, _half, -_half, 1, -1]


@theorem
def a_massless_momentum_has_no_rest_frame_so_it_is_never_zero():
    """Its interval is 0 in every frame and a boost below light speed leaves its momentum nonzero.

    So the limit of equal momenta has a momentum that is not zero to multiply the charge by. A
    massive particle can be boosted to rest. What the current is in that limit is computed for
    spin 1/2 in `a_massless_spin_half_current_is_nonzero_both_ways`.
    """
    energy = quantity("1 GeV") / _c**2
    momentum = (energy, energy * _c)
    seen = _space.seen_from(momentum, _c * exact("99/100"))
    massive = (quantity("2 GeV") / _c**2, quantity("1 GeV") / _c)
    at_rest = _space.seen_from(massive, massive[1] / massive[0])
    # The boost uses a root, so a zero comes out within its bound, far below the size of a momentum.
    nothing = quantity("1e-60 kg^2 m^2 s^-2")
    small = quantity("1e-40 kg m/s")
    return (
        abs(_space.interval(momentum)) < nothing
        and abs(_space.interval(seen)) < nothing
        and seen[1] > small
        and abs(at_rest[1]) < small
        and _space.interval(massive) > nothing
    )


@theorem
def a_massless_spin_half_current_is_nonzero_both_ways():
    """For spin 1/2 the element survives at opposite momenta, and so does the forward limit.

    The current of a massless spin-1/2 particle is the state turned into a vector by the Pauli
    matrices. With the momenta opposite it is the one turn that a vector holds, and it is not
    zero. With equal momenta it is the momentum itself, along z, so the forward limit that the
    proof needs is nonzero too. The state turns are found by turning the two spinors, and the
    vector turn is the matrix of `turns_held`, so they are two ways to the same answer.
    """
    opposite = _current_element(_down, _up)
    forward = _current_element(_up, _up)
    same_way = forward == [1, 0, 0, 1] and opposite[1] == 1 and opposite[2] == _i
    for k in range(_STEPS):
        turned = _spinor_turn(k)
        states = _current_element(turned @ _down, turned @ _up)
        vector = [row[0] for row in (_rotation(k) @ _m.column(*opposite)).rows]
        phase = turn(-exact(k) / _STEPS)
        if states != vector or states != [phase * x for x in opposite]:
            return False
        if _current_element(turned @ _up, turned @ _up) != forward:
            return False
    return same_way and survives(1, _half)


@theorem
def a_minimal_current_of_a_massless_vector_depends_on_the_gauge():
    """For spin 1 the form that would give charge times momentum is not gauge invariant.

    A vector particle's current built from polarization vectors e is (e' . e)(p + p'), with e'
    conjugated. It is -2 times (p + p') for equal momenta, which is charge times momentum, and
    it is zero for opposite ones, as the theorem needs. In between, adding a multiple of the
    momentum to e, which is a change of gauge, changes it by (e' . p)(p + p') and that is not
    zero. So it is not a covariant current in the sense of the theorem, which is why a color
    current is outside the range. Only this one form is tried here. The theorem itself says
    that none other is both covariant and gauge invariant.
    """

    def current(sin, cos, gauge):
        p, p_out = (1, 0, 0, 1), (1, sin, 0, cos)
        e = (gauge, 1, _i, gauge)  # e + gauge * p, and p is lightlike, so e . p stays zero
        e_out_conjugate = (0, cos, -_i, -sin)
        return [_dot(e_out_conjugate, e) * (p[mu] + p_out[mu]) for mu in range(4)]

    def change(sin, cos):
        return [a - b for a, b in zip(current(sin, cos, 1), current(sin, cos, 0), strict=True)]

    steps = (exact(0), exact(1)), (exact("3/5"), exact("4/5")), (exact(0), exact(-1))
    forward, middle_, opposite = (current(*case, 0) for case in steps)
    nothing = [0, 0, 0, 0]
    return (
        forward == [-4, 0, 0, -4]
        and opposite == nothing
        and change(*steps[0]) == nothing
        and change(*steps[2]) == nothing
        and change(*steps[1]) != nothing
        and middle_ != nothing
    )


@theorem
def the_photon_is_neutral_so_helicity_1_is_allowed():
    return charge_needs_helicity_up_to_half(photon) and photon.spin == 1


@theorem
def a_charged_massless_vector_is_refused():
    """Were the photon to carry charge, a covariant current could not hold it."""
    return not charge_needs_helicity_up_to_half(charged_massless_photon)


@theorem
def a_w_boson_with_no_mass_would_be_refused():
    """With its mass the W has three helicities, and the theorem says nothing of it."""
    return not charge_needs_helicity_up_to_half(massless_w_boson)


@theorem
def the_w_boson_is_outside_the_range_because_it_weighs_80_gev():
    """The mass is from the Particle Data Group, in `particles`."""
    return (
        w_boson.charge == 1
        and w_boson.mass > quantity("80 GeV") / _c**2
        and not charge_needs_helicity_up_to_half.applies(w_boson)
        and not energy_needs_helicity_up_to_one.applies(w_boson)
    )


@theorem
def an_electron_has_mass_so_it_is_outside_the_range_though_its_current_is_covariant():
    """The flag says the current is covariant, and the mass keeps the electron out of the range."""
    return (
        electron.properties["covariant_current"]
        and electron.charge == -1
        and not has_a_covariant_current(electron)
        and not charge_needs_helicity_up_to_half.applies(electron)
    )


@theorem
def gluons_carry_color_but_are_outside_the_range():
    """The color current is not gauge invariant, so the theorem does not touch gluons."""
    return gluon.charge != 0 and not charge_needs_helicity_up_to_half.applies(gluon)


@theorem
def gluons_have_helicity_1_and_a_covariant_stress_tensor_is_fine():
    return energy_needs_helicity_up_to_one.applies(gluon) and energy_needs_helicity_up_to_one(gluon)


@theorem
def the_graviton_has_no_covariant_stress_tensor_so_it_is_outside_the_range():
    return (
        graviton.spin == 2
        and not energy_needs_helicity_up_to_one.applies(graviton)
        and charge_needs_helicity_up_to_half.applies(graviton)
    )


@theorem
def a_composite_graviton_is_refused():
    """A massless particle of helicity 2 in a theory with a covariant stress tensor cannot exist."""
    return energy_needs_helicity_up_to_one.applies(
        composite_graviton
    ) and not energy_needs_helicity_up_to_one(composite_graviton)


@theorem
def only_the_photon_and_gluon_of_the_table_are_inside_the_range_of_the_stress_tensor():
    table = (photon, gluon, w_boson, electron, graviton)
    inside = [p.name for p in table if energy_needs_helicity_up_to_one.applies(p)]
    return inside == ["photon", "gluon"]


@theorem
def the_formula_for_the_top_helicity_has_a_range_of_two_ranks():
    return top_helicity.applies(2) and not top_helicity.applies(3) and top_helicity(1) == _half


@theorem
def senseless_cases_are_refused_with_a_reason():
    """A rank that is not 1 or 2, and a helicity that is not a whole or half number, are refused."""

    def refused(call, *arguments):
        try:
            call(*arguments)
        except ChemError as error:
            return str(error)
        return None

    ranks = (3, 0, -1, True, "1", None, exact("1/2"), quantity("1 m"))
    spins = (exact("1/3"), True, "1/2", None, quantity("1 m"))
    messages = [refused(survives, rank, 1) for rank in ranks]
    messages += [refused(turns_held, rank) for rank in ranks]
    helicities = [refused(survives, 1, helicity) for helicity in spins]
    return (
        all(m and "rank 1" in m for m in messages)
        and all(m and "a helicity is" in m for m in helicities)
        and "not Fraction(1, 3)" in helicities[0]
        and not any(top_helicity.applies(rank) for rank in ranks)
    )


# Limits on what the photon is, from the Particle Data Group (2025 update), opened at
# https://pdg.lbl.gov/2025/listings/rpp2025-list-photon.pdf: the mass is below 1e-18 eV (Ryutov
# 2007, the magnetic field of the solar wind) and the charge below 1e-46 e (Altschul 2007, VLBI
# and the Aharonov-Bohm effect, for a "mixed" charge; for a "single" charge the limit is 1e-35 e,
# from the isotropy of the microwave background). A limit is not a measured value. The source
# gives no uncertainty, so "(0)" says that the number itself is exact, and the true value is
# anywhere from zero up to it. The `measured` mark stays, as these rest on experiment.
_PDG = "Particle Data Group 2025, https://pdg.lbl.gov/2025/listings/rpp2025-list-photon.pdf"
_below = Quantity.bounded(exact("1/2"), (0,) * 7, exact("1/2"))
photon_mass_limit = measured("1(0)e-18 eV", _PDG) * _below / _c**2
photon_charge_limit = measured("1(0)e-46", _PDG) * _below  # in units of e
photon_known_by_limits = _with(photon, mass=photon_mass_limit, charge=photon_charge_limit)


@theorem
def the_photon_limits_are_the_published_ones():
    """The mass is below 1e-18 eV and the charge below 1e-46 e, and each is far from zero.

    The mass limit is below 1e-23 of the electron mass (it is about 2e-24). These are the
    numbers as published, and nothing is derived from them.
    """
    return (
        photon_mass_limit < quantity("1.01e-18 eV") / _c**2
        and photon_mass_limit.most > (quantity("0.99e-18 eV") / _c**2).least
        and photon_mass_limit * exact("1e23") < _particles.electron.mass
        and photon_charge_limit < exact("1.01e-46")
        and photon_charge_limit.most > exact("0.99e-46")
    )


@theorem
def a_photon_known_only_by_limits_is_not_shown_to_be_inside_the_range():
    """A limit is not a zero, so the laws do not apply to a photon known only by its limits.

    The theorem is about particles that are massless, and every experiment says only
    "below" some mass. The table takes the photon to be exactly massless, as the Standard
    Model does, and that is an assumption that the limits do not remove.
    """
    around_zero = quantity("1 kg") * Quantity.bounded(exact(0), (0,) * 7, exact("1e-54"))
    return (
        not has_a_covariant_current(_with(photon, mass=around_zero))
        and not has_a_covariant_current(photon_known_by_limits)
        and not charge_needs_helicity_up_to_half.applies(photon_known_by_limits)
        and not energy_needs_helicity_up_to_one.applies(photon_known_by_limits)
        and charge_needs_helicity_up_to_half.applies(photon)
    )
