"""Charges that move in steady electric and magnetic fields, followed in time.

A charged body has a mass, a charge, a place, and a velocity. Rules push it by the Lorentz force
(`magnetism`) or by the Coulomb force (`electrostatics`). Circles, helices, the E x B drift, the
velocity filter, and the magnetic mirror all come out of following the body, and the formulas for
them are held against that. The bodies are slow: Newton's second law is used, and a rule that sees
a charge faster than a tenth of the speed of light says so.
"""

from chemlean import *

_constants = use("constants")
_c, _e = _constants.speed_of_light, _constants.elementary_charge
_magnetism = use("magnetism")
_electrostatics = use("electrostatics")
_relativity = use("relativity")
_particles = use("particles")

_metre, _rest, _none = quantity("1 m"), quantity("0 m/s"), quantity("0 V/m")
_tesla0 = quantity("0 T")


def charged_body(mass_, charge_, place, velocity):
    """Something with a mass, a charge, a place, and a velocity, the last two as three numbers."""
    if len(place) != 3 or len(velocity) != 3:
        raise ChemError("a place and a velocity need three directions: x, y, and z")
    return thing(
        "charged body", mass=mass_, charge=charge_, place=tuple(place), velocity=tuple(velocity)
    )


def _all(world_):
    """Every charged body in a world, by name. Other things may be there too."""
    return {name: one for name, one in world_.things.items() if one.name == "charged body"}


@rule(reverses=True)
def moves(world_):
    """The place of each charged body changes as fast as its velocity says."""
    return {name: {"place": one.velocity} for name, one in _all(world_).items()}


def pushed_by(electric=(_none,) * 3, magnetic=(_tesla0,) * 3):
    """A rule by which fields push each charged body: sideways by `magnetic`, along by `electric`.

    Each is three numbers, or a function that gives them for a place. The fields stay as they are,
    whatever the charges do to them, so this holds for a lone charge or for a beam so thin that its
    own field is small.
    """

    def at(field, place):
        return field(place) if callable(field) else field

    @rule(reverses=True)
    def lorentz_pushes(world_):
        """A steady field gives each charge the Lorentz force of `magnetism`, over its mass."""
        return {
            name: {
                "velocity": tuple(
                    f / one.mass
                    for f in _magnetism.force_on_charge(
                        one.charge, one.velocity, at(electric, one.place), at(magnetic, one.place)
                    )
                )
            }
            for name, one in _all(world_).items()
        }

    return lorentz_pushes


def slow(speed):
    """The speed is below a tenth of the speed of light."""
    return speed * 10 < _c


def bottle(strength, length):
    """A magnetic bottle: the field is `strength` at its middle and grows along z.

    It is the field of two coils, to second order, with no current in the space between them:
    B_z = B (1 + (z^2 - (x^2 + y^2) / 2) / L^2), B_x = -B x z / L^2, B_y = -B y z / L^2.
    """

    def field(place):
        x, y, z = place
        return (
            -strength * x * z / length**2,
            -strength * y * z / length**2,
            strength * (1 + (z**2 - (x**2 + y**2) / 2) / length**2),
        )

    return field


def _too_fast(some):
    return [name for name, one in some.items() if not slow(sqrt(sum(v**2 for v in one.velocity)))]


@rule(reverses=True)
def coulomb_pushes(world_):
    """Two charges push on each other with equal and opposite forces (Coulomb), if both are slow.

    A moving charge also makes a magnetic field that pushes on another moving charge. That push
    is of the order v^2 / c^2 of the electric one, and it is left out. It is not equal and opposite:
    one charge can move straight at the other, which feels nothing from it, while that one moves
    across and does push back. The fields carry the missing momentum. Faster than a tenth of the
    speed of light it matters, so a rule that sees such a charge refuses to go on.
    """
    held = _all(world_)
    if len(held) < 2:
        raise ChemError("it takes two charged bodies to push on each other")
    if fast := _too_fast(held):
        raise ChemError(
            f"{', '.join(fast)} moves faster than a tenth of the speed of light; the magnetic push "
            "between moving charges is not equal and opposite and is not in this rule"
        )
    rates = {name: [_rest / quantity("1 s")] * 3 for name in held}
    names = list(held)
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            away = [x - y for x, y in zip(held[a].place, held[b].place, strict=True)]
            distance = sqrt(sum(x**2 for x in away))
            size = _electrostatics.force(held[a].charge, held[b].charge, distance) / distance
            for name, sign in ((a, 1), (b, -1)):
                gained = [sign * size * x / held[name].mass for x in away]
                rates[name] = [r + g for r, g in zip(rates[name], gained, strict=True)]
    return {name: {"velocity": tuple(r)} for name, r in rates.items()}


def _turn(mass_, charge_, electric, field, speed):
    """Follow a charge across a field along z until it has gone round once.

    It starts at the origin, moving along x at `speed`, with an electric field `electric` along y.
    It gives the time of one turn, found where the speed along y changes sign for the second time,
    and how far it has gone along x by then. A tick is a fortieth of the time in which the field
    could turn the motion by one radian. The numbers must be exact.
    """
    start = charged_body(mass_, charge_, (0 * _metre,) * 3, (speed, _rest, _rest))
    fields = pushed_by((_none, electric, _none), (_tesla0, _tesla0, field))
    tick = mass_ / (abs(charge_) * field) / 40
    here = world(tick).add("q", start).let(moves, fields)
    here = here.after(tick)
    before, crossings = here.q, 0
    while True:
        here = here.after(tick)
        now = here.q
        if (before.velocity[1] > _rest) != (now.velocity[1] > _rest):
            crossings += 1
            if crossings == 2:
                share = before.velocity[1] / (before.velocity[1] - now.velocity[1])
                return (
                    here.time - tick + tick * share,
                    before.place[0] + (now.place[0] - before.place[0]) * share,
                )
        before = now


def _one_turn_time(mass_, charge_, field, speed):
    """Follow a charge across a magnetic field, and time one turn."""
    return _turn(mass_, charge_, _none, field, speed)[0]


def _slow_charge(mass_, charge_, field, speed):
    """The speed is below a tenth of the speed of light."""
    return slow(speed)


_electron = quantity("9.1093837139e-31 kg")
_proton = quantity("1.67262192595e-27 kg")


@reduction(
    of=_one_turn_time,
    when=_slow_charge,
    tried=[
        (_electron, -_e, quantity("1 mT"), quantity("1e6 m/s")),
        (_proton, _e, quantity("1 T"), quantity("1e5 m/s")),
        (4 * _proton, 2 * _e, quantity("0.1 T"), quantity("3e6 m/s")),
    ],
    within=exact("1e-5"),
)
def cyclotron_period(mass_, charge_, field, speed):
    """A charge in a magnetic field goes round in 2 pi m / (|q| B), however fast it goes.

    Approximate: it is 0.5% short at a tenth of the speed of light, and more beyond it.
    """
    return 2 * pi * mass_ / (abs(charge_) * field)


def _slow_turn(period, mass_, charge_, field, speed):
    """The speed is below a tenth of the speed of light."""
    return slow(speed)


@law(when=_slow_turn)
def cyclotron_law(period, mass_, charge_, field, speed):
    """The time of one turn is 2 pi m / (|q| B), and the speed does not come into it."""
    return agrees(period, cyclotron_period(mass_, charge_, field, speed))


def _drift_by_following(mass_, charge_, electric, field):
    """Start a charge at rest in crossed fields and follow it one turn. Give its mean speed."""
    time, along = _turn(mass_, charge_, electric, field, _rest)
    return along / time


def _slow_drift(mass_, charge_, electric, field):
    """The drift speed E / B is below a tenth of the speed of light."""
    return slow(electric / field)


@reduction(
    of=_drift_by_following,
    when=_slow_drift,
    tried=[
        (_electron, -_e, quantity("1 V/m"), quantity("1 mT")),
        (_proton, _e, quantity("1e3 V/m"), quantity("1 T")),
        (4 * _proton, 2 * _e, quantity("1e5 V/m"), quantity("0.1 T")),
    ],
    within=exact("1e-4"),
)
def drift_speed(mass_, charge_, electric, field):
    """Crossed fields carry any charge sideways at E / B, whatever its mass and charge.

    Approximate: it holds to 0.5% at a tenth of the speed of light, and is below light's beyond it.
    """
    return electric / field


def _crossed_and_slow(drift, electric, magnetic):
    """The electric field is across the magnetic one, and E / B is below a tenth of light's."""
    across = sum(e * b for e, b in zip(electric, magnetic, strict=True))
    size = lambda v: sqrt(sum(x**2 for x in v))  # noqa: E731
    return agrees(across, 0 * across) and slow(size(electric) / size(magnetic))


@law(when=_crossed_and_slow)
def drift_law(drift, electric, magnetic):
    """Crossed fields carry a charge at E x B / B^2, the same way for every charge and mass."""
    by = _magnetism.cross(electric, magnetic)
    size = sum(b**2 for b in magnetic)
    return all(agrees(d, x / size) for d, x in zip(drift, by, strict=True))


def filter_speed(electric, field):
    """The one speed that goes straight through crossed electric and magnetic fields: E / B."""
    return electric / field


def _slow_filter(speed, electric, field):
    """The speed is below a tenth of the speed of light."""
    return slow(speed)


@law(when=_slow_filter)
def velocity_filter(speed, electric, field):
    """A charge goes straight through crossed fields only at the speed E / B, for any charge."""
    return agrees(speed, filter_speed(electric, field))


def mirror_point(length, pitch_sin):
    """How far along a bottle a charge goes before it turns back, from its angle to the field.

    At the middle it moves at an angle with sine `pitch_sin` to the field. The field grows as
    1 + z^2 / L^2, so the charge turns where that equals 1 / sin^2, at z = L cot(angle).
    """
    return length * sqrt(1 / pitch_sin**2 - 1)


def _smooth(reached, length, pitch_sin, gyro_radius):
    """The circle that the charge turns in is under a fiftieth of the length of the bottle."""
    return gyro_radius * 50 < length


@law(when=_smooth)
def magnetic_mirror(reached, length, pitch_sin, gyro_radius):
    """Charges turn back where the field is 1 / sin^2 (pitch) times that at the middle.

    The ratio of the energy across the field to the field stays the same while the field changes
    slowly (the magnetic moment is conserved), and a magnetic field does no work.

    Approximate: to a hundredth of the length, when the circle is a fiftieth of it or less.
    """
    return abs(reached / mirror_point(length, pitch_sin) - 1) < exact("1/100")


def relativistic_period(mass_, charge_, field, momentum):
    """The time of one turn at any speed: 2 pi E / (|q| B c^2), the energy in place of the mass.

    The radius is p / (|q| B) and the speed is p c^2 / E, so one turn takes 2 pi r / v.
    """
    energy = sqrt((momentum * _c) ** 2 + (mass_ * _c**2) ** 2)
    return 2 * pi * energy / (abs(charge_) * field * _c**2)


@law
def relativistic_cyclotron(period, mass_, charge_, field, momentum):
    """The time of one turn is 2 pi E / (|q| B c^2), at any speed."""
    return agrees(period, relativistic_period(mass_, charge_, field, momentum))


def _scene(name, mass_, charge_, speed_across, speed_along, field, tick):
    start = charged_body(mass_, charge_, (0 * _metre,) * 3, (speed_across, _rest, speed_along))
    return world(tick).add(name, start)


@theorem
def a_slow_electron_comes_round_in_the_time_of_the_formula():
    """Follow an electron round in a 1 mT field, and the formula gives the time it took."""
    case = (_electron, -_e, quantity("1 mT"), quantity("1e6 m/s"))
    raw = cyclotron_period.raw(*case)
    return abs(raw / cyclotron_period(*case) - 1) < exact("1e-5")


@theorem
def ten_times_faster_goes_round_in_the_same_time():
    """The circle is ten times wider and the time is the same, which a cyclotron relies on."""
    slower = cyclotron_period.raw(_proton, _e, quantity("1 T"), quantity("1e4 m/s"))
    faster = cyclotron_period.raw(_proton, _e, quantity("1 T"), quantity("1e5 m/s"))
    wider = _magnetism.circle_radius(_proton * quantity("1e5 m/s"), _e, quantity("1 T")) / (
        _magnetism.circle_radius(_proton * quantity("1e4 m/s"), _e, quantity("1 T"))
    )
    return abs(faster / slower - 1) < exact("1e-6") and abs(wider - 10) < exact("1e-9")


@theorem
def a_heavier_charge_or_a_weaker_field_goes_round_more_slowly():
    """Twice the mass or half the field gives twice the time; twice the charge gives half."""
    base = (_proton, _e, quantity("1 T"), quantity("1e5 m/s"))
    time = cyclotron_period.raw(*base)
    heavier = cyclotron_period.raw(2 * _proton, _e, quantity("1 T"), quantity("1e5 m/s"))
    weaker = cyclotron_period.raw(_proton, _e, quantity("0.5 T"), quantity("1e5 m/s"))
    charged = cyclotron_period.raw(_proton, 2 * _e, quantity("1 T"), quantity("1e5 m/s"))
    near = exact("1e-5")
    return (
        abs(heavier / time - 2) < 2 * near
        and abs(weaker / time - 2) < 2 * near
        and abs(charged / time - exact("1/2")) < near
    )


@theorem
def the_formula_is_refused_for_a_fast_charge_and_a_wrong_one_is_false():
    """At a tenth of light's speed or more the range stops it, and half the mass is false."""
    case = (_proton, _e, quantity("1 T"), quantity("1e5 m/s"))
    fast = (_proton, _e, quantity("1 T"), quantity("1e8 m/s"))
    right = cyclotron_period(*case)
    return (
        not cyclotron_law.applies(right, *fast)
        and cyclotron_law(right, *case)
        and not cyclotron_law(right / 2, *case)
        and not cyclotron_law(right * 2, *case)
    )


_WHERE = "Hanneke, Fogwell Hoogerheide and Gabrielse, arXiv:1009.4831, Table I"


@theorem
def a_single_electron_in_a_penning_trap_turns_at_150_ghz():
    """The field of 5.36 T and the cyclotron frequency of 150.0 GHz are both read from Table I.

    The trap shifts the frequency of the electron by about a millionth of itself, far below the
    rounding of the table, and the formula is for a free charge.
    """
    field = measured("5.36(1) T", _WHERE)
    frequency = measured("150.0(1) GHz", _WHERE)
    period = 1 / frequency
    return cyclotron_law(period, _particles.electron.mass, -_e, field, quantity("1e6 m/s")) and (
        not agrees(2 * period, cyclotron_period(_particles.electron.mass, -_e, field, _rest))
    )


_RING = "Bennett et al. (Muon g-2), Phys. Rev. D 73, 072003 (2006), arXiv:hep-ex/0602035"


@theorem
def the_muon_ring_is_the_radius_of_its_momentum_over_its_field():
    """Momentum 3.094 GeV/c in 1.4513 T gives 7.112 m: the orbit radius of the Brookhaven ring.

    The radius holds at any speed, and the muons have a speed of 0.9994 c.
    """
    momentum = measured("3.094(1) GeV", _RING) / _c
    field = measured("1.4513(1) T", _RING)
    radius = measured("7.112(1) m", _RING)
    return agrees(_magnetism.circle_radius(momentum, _e, field), radius)


@theorem
def the_muons_in_that_ring_come_round_in_149_ns_and_the_slow_formula_cannot_say_so():
    """The relativistic period fits the measured 149 ns. The slow one is thirty times too short."""
    mass_ = _particles.muon.mass
    momentum = measured("3.094(1) GeV", _RING) / _c
    field = measured("1.4513(1) T", _RING)
    seen = measured("149(1) ns", _RING)
    slow_one = cyclotron_period(mass_, _e, field, quantity("1e5 m/s"))
    return (
        relativistic_cyclotron(seen, mass_, _e, field, momentum)
        and not cyclotron_law.applies(seen, mass_, _e, field, _c * exact("0.9994"))
        and seen / slow_one > 25
    )


@theorem
def at_low_speed_the_relativistic_period_is_the_slow_one_and_carries_the_energy():
    """It differs by the factor gamma, 5.6e-8 here. The energy it gives is that of `relativity`."""
    speed, field = quantity("1e5 m/s"), quantity("1 T")
    slow_one = cyclotron_period(_proton, _e, field, speed)
    momentum = _relativity.momentum(_proton, speed)
    fast_one = relativistic_period(_proton, _e, field, momentum)
    energy = _e * field * _c**2 * fast_one / (2 * pi)
    return (
        relativistic_cyclotron(fast_one, _proton, _e, field, momentum)
        and exact("1e-8") < fast_one / slow_one - 1 < exact("1e-7")
        and agrees(energy, _relativity.energy(_proton, speed))
    )


@theorem
def a_charge_that_also_moves_along_the_field_winds_a_helix():
    """Along the field it keeps its speed. Across, it goes out one diameter and comes back."""
    field, across, along = quantity("1 T"), quantity("1e5 m/s"), quantity("5e4 m/s")
    tick = _proton / (_e * field) / 40
    pushed = pushed_by(magnetic=(_tesla0, _tesla0, field))
    here = _scene("q", _proton, _e, across, along, field, tick).let(moves, pushed)
    widest = 0 * _metre
    for _ in range(260):
        here = here.after(tick)
        widest = max(
            widest, sqrt(here.q.place[0] ** 2 + here.q.place[1] ** 2), key=lambda x: x.value
        )
    radius = _magnetism.circle_radius(_proton * across, _e, field)
    return (
        abs(widest / (2 * radius) - 1) < exact("1e-3")
        and abs(here.q.velocity[2] / along - 1) < exact("1e-12")
        and abs(here.q.place[2] / (along * here.time) - 1) < exact("1e-12")
    )


@theorem
def a_magnetic_field_only_turns_a_charge_and_the_past_can_be_followed():
    """The speed stays. Starting anew from a later state and going back leads to the first."""
    field, across = quantity("1 mT"), quantity("1e6 m/s")
    tick = _electron / (_e * field) / 40
    pushed = pushed_by(magnetic=(_tesla0, _tesla0, field))
    first = _scene("q", _electron, -_e, across, _rest, field, tick).let(moves, pushed)
    later = first.after(tick * 100).q
    anew = world(tick).add("q", later).let(moves, pushed)
    back = anew.before(tick * 100).q
    gap = max(abs(a - b) for a, b in zip(back.place, first.q.place, strict=True))
    speed = sqrt(sum(v**2 for v in later.velocity))
    return abs(speed / across - 1) < exact("1e-9") and gap < quantity("1 um")


@theorem
def crossed_fields_carry_every_charge_the_same_way_at_the_same_speed():
    """An electron and a proton in the same fields drift together, and a reversed drift is false."""
    electric = (_none, quantity("1e3 V/m"), _none)
    magnetic = (_tesla0, _tesla0, quantity("1 T"))
    drift = (quantity("1e3 m/s"), _rest, _rest)
    wrong = (-quantity("1e3 m/s"), _rest, _rest)
    across = (quantity("1 V/m"), _none, _none)
    parallel = (_none, _none, quantity("1e12 V/m"))
    sides = [
        _turn(m, q, quantity("1e3 V/m"), quantity("1 T"), _rest)
        for m, q in ((_electron, -_e), (_proton, _e))
    ]
    return (
        drift_law(drift, electric, magnetic)
        and not drift_law(wrong, electric, magnetic)
        and not drift_law.applies(drift, parallel, magnetic)
        and not drift_law.applies(
            drift, (quantity("1e9 V/m"), _none, _none), (_tesla0, _tesla0, quantity("1 T"))
        )
        and drift_law.applies(drift, across, magnetic)
        and all(abs(x / t - quantity("1e3 m/s")) < quantity("0.1 m/s") for t, x in sides)
    )


@theorem
def the_drift_speed_of_a_reduction_is_refused_when_it_would_be_near_light():
    """E / B of 1e8 m/s is a third of light's speed, so the formula says no."""
    near = (_proton, _e, quantity("1e8 V/m"), quantity("1 T"))
    mild = (_proton, _e, quantity("1e3 V/m"), quantity("1 T"))
    return (
        abs(drift_speed(*mild) - quantity("1e3 m/s")) < quantity("1e-9 m/s")
        and abs(drift_speed.gap(*near)) > 0
        and not drift_speed.applies(*near)
    )


def _goes_through(mass_, charge_, speed, electric, field):
    """Send a charge along x through crossed fields for 500 ticks, and say how far it went in y."""
    tick = mass_ / (abs(charge_) * field) / 40
    pushed = pushed_by((_none, electric, _none), (_tesla0, _tesla0, field))
    here = _scene("q", mass_, charge_, speed, _rest, field, tick).let(moves, pushed)
    return here.after(tick * 500).q.place[1]


@theorem
def only_one_speed_goes_straight_through_crossed_fields():
    """Electron or proton, speed E / B goes straight, while faster and slower ones bend apart."""
    electric, field = quantity("1e3 V/m"), quantity("1 mT")
    speed = filter_speed(electric, field)
    right = [
        _goes_through(m, q, speed, electric, field) for m, q in ((_electron, -_e), (_proton, _e))
    ]
    fast = _goes_through(_proton, _e, speed * 2, electric, field)
    slower = _goes_through(_proton, _e, speed / 2, electric, field)
    return (
        velocity_filter(speed, electric, field)
        and not velocity_filter(speed * 2, electric, field)
        and not velocity_filter.applies(_c, electric, field)
        and all(abs(y) < quantity("1e-12 m") for y in right)
        and fast * slower < quantity("0 m^2")
        and abs(fast) > quantity("1 um")
        and abs(slower) > quantity("1 um")
    )


@theorem
def a_magnetic_bottle_turns_a_charge_back_where_the_formula_says():
    """A proton at pitch sine 3/5 goes to z = 4/3 of the length of the bottle, and turns there."""
    strength, length = quantity("1 T"), quantity("5 cm")
    speed = quantity("1e5 m/s")
    across, along = speed * exact("3/5"), speed * exact("4/5")
    tick = _proton / (_e * strength) / 40
    here = _scene("q", _proton, _e, across, along, strength, tick).let(
        moves, pushed_by(magnetic=bottle(strength, length))
    )
    reached, last = 0 * _metre, here.q
    while True:
        here = here.after(tick)
        reached = max(reached, here.q.place[2], key=lambda x: x.value)
        if here.q.velocity[2] < _rest and last.velocity[2] > _rest:
            break
        last = here.q
    gyro = _magnetism.circle_radius(_proton * across, _e, strength)
    kept = sqrt(sum(v**2 for v in here.q.velocity))
    return (
        magnetic_mirror(reached, length, exact("3/5"), gyro)
        and not magnetic_mirror(reached * 2, length, exact("3/5"), gyro)
        and not magnetic_mirror.applies(reached, length, exact("3/5"), length)
        and abs(kept / speed - 1) < exact("1e-6")
    )


@theorem
def two_protons_pushing_apart_keep_their_momentum_and_energy():
    """Let go 1 nm apart, they gain the energy that the potential between them held."""
    start = quantity("1 nm")
    tick = quantity("1 fs")
    pair = (
        world(tick)
        .add("a", charged_body(_proton, _e, (0 * _metre,) * 3, (_rest,) * 3))
        .add("b", charged_body(_proton, _e, (start, 0 * _metre, 0 * _metre), (_rest,) * 3))
        .let(moves, coulomb_pushes)
    )
    later = pair.after(tick * 400)
    gap = later.b.place[0] - later.a.place[0]
    held = _electrostatics.potential_energy(_e, _e, start)
    left = _electrostatics.potential_energy(_e, _e, gap)
    gained = sum(_proton * v**2 / 2 for one in (later.a, later.b) for v in one.velocity)
    momentum = later.a.velocity[0] + later.b.velocity[0]
    return (
        abs(momentum) < quantity("1e-9 m/s")
        and abs((held - left) / gained - 1) < exact("1e-6")
        and gap > 2 * start
    )


@theorem
def a_charge_going_faster_than_a_tenth_of_light_is_refused_by_the_coulomb_rule():
    """The message says why, and nothing is followed."""
    pair = (
        world(quantity("1 fs"))
        .add("a", charged_body(_proton, _e, (0 * _metre,) * 3, (quantity("1e8 m/s"), _rest, _rest)))
        .add(
            "b",
            charged_body(_proton, _e, (quantity("1 nm"), 0 * _metre, 0 * _metre), (_rest,) * 3),
        )
        .let(moves, coulomb_pushes)
    )
    try:
        pair.after(quantity("1 fs"))
    except ChemError as problem:
        return "not equal and opposite" in str(problem)
    return False


@theorem
def the_magnetic_push_between_two_moving_charges_is_not_equal_and_opposite():
    """One charge moves at the other and the other moves across it. Only one of them is pushed."""
    far, speed = quantity("1 nm"), quantity("1e6 m/s")
    k = _constants.vacuum_permeability / (4 * pi)

    def field(velocity, away):
        size = sqrt(sum(x**2 for x in away))
        return tuple(k * _e / size**3 * part for part in _magnetism.cross(velocity, away))

    none = 0 * far
    mover, crosser = (speed, _rest, _rest), (_rest, speed, _rest)
    on_crosser = _magnetism.force_on_charge(
        _e, crosser, (_none,) * 3, field(mover, (far, none, none))
    )
    on_mover = _magnetism.force_on_charge(
        _e, mover, (_none,) * 3, field(crosser, (-far, none, none))
    )
    electric = _electrostatics.force(_e, _e, far)
    return (
        all(agrees(x, 0 * x) for x in on_crosser)
        and abs(on_mover[1]) > quantity("1e-20 N")
        and abs(abs(on_mover[1]) / electric - (speed / _c) ** 2) < (speed / _c) ** 2 / 1000
    )
