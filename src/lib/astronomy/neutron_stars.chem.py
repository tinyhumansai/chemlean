"""Neutron stars whose neutrons also pull and push each other, as nucleons in a nucleus do.

Neutrons that only avoid each other's states hold up 0.71 suns (`compact_stars`), but a pulsar of
2.08 suns exists. The force between them makes up for it. `nuclear_matter` takes that force from
experiments on nuclei alone, so the masses and radii here are predictions, and no star was used to
choose them.

Nuclei allow a range, from soft to stiff, and the middle of a heavy neutron star is up to ten times
denser than any of them. So this gives a range as well: the heaviest has between 1.5 and 2.1 suns.
How hard nuclei are to squeeze is not sure either, and moves each of these by about 0.1.

Left out are the few protons and the crust, where neutrons still sit in nuclei. Built with protons
and electrons, the heaviest star moves by less than 1%, and the radius of one of 1.4 suns shrinks by
up to 3%. That was worked out once outside the library, and is not checked here.
"""

from chemlean import *

_constants = use("constants")
_c, _gravity = _constants.speed_of_light, _constants.gravitational
_compact = use("compact_stars")
_matter = use("nuclear_matter")
_neutron = use("particles").neutron
_simulation = use("simulation")
_middle = _simulation.middle
_solar = use("stars").solar_mass
_MEV = quantity("1 MeV")
_rest = _middle(_neutron.mass * _c**2 / _MEV)

_FONSECA = "Fonseca et al., ApJL 915, L12 (2021)"
_CHOUDHURY = "Choudhury et al., ApJL 971, L20 (2024)"


def build(made, crowd, steps=48):
    """Build a star of neutrons from the middle outwards, with the gravity of Einstein.

    `made` is a kind of `nuclear_matter`, and `crowd` is the density in the middle, next to that of
    a nucleus. Refused if sound would outrun light there, as the formula means nothing then.

    With 48 shells, mass and radius are good to a part in 1000, compared with 192.
    """
    if not crowd > 0:
        raise ChemError(f"the density in the middle must be above zero, not {crowd}")
    if not _matter.sound_is_slower_than_light(made, crowd):
        raise ChemError(
            f"at {float(exact(crowd)):g} times the density of nuclei sound would outrun light in "
            "this matter, so use a lower density in the middle"
        )
    grows = made.grows

    # Steps go along the energy of motion of the fastest neutron, as crowd^(2/3). It falls evenly
    # to 0 at the surface, while the density there drops more and more steeply.
    def layer(motion):
        if not motion > 0:
            return exact(0), exact(0), 5 * made.moving / 3 / _rest
        root = sqrt(motion)
        packed = motion * root
        pulls = made.lone_pull * root
        pushes = made.lone_push * exp((3 * grows / 2 - 1) * log(motion))
        each = made.moving - pulls + pushes
        push = (2 * made.moving / 3 - pulls + grows * pushes) * motion
        dense = packed * (1 + each * motion / _rest)
        # How the energy to add one more neutron grows, next to that energy itself.
        steep = 5 * made.moving / 3 - 3 * pulls + 3 * grows * (grows + 1) * pushes / 2
        return dense, packed * push / _rest, steep / (_rest + each * motion + push)

    # Clocks run faster further out, by as much as that energy falls (Tolman).
    def outwards(state):
        motion, square, inside = state
        dense, push, steep = layer(max(motion, exact(0)))
        further = -2 * (1 - 2 * square * inside) / (inside + push) * steep
        return exact(1), further, (dense - 3 * inside) / (2 * square) * further

    top = _middle(exp(2 * log(exact(crowd)) / 3))
    first = top / steps
    dense, push, steep = layer(top - first * exact("0.3"))
    start = (
        top - first,
        2 * first * steep / (dense / 3 + push),
        layer(top - first * exact("0.6"))[0] / 3,
    )
    start = tuple(_middle(x) for x in start)
    *_, (_, square, inside) = _simulation.follow(outwards, start, -start[0] / steps, steps)
    length = _c / sqrt(4 * pi * _gravity * made.density * _neutron.mass)
    radius = sqrt(square)
    return thing(
        "neutron star",
        radius=radius * length,
        mass=inside * radius**3 * length * _c**2 / _gravity,
    )


def star_of(made, mass_, low=1, high=7):
    """Find the star of this matter that has this mass, between two densities in its middle."""
    wanted = _middle(mass_)
    low, high = exact(low), exact(high)
    if not _middle(build(made, high).mass) > wanted:
        raise ChemError("no star of this matter is that heavy in this range of densities")
    for _ in range(9):
        crowd = (low + high) / 2
        found = build(made, crowd)
        low, high = (low, crowd) if _middle(found.mass) > wanted else (crowd, high)
    return found


def heaviest(made):
    """The heaviest star of this matter, over steps of one nuclear density in its middle.

    Near the top the mass hardly changes with the density, so steps this coarse miss less than 1%.
    """
    stars = []
    for crowd in range(5, 13):
        if not _matter.sound_is_slower_than_light(made, exact(crowd)):
            break
        stars.append(build(made, exact(crowd)))
    return max(stars, key=lambda star: _middle(star.mass))


_softest, _stiffest = heaviest(_matter.soft), heaviest(_matter.stiff)


@theorem
def finer_shells_change_less_than_a_thousandth():
    def gaps(made, crowd):
        rough, fine = (build(made, exact(crowd), steps) for steps in (48, 96))
        return [
            abs(_middle(getattr(rough, of)) / _middle(getattr(fine, of)) - 1)
            for of in ("mass", "radius")
        ]

    return all(gap < exact("0.001") for gap in gaps(_matter.stiff, 2) + gaps(_matter.soft, 8))


@theorem
def without_the_force_the_star_is_the_one_of_free_neutrons():
    """`compact_stars` walks along another quantity, and counts neutrons at any speed.

    At a tenth of light speed both must give the same, and they do to 1%.
    """
    speed, usual = exact("1/10"), _matter.usual
    free = thing(
        "free neutrons",
        density=usual.density,
        grows=exact(2),
        moving=usual.moving,
        pull=exact(0),
        push=exact(0),
        lone_pull=exact(0),
        lone_push=exact(0),
    )
    crowd = _middle(_compact.crowding(speed, _neutron.mass) / usual.density).value
    one, other = build(free, crowd), _compact.neutron_star(speed)
    return all(
        abs(_middle(getattr(one, of)) / _middle(getattr(other, of)) - 1) < exact("0.01")
        for of in ("mass", "radius")
    )


@theorem
def the_force_more_than_doubles_what_neutrons_can_hold():
    """The heaviest has 1.5 to 2.1 suns, from soft to stiff matter, and not 0.71."""
    low, high = (star.mass / _solar for star in (_softest, _stiffest))
    free = _compact.neutron_star(exact("0.83")).mass / _solar
    return 2 * free < low and exact("1.5") < low < high < exact("2.1")


@theorem
def a_heavy_pulsar_rules_out_the_softest_matter():
    """J0740+6620 has 2.08(7) suns. The softest matter falls short by over three of its errors.

    The stiffest comes within one. So a star says something about the force in nuclei that
    experiments on Earth leave open.
    """
    # The bounds of a measurement here are three of its standard errors wide.
    seen = measured("2.08(7)", _FONSECA) * _solar
    least = _middle(measured("2.08(7)", _FONSECA)) - exact("0.07")
    return _softest.mass < seen and _stiffest.mass > least * _solar


@theorem
def a_pulsar_nearby_has_the_size_that_nuclei_foretell():
    """J0437-4715 has 1.418 suns, and a radius from 10.73 to 12.31 km (one standard error).

    The telescope NICER found that from how its hot spots brighten and fade as it turns. Matter in
    the middle of what nuclei allow gives 11.2 km. Soft matter gives 9.2 km, two errors too small.
    """
    found, small = (
        star_of(made, exact("1.418") * _solar, high=9).radius
        for made in (_matter.usual, _matter.soft)
    )
    # The paper gives +0.95 and -0.63 km. A measurement here has one error, the larger of them.
    nearest = _middle(measured("11.36(95) km", _CHOUDHURY))
    low, high = quantity("0.63 km"), quantity("0.95 km")
    return nearest - low < found < nearest + high and small < nearest - 2 * low


@theorem
def a_heavier_neutron_star_is_not_larger():
    """From 1 to 1.8 suns, the radius of one of stiff matter changes by less than a twentieth."""
    light, heavy = (star_of(_matter.stiff, exact(m) * _solar) for m in ("1", "1.8"))
    return heavy.radius < light.radius and heavy.radius * 20 > light.radius * 19


@theorem
def its_middle_is_denser_than_any_nucleus():
    """For 1.4 suns it is between 2 and 8 times as dense, depending on the matter."""
    solar = exact("1.4") * _solar
    return (
        build(_matter.stiff, exact(2)).mass < solar < build(_matter.stiff, exact(4)).mass
        and build(_matter.soft, exact(6)).mass < solar < build(_matter.soft, exact(8)).mass
    )


@theorem
def a_middle_where_sound_outruns_light_is_refused():
    try:
        build(_matter.stiff, exact(12))
    except ChemError:
        return True
    return False
