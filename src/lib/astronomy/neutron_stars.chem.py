"""Neutron stars whose neutrons also pull and push each other, as nucleons in a nucleus do.

Neutrons that only avoid each other's states hold up 0.71 suns (`compact_stars`), but a pulsar of
2.08 suns exists. The force between them makes up for it. `nuclear_matter` takes that force from
experiments on nuclei alone, so the masses and radii here are predictions, and no star was used to
choose them.

Nuclei allow a range, from soft to stiff, and the middle of a heavy neutron star is up to ten times
denser than any of them. So this gives a range as well: the heaviest has between 1.5 and 2.1 suns.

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
