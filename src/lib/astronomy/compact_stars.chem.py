"""What is left when a star has burned out: white dwarfs, neutron stars, and nothing at all.

A dead star is cold, and no heat holds it up. But no two fermions share a state, so squeezing them
makes them move, and that pushes back. Electrons hold up a white dwarf, which is as large as the
Earth. Neutrons hold up a neutron star, which is as large as a city. Both give in above a certain
mass, as fermions near light speed push back too little.

Here each star is built shell by shell from that one push. `speed` is the momentum of the fastest
fermion in the middle, in units of its mass times the speed of light.
"""

from chemlean import *

_constants = use("constants")
_c, _gravity = _constants.speed_of_light, _constants.gravitational
_hbar = _constants.reduced_planck
_curved = use("curved_spacetime")
_identical = use("identical_particles")
_interiors = use("star_interiors")
_isotopes = use("isotopes")
_particles = use("particles")
_simulation = use("simulation")
_stars = use("stars")
_electron, _neutron = _particles.electron, _particles.neutron
_solar, _sun = _stars.solar_mass, _stars.sun
_nucleon = _isotopes.isotope(H, 1).mass
"""The same mass per nucleon as in `stars`. Binding makes it 0.8% less in carbon."""

_OV = "Oppenheimer and Volkoff, Phys. Rev. 55, 374 (1939), table I"
_BOND = "Bond et al., ApJ 840, 70 (2017)"
_ERI = "Bond, Bergeron, and Bedard, ApJ 848, 16 (2017); Mason et al. (2017)"
_FONSECA = "Fonseca et al., ApJL 915, L12 (2021)"


def crowding(speed, mass_):
    """How many fermions of spin 1/2 there are per volume, if the fastest has this momentum."""
    return (speed * mass_ * _c / _hbar) ** 3 / (3 * pi**2)


def _push_scale(mass_):
    return mass_**4 * _c**5 / (8 * pi**2 * _hbar**3)


def _push_and_energy(speed):
    """Pressure and energy of cold fermions per volume, as a share of `_push_scale`.

    These are the sums over every filled state, each with the energy of `relativity`.
    """
    whole = sqrt(1 + speed**2)
    spread = log(speed + whole)
    return (
        speed * whole * (2 * speed**2 / 3 - 1) + spread,
        speed * whole * (2 * speed**2 + 1) - spread,
    )


def pressure(speed, mass_):
    """How hard cold fermions push back, at any speed."""
    return _push_scale(mass_) * _push_and_energy(speed)[0]


def white_dwarf(speed, nucleons_per_electron=2, steps=64):
    """Build a star held up by cold electrons, shell by shell, with the gravity of Newton.

    Approximate: electric forces are left out, and so is what heat remains.
    """
    per_electron = nucleons_per_electron * _nucleon
    speed = _simulation.middle(speed)
    centre = _simulation.middle(sqrt(1 + speed**2) - 1)

    def dense(depth):
        # An electron that gains this energy moves with this momentum, cubed.
        square = depth * (depth + 2)
        return square * sqrt(square)

    made = _interiors.build(dense, centre, steps)
    density = per_electron * crowding(1, _electron.mass)
    length = sqrt(_electron.mass * _c**2 / (per_electron * 4 * pi * _gravity * density))
    return thing(
        "white dwarf",
        radius=made.radius * length,
        mass=4 * pi * density * length**3 * made.mass,
    )


def neutron_star(speed, steps=64):
    """Build a star held up by cold neutrons, shell by shell, with the gravity of Einstein.

    Pressure has weight too, and space is curved (Tolman, Oppenheimer, and Volkoff). The neutrons
    push each other in no other way here. Real ones do, so this is not what real stars are like.
    """

    def outwards(state):
        energy, square, packed = state
        push, dense = _push_and_energy(sqrt(max(energy**2 - 1, exact(0))))
        further = -2 * (1 - 2 * square * packed) / (energy * (packed + push))
        return exact(1), further, (dense - 3 * packed) / (2 * square) * further

    speed = _simulation.middle(speed)
    centre = _simulation.middle(sqrt(1 + speed**2))
    first = (centre - 1) / steps

    def around(share):
        return _push_and_energy(sqrt((centre - first * share) ** 2 - 1))

    push, _ = around(exact("0.3"))
    start = (
        centre - first,
        2 * first / (centre * (around(exact("0.3"))[1] / 3 + push)),
        around(exact("0.6"))[1] / 3,
    )
    start = tuple(_simulation.middle(x) for x in start)
    *_, (_, square, packed) = _simulation.follow(outwards, start, (1 - start[0]) / steps, steps)
    length = _c**2 / sqrt(4 * pi * _gravity * _push_scale(_neutron.mass))
    radius = sqrt(square)
    return thing(
        "neutron star",
        radius=radius * length,
        mass=packed * radius**3 * length * _c**2 / _gravity,
    )


def white_dwarf_of(mass_, nucleons_per_electron=2):
    """Find the cold white dwarf that has this mass."""
    if not mass_ < _stars.white_dwarf_limit(nucleons_per_electron) * exact("0.99"):
        raise ChemError("cold electrons cannot hold up this much mass, or only just")
    # The search compares middle values only. The star that it returns keeps its bounds.
    low, high, wanted = exact("1/100"), exact(40), _simulation.middle(mass_)
    for _ in range(16):
        speed = _simulation.middle(sqrt(low * high))
        found = white_dwarf(speed, nucleons_per_electron)
        heavier = _simulation.middle(found.mass) > wanted
        low, high = (low, speed) if heavier else (speed, high)
    return found


def _squeeze_a_white_dwarf(nucleons_per_electron):
    """Build a star of cold electrons that move at 0.9998 of the speed of light in its middle."""
    return white_dwarf(50, nucleons_per_electron).mass


@reduction(of=_squeeze_a_white_dwarf, tried=[(2,), (exact("56/26"),)], within=exact("0.003"))
def heaviest_white_dwarf(nucleons_per_electron):
    """No cold star that electrons hold up is heavier than the limit of Chandrasekhar."""
    return _stars.white_dwarf_limit(nucleons_per_electron)


def _build_one_of_this_mass(mass_):
    """Build cold stars of carbon, shell by shell, until one has this mass, and measure it."""
    return white_dwarf_of(mass_).radius


def _light(mass_):
    """The star weighs less than a tenth of the Sun, so its electrons are slow."""
    return mass_ * 10 < _solar


@reduction(
    of=_build_one_of_this_mass,
    when=_light,
    tried=[(_solar / 20,), (_solar / 12,)],
    within=exact("0.05"),
)
def light_white_dwarf_radius(mass_):
    """A white dwarf gets smaller as it gains mass: its radius goes as 1 / mass^(1/3)."""
    shape = _interiors.ball(exact("3/2"))
    per_electron = 2 * _nucleon
    # Slow fermions push with this times their number per volume to the power 5/3.
    stiffness = 2 * _identical.fermi_energy(quantity("1 m^-3"), _electron.mass) / 5
    stars_per = mass_ / (4 * pi * shape.mass * per_electron) * shape.radius**3
    crowd = stars_per / quantity("1 m^3") / quantity("1 m^-3")
    squeeze = stiffness * quantity("1 m^-3") * exp(5 * log(crowd) / 3)
    weight = _gravity * mass_**2 * shape.radius**4 / (10 * pi * shape.mass**2)
    # The push in the middle is `squeeze` over radius^5, and the weight is `weight` over radius^4.
    return squeeze * quantity("1 m^5") / weight


@law
def nothing_smaller_stands(mass_, radius):
    """No star stands that is smaller than 9/8 of its Schwarzschild radius (Buchdahl, 1959).

    Whatever it is made of, the pressure in the middle would have to be endless. This takes a
    round star that is still, with density that does not grow outwards.
    """
    return 8 * radius > 9 * _curved.schwarzschild_radius(_gravity * mass_)
