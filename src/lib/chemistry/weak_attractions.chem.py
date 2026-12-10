"""The weak pull between molecules that have no bond: dipoles, induced dipoles, and London's pull.

Two dipoles, a dipole and an atom it bends, and two atoms whose electrons sway together all pull
with an energy that falls as 1/r^6 once the dipoles turn with the heat. This program writes each
formula and holds it against what it replaces: charges added up one by one, dipoles turned in every
direction, and two coupled oscillators. It compares argon's pair with the Lennard-Jones shape and
with the van der Waals constants of `gases`, and shows that water boils far later than the weak
pulls alone allow.
"""

from chemlean import *

_constants = use("constants")
_k = _constants.coulomb
_kt = _constants.boltzmann
_hbar = _constants.reduced_planck
_electrostatics = use("electrostatics")
_gases = use("gases")

# One debye is 1e-21 / c coulomb metres.
_debye = exact("1e-21") / 299792458 * quantity("1 C m")
_angstrom = quantity("1e-10 m")
_cm_inverse = _constants.planck * _constants.speed_of_light * quantity("100 m^-1")
# CODATA 2022, physics.nist.gov/cgi-bin/cuu/Value?hr and ?bohrrada0.
_hartree = measured("4.3597447222060(48)e-18 J", "CODATA 2022, Hartree energy")
_bohr = measured("5.29177210544(82)e-11 m", "CODATA 2022, Bohr radius")


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


# Dipoles: charges at rest, added up.


def point_dipoles(q, d, u1, u2, r):
    """The energy of two small dipoles, each a charge q and -q a distance d apart, along unit
    vectors u1 and u2, with the second one a distance r away along the third axis."""
    p = q * d
    return _k * p * p / r**3 * (_dot(u1, u2) - 3 * u1[2] * u2[2])


def _add_up_four_charges(q, d, u1, u2, r):
    """Place the four charges in space and add up the Coulomb energy of the two across pairs."""
    total = quantity("0 J")
    for s1 in (1, -1):
        for s2 in (1, -1):
            a = [s1 * d / 2 * x for x in u1]
            b = [s2 * d / 2 * x for x in u2]
            b[2] = b[2] + r
            gap = sqrt(sum((x - y) ** 2 for x, y in zip(a, b, strict=True)))
            total += _electrostatics.potential_energy(s1 * q, s2 * q, gap)
    return total


def _far_apart(q, d, u1, u2, r):
    """The dipoles are at least 20 times further apart than the length of each one."""
    return r > 20 * d


@reduction(
    of=_add_up_four_charges,
    when=_far_apart,
    tried=[
        (quantity("1.6e-19 C"), quantity("0.1 nm"), (0, 0, 1), (0, 0, 1), quantity("2 nm")),
        (quantity("1.6e-19 C"), quantity("0.1 nm"), (1, 0, 0), (1, 0, 0), quantity("2 nm")),
        (quantity("1.6e-19 C"), quantity("0.1 nm"), (exact("3/5"), 0, exact("4/5")),
         (0, 1, 0), quantity("3 nm")),
    ],
    within=exact("0.005"),
)
def dipole_dipole(q, d, u1, u2, r):
    """Far from each other, two dipoles have energy k p1 p2 (u1.u2 - 3 u1z u2z) / r^3.

    Approximate: it is the first term of the sum over charges, wrong by about (d / r)^2.
    """
    return point_dipoles(q, d, u1, u2, r)


# Dipoles turning with the heat: Keesom.


def keesom_c6(p1, p2, temperature):
    """The constant C in the average energy -C / r^6 of two dipoles that turn freely."""
    return 2 * (_k * p1 * p2) ** 2 / (3 * _kt * temperature)


def _turn_in_every_direction(p1, p2, temperature, r):
    """Average the energy of two dipoles over all their directions, each weighted by its Boltzmann
    factor. Directions are 8 slices of equal area for each polar angle and 8 turns about the axis."""
    n = 8
    coupling = _k * p1 * p2 / r**3
    turns = [cos(2 * pi * j / n) for j in range(n)]
    top, bottom = quantity("0 J"), exact(0)
    for i in range(n):
        c1 = exact(2 * i + 1) / n - 1
        for j in range(n):
            c2 = exact(2 * j + 1) / n - 1
            s = sqrt((1 - c1**2) * (1 - c2**2))
            for cos_turn in turns:
                energy = coupling * (s * cos_turn - 2 * c1 * c2)
                weight = exp(-energy / (_kt * temperature))
                top += energy * weight
                bottom += weight
    return top / bottom


def _warm(p1, p2, temperature, r):
    """The energy of two dipoles side by side is under a fifth of kT."""
    return 5 * _k * p1 * p2 / r**3 < _kt * temperature


@reduction(
    of=_turn_in_every_direction,
    when=_warm,
    tried=[
        (2 * _debye, 2 * _debye, quantity("300 K"), quantity("0.8 nm")),
        (_debye, 3 * _debye, quantity("150 K"), quantity("0.6 nm")),
    ],
    within=exact("0.05"),
)
def keesom(p1, p2, temperature, r):
    """Dipoles that turn freely with the heat attract with energy -2 (k p1 p2)^2 / 3 kT r^6.

    Approximate: it keeps only the first term in (energy / kT), so it holds when the pull is
    small against heat. Colder or closer, dipoles lock in line and it fails.
    """
    return -keesom_c6(p1, p2, temperature) / r**6


# An atom bent by a dipole: Debye.


def _field_energy(p, polarizability_volume, r):
    """Bend an atom by the field of a dipole, made of two charges 0.01 nm apart and found with
    `electrostatics`, with the dipole along each of the 3 axes in turn. The energy of the bent
    atom is -1/2 a E^2, where the polarizability a is a' over k. Average the 3 turns."""
    d = quantity("0.01 nm")
    q = p / d
    zero = quantity("0 m")
    here = (zero, zero, r)
    total = quantity("0 J")
    for axis in range(3):
        up, down = [zero, zero, zero], [zero, zero, zero]
        up[axis], down[axis] = d / 2, -d / 2
        field = _electrostatics.field([(q, tuple(up)), (-q, tuple(down))], here)
        total += -polarizability_volume / (2 * _k) * sum(e**2 for e in field)
    return total / 3


def _beyond_the_charges(p, polarizability_volume, r):
    """The atom is further than 0.2 nm from the dipole, 20 times the gap between its charges."""
    return r > quantity("0.2 nm")


@reduction(
    of=_field_energy,
    when=_beyond_the_charges,
    tried=[
        (2 * _debye, quantity("1.5e-30 m^3"), quantity("0.5 nm")),
        (_debye, quantity("3.6e-30 m^3"), quantity("0.3 nm")),
    ],
    within=exact("0.001"),
)
def debye_induction(p, polarizability_volume, r):
    """A dipole p bends an atom of polarizability volume a' and pulls it: energy -k a' p^2 / r^6.

    This is the average over the directions of the dipole, and it needs no heat.
    Approximate: the atom is bent in proportion to the field, which fails for very strong ones.
    """
    return -_k * polarizability_volume * p**2 / r**6


# The pull between all atoms: London.


def london_c6(i1, i2, a1, a2):
    """London's constant C in the energy -C / r^6: (3/2) I1 I2 / (I1 + I2) a1' a2'.

    I are ionization energies and a' polarizability volumes, the polarizability over 4 pi eps0.
    """
    return exact("3/2") * i1 * i2 / (i1 + i2) * a1 * a2


def _volume(q, m, w):
    """The polarizability volume of a charge q and mass m on a spring of angular frequency w."""
    return _k * q**2 / (m * w**2)


def _swaying_electrons(q1, m1, w1, q2, m2, w2, r):
    """Two charges on springs, one in each atom, pull on each other as dipoles do. Find the normal
    modes exactly, 3 pairs, and take the drop of the zero-point energy, a half hbar w a mode."""
    g = _k * q1 * q2 / (r**3 * sqrt(m1 * m2))
    middle, half = (w1**2 + w2**2) / 2, (w1**2 - w2**2) / 2
    shift = quantity("0 J")
    for strength in (2, 1, 1):
        root = sqrt(half**2 + (strength * g) ** 2)
        shift += _hbar / 2 * (sqrt(middle + root) + sqrt(middle - root) - w1 - w2)
    return shift


def _loose(q1, m1, w1, q2, m2, w2, r):
    """The atoms are so far apart that 100 times the product of their polarizability volumes is
    less than r^6."""
    return 100 * _volume(q1, m1, w1) * _volume(q2, m2, w2) < r**6


_e, _me = _constants.elementary_charge, quantity("9.1093837139e-31 kg")
_fast, _slow = quantity("2.4e16 s^-1"), quantity("1.0e16 s^-1")


@reduction(
    of=_swaying_electrons,
    when=_loose,
    tried=[
        (_e, _me / 4, _fast, _e, _me / 4, _fast, quantity("0.5 nm")),
        (_e, _me / 4, _fast, _e, _me / 2, _slow, quantity("0.7 nm")),
    ],
    within=exact("0.05"),
)
def london_of_oscillators(q1, m1, w1, q2, m2, w2, r):
    """The pull between two atoms is London's -(3/2) I1 I2 / (I1 + I2) a1' a2' / r^6, with
    I = hbar w for each atom's one swaying charge.

    Approximate: it keeps the first term in a1' a2' / r^6. Light takes time to cross, which
    weakens the pull beyond about 10 nm; that is not in this model.
    """
    i1, i2 = _hbar * w1, _hbar * w2
    return -london_c6(i1, i2, _volume(q1, m1, w1), _volume(q2, m2, w2)) / r**6


# The shape of the whole pair: Lennard-Jones.


@law
def lennard_jones(energy, epsilon, sigma, r):
    """The energy of two atoms is 4 e ((s/r)^12 - (s/r)^6): the pull falls as 1/r^6, and a wall
    that rises as 1/r^12 stops them. It is zero at r = s and lowest, -e, at 2^(1/6) s.

    Approximate: the 1/r^12 is chosen for easy sums and has no basis in theory.
    """
    x = (sigma / r) ** 6
    return agrees(energy, 4 * epsilon * (x * x - x))


def lennard_jones_energy(epsilon, sigma, r):
    """The Lennard-Jones energy of a pair."""
    x = (sigma / r) ** 6
    return 4 * epsilon * (x * x - x)


def lowest_point(sigma):
    """The distance where the Lennard-Jones pair has the least energy."""
    return sigma * exp(log(2) / 6)


# Measured. Argon pair, from a spectrum of the dimer: depth 99.2(10) per cm and distance 3.761(3) A,
# Herman et al., quoted in arXiv:2304.14719, section 1. Its C6 of 64.2295 atomic units is a
# calculation (same paper, section 3), not a measurement.
_depth = measured("99.2(10)", "Herman et al., via arXiv:2304.14719") * _cm_inverse
_distance = measured("3.761(3) m", "Herman et al., via arXiv:2304.14719") * _angstrom / quantity("1 m")
_c6_published = exact("64.2295") * _hartree * _bohr**6

# Argon: ionization energy NIST WebBook, polarizability volume CCCBDB (1997Oln/Can).
_argon_i = measured("15.759(1) eV", "NIST Chemistry WebBook, argon, IE evaluated")
_argon_a = measured("1.664 m", "NIST CCCBDB experimental polarizabilities") * quantity("1e-30 m^3") / quantity("1 m")

# Argon's van der Waals constants, Wikipedia "Van der Waals constants (data page)".
argon = thing(
    "argon",
    attraction=exact("1.355") * quantity("1 L^2 bar mol^-2"),
    size=exact("0.03201") * quantity("1 L/mol"),
)
