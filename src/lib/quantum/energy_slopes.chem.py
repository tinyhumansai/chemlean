"""How a level moves when a setting of the Hamiltonian is turned: the theorem of Hellmann and Feynman.

If a level is an exact state of the Hamiltonian H(x), then its slope is the average of the slope of
H in that state: dE/dx = <dH/dx>. Nobody needs to know how the state changes with x, which is
why forces on nuclei, <1/r> of hydrogen, and the pressure on the wall of a box can be read off.
It holds for the best state of a family too, if the family does not move with x. It fails for any
other state, for a level that crosses another, and for orbitals that move with the nuclei (the force
of Pulay). Slopes of levels come from levels at two nearby settings, and averages from the states.
Lengths are in Bohr radii and energies in hartrees where a quantity has no unit.
"""

from chemlean import *
from chemlean.units import Quantity as _Quantity

_constants = use("constants")
_gaussians = use("gaussian_orbitals")
_hydrogen = use("hydrogen")
_matrices = use("matrices")
_perturbation = use("perturbation")
_variation = use("variation")
_wells = use("wells")
_hbar, _h = _constants.reduced_planck, _constants.planck
_PLUS_MINUS = _Quantity.bounded(exact(0), (0,) * 7, exact(1))


def slope_between(below, above, step, bending=0, rounding=0):
    """The slope of a level from its values a step to each side: (above - below) / (2 step).

    The error of that is at most bending * step^2 / 6, where `bending` bounds the third slope of
    the level in between, and rounding / step, where `rounding` bounds the error of each value. For
    a level that is a square or a line, give no bending: it is exact. The bound on the bending is
    an assumption about the level, and only the size of the error depends on it.
    """
    value = (above - below) / (2 * step)
    errors = [x for x in (bending * step**2 / 6 if bending else 0, rounding / step if rounding else 0) if x]
    return value + sum(errors[1:], errors[0]) * _PLUS_MINUS if errors else value


def _surely_above_zero(x):
    return (x.least if isinstance(x, _Quantity) else x) > 0


def _alone(slope, average, gap):
    """The level has no other level at its own energy: the gap to the nearest one is above zero."""
    return _surely_above_zero(gap)


@law(when=_alone)
def hellmann_feynman(slope, average, gap):
    """The slope of a level is the average of the slope of H in its state (Hellmann, Feynman).

    `slope` is dE/dx, `average` is <dH/dx> in the state of that level, and `gap` is how far the
    nearest other level lies. The state must be exact, or the best of a family that does not
    depend on x. If two levels cross, the level has a corner and no slope, so the law is not asked.
    """
    return agrees(slope, average)


# --- Matrices of any setting ---------------------------------------------------------------


def _determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum(
        (-1) ** j * x * _determinant([row[:j] + row[j + 1 :] for row in rows[1:]])
        for j, x in enumerate(rows[0])
    )


def _cofactor(rows, i, j):
    left = [row[:j] + row[j + 1 :] for k, row in enumerate(rows) if k != i]
    return (-1) ** (i + j) * (_determinant(left) if left else exact(1))


def _bracket(matrix):
    """Two values with every eigenvalue between them: a row's sum of sizes bounds them all."""
    reach = max(sum(abs(x) for x in row) for row in matrix.rows)
    return -reach - exact("1/7"), reach + exact("1/7")


def eigenstate(matrix, value):
    """The state of a level of a real symmetric matrix, as a column, from the level's value.

    Every column of the cofactors of (matrix - value) is one, since their product is its
    determinant, which is zero. A level that is shared has no single state, and is refused.
    """
    size = matrix.shape[0]
    shifted = (matrix - _matrices.identity(size) * value).rows
    for i in range(size):
        found = [_cofactor(shifted, i, j) for j in range(size)]
        if _surely_above_zero(sum(x * x for x in found)):
            return _matrices.column(*found)
    raise ChemError("this level is shared by several states, so no one state belongs to it")


def _check_index(matrix, index):
    if not isinstance(index, int) or not 0 <= index < matrix.shape[0]:
        raise ChemError(f"a matrix of {matrix.shape[0]} states has levels 0 up to, not {index}")


def level_state(matrix, index):
    """The state of the level that is `index`th from the bottom, counting from 0."""
    _check_index(matrix, index)
    value = _matrices.eigenvalue(matrix, index, *_bracket(matrix), halvings=30)
    return eigenstate(matrix, value)


def level_gap(matrix, index):
    """A distance that the level surely keeps from every other level of a matrix."""
    _check_index(matrix, index)
    low, high = _bracket(matrix)
    levels = [
        _matrices.eigenvalue(matrix, k, low, high, halvings=12) for k in range(matrix.shape[0])
    ]
    apart = [
        max(levels[k].least - levels[index].most, levels[index].least - levels[k].most, 0)
        for k in range(matrix.shape[0])
        if k != index
    ]
    return min(apart)


def state_average(dh, state):
    """The average of a matrix in a state, which need not have size 1."""
    size = _matrices.identity(state.shape[0])
    return _matrices.average(dh, state) / _matrices.average(size, state)


def _slope_of_levels(h, dh, x, index):
    """Find the level at two settings a thousandth to each side, with its bounds, and take the slope.

    This never looks at a state. The third slope of such a level is small, and the step is small,
    so the error is a few parts in 10^7 in the cases that `level_slope` is used for.
    """
    step = exact("1/1000")
    found = []
    for at in (x - step, x + step):
        matrix = h(at)
        found.append(_matrices.eigenvalue(matrix, index, *_bracket(matrix)))
    return (found[1] - found[0]) / (2 * step)


def _apart(h, dh, x, index):
    """The level is at least a half away from every other level of the matrix, in its units."""
    return level_gap(h(x), index) > exact("1/2")


def _two_h(x):
    return _matrices.Matrix([[x, 1], [1, -x]])


def _two_dh(x):
    return _matrices.Matrix([[1, 0], [0, -1]])


def _three_h(x):
    return _matrices.Matrix([[0, 1, 0], [1, x, x], [0, x, 2 - x * x]])


def _three_dh(x):
    return _matrices.Matrix([[0, 0, 0], [0, 1, 1], [0, 1, -2 * x]])


@reduction(
    of=_slope_of_levels,
    when=_apart,
    tried=[
        (_two_h, _two_dh, exact("3/4"), 0),
        (_three_h, _three_dh, exact("1/2"), 2),
        (_three_h, _three_dh, exact("-1/3"), 1),
    ],
    within=exact("1e-5"),
)
def level_slope(h, dh, x, index):
    """The slope of a level of a real symmetric matrix H(x), without a second diagonalisation.

    `h` and `dh` give H and its slope at a setting x. The answer is the average of dH in the
    state of the level (Hellmann and Feynman), so one diagonalisation is enough.
    """
    return state_average(dh(x), level_state(h(x), index))


# --- Hydrogen: the slopes in the charge and in the angular momentum ---------------------------

# The radial state u(r) = P(r) e^(-k r) is kept as the powers of r in P, with their weights.
# A power need not be whole, so that the angular momentum l can be any number from 0 up.


def _needs(n_r, l, z):
    if not isinstance(n_r, int) or n_r < 0 or l < 0 or z <= 0:
        raise ChemError(f"need a whole count of nodes from 0, l from 0, and a charge above 0: {n_r}, {l}, {z}")


def _binomial(top, k):
    found = exact(1)
    for i in range(k):
        found = found * (top - i) / (i + 1)
    return found


def _radial_part(n_r, l, z):
    """The powers of r and weights of P in u = P e^(-k r), with k = z / (n_r + l + 1).

    The weights are those of a Laguerre polynomial of order n_r and degree 2 l + 1 in 2 k r.
    """
    _needs(n_r, l, z)
    k2 = 2 * z / (n_r + l + 1)
    return {
        l + 1 + j: (-1) ** j * _binomial(n_r + 2 * l + 1, n_r - j) * k2**j / _fact(j)
        for j in range(n_r + 1)
    }


def _fact(j):
    return exact(1) if j < 2 else j * _fact(j - 1)


def _slope(poly):
    return {e - 1: e * c for e, c in poly.items() if e}


def _plus(*polys):
    total = {}
    for poly in polys:
        for e, c in poly.items():
            total[e] = total.get(e, exact(0)) + c
    return {e: c for e, c in total.items() if c}


def _times(poly, by, power=0):
    return {e + power: c * by for e, c in poly.items()}


def hydrogen_level(n_r, l, z):
    """The energy of the radial state with n_r nodes: -z^2 / (2 (n_r + l + 1)^2).

    It is only given once u = P e^(-k r) is shown to solve -u''/2 + (l (l + 1) / (2 r^2) - z / r) u
    = E u, term by term. Then it is an exact state, and with n_r nodes it is the (n_r)th level.
    """
    poly = _radial_part(n_r, l, z)
    k = z / (n_r + l + 1)
    energy = -z * z / (2 * (n_r + l + 1) ** 2)
    first, second = _slope(poly), _slope(_slope(poly))
    motion = _times(_plus(second, _times(first, -2 * k), _times(poly, k * k)), exact("-1/2"))
    pull = _plus(_times(poly, l * (l + 1) / 2, -2), _times(poly, -z, -1))
    if _plus(motion, pull, _times(poly, -energy)):
        raise ChemError(f"n_r={n_r}, l={l}, z={z} is not a state of this radial equation")
    return energy


def _rising(g, m):
    """Gamma(g + m) over Gamma(g) for a whole m, which may be below zero."""
    found = exact(1)
    for t in range(m) if m >= 0 else range(m, 0):
        found *= g + t
    return found if m >= 0 else 1 / found


def radial_average(n_r, l, z, power):
    """The average of r^power in that state, from the integrals of r^s e^(-2 k r) over r.

    Each integral is a Gamma function, and all of them are written next to one of them, so the
    numbers stay fractions.
    """
    poly = _radial_part(n_r, l, z)
    k2 = 2 * z / (n_r + l + 1)
    g = 2 * l + 3  # The integral of u^2 is a sum of Gamma(g + m) / (2k)^(g + m), with m from 0 up.
    if g + power <= 0:
        raise ChemError(f"the average of r^{power} does not exist for l = {l}: u^2 r^{power} blows up")

    def total(extra):
        return sum(
            a * b * _rising(g, m + extra) / k2 ** (m + extra)
            for e1, a in poly.items()
            for e2, b in poly.items()
            for m in [int(e1 + e2 - 2 * l - 2)]
        )

    return total(power) / total(0)


def hydrogen_gap(n_r, l, z):
    """How far the next level of the same l lies above that state."""
    return hydrogen_level(n_r + 1, l, z) - hydrogen_level(n_r, l, z)


def hydrogen_slope_in_charge(n_r, l, z):
    """The slope of a level with the charge of the nucleus, from the levels at z to each side.

    A level is a square in z, so the step leaves no error.
    """
    step = exact("1/1000")
    return slope_between(hydrogen_level(n_r, l, z - step), hydrogen_level(n_r, l, z + step), step)


def hydrogen_slope_in_l(n_r, l, z):
    """The slope of a level with l, as if l could take any value, from levels to each side.

    The third slope of -z^2 / (2 (n_r + l + 1)^2) is 12 z^2 / (n_r + l + 1)^5, below 12 z^2.
    """
    step = exact("1/1000")
    below, above = (hydrogen_level(n_r, l + s, z) for s in (-step, step))
    return slope_between(below, above, step, bending=12 * z**2)


def hydrogen_slope_of_h_in_charge(n_r, l, z):
    """The average of the slope of H with z, which is -1/r."""
    return -radial_average(n_r, l, z, -1)


def hydrogen_slope_of_h_in_l(n_r, l, z):
    """The average of the slope of H with l, which is (2 l + 1) / (2 r^2)."""
    return (2 * l + 1) / 2 * radial_average(n_r, l, z, -2)


# --- A trial state that is only the best of its family -------------------------------------


def gaussian_energy(a, z):
    """The energy of the trial state e^(-a r^2) in a charge z: 3 a / 2 - 2 z sqrt(2 a / pi)."""
    return 3 * a / 2 - 2 * z * sqrt(2 * a / pi)


def gaussian_best(z):
    """The width a = 8 z^2 / (9 pi) that has the least energy, where the slope in a is zero."""
    return 8 * z**2 / (9 * pi)


def gaussian_inverse_radius(a):
    """The average of 1/r in e^(-a r^2): 2 sqrt(2 a / pi)."""
    return 2 * sqrt(2 * a / pi)


# --- The swing and the box -------------------------------------------------------------------


def swing_slope(level, frequency):
    """The slope of a level of a swing with its angular frequency, from levels to each side."""
    step = frequency / 1000
    below, above = (
        _wells.harmonic_energy(level, (frequency + s) / (2 * pi)) for s in (-step, step)
    )
    return slope_between(below, above, step)


def swing_average(level, mass_, frequency):
    """The average of the slope of H = p^2 / 2m + m w^2 x^2 / 2 with w, which is m w x^2.

    The average of x^2 comes from the raising and lowering of the ladder, in units of
    hbar / (m w), and is exact.
    """
    state = {level: exact(1)}
    shape = _perturbation.overlap(state, _perturbation.position_squared(state)) / (
        _perturbation.overlap(state, state)
    )
    return mass_ * frequency * shape * _hbar / (mass_ * frequency)


def wall_force(level, mass_, width):
    """The push of a particle on a wall: hbar^2 |u'|^2 / 2m at the wall, with u = sqrt(2 / L) sin(n pi x / L).

    There |u'|^2 = 2 (n pi / L)^2 / L, as the cosine there is plus or minus 1.
    """
    return _hbar**2 / (2 * mass_) * 2 * (level * pi / width) ** 2 / width


def box_slope(level, mass_, width):
    """The slope of a level with the width, from the levels a thousandth of it to each side.

    The level is 1 / L^2, with third slope -24 E / L^3, which is largest at the narrow end.
    """
    step = width / 1000
    below, above = (_wells.box_energy(level, mass_, width + s) for s in (-step, step))
    return slope_between(below, above, step, bending=24 * below / (width - step) ** 3)


def box_gap(level, mass_, width):
    """How far the next level lies above."""
    return _wells.box_energy(level + 1, mass_, width) - _wells.box_energy(level, mass_, width)


# --- Two protons and an electron: the force on a nucleus -------------------------------------

_REACH = exact("2/5")  # How fast each Gaussian falls off; it is not tuned, and any would do.
_STEP = exact("1/1000")
_ROUNDING = 100 * 33741 / _variation.ONE  # The tables are within 33741 steps of 2^-128.
_found = {}


def _table(centre, nucleus):
    """H and the overlaps for Gaussians at 0 and `centre`, with protons at 0 and `nucleus`."""
    if (centre, nucleus) not in _found:
        shells = [_gaussians.Shell((0, 0, z), [_REACH], [1]) for z in (0, centre)]
        both = _gaussians.Integrals(shells, [(1, (0, 0, 0)), (1, (0, 0, nucleus))])
        _found[centre, nucleus] = [
            [[exact(x) / _variation.ONE for x in row] for row in table]
            for table in (both.energies, both.overlaps)
        ]
    return _found[centre, nucleus]


def _even_energy(centre, nucleus):
    """The energy of the state that adds the two functions, with the protons pushing apart."""
    (h, s) = _table(centre, nucleus)
    return (h[0][0] + h[1][1] + 2 * h[0][1]) / (s[0][0] + s[1][1] + 2 * s[0][1]) + 1 / nucleus


def _levels_of_two(centre, nucleus):
    """The two levels from the two functions, from det(H - E S) = 0, with the protons' push."""
    (h, s) = _table(centre, nucleus)
    a = s[0][0] * s[1][1] - s[0][1] ** 2
    b = -(h[0][0] * s[1][1] + h[1][1] * s[0][0] - 2 * h[0][1] * s[0][1])
    c = h[0][0] * h[1][1] - h[0][1] ** 2
    root = sqrt(b * b - 4 * a * c)
    return tuple((-b + sign * root) / (2 * a) + 1 / nucleus for sign in (-1, 1))


def nucleus_slopes(distance):
    """Slopes of the energy of H2+ with the place of one proton, four ways, and the next gap.

    `moving`: both the proton and its Gaussian go. `frozen`: only the proton goes, and the
    state stays as it was, so this is the average of the slope of H. `basis`: only the Gaussian
    goes. `fixed`: only the proton goes, but the best state of those two functions is found again.
    The third slope of each is taken to be below 6 hartrees per Bohr radius cubed.
    """
    d = distance
    cases = {
        "moving": lambda e: _even_energy(d + e, d + e),
        "frozen": lambda e: _even_energy(d, d + e),
        "basis": lambda e: _even_energy(d + e, d) - 1 / d,
        "fixed": lambda e: _levels_of_two(d, d + e)[0],
    }
    found = {
        name: slope_between(f(-_STEP), f(_STEP), _STEP, bending=6, rounding=_ROUNDING)
        for name, f in cases.items()
    }
    low, high = _levels_of_two(d, d)
    return found, high - low
