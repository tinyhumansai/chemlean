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
_hbar = _constants.reduced_planck
_electron_mass = use("particles").electron.mass
_PLUS_MINUS = _Quantity.bounded(exact(0), (0,) * 7, exact(1))


def slope_between(below, above, step, bending=0, rounding=0):
    """The slope of a level from its values a step to each side: (above - below) / (2 step).

    The error of that is at most bending * step^2 / 6, where `bending` bounds the third slope of
    the level in between, and rounding / step, where `rounding` bounds the error of each value. For
    a level that is a square or a line, give no bending: it is exact. The bound on the bending is
    an assumption about the level, and only the size of the error depends on it.
    """
    value = (above - below) / (2 * step)
    errors = [
        x
        for x in (bending * step**2 / 6 if bending else 0, rounding / step if rounding else 0)
        if x
    ]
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
        raise ChemError(
            f"need a whole count of nodes from 0, l from 0, and a charge above 0: {n_r}, {l}, {z}"
        )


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
        raise ChemError(
            f"the average of r^{power} does not exist for l = {l}: u^2 r^{power} blows up"
        )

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


# --- Proof for every two-level matrix ---------------------------------------------------------
# H = [[a, b], [b, d]] in a state (p, q) of size 1. The state only turns, at the rate w, so its
# size stays 1 whatever else changes. H changes at the rates a', b', d' that nobody has chosen.

_a, _b, _d, _p, _q = (unknown(name) for name in "abdpq")
_da, _db, _dd, _w = (unknown(name) for name in ("a'", "b'", "d'", "w"))
_mean = _a * _p**2 + 2 * _b * _p * _q + _d * _q**2
_mean_slope = _da * _p**2 + 2 * _db * _p * _q + _dd * _q**2
# What H does to the state, along the state that is at a right angle to it. It is zero exactly if
# H leaves the state pointing the same way, which is what being a level of H means.
_sideways = _b * (_p**2 - _q**2) + (_d - _a) * _p * _q
_changes = [(_a, _da), (_b, _db), (_d, _dd)]


@theorem
def every_two_level_matrix_obeys_the_theorem_turning_one_way():
    """For any H, and any rate of change of H, a level that turns by w >= 0 has slope <dH>."""
    with given(_sideways == 0, _w >= 0):
        slope = change(_mean, [*_changes, (_p, -_w * _q), (_q, _w * _p)])
        return show(slope == _mean_slope)


@theorem
def every_two_level_matrix_obeys_the_theorem_turning_the_other_way():
    with given(_sideways == 0, _w >= 0):
        slope = change(_mean, [*_changes, (_p, _w * _q), (_q, -_w * _p)])
        return show(slope == _mean_slope)


@theorem
def a_state_that_is_not_a_level_misses_by_twice_the_turn_times_the_sideways_push():
    """If the state is not a level, d<H>/dx and <dH/dx> differ by 2 w times what H does sideways."""
    with given(_w > 0):
        slope = change(_mean, [*_changes, (_p, -_w * _q), (_q, _w * _p)])
        return show(slope == _mean_slope + 2 * _w * _sideways)


# --- Matrices, with the raw levels -----------------------------------------------------------

_TWO = _matrices.Matrix([[exact("3/4"), 1], [1, exact("-3/4")]])
_X = exact("3/4")


@theorem
def a_two_level_matrix_has_the_slope_of_its_state_average():
    """H = [[x, 1], [1, -x]] at x = 3/4 has levels +-5/4, with slope x / E = +-3/5.

    The slope comes from E^2 = x^2 + 1, so 2 E dE = 2 x dx. The state of the upper level is
    (1, 1/2), and the average of dH = diag(1, -1) in it is (1 - 1/4) / (1 + 1/4).
    """
    upper = exact("5/4")
    state = eigenstate(_TWO, upper)
    average = state_average(_two_dh(_X), state)
    return (
        _matrices.is_eigenstate(_TWO, state, upper)
        and average == exact("3/5") == _X / upper
        and hellmann_feynman(_X / upper, average, level_gap(_TWO, 1) + 2 * upper)
    )


@theorem
def a_state_that_is_not_the_level_breaks_the_theorem():
    """The state (1, 0) is no level of that matrix. Its average of dH is 1, not the slope 3/5."""
    slope = exact("3/5")
    state = _matrices.column(exact(1), exact(0))
    return state_average(_two_dh(_X), state) == 1 and not hellmann_feynman(
        slope, state_average(_two_dh(_X), state), exact(5) / 2
    )


@theorem
def levels_that_cross_have_no_slope_to_ask_for():
    """H = diag(x, -x) at x = 0 has both levels at 0, so the gap is zero and the law is not asked."""
    crossing = _matrices.diagonal(exact(0), exact(0))
    return (
        level_gap(crossing, 0) == 0
        and not hellmann_feynman.applies(exact(1), exact(1), level_gap(crossing, 0))
        and hellmann_feynman.applies(exact(1), exact(1), exact("1/2"))
    )


@theorem
def a_level_is_refused_that_the_matrix_does_not_have():
    try:
        level_state(_TWO, 2)
    except ChemError as error:
        return "levels 0 up to" in str(error)
    return False


@theorem
def the_state_formula_gives_the_slope_of_raw_levels():
    """Slopes of the lowest and middle levels of a three-state matrix, from the state, agree.

    Raw: the levels at settings a thousandth to each side, found by `matrices`.
    """
    cases = [(_two_h, _two_dh, _X, 0), (_three_h, _three_dh, exact("1/2"), 1)]
    return all(
        level_slope.applies(*case) and abs(level_slope.gap(*case)) < exact("1e-5") for case in cases
    ) and not level_slope.applies(
        lambda x: _matrices.Matrix([[x, exact("1/10")], [exact("1/10"), -x]]),
        _two_dh,
        exact("1/10"),
        0,
    )


# --- Hydrogen ---------------------------------------------------------------------------------

_STATES = [
    (0, 0, exact(1)),
    (1, 0, exact(1)),
    (1, 1, exact(2)),
    (2, 1, exact("3/2")),
    (0, 2, exact(1)),
]


@theorem
def the_charge_slope_of_hydrogen_levels_is_minus_the_average_of_one_over_r():
    """For ten states and charges, the slope of the level is -<1/r>, from two different sums.

    The slope comes from the levels at z to each side, each shown to solve the radial equation.
    The average comes from integrals of the squared state.
    """
    return all(
        hellmann_feynman(
            hydrogen_slope_in_charge(n_r, l, z),
            hydrogen_slope_of_h_in_charge(n_r, l, z),
            hydrogen_gap(n_r, l, z),
        )
        for n_r, l, z in _STATES
    )


@theorem
def the_slope_of_a_level_with_l_gives_the_average_of_one_over_r_squared():
    """Treat l as a setting. The slope of the level is (2 l + 1) <1/r^2> / 2, for l that is not whole too.

    For the lowest s state this gives <1/r^2> = 2 z^2 / (n^3 (2 l + 1)) times 2, the known 2, and
    the same holds with nodes or with a fraction as l.
    """
    cases = [(0, exact("1/2"), exact(1)), (1, exact("3/2"), exact(1)), (0, exact(1), exact(2))]
    return (
        all(
            hellmann_feynman(
                hydrogen_slope_in_l(n_r, l, z),
                hydrogen_slope_of_h_in_l(n_r, l, z),
                hydrogen_gap(n_r, l, z),
            )
            for n_r, l, z in cases
        )
        and radial_average(0, 0, 1, -2) == 2
        and radial_average(1, 0, 1, -1) == exact("1/4")
    )


@theorem
def the_known_averages_follow_from_the_slopes():
    """Kramers: <1/r> = z / n^2, and <1/r^2> = z^2 / (n^3 (l + 1/2))."""
    return all(
        radial_average(n_r, l, z, -1) == z / (n_r + l + 1) ** 2
        and radial_average(n_r, l, z, -2) == z**2 / ((n_r + l + 1) ** 3 * (l + exact("1/2")))
        for n_r, l, z in _STATES
    )


@theorem
def a_state_of_another_charge_does_not_give_the_slope():
    """The 1s state of charge 2 has <1/r> = 2. It is not a state of charge 1, whose slope is -1."""
    slope = hydrogen_slope_in_charge(0, 0, exact(1))
    return slope == -1 and not hellmann_feynman(
        slope, hydrogen_slope_of_h_in_charge(0, 0, exact(2)), hydrogen_gap(0, 0, exact(1))
    )


@theorem
def a_gaussian_that_is_the_best_of_its_family_obeys_the_theorem():
    """The trial state e^(-a r^2) with the best a: E = -4 z^2 / (3 pi), and slope -8 z / (3 pi)."""
    z = exact(1)
    a = gaussian_best(z)
    step = exact("1/1000")
    best = all(
        gaussian_energy(a * (1 + s), z) > gaussian_energy(a, z) for s in (-step, step, 10 * step)
    )
    slope = slope_between(-4 * (z - step) ** 2 / (3 * pi), -4 * (z + step) ** 2 / (3 * pi), step)
    return (
        best
        and agrees(gaussian_energy(a, z), -4 / (3 * pi))
        and hellmann_feynman(slope, -gaussian_inverse_radius(a), hydrogen_gap(0, 0, z))
    )


@theorem
def a_gaussian_that_is_not_the_best_of_its_family_breaks_the_theorem():
    """With the width 1/2 instead of 8 / (9 pi), the average of -1/r is -1.128, not -0.849."""
    z, a = exact(1), exact("1/2")
    slope = slope_between(-4 * (z - 1) ** 2 / (3 * pi), -4 * (z + 1) ** 2 / (3 * pi), exact(1))
    return not hellmann_feynman(slope, -gaussian_inverse_radius(a), hydrogen_gap(0, 0, z))


# --- The swing and the box -------------------------------------------------------------------

_PROTON = quantity(
    "1.6726e-27 kg"
)  # Only a size for the example: the answer does not depend on it.
_ROUND = quantity("5e14 s^-1")


@theorem
def the_slope_of_a_swing_level_with_its_frequency_is_m_omega_x_squared():
    """The level n + 1/2 steps of hbar w has slope (n + 1/2) hbar, and m w <x^2> is the same."""
    return all(
        hellmann_feynman(swing_slope(n, _ROUND), swing_average(n, _PROTON, _ROUND), _hbar * _ROUND)
        for n in range(5)
    ) and not hellmann_feynman(
        swing_slope(1, _ROUND), swing_average(2, _PROTON, _ROUND), _hbar * _ROUND
    )


@theorem
def the_pressure_of_a_particle_on_the_wall_of_a_box_is_minus_the_slope_of_its_level():
    """The slope of the level with the width is minus the push of u'^2 on the wall: hbar^2 u'^2 / 2 m."""
    mass_, width = _electron_mass, quantity("1 nm")
    return all(
        hellmann_feynman(
            box_slope(n, mass_, width), -wall_force(n, mass_, width), box_gap(n, mass_, width)
        )
        for n in (1, 2, 3)
    ) and not hellmann_feynman(
        box_slope(1, mass_, width), -wall_force(2, mass_, width), box_gap(1, mass_, width)
    )


# --- Forces on nuclei -----------------------------------------------------------------------


@theorem
def the_best_state_of_a_fixed_basis_gives_the_force_from_the_average():
    """Two Gaussians stay put, one proton moves, and the best state is found again each time.

    The slope of that energy is the average of the slope of H in the state that was best before.
    """
    found, gap = nucleus_slopes(exact(2))
    return hellmann_feynman(found["fixed"], found["frozen"], gap)


@theorem
def orbitals_that_move_with_the_nuclei_add_the_force_of_pulay():
    """With a Gaussian that follows its proton, the slope is not the average of the slope of H.

    The slope of the energy is -0.018, but the average is -0.066. The rest, +0.048, is the slope
    from moving the Gaussian alone. They add up, which is the chain rule, found from three
    separate sets of integrals. A better basis has less of it, and a complete one none.
    """
    found, gap = nucleus_slopes(exact(2))
    return (
        not hellmann_feynman(found["moving"], found["frozen"], gap)
        and agrees(found["moving"], found["frozen"] + found["basis"])
        and found["basis"] > exact("0.04")
    )


# --- What was measured ----------------------------------------------------------------------

# Ionisation energies of H, He+, and Li2+, from the NIST Atomic Spectra Database (ver. 5.12,
# Kramida et al., doi 10.18434/T4W30F), tables of ionization energies, levels H I, He II, Li III.
_MEASURED = {
    1: measured("13.598434599702(12) eV", "NIST ASD 5.12, H I"),
    2: measured("54.4177655282(10) eV", "NIST ASD 5.12, He II"),
    3: measured("122.45435913(11) eV", "NIST ASD 5.12, Li III"),
}


@theorem
def adding_up_slopes_in_the_charge_gives_the_measured_ionisation_energies():
    """Charge 1 to z: the slope is -z <1/r> / ... and adds up to a ratio of z^2 to charge 1.

    The slope of a 1s level in z is -z, so the energy -1/2 at z = 1 grows to -z^2 / 2, found
    by adding the slope halfway along (the trapezoid is exact for a straight slope). The measured
    ratios are 4.0018 and 9.0049. The reduced mass of the electron (0.05% for hydrogen) and the
    fine structure ((z / 137)^2) leave the rest, so the match is to 0.1%, not better.
    """
    start = hydrogen_level(0, 0, exact(1))
    ok = True
    for z in (2, 3):
        slopes = hydrogen_slope_in_charge(0, 0, exact(1)) + hydrogen_slope_in_charge(0, 0, exact(z))
        predicted = (start + (z - 1) * slopes / 2) / start
        ratio = _MEASURED[z] / _MEASURED[1]
        ok = ok and predicted == z**2 and abs(ratio - predicted) < predicted / 1000
        # A slope that was half as large would give a ratio of (z^2 + 1) / 2.
        ok = ok and not abs(ratio - (z**2 + 1) / 2) < predicted / 1000
    return ok and abs(_MEASURED[1] - _hydrogen.rydberg_energy) < _MEASURED[1] / 1000
