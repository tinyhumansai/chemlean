"""How a level moves when a setting of the Hamiltonian is turned: the theorem of Hellmann and Feynman.

If a level is an exact state of H(x), its slope is the average of the slope of H in that state:
dE/dx = <dH/dx>. How the state itself changes is not needed, which is why the force on a nucleus,
<1/r> of hydrogen, and the push on the wall of a box can be read off a state. It holds for the best
state of a family that does not move with x. It fails for any other state, for a level that
crosses another, and for orbitals that move with the nuclei (the force of Pulay). Slopes of levels
come from levels at two settings, and averages from states. A quantity with no unit is in atomic
units: Bohr radii and hartrees.
"""

from math import factorial as _fact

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
_electron = use("particles").electron.mass
_PLUS_MINUS = _Quantity.bounded(exact(0), (0,) * 7, exact(1))


def slope_between(below, above, step, bending=0, rounding=0):
    """The slope of a level from its values a step to each side: (above - below) / (2 step).

    The error is at most bending step^2 / 6 + rounding / step, where `bending` bounds the third
    slope of the level between the two, and `rounding` the error of each value. A level that is a
    line or a square needs no bending. The bound on the bending is an assumption about the level.
    """
    value = (above - below) / (2 * step)
    errors = [bending * step**2 / 6] * bool(bending) + [rounding / step] * bool(rounding)
    return value + sum(errors[1:], errors[0]) * _PLUS_MINUS if errors else value


def _surely_above_zero(x):
    return (x.least if isinstance(x, _Quantity) else x) > 0


def _alone(slope, average, gap):
    """The level has no other level at its own energy: the gap to the nearest one is above zero."""
    return _surely_above_zero(gap)


@law(when=_alone)
def hellmann_feynman(slope, average, gap):
    """The slope of a level is the average of the slope of H in its state (Hellmann, Feynman).

    `slope` is dE/dx, `average` is <dH/dx> in the state of that level, and `gap` is the distance
    to the nearest other level. The state must be exact, or the best of a family that does not
    depend on x. Where two levels cross, the level has a corner and no slope, so it is not asked.
    Proof: E = <H> and <psi|psi> = 1, so dE/dx = <dH/dx> + 2 Re <dpsi|H - E|psi> = <dH/dx>.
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


def _bracket(matrix):
    """Two values with every eigenvalue between them: a row's sum of sizes bounds them all."""
    reach = max(sum(abs(x) for x in row) for row in matrix.rows)
    return -reach - exact("1/7"), reach + exact("1/7")


def eigenstate(matrix, value):
    """The state of a level of a real symmetric matrix, as a column, from the level's value.

    A row of cofactors of (matrix - value) is one, since its product with a row is a determinant
    that is zero. A level shared by several states has none, and is refused.
    """
    size = matrix.shape[0]
    rows = (matrix - _matrices.identity(size) * value).rows
    for i in range(size):
        left = [r for k, r in enumerate(rows) if k != i]
        found = [
            (-1) ** (i + j) * _determinant([r[:j] + r[j + 1 :] for r in left]) if left else exact(1)
            for j in range(size)
        ]
        if _surely_above_zero(sum(x * x for x in found)):
            return _matrices.column(*found)
    raise ChemError("this level is shared by several states, so no one state belongs to it")


def _levels(matrix, halvings):
    low, high = _bracket(matrix)
    return [_matrices.eigenvalue(matrix, k, low, high, halvings) for k in range(matrix.shape[0])]


def _has_level(matrix, index):
    if not isinstance(index, int) or not 0 <= index < matrix.shape[0]:
        raise ChemError(f"a matrix of {matrix.shape[0]} states has levels 0 up to, not {index}")


def level_state(matrix, index):
    """The state of the `index`th level from the bottom, counting from 0."""
    _has_level(matrix, index)
    return eigenstate(matrix, _levels(matrix, 30)[index])


def level_gap(matrix, index):
    """A distance that a level surely keeps from every other level of a matrix."""
    _has_level(matrix, index)
    found = _levels(matrix, 12)
    mine = found[index]
    return min(
        max(a.least - mine.most, mine.least - a.most, 0) for k, a in enumerate(found) if k != index
    )


def state_average(dh, state):
    """The average of a matrix in a state, which need not have size 1."""
    size = _matrices.identity(state.shape[0])
    return _matrices.average(dh, state) / _matrices.average(size, state)


def _slope_of_levels(h, dh, x, index):
    """Find the level with bounds at two settings a thousandth to each side, and take the slope.

    It never looks at a state. The step leaves an error of a few parts in 10^7 where the level
    bends gently.
    """
    step = exact("1/1000")
    below, above = (_levels(h(x + s), 40)[index] for s in (-step, step))
    return (above - below) / (2 * step)


def _apart(h, dh, x, index):
    """The level is more than 1 from every other level, and no row of dH adds up to over 2 in size.

    The levels and dH are in the same units, and a thousandth of a step is then small for them.
    """
    sizes = (sum(abs(v) for v in row) for row in dh(x).rows)
    return level_gap(h(x), index) > 1 and max(sizes) <= 2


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
        (_three_h, _three_dh, exact("1/2"), 0),
        (_three_h, _three_dh, exact("-1/3"), 1),
    ],
    within=exact("1e-5"),
)
def level_slope(h, dh, x, index):
    """The slope of a level of a real symmetric matrix H(x), from one diagonalisation.

    `h` and `dh` give H and its slope at x. The answer is the average of dH in the state of the
    level, so the matrix need not be diagonalised again at a second setting.
    """
    return state_average(dh(x), level_state(h(x), index))


# --- Hydrogen: the slopes in the charge and in the angular momentum ---------------------------
# A radial state is u = P(r) e^(-k r). P is kept as its powers of r with their weights. A power
# need not be whole, so that l can be any number from 0 up.


def _radial_part(nodes, ang, z):
    """P for a state with `nodes` nodes: a Laguerre polynomial of degree 2 l + 1 in 2 k r."""
    if not isinstance(nodes, int) or nodes < 0 or ang < 0 or z <= 0:
        raise ChemError(
            f"need whole nodes and l from 0 and a charge above 0, not {nodes}, {ang}, {z}"
        )
    k2, top, found = 2 * z / (nodes + ang + 1), nodes + 2 * ang + 1, {}
    for j in range(nodes + 1):
        choose = exact(1)
        for i in range(nodes - j):
            choose = choose * (top - i) / (i + 1)
        found[ang + 1 + j] = (-1) ** j * choose * k2**j / _fact(j)
    return found


def hydrogen_level(nodes, ang, z):
    """The energy of the radial state with these nodes: -z^2 / (2 (nodes + l + 1)^2).

    It is given only once P e^(-k r) is shown, power by power, to solve -u''/2 +
    (l (l + 1) / (2 r^2) - z / r) u = E u. Then it is an exact state, and the lowest with that many
    nodes, so it is level number `nodes` of this l.
    """
    poly, n = _radial_part(nodes, ang, z), nodes + ang + 1
    k, energy, left = z / n, -z * z / (2 * n * n), {}
    for e, c in poly.items():
        for power, weight in (
            (e - 2, ang * (ang + 1) / 2 - e * (e - 1) / 2),
            (e - 1, k * e - z),
            (e, -k * k / 2 - energy),
        ):
            left[power] = left.get(power, 0) + c * weight
    if any(left.values()):
        raise ChemError(f"nodes={nodes}, l={ang}, z={z} is not a state of this radial equation")
    return energy


def radial_average(nodes, ang, z, power):
    """The average of r^power in that state. Integrals of r^s e^(-2 k r) are Gamma functions.

    All are written next to Gamma(2 l + 3), so that every number is a fraction.
    """
    poly, g = _radial_part(nodes, ang, z), 2 * ang + 3
    if g + power <= 0:
        raise ChemError(f"<r^{power}> does not exist for l = {ang}: the integral blows up at 0")
    k2 = 2 * z / (nodes + ang + 1)

    def next_to_gamma(m):  # Gamma(g + m) / Gamma(g), divided by k2^m.
        found = exact(1)
        for t in range(m) if m >= 0 else range(m, 0):
            found *= g + t
        return (found if m >= 0 else 1 / found) / k2**m

    def total(extra):
        return sum(
            a * b * next_to_gamma(int(e + f - 2 * ang - 2) + extra)
            for e, a in poly.items()
            for f, b in poly.items()
        )

    return total(power) / total(0)


def hydrogen_gap(nodes, ang, z):
    """The distance up to the next level of the same l."""
    return hydrogen_level(nodes + 1, ang, z) - hydrogen_level(nodes, ang, z)


def hydrogen_slope_in_charge(nodes, ang, z):
    """The slope of a level with the charge, from levels at z to each side.

    A level is a square in z, so the step leaves no error.
    """
    step = exact("1/1000")
    below, above = (hydrogen_level(nodes, ang, z + s) for s in (-step, step))
    return slope_between(below, above, step)


def hydrogen_slope_in_l(nodes, ang, z):
    """The slope of a level with l, as if l could be any number, from levels to each side.

    The third slope of -z^2 / (2 (nodes + l + 1)^2) is 12 z^2 / (nodes + l + 1)^5, below 12 z^2.
    """
    step = exact("1/1000")
    below, above = (hydrogen_level(nodes, ang + s, z) for s in (-step, step))
    return slope_between(below, above, step, bending=12 * z**2)


# --- A trial state that is only the best of its family -------------------------------------


def gaussian_energy(a, z):
    """The energy of the trial state e^(-a r^2) in the charge z: 3 a / 2 - 2 z sqrt(2 a / pi)."""
    return 3 * a / 2 - 2 * z * sqrt(2 * a / pi)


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


def swing_average(level, mass, frequency):
    """The average of the slope of p^2 / 2m + m w^2 x^2 / 2 with w, which is m w <x^2>.

    <x^2> comes from raising and lowering in the ladder, in units of hbar / (m w).
    """
    state = {level: exact(1)}
    squared = _perturbation.position_squared(state)
    shape = _perturbation.overlap(state, squared) / _perturbation.overlap(state, state)
    return mass * frequency * shape * _hbar / (mass * frequency)


def wall_force(level, mass, width):
    """The push on a wall, hbar^2 |u'|^2 / 2m there, for u = sqrt(2 / L) sin(n pi x / L).

    At the wall |u'|^2 = 2 (n pi / L)^2 / L, as the cosine is plus or minus 1 there.
    """
    return _hbar**2 / (2 * mass) * 2 * (level * pi / width) ** 2 / width


def box_slope(level, mass, width):
    """The slope of a level with the width, from levels a thousandth of it to each side.

    The level goes as 1 / L^2, with third slope -24 E / L^3, which is largest at the narrow end.
    """
    step = width / 1000
    below, above = (_wells.box_energy(level, mass, width + s) for s in (-step, step))
    return slope_between(below, above, step, bending=24 * below / (width - step) ** 3)


def box_gap(level, mass, width):
    """The distance up to the next level."""
    return _wells.box_energy(level + 1, mass, width) - _wells.box_energy(level, mass, width)


# --- Two protons and an electron: the force on a nucleus -------------------------------------

_REACH = exact("2/5")  # How fast each Gaussian falls off. It is not tuned: any would do.
_STEP = exact("1/1000")
_ROUNDING = 100 * 33741 / _variation.ONE  # Each table is within 33741 steps of 2^-128.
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


def _even_energy(centre, nucleus, weight=1):
    """The energy of one function plus `weight` of the other, with the protons pushing apart.

    With weight 1 this is the sum of the two, which is the best state when the protons are alike.
    """
    h, s = _table(centre, nucleus)
    w = weight

    def mean(t):
        return t[0][0] + w * w * t[1][1] + 2 * w * t[0][1]

    return mean(h) / mean(s) + 1 / nucleus


def _levels_of_two(centre, nucleus):
    """Both levels from the two functions, as the roots of det(H - E S) = 0, with the push."""
    h, s = _table(centre, nucleus)
    a = s[0][0] * s[1][1] - s[0][1] ** 2
    b = -(h[0][0] * s[1][1] + h[1][1] * s[0][0] - 2 * h[0][1] * s[0][1])
    c = h[0][0] * h[1][1] - h[0][1] ** 2
    root = sqrt(b * b - 4 * a * c)
    return tuple((-b + sign * root) / (2 * a) + 1 / nucleus for sign in (-1, 1))


def nucleus_slopes(distance):
    """Slopes of the energy of H2+ with the place of one proton, five ways, and the next gap.

    `moving`: the proton and its Gaussian go together. `frozen`: only the proton goes, so this is
    the average of the slope of H in the state as it was. `basis`: only the Gaussian goes.
    `fixed`: only the proton goes, and the best state of the same two functions is found again.
    `lopsided`: as `frozen`, but in a state with half as much of the second function, which is not
    the best state.
    The third slope of each is taken to be below 6 hartrees per Bohr radius cubed.
    """
    d = distance
    ways = {
        "moving": lambda e: _even_energy(d + e, d + e),
        "frozen": lambda e: _even_energy(d, d + e),
        "lopsided": lambda e: _even_energy(d, d + e, exact("1/2")),
        "basis": lambda e: _even_energy(d + e, d) - 1 / d,
        "fixed": lambda e: _levels_of_two(d, d + e)[0],
    }
    found = {
        name: slope_between(f(-_STEP), f(_STEP), _STEP, bending=6, rounding=_ROUNDING)
        for name, f in ways.items()
    }
    low, high = _levels_of_two(d, d)
    return found, high - low


# --- Proof for every two-level matrix ---------------------------------------------------------
# H = [[a, b], [b, d]] in a state (p, q) of size 1, which only turns, at the rate w, so its size
# stays 1 whatever else changes. H changes at rates a', b', d' that nobody has chosen.

_a, _b, _d, _p, _q = (unknown(name) for name in "abdpq")
_da, _db, _dd, _w = (unknown(name) for name in ("a'", "b'", "d'", "w"))
_mean = _a * _p**2 + 2 * _b * _p * _q + _d * _q**2
_mean_slope = _da * _p**2 + 2 * _db * _p * _q + _dd * _q**2
# What H does to the state along the state at a right angle to it. It is zero exactly if H leaves
# the state pointing the same way, which is what being a level of H means.
_sideways = _b * (_p**2 - _q**2) + (_d - _a) * _p * _q
_changes = [(_a, _da), (_b, _db), (_d, _dd)]


@theorem
def every_two_level_matrix_obeys_the_theorem_whichever_way_its_state_turns():
    """For any H, any rates of change of H, and a level that turns at any rate w, up or down."""
    with given(_sideways == 0, _w >= 0):
        up = change(_mean, [*_changes, (_p, -_w * _q), (_q, _w * _p)])
        down = change(_mean, [*_changes, (_p, _w * _q), (_q, -_w * _p)])
        return show(up == _mean_slope) and show(down == _mean_slope)


@theorem
def a_state_that_is_not_a_level_misses_by_twice_the_turn_times_the_sideways_push():
    """If the state is no level, d<H>/dx and <dH/dx> differ by 2 w times what H does sideways."""
    with given(_w > 0):
        slope = change(_mean, [*_changes, (_p, -_w * _q), (_q, _w * _p)])
        return show(slope == _mean_slope + 2 * _w * _sideways)


# --- Matrices, with the raw levels -----------------------------------------------------------

_X = exact("3/4")
_TWO = _two_h(_X)


@theorem
def a_two_level_matrix_has_the_slope_of_its_state_average():
    """H = [[x, 1], [1, -x]] at x = 3/4 has levels +-5/4 with slope x / E = +-3/5.

    The slope is from E^2 = x^2 + 1. The state of the upper level is (1, 1/2), and the average
    of dH = diag(1, -1) in it is (1 - 1/4) / (1 + 1/4).
    """
    upper = exact("5/4")
    state = eigenstate(_TWO, upper)
    average = state_average(_two_dh(_X), state)
    return (
        _matrices.is_eigenstate(_TWO, state, upper)
        and average == exact("3/5") == _X / upper
        and hellmann_feynman(_X / upper, average, level_gap(_TWO, 1))
    )


@theorem
def a_state_that_is_not_the_level_breaks_the_theorem():
    """The state (1, 0) is no level of that matrix. Its average of dH is 1, not the slope 3/5."""
    state = _matrices.column(exact(1), exact(0))
    average = state_average(_two_dh(_X), state)
    return average == 1 and not hellmann_feynman(exact("3/5"), average, level_gap(_TWO, 1))


@theorem
def levels_that_cross_are_not_asked():
    """H = diag(x, -x) at x = 0 has both levels at 0, so their gap is zero, and so is the range."""
    gap = level_gap(_matrices.diagonal(exact(0), exact(0)), 0)
    return (
        gap == 0
        and not hellmann_feynman.applies(exact(1), exact(1), gap)
        and hellmann_feynman.applies(exact(1), exact(1), exact("1/2"))
    )


@theorem
def a_level_that_the_matrix_does_not_have_is_refused():
    try:
        level_state(_TWO, 2)
    except ChemError as error:
        return "levels 0 up to" in str(error)
    return False


def _close_h(x):
    return _matrices.Matrix([[x, exact("1/10")], [exact("1/10"), -x]])


@theorem
def the_slope_from_a_state_matches_the_raw_levels_where_they_are_apart():
    """The raw slope is from levels at x to each side. Near a crossing it is no slope at all.

    A gap of 0.2 puts the case outside the range, where the raw levels bend too fast for a
    thousandth step: the two then differ by more than the 1e-5 that holds inside the range.
    """
    inside = [(_two_h, _two_dh, _X, 0), (_three_h, _three_dh, exact("-1/3"), 2)]
    outside = (_close_h, _two_dh, exact("1/10"), 0)
    return (
        all(level_slope.applies(*c) and abs(level_slope.gap(*c)) < exact("1e-5") for c in inside)
        and not level_slope.applies(*outside)
        and abs(level_slope.gap(*outside)) > exact("1e-5")
    )


# --- Hydrogen ---------------------------------------------------------------------------------

_STATES = [(0, 0, 1), (1, 0, 1), (1, 1, 2), (2, 1, exact("3/2")), (0, 2, 1)]  # nodes, l, charge


@theorem
def the_charge_slope_of_a_hydrogen_level_is_minus_the_average_of_one_over_r():
    """For five states, the slope of the level in z is -<1/r>, from two different sums.

    The slope is from levels at z to each side, each shown to solve the radial equation. The
    average is from integrals of the squared state.
    """
    return all(
        hellmann_feynman(
            hydrogen_slope_in_charge(*state), -radial_average(*state, -1), hydrogen_gap(*state)
        )
        for state in _STATES
    )


@theorem
def the_slope_of_a_level_in_l_is_the_average_of_one_over_r_squared():
    """Treat l as a setting: the slope is (2 l + 1) <1/r^2> / 2, also for a fraction as l.

    The slope comes from levels at l to each side, to within 1e-5.
    """
    cases = [(0, exact("1/2"), 1), (1, exact("3/2"), 1), (0, 1, 2)]
    return all(
        hellmann_feynman(
            hydrogen_slope_in_l(*state),
            (2 * state[1] + 1) / 2 * radial_average(*state, -2),
            hydrogen_gap(*state),
        )
        for state in cases
    )


@theorem
def the_averages_are_those_of_kramers():
    """<1/r> = z / n^2 and <1/r^2> = z^2 / (n^3 (l + 1/2)), from the integrals alone."""
    return all(
        radial_average(*state, -1) == state[2] / (state[0] + state[1] + 1) ** 2
        and radial_average(*state, -2)
        == state[2] ** 2 / ((state[0] + state[1] + 1) ** 3 * (state[1] + exact("1/2")))
        for state in _STATES
    )


@theorem
def a_state_of_another_charge_does_not_give_the_slope():
    """The 1s state of charge 2 has <1/r> = 2. It is no state of charge 1, whose slope is -1."""
    slope = hydrogen_slope_in_charge(0, 0, 1)
    wrong = -radial_average(0, 0, 2, -1)
    return slope == -1 and wrong == -2 and not hellmann_feynman(slope, wrong, hydrogen_gap(0, 0, 1))


@theorem
def the_best_gaussian_of_its_family_obeys_the_theorem_and_another_does_not():
    """The trial state e^(-a r^2) has the least energy -4 z^2 / (3 pi) at a = 8 z^2 / (9 pi).

    There the slope in z is -8 z / (3 pi), which is -<1/r>. With a = 1/2 the average is
    -1.128, not -0.849.
    """
    z, step, a = exact(1), exact("1/1000"), 8 / (9 * pi)
    slope = slope_between(-4 * (z - step) ** 2 / (3 * pi), -4 * (z + step) ** 2 / (3 * pi), step)
    around = [
        gaussian_energy(a * (1 + s), z) > gaussian_energy(a, z) for s in (-step, step, 10 * step)
    ]
    gap = hydrogen_gap(0, 0, z)
    return (
        all(around)
        and agrees(gaussian_energy(a, z), -4 / (3 * pi))
        and hellmann_feynman(slope, -gaussian_inverse_radius(a), gap)
        and not hellmann_feynman(slope, -gaussian_inverse_radius(exact("1/2")), gap)
    )


# --- The swing and the box -------------------------------------------------------------------

_MASS = quantity("1.6726e-27 kg")  # Any mass will do: the answer does not depend on it.
_RATE = quantity("5e14 s^-1")


@theorem
def the_slope_of_a_swing_level_with_its_frequency_is_m_omega_x_squared():
    """The level (n + 1/2) hbar w has slope (n + 1/2) hbar, and so has m w <x^2> from the ladder."""
    gap = _hbar * _RATE
    return all(
        hellmann_feynman(swing_slope(n, _RATE), swing_average(n, _MASS, _RATE), gap)
        for n in range(5)
    ) and not hellmann_feynman(swing_slope(1, _RATE), swing_average(2, _MASS, _RATE), gap)


@theorem
def the_slope_of_a_box_level_with_its_width_is_minus_the_push_on_the_wall():
    """The slope is minus hbar^2 |u'|^2 / 2m at the wall: levels 1, 2, 3 of an electron in 1 nm."""
    width = quantity("1 nm")

    def holds(level, other):
        slope, gap = box_slope(level, _electron, width), box_gap(level, _electron, width)
        return hellmann_feynman(slope, -wall_force(other, _electron, width), gap)

    return all(holds(n, n) for n in (1, 2, 3)) and not holds(1, 2)


# --- Forces on nuclei -----------------------------------------------------------------------


@theorem
def the_best_state_of_a_fixed_basis_gives_the_force_from_the_average():
    """Two Gaussians stay put, one proton moves, and the best state is found again each time.

    The slope of that energy is the average of the slope of H in the state that was best before.
    In a state that was not the best, with half of the second function, it is not.
    """
    found, gap = nucleus_slopes(exact(2))
    return hellmann_feynman(found["fixed"], found["frozen"], gap) and not hellmann_feynman(
        found["fixed"], found["lopsided"], gap
    )


@theorem
def orbitals_that_move_with_the_nuclei_add_the_force_of_pulay():
    """With a Gaussian that follows its proton, the slope is not the average of the slope of H.

    The slope of the energy is -0.018, and the average is -0.066. The rest, +0.048, is the slope
    from moving the Gaussian alone. They add up, as the chain rule says, from separate integrals.
    A complete basis would have none of it.
    """
    found, gap = nucleus_slopes(exact(2))
    return (
        not hellmann_feynman(found["moving"], found["frozen"], gap)
        and agrees(found["moving"], found["frozen"] + found["basis"])
        and found["basis"] > exact("0.04")
    )


# --- What was measured ----------------------------------------------------------------------

# Ionisation energies of H, He+, and Li2+: NIST Atomic Spectra Database ver. 5.12 (Kramida and
# others, doi 10.18434/T4W30F), ionization energies of H I, He II, and Li III.
_MEASURED = {
    1: measured("13.598434599702(12) eV", "NIST ASD 5.12, H I"),
    2: measured("54.4177655282(10) eV", "NIST ASD 5.12, He II"),
    3: measured("122.45435913(11) eV", "NIST ASD 5.12, Li III"),
}


@theorem
def adding_up_slopes_in_the_charge_gives_the_measured_ionisation_energies():
    """The slope of the 1s level in z is -z, so the level goes from -1/2 at z = 1 to -z^2 / 2.

    Adding the slope halfway along gives this exactly, as the slope is straight. The measured
    ratios are 4.0018 and 9.0049. The reduced mass (0.05% for hydrogen) and fine structure
    ((z / 137)^2) leave the rest, so this holds to 0.1%. A slope of half the size gives
    (z^2 + 1) / 2, which is 2.5 and 5.
    """
    start = hydrogen_level(0, 0, 1)
    results = []
    for z in (2, 3):
        slopes = hydrogen_slope_in_charge(0, 0, 1) + hydrogen_slope_in_charge(0, 0, z)
        predicted = (start + (z - 1) * slopes / 2) / start
        ratio = _MEASURED[z] / _MEASURED[1]
        results += [predicted == z**2, abs(ratio - predicted) < predicted / 1000]
        results.append(not abs(ratio - (z**2 + 1) / 2) < predicted / 1000)
    # The Rydberg energy of the library, for a nucleus that does not move, is the same level.
    return all(results) and abs(_MEASURED[1] - _hydrogen.rydberg_energy) < _MEASURED[1] / 1000
