"""Mixed states: what is left when a system is only partly known.

A state is a matrix `rho`, not a column. A pure state is `psi psi-dagger`. A mixture of states is
their sum, weighted by chance, and is not the same as a superposition. The average of an
observable is the trace of `rho` times it. Half of an entangled pair is fully mixed, a mixed state
has von Neumann entropy, and anything that records which path a particle took (or that kicks its
phase at random) turns coherence into mixture. This program holds one qubit and two qubits.
"""

from random import Random as _Random

from chemlean import *

_matrices = use("matrices")
_spin = use("spin")
_statistical = use("statistical_mechanics")
_constants = use("constants")

_Matrix, _together, _pauli = _matrices.Matrix, _matrices.together, _matrices.pauli
_one, _half = amplitude(1), exact("1/2")
_ground, _excited = 0, 1


def _real(x):
    return x.re if isinstance(x, Amplitude) else x


def _nonnegative(x):
    """Whether x could be zero or more, given its error."""
    return x.value + x.error >= 0


def _exactly_zero(x):
    return not x.error and x.value == 0


def _square(*rows):
    return _Matrix([x * _one for x in row] for row in rows)


def trace(rho):
    """The sum down the diagonal, as a plain number."""
    return _real(rho.trace)


def purity(rho):
    """Tr(rho^2): 1 for a pure state, and 1/d for the most mixed state of d levels."""
    return _real((rho @ rho).trace)


def pure(state):
    """The density matrix `psi psi-dagger` of a column, scaled so that its trace is 1."""
    return (state @ state.dagger) / _real((state.dagger @ state).rows[0][0])


def mix(chances, states):
    """The mixture of density matrices, each with its chance. The chances must add up to 1."""
    if sum(chances) != 1:
        raise ChemError("the chances of a mixture must add up to 1")
    total = None
    for chance, rho in zip(chances, states, strict=True):
        total = rho * chance if total is None else total + rho * chance
    return total


def bloch(rho):
    """The three averages of the Pauli matrices. A qubit state is this point in a unit ball."""
    return tuple(_real((rho @ s).trace) for s in _pauli)


def from_bloch(x, y, z):
    """The qubit state with these Pauli averages: (1 + x sigma_x + y sigma_y + z sigma_z) / 2."""
    one = _matrices.identity(2) * _one
    return (one + _pauli[0] * x + _pauli[1] * y + _pauli[2] * z) / 2


def eigenvalues(rho):
    """The two eigenvalues of a qubit state, (1 - r) / 2 and (1 + r) / 2, r being its Bloch length."""
    x, y, z = bloch(rho)
    length = sqrt(x**2 + y**2 + z**2)
    return (1 - length) / 2, (1 + length) / 2


def entropy(rho):
    """The von Neumann entropy of a qubit, -k Tr(rho ln rho), as `statistical_mechanics` counts it."""
    chances = eigenvalues(rho)
    if any(not _exactly_zero(p) and not p.error and p.value == 0 for p in chances):
        raise ChemError("an eigenvalue is zero; write the state with exact numbers")
    if any(p.error and p.value <= p.error for p in chances):
        raise ChemError("cannot tell if an eigenvalue is zero; write the state with exact numbers")
    return _statistical.entropy([p for p in chances if not _exactly_zero(p)])


def keep_first(rho):
    """The state of the first of two qubits alone: sum over the second (the partial trace)."""
    return _Matrix(
        [rho.rows[2 * i + k][2 * j + k] for k in (0, 1)].__class__(
            sum(rho.rows[2 * i + k][2 * j + k] for k in (0, 1)) for j in (0, 1)
        )
        for i in (0, 1)
    )


def keep_second(rho):
    """The state of the second of two qubits alone."""
    return _Matrix(
        [sum(rho.rows[2 * k + i][2 * k + j] for k in (0, 1)) for j in (0, 1)] for i in (0, 1)
    )


def turned(rho, unitary):
    """The state after something that keeps chances adding to 1: U rho U-dagger."""
    return unitary @ rho @ unitary.dagger


def _a_qubit_state(rho):
    """The matrix is a qubit state: equal to its dagger, with trace 1 and no negative chance."""
    diagonal_parts = [_real(rho.rows[i][i]) for i in (0, 1)]
    determinant = _real(rho.rows[0][0] * rho.rows[1][1] - rho.rows[0][1] * rho.rows[1][0])
    return (
        rho.shape == (2, 2)
        and _matrices.observable(rho)
        and agrees(trace(rho), 1)
        and all(_nonnegative(p) for p in diagonal_parts)
        and _nonnegative(determinant)
    )


def a_density_matrix(average, rho, observable):
    """The matrix `rho` is a qubit state: Hermitian, trace 1, and no negative eigenvalue."""
    return _a_qubit_state(rho)


def a_density_matrix_of(value, rho):
    """The matrix `rho` is a qubit state: Hermitian, trace 1, and no negative eigenvalue."""
    return _a_qubit_state(rho)


@law(when=a_density_matrix)
def average_is_trace(average, rho, observable):
    """The average result of measuring an observable is Tr(rho A), for pure and mixed alike."""
    return agrees(average, _real((rho @ observable).trace))


@law(when=a_density_matrix_of)
def entropy_is_bounded(value, rho):
    """The entropy of a qubit is at least 0, and at most k ln 2 only when fully mixed."""
    most = _statistical.entropy_of_count(2)
    return (agrees(value, 0) or value > 0 * value) and (agrees(value, most) or value < most)


@law
def visibility_and_distinguishability(visibility, distinguishability):
    """Fringes and path knowledge trade off: V^2 + D^2 is at most 1, and 1 for pure recorders.

    Here the two paths are equally likely beforehand. Distinguishability is the most that any
    measurement of the recorder can tell about the path (Englert).
    """
    total = visibility**2 + distinguishability**2
    return agrees(total, 1) or total < 1


@law
def coherence_time_limit(t1, t2):
    """T2 is at most 2 T1, the equal sign being decay of the excited state with no dephasing.

    Dephasing only adds to the rate at which the coherence is lost: 1/T2 = 1/(2 T1) + 1/Tphi.
    """
    return agrees(t2, 2 * t1) or t2 < 2 * t1


# --- Which path: an interferometer with a recorder ---------------------------------------------


def which_path(sharpness, cosine, sine):
    """The path (first qubit) and a recorder (second) after the particle turned the recorder.

    The recorder starts mixed, with Bloch length `sharpness` along z (1 is pure, 0 is fully
    mixed). A particle on the second path turns it by an angle whose half has this cosine and
    sine, about x. On the first path it is left alone.
    """
    if cosine**2 + sine**2 != 1:
        raise ChemError("the cosine and sine of the half angle must have squares that add to 1")
    turn = _square([cosine, -amplitude(0, 1) * sine], [-amplitude(0, 1) * sine, cosine])
    states = []
    for k in (_ground, _excited):
        recorder = _matrices.column(*(amplitude(int(i == k)) for i in (0, 1)))
        turned_recorder = turn @ recorder
        both = [*recorder.rows, *turned_recorder.rows]
        states.append(pure(_Matrix(both)))
    return mix([(1 + sharpness) / 2, (1 - sharpness) / 2], states)


def visibility(joint):
    """The fringe visibility of the path: twice the size of its off-diagonal entry."""
    off = keep_first(joint).rows[0][1]
    return 2 * sqrt(off.probability)


def distinguishability(joint):
    """How well the recorder tells the paths apart: the trace distance of its two states."""
    quarter = [[joint.rows[2 * a + i][2 * b + j] for j in (0, 1)] for i in (0, 1) for a, b in ((0, 0),)]
    first = _Matrix(quarter[0:1] + quarter[1:2]) * 2
    second = _Matrix([[joint.rows[2 + i][2 + j] * 2 for j in (0, 1)] for i in (0, 1)])
    one, two = bloch(first), bloch(second)
    return sqrt(sum((p - q) ** 2 for p, q in zip(one, two, strict=True))) / 2
