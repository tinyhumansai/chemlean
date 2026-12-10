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

_Matrix, _pauli = _matrices.Matrix, _matrices.pauli
_one, _half = amplitude(1), exact("1/2")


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
    """The two eigenvalues of a qubit state: (1 - r) / 2 and (1 + r) / 2, for Bloch length r."""
    x, y, z = bloch(rho)
    length = sqrt(x**2 + y**2 + z**2)
    return (1 - length) / 2, (1 + length) / 2


def entropy(rho):
    """The von Neumann entropy of a qubit, -k Tr(rho ln rho), as `statistical_mechanics` counts it.

    An eigenvalue that is exactly zero adds nothing. One that might be zero or negative, within
    its error, is refused: write the state with exact numbers.
    """
    kept = []
    for chance in eigenvalues(rho):
        if _exactly_zero(chance):
            continue
        if not chance.value > chance.error:
            raise ChemError("an eigenvalue may be zero or negative; write the state exactly")
        kept.append(chance)
    return _statistical.entropy(kept)


def keep_first(rho):
    """The state of the first of two qubits alone: sum over the second (the partial trace)."""
    return _Matrix(
        [sum(rho.rows[2 * i + k][2 * j + k] for k in (0, 1)) for j in (0, 1)] for i in (0, 1)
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
    least = 0 * most
    return (agrees(value, least) or value > least) and (agrees(value, most) or value < most)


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
    for k in (0, 1):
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
    states = [
        _Matrix([joint.rows[2 * path + i][2 * path + j] * 2 for j in (0, 1)] for i in (0, 1))
        for path in (0, 1)
    ]
    first, second = (bloch(rho) for rho in states)
    return sqrt(sum((p - q) ** 2 for p, q in zip(first, second, strict=True))) / 2


# --- Loss of coherence: T1, T2, and the master equation ----------------------------------------

# Level 0 is the ground state and level 1 the excited one. Lowering takes 1 to 0.
_lowering = _square([0, 1], [0, 0])
_sigma_z = _pauli[2]
_equator = pure(_matrices.column(_one, _one))


def _physical(t1, t2, time):
    """T2 is at most twice T1, so that dephasing has a rate that is not negative, and the time is at most 40 T2, so that each of the 80 steps is shorter than T2 / 2."""
    return coherence_time_limit(t1, t2) and time <= 40 * t2


def relax(rho, t1, t2, time):
    """The qubit state after `time` of decay: the excited share falls with T1, coherence with T2.

    Population that leaves the excited level goes to the ground level. This only describes
    a state if T2 is at most 2 T1: see `coherence_time_limit`.
    """
    stay, keep = exp(-time / t1), exp(-time / t2)
    return _square(
        [rho.rows[0][0] + rho.rows[1][1] * (1 - stay), rho.rows[0][1] * keep],
        [rho.rows[1][0] * keep, rho.rows[1][1] * stay],
    )


def _rate_of_change(rho, decay, dephasing):
    """The Lindblad terms for a lowering jump and a sigma_z jump, each rate times time step."""
    total = None
    for jump, rate in ((_lowering, decay), (_sigma_z, dephasing)):
        after = jump.dagger @ jump
        term = (jump @ rho @ jump.dagger - (after @ rho + rho @ after) / 2) * rate
        total = term if total is None else total + term
    return total


def _follow_master_equation(t1, t2, time):
    """Follow the Lindblad master equation of a qubit in 80 steps, from an equal superposition.

    Decay is a lowering jump at rate 1/T1, and dephasing a sigma_z jump at half the rate
    1/T2 - 1/(2 T1). Each step is second order (Heun). Return the purity at the end.
    """
    decay = 1 / t1
    dephasing = (1 / t2 - decay / 2) / 2
    if dephasing < 0 * decay:
        raise ChemError("T2 cannot be more than 2 T1: dephasing would need a negative rate")
    step, rho = time / 80, _equator
    for _ in range(80):
        slope = _rate_of_change(rho, decay * step, dephasing * step)
        guess = rho + slope
        rho = rho + (slope + _rate_of_change(guess, decay * step, dephasing * step)) / 2
    return purity(rho)


@reduction(
    of=_follow_master_equation,
    tried=[
        (quantity("1 ms"), quantity("2 ms"), quantity("1 ms")),
        (quantity("1 ms"), quantity("1 ms"), quantity("1 ms")),
        (quantity("2 ms"), quantity("0.5 ms"), quantity("0.6 ms")),
        (quantity("1 ms"), quantity("1.2 ms"), quantity("3 ms")),
    ],
    when=_physical,
    within=exact("1e-4"),
)
def purity_after(t1, t2, time):
    """The purity of an equal superposition after `time`, from T1 and T2 alone.

    It is the purity of `relax` applied to that state, which holds if T2 is at most 2 T1. The
    stepping is the limit on time: with steps longer than T2 / 2 the Heun method grows without
    bound (T1 = 0.1 ms, T2 = 0.01 ms, 1.6 ms: purity 1.5, which no state has, where it should be 1/2).
    """
    return purity(relax(_equator, t1, t2, time))


# --- Loss of coherence: random kicks of the phase ----------------------------------------------


def small_kicks(kick, steps):
    """Each kick turns the phase by at most a quarter of a radian, and steps x kick^2 is at most 1."""
    return kick <= exact("1/4") and steps * kick**2 <= 1


def _throw_dice(kick, steps):
    """Throw a die for each of 20,000 copies of an equal superposition, `steps` times.

    A throw turns the relative phase of one copy by +kick or by -kick. Average the density
    matrices of all copies, and return twice the size of the off-diagonal entry.
    """
    copies, draw, seen = 20_000, _Random(7), {}
    for _ in range(copies):
        net = 2 * draw.getrandbits(steps).bit_count() - steps
        seen[net] = seen.get(net, 0) + 1
    total = None
    for net, number in seen.items():
        part = turned(_equator, _matrices.diagonal(_one, phase(net * kick))) * (
            exact(number) / copies
        )
        total = part if total is None else total + part
    return 2 * sqrt(total.rows[0][1].probability)


@reduction(
    of=_throw_dice,
    tried=[
        (exact("1/5"), 10),
        (exact("1/5"), 25),
        (exact("1/10"), 100),
        (exact("1/4"), 16),
        (exact("1/20"), 400),
    ],
    when=small_kicks,
    within=exact("0.03"),
)
def coherence_after_kicks(kick, steps):
    """Random kicks of the phase wear a superposition down as exp(-steps kick^2 / 2).

    This is a Lindblad master equation for dephasing: each kick adds kick^2 / 2 to the rate at
    which the coherence is lost, and the coherence is the size of the off-diagonal entry.

    Approximate: the exact mean is cos(kick)^steps, which is lower by a part in 12 of
    steps x kick^4. The other limit is the dice: 20,000 copies leave a noise of 0.007 in the
    coherence, which is more than 3% of it below 0.25. The range keeps the coherence above 0.6.
    """
    return exp(-steps * kick**2 / 2)


# --- What the program claims -------------------------------------------------------------------

_up = pure(_matrices.column(_one, amplitude(0)))
_down = pure(_matrices.column(amplitude(0), _one))
_fair = mix([_half, _half], [_up, _down])
_three_fours = _matrices.column(amplitude(3), amplitude(0, 4))
_slanted = pure(_three_fours)
_bell = pure(_matrices.column(*(amplitude(x) for x in (1, 0, 0, 1))))
_k_ln_2 = _statistical.entropy_of_count(2)
_zero_entropy = quantity("0 J/K")
_not_a_state = _square([2, 0], [0, -1])


@theorem
def a_superposition_is_not_a_coin_toss():
    """Both give up and down equally along z, but only the superposition is sure along x."""
    z, x = _pauli[2], _pauli[0]
    biased = mix([exact("3/4"), exact("1/4")], [_up, _down])
    return (
        all(average_is_trace(0, rho, z) for rho in (_equator, _fair))
        and average_is_trace(1, _equator, x)
        and average_is_trace(0, _fair, x)
        and not average_is_trace(1, _fair, x)
        and average_is_trace(exact("3/4"), biased, _up)
        and not average_is_trace(exact("9/16"), biased, _up)
    )


@theorem
def the_trace_rule_asks_for_a_state():
    """A matrix with a negative eigenvalue is not a state, so the rule is not applied to it."""
    return (
        average_is_trace.applies(0, _fair, _pauli[0])
        and not average_is_trace.applies(0, _not_a_state, _pauli[0])
        and not entropy_is_bounded.applies(_k_ln_2, _not_a_state)
    )


@theorem
def a_pure_state_averages_as_matrices_does():
    """For psi psi-dagger the trace is the average that `matrices` finds from the column."""
    column = _matrices.column(amplitude(exact("3/5")), amplitude(0, exact("4/5")))
    return all(
        average_is_trace(_matrices.average(s, column), _slanted, s) for s in _pauli
    ) and agrees(bloch(_slanted)[1], _matrices.average(_pauli[1], column))


@theorem
def a_pure_state_has_one_chance_and_no_entropy():
    return (
        purity(_slanted) == 1
        and eigenvalues(_slanted) == (0, 1)
        and agrees(entropy(_slanted), _zero_entropy)
        and entropy_is_bounded(entropy(_slanted), _slanted)
    )


@theorem
def a_fair_mixture_has_the_most_entropy():
    most = entropy(_fair)
    return (
        purity(_fair) == _half
        and agrees(most, _k_ln_2)
        and entropy_is_bounded(most, _fair)
        and not entropy_is_bounded(2 * most, _fair)
    )


@theorem
def half_of_an_entangled_pair_is_fully_mixed():
    """The pair is in one state (purity 1), but each half alone is a fair coin."""
    halves = keep_first(_bell), keep_second(_bell)
    return (
        purity(_bell) == 1
        and all(_matrices.same(half, _fair) for half in halves)
        and all(agrees(entropy(half), _k_ln_2) for half in halves)
    )


@theorem
def a_spin_of_the_singlet_alone_is_a_fair_coin_along_any_axis():
    """The singlet is from `spin`. Its first spin is up along an axis with chance Tr(rho P)."""
    keys = [("up", "up"), ("up", "down"), ("down", "up"), ("down", "down")]
    pair = pure(_matrices.column(*(_spin.singlet.get(key, amplitude(0)) for key in keys)))
    alone = keep_first(pair)
    return agrees(purity(pair), 1) and all(
        agrees(
            _real((alone @ pure(_matrices.column(*_spin.pointing(angle).values()))).trace), _half
        )
        and agrees(
            sum(
                c
                for (first, _), c in _spin.measure_pair(_spin.singlet, angle, 1).items()
                if first == "up"
            ),
            _half,
        )
        for angle in (0, 1, 2)
    )


@theorem
def a_weakly_entangled_pair_has_less_mixed_halves():
    """With chances 9/25 and 16/25 for both up and both down, the halves have that entropy."""
    pair = pure(_matrices.column(*(amplitude(x) for x in (3, 0, 0, 4))))
    halves = keep_first(pair), keep_second(pair)
    expected = _statistical.entropy([exact("9/25"), exact("16/25")])
    return (
        purity(pair) == 1
        and all(agrees(entropy(half), expected) for half in halves)
        and expected < _k_ln_2
        and expected > _zero_entropy
    )


_levels = {"low": (quantity("0 eV"), 1), "high": (quantity("0.02 eV"), 1)}
_energy = _matrices.diagonal(quantity("0 eV"), quantity("0.02 eV"))


def _thermal(temperature):
    chances = _statistical.populations(_levels, temperature)
    return _square([chances["low"], 0], [0, chances["high"]])


@theorem
def heating_a_qubit_adds_entropy_between_heat_over_hot_and_cold():
    """Heat over temperature is entropy (Clausius): dS = dU / T, with U = Tr(rho H)."""
    cool, warm = quantity("300 K"), quantity("310 K")
    rho_cool, rho_warm = _thermal(cool), _thermal(warm)
    heat = _real((rho_warm @ _energy).trace) - _real((rho_cool @ _energy).trace)
    gained = entropy(rho_warm) - entropy(rho_cool)
    return heat / warm < gained < heat / cool and not (heat / warm < 2 * gained < heat / cool)


@theorem
def entropy_is_the_same_in_any_basis():
    """A thermal state turned to another basis has other entries and the same entropy."""
    turn = _square([exact("3/5"), exact("-4/5")], [exact("4/5"), exact("3/5")])
    rho = _thermal(quantity("300 K"))
    return (
        not _matrices.same(rho, turned(rho, turn))
        and agrees(entropy(turned(rho, turn)), entropy(rho))
        and entropy_is_bounded(entropy(rho), rho)
    )


# Measured: Schwindt, Kwiat and Englert, Physical Review A 60, 4285 (1999), arXiv:quant-ph/9908072.
_SCHWINDT = "Schwindt, Kwiat, Englert, Phys. Rev. A 60, 4285 (1999), arXiv:quant-ph/9908072"
_pure_total = measured("0.976(17)", _SCHWINDT + ", text of Section II.A: average of V^2 + K^2")
_mixed_total = measured("0.003(1)", _SCHWINDT + ", caption of Fig. 3: nearly fully mixed input")
_purity = measured("0.65(1)", _SCHWINDT + ", caption of Fig. 3b: partially mixed input")


@theorem
def recording_the_path_trades_fringes_for_knowledge():
    """Pure recorders (sharpness 1) have V^2 + D^2 = 1; mixed ones lose by (1 - s^2) times sin^2."""
    turns = [(1, 0), (exact("4/5"), exact("3/5")), (exact("3/5"), exact("4/5")), (0, 1)]
    for cosine, sine in turns:
        joint = which_path(exact(1), exact(cosine), exact(sine))
        total = visibility(joint) ** 2 + distinguishability(joint) ** 2
        mixed = which_path(exact("1/2"), exact(cosine), exact(sine))
        total_mixed = visibility(mixed) ** 2 + distinguishability(mixed) ** 2
        if total != 1 or total_mixed != 1 - exact("3/4") * exact(sine) ** 2:
            return False
        if not visibility_and_distinguishability(visibility(mixed), distinguishability(mixed)):
            return False
    return not visibility_and_distinguishability(exact("4/5"), exact("4/5"))


@theorem
def a_recorder_that_turns_fully_has_the_purity_of_the_paper():
    """Paths told apart as far as possible: V^2 + D^2 = 2 Tr(rho^2) - 1 for the recorder."""
    for sharpness in (1, exact("2/3"), exact("1/2"), 0):
        joint = which_path(exact(sharpness), 0, 1)
        recorder = from_bloch(0, 0, exact(sharpness))
        if visibility(joint) ** 2 + distinguishability(joint) ** 2 != 2 * purity(recorder) - 1:
            return False
    return True


@theorem
def a_photon_with_polarization_labelling_the_path_obeys_the_duality_relation():
    """Pure input: measured V^2 + K^2 is 1 within error. A fully mixed input gives about 0.

    The measured 0.003(1) is a few thousandths from the ideal 0. The paper's own theory, from the
    state it measured (4% residual polarization), is 0.017(3), so the ideal is not quite reached.
    """
    pure_joint, mixed_joint = which_path(exact(1), 0, 1), which_path(0, 0, 1)
    pure_total = visibility(pure_joint) ** 2 + distinguishability(pure_joint) ** 2
    mixed_total = visibility(mixed_joint) ** 2 + distinguishability(mixed_joint) ** 2
    return (
        agrees(_pure_total, pure_total)
        and agrees(_mixed_total, mixed_total)
        and visibility_and_distinguishability(
            visibility(mixed_joint), distinguishability(mixed_joint)
        )
    )


@theorem
def the_prepared_mixture_has_the_measured_purity():
    """Five vertical photons to one horizontal have Bloch length 2/3, as measured (0.65).

    The paper calls this the fractional purity: 2/3 pure and 1/3 completely mixed. It prepared
    2/3 and measured 0.65(1), within the error as `measured` bounds it, but not within one sigma.

    The other reading of purity, Tr(rho^2) = 13/18, is ruled out by the measurement.
    """
    rho = mix([exact("5/6"), exact("1/6")], [_up, _down])
    length = sqrt(sum(x**2 for x in bloch(rho)))
    return agrees(_purity, length) and not agrees(_purity, purity(rho))


# Measured: T1 and T2 of superconducting qubits. The transmon T1 is the peak of the best device
# (its average is lower, 0.15 to 0.30 ms for the devices), so T2 against it is a weak test.
_PLACE = "Place et al., Nature Communications 12, 1779 (2021), arXiv:2003.00024"
_SOMOROFF = "Somoroff et al., Physical Review Letters 130, 267001 (2023), arXiv:2103.08578"
_transmon_t1 = measured("0.36(1) ms", _PLACE + ", text: peak T1 of the best device")
_transmon_t2 = measured("0.20(3) ms", _PLACE + ", text: time-averaged T2,Echo of the best device")
_fluxonium_t1 = measured("1.20(3) ms", _SOMOROFF + ", caption of Fig. 2: average T1")
_fluxonium_t2 = measured("1.16(5) ms", _SOMOROFF + ", text: Ramsey T2* averaged over 12 hours")


@theorem
def measured_qubits_keep_t2_below_twice_t1():
    pairs = [(_transmon_t1, _transmon_t2), (_fluxonium_t1, _fluxonium_t2)]
    return all(coherence_time_limit(t1, t2) for t1, t2 in pairs) and not any(
        coherence_time_limit(t1, 2 * t1 * exact("1.5")) for t1, _ in pairs
    )


@theorem
def more_than_twice_t1_is_not_a_state_late_enough():
    """Decay from an equal superposition. At T2 = 2 T1 the result is a state at all times."""
    t1, ms = quantity("1 ms"), quantity("1 ms")
    states = [(2, time) for time in (exact("0.1"), 1, 5, 20)]
    ok = all(a_density_matrix_of(0, relax(_equator, t1, 2 * t1, time * ms)) for _, time in states)
    return (
        ok
        and a_density_matrix_of(0, relax(_equator, t1, 3 * t1, exact("0.1") * ms))
        and not a_density_matrix_of(0, relax(_equator, t1, 3 * t1, 5 * ms))
        and not purity_after.applies(t1, 3 * t1, 5 * ms)
    )


@theorem
def steps_longer_than_the_coherence_time_make_the_master_equation_blow_up():
    """Eighty steps over 1.6 ms of T2 = 0.01 ms are 2 T2 long, and purity 1.5 comes out for 1/2, which no state has."""
    case = quantity("0.1 ms"), quantity("0.01 ms"), quantity("1.6 ms")
    return not purity_after.applies(*case) and purity_after.gap(*case) > exact("0.3")


@theorem
def purity_after_decay_follows_the_master_equation():
    """With T2 = T1 the lost coherence and the lost excitation both count."""
    case = quantity("1 ms"), quantity("1 ms"), quantity("1 ms")
    return purity_after.gap(*case) < exact("1e-4") and exact("0.76") < purity_after(*case) < exact(
        "0.77"
    )


@theorem
def random_phase_kicks_follow_the_formula_inside_its_range_only():
    return (
        coherence_after_kicks.applies(exact("1/5"), 25)
        and not coherence_after_kicks.applies(1, 4)
        and coherence_after_kicks.gap(1, 4) > exact("0.2")
        and not coherence_after_kicks.applies(exact("1/4"), 100)
        and coherence_after_kicks.gap(exact("1/4"), 100) > exact("0.03")
    )


@theorem
def many_random_kicks_leave_a_fully_mixed_state():
    """Coherence is lost and the entropy goes to k ln 2, as the diagonal has the same chances."""
    left = coherence_after_kicks.raw(exact("1/4"), 200)
    rho = from_bloch(left, 0, 0)
    return left < exact("0.05") and entropy(rho) > exact("0.99") * _k_ln_2
