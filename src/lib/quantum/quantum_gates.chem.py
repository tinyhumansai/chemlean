"""Quantum gates: qubits changed by unitary matrices, and what that makes possible.

A qubit is a column of two amplitudes and a gate is a unitary matrix. Gates make an entangled pair,
teleport a state, search a list, correct a flipped qubit, and share a secret key. Every state here
is kept unscaled, with whole-number amplitudes, so a chance is an exact fraction: the Hadamard gate
is written as sqrt(2) times itself, and the chances divide that factor out.
"""

from math import comb as _comb

from chemlean import *

_matrices = use("matrices")
_spin = use("spin")
_superposition = use("superposition")
_i = amplitude(0, 1)


def _gate(rows):
    return _matrices.Matrix(rows) * amplitude(1)


identity2 = _gate([[1, 0], [0, 1]])
flip = _matrices.pauli_x
sign = _matrices.pauli_z
# The Hadamard gate times sqrt(2). Divide by sqrt(2) and it is unitary.
hadamard_scaled = _gate([[1, 1], [1, -1]])
phase_quarter = _gate([[1, 0], [0, _i]])


def state(*entries):
    """A column of amplitudes. Numbers are taken as real amplitudes. It need not add up to 1."""
    return _matrices.column(*[x if isinstance(x, Amplitude) else amplitude(x) for x in entries])


def entries(column):
    """The amplitudes of a column state, top to bottom."""
    return [row[0] for row in column.rows]


def basis(*bits):
    """The state of qubits that are surely these bits, such as `basis(1, 0)`."""
    size = [0] * 2 ** len(bits)
    size[int("".join(map(str, bits)), 2)] = 1
    return state(*size)


def chances(column):
    """The chance of each outcome, from first to last, as exact fractions."""
    amps = entries(column)
    total = sum(a.probability for a in amps)
    return [a.probability / total for a in amps]


def on(gate, qubits, which):
    """A gate acting on one qubit (counting from 0) of a row of qubits, and leaving the rest."""
    parts = [gate if k == which else identity2 for k in range(qubits)]
    result = parts[0]
    for part in parts[1:]:
        result = _matrices.together(result, part)
    return result


def reversible(qubits, change):
    """The gate that sends each row of bits to `change(bits)`, which must not repeat an answer."""
    size = 2**qubits

    def bits(index):
        return tuple(int(c) for c in format(index, f"0{qubits}b"))

    where = {int("".join(map(str, change(bits(j)))), 2): j for j in range(size)}
    if len(where) != size:
        raise ChemError("a gate must send different inputs to different outputs")
    return _gate([[int(where[r] == c) for c in range(size)] for r in range(size)])


def controlled_not(qubits, control, target):
    """Flip the target qubit if the control is 1."""
    return reversible(
        qubits,
        lambda b: tuple(x ^ (b[control] if k == target else 0) for k, x in enumerate(b)),
    )


def proportional(first, second):
    """Whether two states are the same state: one is the other times a nonzero number."""
    a, b = entries(first), entries(second)

    def nothing(x):
        return agrees(x.re, 0) and agrees(x.im, 0)

    crossed = all(nothing(a[i] * b[j] - a[j] * b[i]) for i in range(len(a)) for j in range(i))
    return crossed and not all(nothing(x) for x in a) and not all(nothing(x) for x in b)


def fidelity(first, second):
    """How much two states are alike: 1 if they are the same state, 0 if they never overlap."""
    ((found,),) = (first.dagger @ second).rows
    both = [(x.dagger @ x).rows[0][0].re for x in (first, second)]
    return found.probability / (both[0] * both[1])


def _scale(gate):
    return (gate @ gate.dagger).rows[0][0]


@law
def unitary_up_to_scale(gate):
    """A gate keeps the chances adding up: it times its dagger is a positive number times 1.

    The matrix must be square. A tall or wide matrix can pass the product test and still lose
    or invent states, as [[1, 0]] does.
    """
    if gate.shape[0] != gate.shape[1]:
        return False
    scale = _scale(gate)
    one = _matrices.identity(gate.shape[0])
    return scale.im == 0 and scale.re > 0 and _matrices.same(gate @ gate.dagger, one * scale)


# Two qubits in an entangled pair: the first Hadamard and a controlled-not on |00>.
bell = controlled_not(2, 0, 1) @ on(hadamard_scaled, 2, 0) @ basis(0, 0)


@law
def entangled(pair):
    """Two qubits are entangled if a00 a11 differs from a01 a10, so no state of each gives them."""
    a = entries(pair)
    gap = a[0] * a[3] - a[1] * a[2]
    return not (agrees(gap.re, 0) and agrees(gap.im, 0))


# Teleportation: Alice holds the state and one half of a pair, Bob the other half.
def teleport(psi):
    """Each result that Alice may find, as (her two bits, its chance, Bob's state with no fix,
    Bob's state after the fix those bits ask for)."""
    mixed = on(hadamard_scaled, 3, 0) @ controlled_not(3, 0, 1) @ _matrices.together(psi, bell)
    a, total, results = entries(mixed), sum(x.probability for x in entries(mixed)), []
    for m0 in (0, 1):
        for m1 in (0, 1):
            k = 4 * m0 + 2 * m1
            bob = state(a[k], a[k + 1])
            fixed = flip @ bob if m1 else bob
            fixed = sign @ fixed if m0 else fixed
            chance = (a[k].probability + a[k + 1].probability) / total
            results.append((m0, m1, chance, bob, fixed))
    return results


# Linearity forbids copies: a gate that copies |0> and |1> turns |0>+|1> into an entangled pair.
_plus = state(1, 1)
_cnot = controlled_not(2, 0, 1)
_phase_on_both = _gate([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]])
_other_copier = _cnot @ _phase_on_both


def clones(gate, psi):
    """Whether the gate turns `psi` and a fresh |0> into two copies of `psi`."""
    return proportional(gate @ _matrices.together(psi, state(1, 0)), _matrices.together(psi, psi))


def _copies_zero_and_one(gate):
    """The gate copies both basis states, 0 and 1, correctly."""
    return clones(gate, state(1, 0)) and clones(gate, state(0, 1))


@law(when=_copies_zero_and_one)
def no_cloning(gate):
    """No gate that copies |0> and |1> also copies |0>+|1>, because gates are linear."""
    return not clones(gate, _plus)


# Deutsch-Jozsa: one use of an oracle, on two input bits, tells constant from balanced.
def deutsch_jozsa(table):
    """The chance that all inputs read 0, for an oracle f(x) = table[2 x0 + x1] on two bits."""
    oracle = reversible(3, lambda b: (b[0], b[1], b[2] ^ table[2 * b[0] + b[1]]))
    everything = _matrices.together(
        hadamard_scaled, _matrices.together(hadamard_scaled, hadamard_scaled)
    )
    out = (
        on(hadamard_scaled, 3, 0) @ on(hadamard_scaled, 3, 1) @ oracle @ everything @ basis(0, 0, 1)
    )
    both_zero = chances(out)
    return both_zero[0] + both_zero[1]


# Grover: amplitudes of N items, all real. The oracle flips the sign of the wanted one, and the
# diffusion step turns each amplitude into twice the mean minus itself.
def diffusion(size):
    """Twice the projector on the equal state, minus 1: 2 / size, less 1 on the diagonal."""
    return _gate([[exact(2) / size - int(r == c) for c in range(size)] for r in range(size)])


def _search_by_amplitudes(size, steps):
    """Start with equal amplitudes, then flip the wanted item's sign and diffuse, `steps` times."""
    oracle = _gate(
        [[(-1 if r == 0 else 1) * int(r == c) for c in range(size)] for r in range(size)]
    )
    found = state(*[1] * size)
    for _ in range(steps):
        found = diffusion(size) @ (oracle @ found)
    return chances(found)[0]


def _chebyshev(order, x):
    last, now = exact(1), x
    for _ in range(order - 1):
        last, now = now, 2 * x * now - last
    return now if order else last


@reduction(
    of=_search_by_amplitudes, tried=[(4, 1), (8, 2), (16, 3), (8, 4)], within=exact("1/1000000")
)
def search_chance(size, steps):
    """The wanted item is found with chance (1 - T(2 steps + 1)(1 - 2 / size)) / 2.

    T is the Chebyshev polynomial. This is sin^2((2 steps + 1) theta) with sin^2 theta = 1 / size.
    """
    return (1 - _chebyshev(2 * steps + 1, 1 - exact(2) / size)) / 2


# Three copies against a bit flip.
def encode(psi):
    """Spread a state over three qubits: a|0> + b|1> becomes a|000> + b|111>."""
    return controlled_not(3, 0, 2) @ controlled_not(3, 0, 1) @ _matrices.together(psi, basis(0, 0))


def flipped(three, which):
    """The three qubits after a bit flip on each qubit named in `which`."""
    for k in which:
        three = on(flip, 3, k) @ three
    return three


def syndrome(three):
    """Whether qubit 0 differs from qubit 1, and qubit 1 from qubit 2, without disturbing it."""
    seen = {
        (k >> 2 ^ k >> 1 & 1, k >> 1 & 1 ^ k & 1)
        for k, a in enumerate(entries(three))
        if not (agrees(a.re, 0) and agrees(a.im, 0))
    }
    if len(seen) != 1:
        raise ChemError("the state is not one that three copies can mend")
    return seen.pop()


def mend(three):
    """Flip back the qubit that the syndrome points to."""
    wrong = {(1, 0): 0, (1, 1): 1, (0, 1): 2}.get(syndrome(three))
    return three if wrong is None else on(flip, 3, wrong) @ three


def recover(three):
    """Mend the three qubits, then undo the encoding. Gives the state of one qubit."""
    a = entries(controlled_not(3, 0, 2) @ controlled_not(3, 0, 1) @ mend(three))
    return state(sum(a[0:4]), sum(a[4:8]))


def _below_one_flip(psi, which):
    """At most one of the three qubits is flipped."""
    return len(which) <= 1


@law(when=_below_one_flip)
def three_copies_mend(psi, which):
    """Three copies and a vote restore the state exactly if at most one qubit flipped."""
    return proportional(recover(flipped(encode(psi), which)), psi)


def _fail_chance_by_patterns(p):
    """Flip each qubit with chance p in all eight ways, mend, and add up the failures."""
    psi, total = state(3, 4 * _i), exact(0)
    for k in range(8):
        which = [q for q in range(3) if k >> q & 1]
        if not proportional(recover(flipped(encode(psi), which)), psi):
            total += p ** len(which) * (1 - p) ** (3 - len(which))
    return total


@reduction(
    of=_fail_chance_by_patterns,
    tried=[exact("1/10"), exact("1/4"), exact("3/4")],
    within=exact("1/1000000"),
)
def coded_failure(p):
    """Three copies fail when two or three qubits flip, with chance 3 p^2 (1 - p) + p^3."""
    return sum(_comb(3, w) * p**w * (1 - p) ** (3 - w) for w in (2, 3))


def _p_below_half(coded, p):
    """A qubit flips with a chance below one half."""
    return p < exact("1/2")


@law(when=_p_below_half)
def copies_help(coded, p):
    """The coded chance of failure is smaller than that of a single qubit."""
    return coded < p


# BB84: a bit in the Z or the X basis, read by Bob in the Z or X basis. Eve reads and resends.
def _prepare(bit, basis_x):
    one = flip @ basis(0) if bit else basis(0)
    return hadamard_scaled @ one if basis_x else one


def _read(psi, basis_x):
    return chances(hadamard_scaled @ psi if basis_x else psi)


def _error_on_the_sifted_key(share):
    """Send every bit and basis. Eve reads a share of the qubits in a random basis, and resends."""
    wrong = exact(0)
    for bit in (0, 1):
        for basis_x in (0, 1):
            sent = _prepare(bit, basis_x)
            wrong += (1 - share) * _read(sent, basis_x)[1 - bit]
            for eve in (0, 1):
                for found, seen in enumerate(_read(sent, eve)):
                    wrong += share * seen / 2 * _read(_prepare(found, eve), basis_x)[1 - bit]
    return wrong / 4


def _a_share(share):
    """The share of qubits that Eve reads is between 0 and 1."""
    return 0 <= share <= 1


@reduction(
    of=_error_on_the_sifted_key,
    when=_a_share,
    tried=[exact("1/3"), exact("1/2"), exact(1)],
    within=exact("1/1000000"),
)
def error_rate(share):
    """Eve reads a share of the qubits, so a quarter of that share of the sifted key is wrong."""
    return share / 4


def key_rate(error):
    """The least share of the sifted key left secret per bit, 1 - 2 H(error) (Shor and Preskill)."""

    def h(x):
        return -(x * log(x) + (1 - x) * log(1 - x)) / log(2)

    return 1 - 2 * h(error)


# Dense coding: two bits ride on one qubit that Alice sends, because Bob already holds the other.
def dense_coding(first, second):
    """Alice flips and signs her half of the pair by her two bits, and Bob decodes them."""
    sent = bell
    if second:
        sent = on(flip, 2, 0) @ sent
    if first:
        sent = on(sign, 2, 0) @ sent
    decoded = on(hadamard_scaled, 2, 0) @ controlled_not(2, 0, 1) @ sent
    seen = chances(decoded)
    k = seen.index(max(seen))
    return (k >> 1, k & 1), seen[k]


_states = [state(1, 0), state(3, 4 * _i), state(1, 2), state(1 + _i, 2), state(5, -12), state(0, 1)]


@theorem
def gates_are_unitary_and_the_hadamard_is_root_two_short():
    exact_ones = [flip, sign, _matrices.pauli_y, _cnot, controlled_not(3, 0, 2), phase_quarter]
    return (
        all(_matrices.unitary(g) for g in exact_ones)
        and unitary_up_to_scale(hadamard_scaled)
        and _scale(hadamard_scaled).re == 2
        and not unitary_up_to_scale(_gate([[1, 1], [0, 1]]))
        and not unitary_up_to_scale(_gate([[1, 1], [1, 1]]))
        and not unitary_up_to_scale(_gate([[1, 0]]))
        and not unitary_up_to_scale(_gate([[1, 0, 0], [0, 1, 0]]))
        and not unitary_up_to_scale(_gate([[0, 0], [0, 0]]))
    )


@theorem
def a_hadamard_makes_a_spin_that_points_sideways():
    mine = chances(hadamard_scaled @ basis(0))
    both = _spin.measure(_spin.up, pi / 2)
    return agrees(mine[0], both["up"]) and agrees(mine[1], both["down"]) and mine[0] == exact("1/2")


@theorem
def hadamard_and_controlled_not_make_an_entangled_pair():
    return (
        chances(bell) == [exact("1/2"), 0, 0, exact("1/2")]
        and entangled(bell)
        and not entangled(basis(0, 1))
        and not entangled(_matrices.together(hadamard_scaled @ basis(0), basis(1)))
    )


@theorem
def a_measured_pair_finds_both_qubits_alike():
    """Measuring both qubits of the pair finds 00 or 11, each half the time."""
    superposed = _superposition.normalized({"00": amplitude(1), "11": amplitude(1)})
    return all(
        agrees(_superposition.chances(superposed)[k], c)
        for k, c in (("00", exact("1/2")), ("11", exact("1/2")))
    )


@theorem
def teleportation_works_for_every_state_and_every_outcome():
    for psi in _states:
        for _m0, _m1, chance, _bob, fixed in teleport(psi):
            same = _superposition.overlap(
                _superposition.normalized({0: entries(fixed)[0], 1: entries(fixed)[1]}),
                _superposition.normalized({0: entries(psi)[0], 1: entries(psi)[1]}),
            )
            if (
                chance != exact("1/4")
                or not proportional(fixed, psi)
                or not agrees(same.probability, 1)
            ):
                return False
    return True


@theorem
def without_the_fix_bob_holds_the_wrong_state():
    psi = state(3, 4 * _i)
    flipped_ones = [
        proportional(bob, psi) for m0, m1, chance, bob, fixed in teleport(psi) if m0 or m1
    ]
    return not any(flipped_ones) and len(flipped_ones) == 3


@theorem
def a_copying_gate_for_zero_and_one_cannot_copy_the_sum():
    return (
        clones(_cnot, state(1, 0))
        and clones(_cnot, state(0, 1))
        and not clones(_cnot, _plus)
        and entangled(_cnot @ _matrices.together(_plus, state(1, 0)))
        and no_cloning(_cnot)
        and no_cloning(_other_copier)
        and not no_cloning.applies(reversible(2, lambda b: b))
    )


@theorem
def deutsch_jozsa_tells_constant_from_balanced_in_one_use():
    constant = balanced = other = 0
    for k in range(16):
        table = [k >> j & 1 for j in range(4)]
        chance = deutsch_jozsa(table)
        if len(set(table)) == 1:
            constant += chance == 1
        elif sum(table) == 2:
            balanced += chance == 0
        else:
            other += 0 < chance < 1
    return (constant, balanced, other) == (2, 6, 8)


@theorem
def one_search_step_in_four_items_finds_it_surely():
    return (
        _search_by_amplitudes(4, 1) == 1
        and search_chance(4, 1) == 1
        and search_chance(4, 0) == exact("1/4")
    )


@theorem
def too_many_steps_carry_the_search_past_the_item():
    return (
        search_chance(4, 2) == exact("1/4")
        and search_chance(8, 2) == exact("121/128")
        and search_chance(8, 4) < search_chance(8, 2)
    )


@theorem
def the_search_formula_matches_the_simulation_exactly():
    return (
        search_chance.gap(8, 2) == 0
        and search_chance(16, 3) != exact("1/16")
        and search_chance(16, 3) > exact("0.9")
    )


@theorem
def three_copies_mend_one_flip_but_not_two():
    psi = state(3, 4 * _i)
    return (
        all(three_copies_mend(psi, [q]) for q in range(3))
        and three_copies_mend(psi, [])
        and all(proportional(mend(flipped(encode(psi), [q])), encode(psi)) for q in range(3))
        and not three_copies_mend.applies(psi, [0, 1])
        and not proportional(recover(flipped(encode(psi), [0, 1])), psi)
        and proportional(recover(flipped(encode(psi), [0, 1])), flip @ psi)
    )


@theorem
def three_copies_fail_less_below_one_half_and_more_above():
    return (
        coded_failure(exact("1/10")) == exact("28/1000")
        and copies_help(coded_failure(exact("1/10")), exact("1/10"))
        and not copies_help.applies(coded_failure(exact("3/4")), exact("3/4"))
        and not copies_help.applies(coded_failure(exact("5/8")), exact("5/8"))
        and coded_failure(exact("5/8")) > exact("5/8")
        and coded_failure(exact("3/4")) > exact("3/4")
    )


@theorem
def an_eavesdropper_who_reads_every_qubit_makes_a_quarter_wrong():
    return (
        error_rate(1) == exact("1/4")
        and _error_on_the_sifted_key(exact(1)) == exact("1/4")
        and error_rate(0) == 0
        and error_rate(exact("1/2")) == exact("1/8")
        and not error_rate.applies(2)
    )


@theorem
def eavesdropping_is_seen_below_the_published_limit_only_if_it_is_rare():
    """Shor and Preskill: a key can be made while errors are under 11%, so Eve may read under 44%.

    Their rate 1 - 2 H(error) is 0 at 11% (arXiv quant-ph/0003004). Reading all qubits gives 25%."""
    return (
        key_rate(exact("0.109")) > 0
        and key_rate(exact("0.111")) < 0
        and key_rate(error_rate(exact("43/100"))) > 0
        and key_rate(error_rate(exact("45/100"))) < 0
        and key_rate(error_rate(1)) < 0
    )


@theorem
def dense_coding_sends_two_bits_in_one_qubit():
    found = {dense_coding(a, b) for a in (0, 1) for b in (0, 1)}
    return found == {((a, b), 1) for a in (0, 1) for b in (0, 1)}


# Measured. Teleportation of photon polarisation, first done by Bouwmeester and others in 1997:
# fidelity 0.80 +- 0.05 (arXiv quant-ph/9910043, abstract, "as high as 0.80 +- 0.05"), against 2/3
# for the best measure-and-resend. 0.80 is only 2.7 standard deviations above 2/3, so the bound of
# three deviations cannot separate them, and no theorem here says that it does.
_teleport_fidelity = measured("0.80(5)", "Bouwmeester et al., quant-ph/9910043: 0.80 +- 0.05")
# Dense coding with all four Bell states told apart, using photons entangled in two ways:
# channel capacity 1.630(6) bits (Barreiro et al., arXiv 1009.5128, "CC = 1.630(6) bits").
_dense_capacity = measured("1.630(6)", "Barreiro et al., arXiv 1009.5128: 1.630(6) bits")


@theorem
def teleportation_beats_measuring_in_theory_and_falls_short_in_the_lab():
    poles = [state(1, 0), state(0, 1), state(1, 1), state(1, -1), state(1, _i), state(1, -_i)]
    # Measure along z and resend what was found: the fidelity is the chance of the state found.
    classical = sum(sum(c * c for c in chances(psi)) for psi in poles) / 6
    quantum = sum(fidelity(f, psi) for psi in poles for *_, f in teleport(psi)) / 4 / 6
    return classical == exact("2/3") and quantum == 1 and _teleport_fidelity < 1


@theorem
def measured_dense_coding_beats_a_classical_bit_and_the_linear_optics_limit():
    return (
        _dense_capacity > 1
        and _dense_capacity > log(3) / log(2)
        and _dense_capacity < log(4) / log(2)
        and agrees(log(len({dense_coding(a, b)[0] for a in (0, 1) for b in (0, 1)})) / log(2), 2)
    )
