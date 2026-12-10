"""Many qubits described by a short table instead of by every amplitude.

A state may be fixed by what surely comes out if products of Pauli matrices are measured, such as
"both alike" for a pair. One such check for each qubit is enough. Hadamard gates, quarter turns, and
controlled flips turn each check into another one, so a circuit of these can be followed for hundreds
of qubits (Gottesman, Knill). An eighth of a turn cannot, and that is where a quantum computer may
be faster than this.

A product of Pauli matrices is written as a word, such as "XZI" or "-YY", with one letter for each
qubit.
"""

from chemlean import *

_entanglement = use("entanglement")
_m = use("matrices")
_q = use("qubits")
_simulation = use("simulation")
_superposition = use("superposition")


class Pauli:
    """A product of Pauli matrices: i^power X^x Z^z, with one bit of x and z for each qubit.

    The bits of all qubits are kept in one whole number each, so that hundreds cost little.
    """

    def __init__(self, count, x, z, power=0):
        """Keep the bits, and the power of i below 4."""
        self.count, self.x, self.z, self.power = count, x, z, power % 4

    def __matmul__(self, other):
        """The product. Moving a Z past an X on the same qubit reverses the sign."""
        if self.count != other.count:
            raise ChemError("these are about different numbers of qubits")
        passed = 2 * (self.z & other.x).bit_count()
        return Pauli(
            self.count, self.x ^ other.x, self.z ^ other.z, self.power + other.power + passed
        )

    def commutes_with(self, other):
        """Whether both can be measured together. Two of them commute, or else the sign turns."""
        return not ((self.x & other.z).bit_count() + (self.z & other.x).bit_count()) % 2

    @property
    def word(self):
        """The product in letters, such as "-XIZ"."""
        both = self.x & self.z  # Y is i X Z, so each Y takes one power of i.
        sign = (self.power - both.bit_count()) % 4
        letters = "".join(
            "IXZY"[(self.x >> k & 1) + 2 * (self.z >> k & 1)] for k in range(self.count)
        )
        return ("", "i", "-", "-i")[sign] + letters

    @property
    def weight(self):
        """How many qubits it touches."""
        return (self.x | self.z).bit_count()

    @property
    def is_real(self):
        """Whether it can be measured: it equals its own dagger, so its sign is 1 or -1."""
        return not (self.power - (self.x & self.z).bit_count()) % 2


def pauli(word):
    """Read a product of Pauli matrices, such as "XZI" or "-YY". The first letter is qubit 0."""
    letters = word.removeprefix("-")
    if not letters or not set(letters) <= set("IXYZ"):
        raise ChemError(f"write a product with the letters I, X, Y, and Z, as in '-XZI', not {word!r}")
    x = sum(1 << k for k, letter in enumerate(letters) if letter in "XY")
    z = sum(1 << k for k, letter in enumerate(letters) if letter in "ZY")
    return Pauli(len(letters), x, z, letters.count("Y") + 2 * word.startswith("-"))


def single(letter, place, count):
    """One Pauli matrix on one of so many qubits."""
    if not 0 <= place < count:
        raise ChemError(f"there is no qubit {place} among {count}")
    return pauli("I" * place + letter + "I" * (count - place - 1))


def start(count):
    """The checks of so many qubits that are all 0: Z is surely 1 on each."""
    if count < 1:
        raise ChemError("a table is about at least one qubit")
    return tuple(single("Z", k, count) for k in range(count))


def apply(table, name, *places):
    """The checks after a gate: 'hadamard', 'quarter', 'flip', 'sign_flip', or 'controlled_not'.

    What was surely the result of a check P is afterwards that of G P G-dagger.
    """
    count_ = table[0].count
    if not all(0 <= place < count_ for place in places) or len(set(places)) != len(places):
        raise ChemError(f"gate '{name}' cannot act on qubits {places}, of {count_}")
    if name not in _CHANGES:
        known = ", ".join(_CHANGES)
        raise ChemError(f"a table can follow {known}, and not '{name}'; use `qubits` for others")
    needed = 2 if name == "controlled_not" else 1
    if len(places) != needed:
        raise ChemError(f"gate '{name}' acts on {needed} qubits, not {len(places)}")
    return tuple(_CHANGES[name](check, *places) for check in table)


def _hadamard(check, q):
    x, z = check.x >> q & 1, check.z >> q & 1
    swapped = (x ^ z) << q
    # X Z becomes Z X, which is -X Z.
    return Pauli(check.count, check.x ^ swapped, check.z ^ swapped, check.power + 2 * x * z)


def _quarter(check, q):
    x = check.x >> q & 1  # X becomes Y = i X Z, and Z stays.
    return Pauli(check.count, check.x, check.z ^ x << q, check.power + x)


def _flip(check, q):
    return Pauli(check.count, check.x, check.z, check.power + 2 * (check.z >> q & 1))


def _sign_flip(check, q):
    return Pauli(check.count, check.x, check.z, check.power + 2 * (check.x >> q & 1))


def _controlled_not(check, control, target):
    x = check.x ^ (check.x >> control & 1) << target
    z = check.z ^ (check.z >> target & 1) << control
    return Pauli(check.count, x, z, check.power)


_CHANGES = {
    "hadamard": _hadamard,
    "quarter": _quarter,
    "flip": _flip,
    "sign_flip": _sign_flip,
    "controlled_not": _controlled_not,
}


def run(table, *steps):
    """The checks after a circuit, given as steps such as ("hadamard", 0)."""
    for name, *places in steps:
        table = apply(table, name, *places)
    return table


def product_of(checks, wanted):
    """The product of some of these checks that has the letters of `wanted`, or None.

    Its sign may differ. The checks must commute with each other, so their order does not matter.
    """
    left = Pauli(wanted.count, 0, 0)
    rows = list(checks)
    missing_x, missing_z = wanted.x, wanted.z
    for part in ("x", "z"):
        for k in range(wanted.count):
            bit = 1 << k
            row = next((r for r in rows if getattr(r, part) & bit), None)
            if row is None:
                continue
            rows = [r @ row if getattr(r, part) & bit else r for r in rows if r is not row]
            if (missing_x if part == "x" else missing_z) & bit:
                left = left @ row
                missing_x, missing_z = missing_x ^ row.x, missing_z ^ row.z
    return None if missing_x or missing_z else left


def measure(table, check):
    """Measure a product: for each result, 1 or -1, its chance and the checks that hold afterwards."""
    if not check.is_real:
        raise ChemError(f"{check.word} cannot be measured: its results would not be real")
    against = [k for k, one in enumerate(table) if not one.commutes_with(check)]
    if not against:
        found = product_of(table, check)
        if found is None:
            raise ChemError("these checks do not fix a state: one is needed for each qubit")
        return {1 if found.power == check.power else -1: (exact(1), table)}
    first = table[against[0]]
    after = [one @ first if k in against else one for k, one in enumerate(table)]
    results = {}
    for result in (1, -1):
        after[against[0]] = Pauli(check.count, check.x, check.z, check.power + 1 - result)
        results[result] = exact("1/2"), tuple(after)
    return results


def chances(table, *places):
    """The chance of each outcome of measuring these qubits, one after another."""
    found = {(): (exact(1), table)}
    for place in places:
        found = {
            (*bits, int(result < 0)): (chance * next_, after)
            for bits, (chance, now) in found.items()
            for result, (next_, after) in measure(now, single("Z", place, now[0].count)).items()
        }
    return {bits: chance for bits, (chance, _) in found.items()}


def done_to(state, check):
    """A product of Pauli matrices applied to a full state, as `qubits` writes it."""
    found = {}
    for bits, size in state.items():
        signs = sum(bit for k, bit in enumerate(bits) if check.z >> k & 1)
        after = tuple(bit ^ (check.x >> k & 1) for k, bit in enumerate(bits))
        found[after] = size * turn(exact(check.power) / 4 + exact(signs) / 2)
    return found


@law
def describes(table, state):
    """Every check of the table surely gives 1 in this state.

    With a check for each qubit, none of which follows from the others, no other state passes.
    """
    return all(done_to(state, check) == state for check in table)


_AS_GATES = {
    "hadamard": _q.hadamard,
    "quarter": _q.quarter,
    "flip": _q.flip,
    "sign_flip": _q.sign_flip,
    "controlled_not": _q.controlled_not,
}


def _any_circuit(dice, count, length):
    """A circuit of gates that a table can follow, at random."""
    steps = []
    for _ in range(length):
        name = tuple(_CHANGES)[dice.below(len(_CHANGES))]
        first = dice.below(count)
        other = (first + 1 + dice.below(count - 1)) % count
        steps.append((name, first, other) if name == "controlled_not" else (name, first))
    return steps
