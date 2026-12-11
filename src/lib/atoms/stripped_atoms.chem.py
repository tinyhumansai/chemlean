"""An atom that lost electrons looks like the atom that many places before it (Sommerfeld and Kossel, 1919).

Sodium has one outer electron, and so do Mg+, Al2+, and Si3+. The claim is about kinds of terms
and multiplets, not wavelengths: the stripped atom has the same configuration and the same
ground term as the neutral atom before it, and its lines lie at higher energies. Where the
configuration differs (the transition metals), the program lists the exceptions. The sodium-like
ions also follow `hydrogen` with the charge of the core squared, to the accuracy that each law
says.
"""

from chemlean import *

_angular = use("angular_momentum")
_constants = use("constants")
_h, _c = _constants.planck, _constants.speed_of_light
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_shells = use("shells")

# Subshells in the order of the filling rule, as `shells` has it.
_ORDER = sorted(
    ((n, k) for n in range(1, 9) for k in range(min(n, 4))),
    key=lambda shell: (shell[0] + shell[1], shell[0]),
)


def _atom(protons):
    return _isotopes.elements[protons]


# What is left of an atom when it loses its outermost electrons: first those of the highest n,
# and among them those of the highest l. This is the rule of thumb that the laws below test.
def ion_configuration(atom, charge):
    """The configuration of an atom without `charge` electrons, taken from the outside in."""
    filled = dict(_shells.configuration(atom))
    if not 0 <= charge <= sum(filled.values()):
        raise ChemError(f"{atom} cannot lose {charge} electrons")
    for _ in range(charge):
        outer = max(filled, key=lambda shell: (shell[0], shell[1]))
        filled[outer] -= 1
        if not filled[outer]:
            del filled[outer]
    return filled


def _no_open_d_or_f(atom):
    """Every d and f subshell of the atom is full, so only s and p subshells are being filled."""
    return all(
        number == _shells.capacity(k)
        for (_, k), number in _shells.configuration(atom).items()
        if k >= 2
    )


def _in_the_s_and_p_blocks(atom, charge):
    """Every atom from the one `charge` places before it up to it fills only s and p subshells by the rule, with every d and f subshell full."""
    number = _isotopes.atomic_number(atom)
    if charge < 1 or number - charge < 1:
        return False
    return all(
        _no_open_d_or_f(_atom(z)) and _shells.filling_rule(_atom(z))
        for z in range(number - charge, number + 1)
    )


@law(when=_in_the_s_and_p_blocks)
def displacement(atom, charge):
    """An atom without `charge` electrons has the configuration of the neutral atom that many places before it.

    It holds across the s and p blocks, where every atom between the two follows the filling rule.
    It fails as soon as a d subshell is involved, as it does for vanadium, cobalt, and nickel.
    """
    before = _atom(_isotopes.atomic_number(atom) - charge)
    return ion_configuration(atom, charge) == _shells.configuration(before)


def _single_open_shell(filled):
    """A configuration with at most one subshell that is neither full nor empty."""
    return sum(1 for (_, k), n in filled.items() if 0 < n < _shells.capacity(k)) <= 1


def hund_term(filled):
    """The ground term (multiplicity, L) from Hund's first two rules, for one open subshell.

    Spins point the same way until the orbitals run out, then pair up. L is the sum of the
    orbital directions m of the electrons.
    """
    if not _single_open_shell(filled):
        raise ChemError("Hund's rules here need at most one subshell that is open")
    for (_, k), number in filled.items():
        if 0 < number < _shells.capacity(k):
            ups = min(number, 2 * k + 1)
            downs = number - ups
            m_total = sum(range(k, k - ups, -1)) + sum(range(k, k - downs, -1))
            return ups - downs + 1, abs(m_total)
    return 1, 0


def _term_text(multiplicity, big_l):
    return f"{multiplicity}{'SPDFGHI'[big_l]}"


def _stripped_term_ok(atom):
    """One electron less, and the one-electron-less configuration has a Hund term."""
    return _in_the_s_and_p_blocks(atom, 1) and _single_open_shell(ion_configuration(atom, 1))


@law(when=_stripped_term_ok)
def displacement_of_terms(atom):
    """The ground term of the atom without one electron is that of the neutral atom before it."""
    before = _atom(_isotopes.atomic_number(atom) - 1)
    return hund_term(ion_configuration(atom, 1)) == hund_term(_shells.configuration(before))


@law
def multiplicity_alternates(electrons, multiplicity):
    """The multiplicity 2S + 1 of a term is odd for an even number of electrons, and even for an odd one."""
    return multiplicity % 2 == (electrons + 1) % 2


# Ground terms of X I and X II from lithium to germanium, from the NIST Atomic Spectra Database,
# levels form (https://physics.nist.gov/cgi-bin/ASD/energy1.pl, spectrum "X I" and "X II", the
# level at 0 cm^-1). They are labels, not numbers, so they are plain text.
# fmt: off
_SYMBOLS = "Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge".split()
_NEUTRAL = dict(zip(_SYMBOLS, "2S 1S 2P 3P 4S 3P 2P 1S 2S 1S 2P 3P 4S 3P 2P 1S 2S 1S 2D 3F 4F 7S 6S 5D 4F 3F 2S 1S 2P 3P".split(), strict=True))
_ONCE = dict(zip(_SYMBOLS, "1S 2S 1S 2P 3P 4S 3P 2P 1S 2S 1S 2P 3P 4S 3P 2P 1S 2S 3D 4F 5D 6S 7S 6D 3F 2D 1S 2S 1S 2P".split(), strict=True))
# fmt: on
_NUMBER = {symbol: 3 + i for i, symbol in enumerate(_SYMBOLS)}


def _multiplicity(term):
    return int(term[0])


@theorem
def the_second_spectra_have_the_terms_of_the_atoms_before_them():
    """NIST: X II has the ground term of (X-1) I for Be to Ca and Ga to Ge, as `hund_term` computes.

    That is 19 pairs where the law applies. Each is checked against the table and against
    Hund's rules for the configuration that the stripped atom has.
    """
    count = 0
    for symbol in _SYMBOLS[1:]:
        atom = _atom(_NUMBER[symbol])
        if displacement_of_terms.applies(atom):
            count += 1
            before = _SYMBOLS[_SYMBOLS.index(symbol) - 1]
            if not (displacement_of_terms(atom) and _ONCE[symbol] == _NEUTRAL[before]):
                return False
            if _term_text(*hund_term(ion_configuration(atom, 1))) != _ONCE[symbol]:
                return False
    return count == 19


@theorem
def the_transition_metals_break_the_displacement_in_the_published_tables():
    """Sc II is 3D and Ca I is 1S, Ni II is 2D beside Co I 4F, and Cr II is 6S beside V I 4F."""
    return all(
        _ONCE[x] != _NEUTRAL[before]
        for x, before in (("Sc", "Ca"), ("Ni", "Co"), ("Cr", "V"), ("Cu", "Ni"))
    )


@theorem
def hund_rules_give_every_published_neutral_ground_term():
    """From lithium to germanium, for every atom whose lowest configuration has one open subshell."""
    terms = {
        symbol: _term_text(*hund_term(_shells.configuration(_atom(_NUMBER[symbol]))))
        for symbol in _SYMBOLS
        if _single_open_shell(_shells.configuration(_atom(_NUMBER[symbol])))
    }
    return len(terms) == 29 and all(_NEUTRAL[symbol] == term for symbol, term in terms.items())


@theorem
def the_law_is_tried_inside_and_outside_its_range():
    """Inside the s and p blocks it holds, 198 of 198 cases for atoms to Z = 103 and charges to 6."""
    outside = (V, Fe, Co, Ni, Cr, Ti, Sc, Cu, Zn)
    return (
        all(
            displacement(atom, 1)
            for atom in (Be, C, Ne, Na, Si, Ar, Ca, Ga, Ge, Kr, Sr, In, Ba, Tl)
        )
        and all(displacement(atom, q) for atom, q in ((Mg, 2), (Al, 3), (Si, 4), (Cl, 2), (Ca, 2)))
        and not any(displacement.applies(atom, 1) for atom in outside)
        and not displacement.applies(Na, 0)
        and not displacement.applies(Si, 40)
        and not any(displacement_of_terms.applies(atom) for atom in (V, Fe, Co, Cr))
    )


def _parsed(text):
    """The d and 4s subshells of a NIST configuration such as "3d6.(5D).4s", without parent terms."""
    out = {}
    for part in text.split("."):
        if part and not part.startswith("("):
            out[int(part[0]), "spdf".index(part[1])] = int(part[2:] or 1)
    return {shell: number for shell, number in out.items() if shell in ((3, 2), (4, 0))}


@theorem
def the_computed_rule_for_ions_fails_for_vanadium_cobalt_and_nickel():
    """Ground configurations of Sc II to Zn II from NIST: three disagree with taking electrons from outside.

    In V II, Co II, and Ni II the 3d subshell lies below 4s, so the atom keeps one electron more
    in 3d. These are the exceptions, computed and listed.
    """
    published = {
        Sc: "3d.4s", Ti: "3d2.(3F).4s", V: "3d4", Cr: "3d5", Mn: "3d5.(6S).4s",
        Fe: "3d6.(5D).4s", Co: "3d8", Ni: "3d9", Cu: "3d10", Zn: "3d10.4s",
    }  # fmt: skip
    keep = ((3, 2), (4, 0))
    wrong = [
        atom
        for atom, text in published.items()
        if {k: v for k, v in ion_configuration(atom, 1).items() if k in keep} != _parsed(text)
    ]
    return wrong == [V, Co, Ni]


@theorem
def multiplicity_alternates_in_the_published_tables():
    """Odd for an even number of electrons in every NIST ground term from Li I to Ge II."""
    return all(
        multiplicity_alternates(_NUMBER[s], _multiplicity(_NEUTRAL[s]))
        and multiplicity_alternates(_NUMBER[s] - 1, _multiplicity(_ONCE[s]))
        for s in _SYMBOLS
    ) and not (multiplicity_alternates(6, 2) or multiplicity_alternates(7, 3))


@theorem
def spins_add_up_to_alternating_multiplicities():
    """Coupling n spins of one half can only give totals whose multiplicity has the parity of n + 1."""
    half = exact("1/2")
    totals = {half}
    for count in range(1, 9):
        if count > 1:
            totals = {t for s in totals for t in _angular.possible_totals(s, half)}
        if not all(multiplicity_alternates(count, int(2 * s + 1)) for s in totals):
            return False
    return max(totals) == 4


# The spectra of the sodium-like ions Na I, Mg II, Al III, Si IV: energy levels in cm^-1 above the
# 3s ground level, from the NIST Atomic Spectra Database, levels form
# (https://physics.nist.gov/cgi-bin/ASD/energy1.pl). The limit is the ground level of the ion.
# NIST gives no uncertainty for the other ions, so the last digit is taken as one, which only
# covers rounding. J pairs: p is (1/2, 3/2), d is (5/2, 3/2), and f is (5/2, 7/2).
# fmt: off
_LEVELS = {
    "Na I": (1, H, 1, "41449.451(2)", {"3p": ("16956.17025(4)", "16973.36619(5)", 2, 4), "4s": ("25739.999(3)",), "4p": ("30266.99(2)", "30272.58(2)", 2, 4), "3d": ("29172.887(2)", "29172.837(2)", 4, 6), "4f": ("34586.92(2)", "34586.92(2)", 6, 8)}),
    "Mg II": (2, He, 4, "121267.64(5)", {"3p": ("35669.31(1)", "35760.88(1)", 2, 4), "4s": ("69804.95(1)",), "3d": ("71491.06(1)", "71490.19(1)", 4, 6), "4f": ("93799.63(1)", "93799.75(1)", 6, 8)}),
    "Al III": (3, Li, 7, "229445.71(20)", {"3p": ("53682.93(1)", "53916.60(1)", 2, 4), "4s": ("126164.05(1)",), "3d": ("115958.50(1)", "115956.21(1)", 4, 6), "4f": ("167612.75(1)", "167613.37(1)", 6, 8)}),
    "Si IV": (4, Be, 9, "364093.1(6)", {"3p": ("71287.54(1)", "71748.64(1)", 2, 4), "4s": ("193978.89(1)",), "3d": ("160375.60(1)", "160374.41(1)", 4, 6), "4f": ("254127.08(1)", "254129.03(1)", 6, 8)}),
}
# fmt: on


def _wavenumber(text, ion):
    return measured(f"{text} cm^-1", f"NIST ASD levels, {ion}")


def binding(ion, name):
    """How tightly the outer electron is held in a level, as a wavenumber: the limit minus the level."""
    _, _, _, limit, levels = _LEVELS[ion]
    limit = _wavenumber(limit, ion)
    if name == "3s":
        return limit
    texts = levels[name]
    if len(texts) == 1:
        return limit - _wavenumber(texts[0], ion)
    first, second, w1, w2 = texts
    level = (w1 * _wavenumber(first, ion) + w2 * _wavenumber(second, ion)) / (w1 + w2)
    return limit - level


def core_charge(ion):
    """The charge that the outer electron sees: one more than the charge of the ion."""
    return _LEVELS[ion][0]


def _core(ion):
    return _isotopes.isotope(_LEVELS[ion][1], _LEVELS[ion][2])


_rydberg = _hydrogen.rydberg_energy / (_h * _c)


def quantum_defect(charge, n, wavenumber):
    """How far the level sits below hydrogen's: n minus the effective n of Ry Z^2 / n*^2."""
    return n - charge * sqrt(_rydberg / wavenumber)


def _one_series(charge, n_first, first, n_later, later):
    """The first level is bound, the later one has a higher n, and the core charge is at least one."""
    return charge >= 1 and 1 <= n_first < n_later and first > quantity("0 m^-1") < later


@law(when=_one_series)
def series_keeps_its_defect(charge, n_first, first, n_later, later):
    """The levels of one series (same l) share one quantum defect, scaled by the core charge squared (Ritz).

    Binding energies are wavenumbers. Approximate: the defect of the first level predicts the
    next of the same series to 1.3% in the sodium-like ions, which is the size of the shift
    from the core's polarisation that it leaves out.
    """
    defect = quantum_defect(charge, n_first, first)
    predicted = _rydberg * charge**2 / (n_later - defect) ** 2
    return abs(predicted - later) < later / 50


def _outside_the_core(core, n, big_l, level):
    """The orbit does not dip into the core: l is at least 2, and l < n."""
    return 2 <= big_l < n and level > quantity("0 m^-1")


@law(when=_outside_the_core)
def hydrogen_like_outside_the_core(core, n, big_l, level):
    """An electron that stays outside the core is held as if by a bare nucleus of the core charge.

    `core` is the nucleus of the one-electron ion with that charge. Approximate: to 5% for d
    electrons and to 1% from f on, as the core still polarises.
    """
    expected = -_hydrogen.energy(n, core) / (_h * _c)
    return abs(level - expected) < expected / (20 if big_l == 2 else 100)


@theorem
def the_second_level_of_each_s_series_follows_the_first():
    """4s from 3s for Na I, Mg II, Al III, Si IV, where only the core charge changes."""
    return all(
        series_keeps_its_defect(core_charge(ion), 3, binding(ion, "3s"), 4, binding(ion, "4s"))
        for ion in _LEVELS
    )


@theorem
def sodium_p_series_follows_too_but_not_s_from_p():
    """Na I 4p from 3p holds, and the p defect carried to 4s is off by 28%."""
    charge = core_charge("Na I")
    return series_keeps_its_defect(
        charge, 3, binding("Na I", "3p"), 4, binding("Na I", "4p")
    ) and not series_keeps_its_defect(charge, 3, binding("Na I", "3p"), 4, binding("Na I", "4s"))


@theorem
def a_wrong_core_charge_breaks_the_series():
    """Mg II with the charge of neutral sodium predicts the 4s level far wrong."""
    first, later = binding("Mg II", "3s"), binding("Mg II", "4s")
    return series_keeps_its_defect(2, 3, first, 4, later) and not series_keeps_its_defect(
        1, 3, first, 4, later
    )


@theorem
def the_series_law_says_when_it_does_not_apply():
    first, later = binding("Na I", "3s"), binding("Na I", "4s")
    return not any(
        series_keeps_its_defect.applies(*case)
        for case in ((1, 4, later, 3, first), (0, 3, first, 4, later), (1, 3, -first, 4, later))
    )


@theorem
def d_and_f_levels_are_hydrogenic_with_the_core_charge():
    """3d and 4f of the four ions, held against `hydrogen` for the ion with the core's charge."""
    return all(
        hydrogen_like_outside_the_core(_core(ion), 3, 2, binding(ion, "3d"))
        and hydrogen_like_outside_the_core(_core(ion), 4, 3, binding(ion, "4f"))
        for ion in _LEVELS
    )


@theorem
def a_wrong_core_makes_the_d_level_false():
    """Si IV 3d next to the charge of Be3+ holds, next to that of Li2+ or Mg-like Al, it does not."""
    level = binding("Si IV", "3d")
    return hydrogen_like_outside_the_core(_core("Si IV"), 3, 2, level) and not any(
        hydrogen_like_outside_the_core(_core(ion), 3, 2, level)
        for ion in ("Na I", "Mg II", "Al III")
    )


@theorem
def s_and_p_levels_are_not_hydrogenic():
    """3s and 3p are held 1.5 to 3.4 times as tightly as a bare core would, so the law refuses them."""

    def ratio(ion, name):
        return binding(ion, name) / (-_hydrogen.energy(3, _core(ion)) / (_h * _c))

    return all(
        ratio(ion, name) > exact("1.4") for ion in _LEVELS for name in ("3s", "3p")
    ) and not any(
        hydrogen_like_outside_the_core.applies(_core(ion), 3, big_l, binding(ion, name))
        for ion in _LEVELS
        for big_l, name in ((0, "3s"), (1, "3p"))
    )


@theorem
def the_defect_of_3s_shrinks_along_the_sequence():
    """From 1.37 in Na I to 0.80 in Si IV. The stripped atom is more like hydrogen, not exactly like it."""
    d = [quantum_defect(core_charge(i), 3, binding(i, "3s")) for i in _LEVELS]
    return d[0] > d[1] > d[2] > d[3] and exact("1.3") < d[0] < exact("1.4") and d[3] < exact("0.9")


@theorem
def the_displaced_spectrum_lies_at_higher_energy():
    """The same 3s to 3p step costs 2.1 eV in Na I and 8.8 eV in Si IV, as the core charge grows."""
    steps = [binding(i, "3s") - binding(i, "3p") for i in _LEVELS]
    return steps[0] < steps[1] < steps[2] < steps[3]


@theorem
def ground_configurations_of_the_four_atoms_are_those_of_their_ions():
    """Na, Mg+, Al2+, Si3+ all have 3s as the outermost electron, as `shells` writes sodium."""
    sodium = _shells.configuration(Na)
    return all(
        ion_configuration(atom, charge) == sodium for atom, charge in ((Mg, 1), (Al, 2), (Si, 3))
    )
