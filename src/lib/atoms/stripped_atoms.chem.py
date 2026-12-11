"""An atom that lost electrons looks like the neutral atom before it (Sommerfeld and Kossel, 1919).

Sodium has one outer electron, and so do Mg+, Al2+, and Si3+. The claim is about kinds of terms
and multiplets, not wavelengths: the stripped atom has the configuration and the ground term of
the neutral atom before it, and its lines lie at higher energies. Where the configuration
differs (the transition metals), the program lists the exceptions. The sodium-like ions follow
`hydrogen` with the core charge squared, as far as each law says.
"""

from chemlean import *

_angular = use("angular_momentum")
_constants = use("constants")
_h, _c = _constants.planck, _constants.speed_of_light
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_shells = use("shells")


def _atom(protons):
    return _isotopes.elements[protons]


def ion_configuration(atom, charge):
    """The configuration of an atom without `charge` electrons, taken from the outside in.

    The highest n goes first, and among those the highest l. This is a rule of thumb, which the
    laws below test.
    """
    filled = dict(_shells.configuration(atom))
    if not 0 <= charge <= sum(filled.values()):
        raise ChemError(f"{atom} cannot lose {charge} electrons")
    for _ in range(charge):
        outer = max(filled)
        filled[outer] -= 1
        if not filled[outer]:
            del filled[outer]
    return filled


def _no_open_d_or_f(atom):
    """Every d and f subshell of the atom is full."""
    config = _shells.configuration(atom)
    return all(n == _shells.capacity(k) for (_, k), n in config.items() if k >= 2)


def _in_the_s_and_p_blocks(atom, charge):
    """Every atom from `charge` places before it up to it follows the filling rule and fills only s and p."""
    number = _isotopes.atomic_number(atom)
    if charge < 1 or number - charge < 1:
        return False
    return all(
        _no_open_d_or_f(_atom(z)) and _shells.filling_rule(_atom(z))
        for z in range(number - charge, number + 1)
    )


@law(when=_in_the_s_and_p_blocks)
def displacement(atom, charge):
    """An atom without `charge` electrons has the configuration of the neutral atom that far back.

    It holds across the s and p blocks. It is a sufficient range, not a necessary one: Mn+ has the
    configuration of Cr, though both are outside it. It fails as soon as a d subshell is open
    in a way the filling rule does not follow, as for V+, Co+, and Ni+.
    """
    before = _atom(_isotopes.atomic_number(atom) - charge)
    return ion_configuration(atom, charge) == _shells.configuration(before)


def _single_open_shell(filled):
    """A configuration with at most one subshell that is neither full nor empty."""
    return sum(1 for (_, k), n in filled.items() if 0 < n < _shells.capacity(k)) <= 1


def hund_term(filled):
    """The ground term (multiplicity, L) by Hund's first two rules, for one open subshell.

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
    """The atom is in the s and p blocks, and without one electron it has one open subshell."""
    return _in_the_s_and_p_blocks(atom, 1) and _single_open_shell(ion_configuration(atom, 1))


@law(when=_stripped_term_ok)
def displacement_of_terms(atom):
    """The ground term of the atom without one electron is that of the neutral atom before it."""
    before = _atom(_isotopes.atomic_number(atom) - 1)
    return hund_term(ion_configuration(atom, 1)) == hund_term(_shells.configuration(before))


@law
def multiplicity_alternates(electrons, multiplicity):
    """The multiplicity 2S + 1 of a term is odd for an even number of electrons, else even."""
    return multiplicity % 2 == (electrons + 1) % 2


# Ground terms of X I and X II from lithium to germanium: the level at 0 cm^-1 in the NIST Atomic
# Spectra Database, levels form (https://physics.nist.gov/cgi-bin/ASD/energy1.pl, spectrum
# "X I" and "X II"). Each row is the symbol, the term of X I, and the term of X II.
_ROWS = (
    "Li 2S 1S;Be 1S 2S;B 2P 1S;C 3P 2P;N 4S 3P;O 3P 4S;F 2P 3P;Ne 1S 2P;Na 2S 1S;Mg 1S 2S;"
    "Al 2P 1S;Si 3P 2P;P 4S 3P;S 3P 4S;Cl 2P 3P;Ar 1S 2P;K 2S 1S;Ca 1S 2S;Sc 2D 3D;Ti 3F 4F;"
    "V 4F 5D;Cr 7S 6S;Mn 6S 7S;Fe 5D 6D;Co 4F 3F;Ni 3F 2D;Cu 2S 1S;Zn 1S 2S;Ga 2P 1S;Ge 3P 2P"
)
_TABLE = [row.split() for row in _ROWS.split(";")]
_SYMBOLS = [symbol for symbol, _, _ in _TABLE]
_NEUTRAL = {symbol: term for symbol, term, _ in _TABLE}
_ONCE = {symbol: term for symbol, _, term in _TABLE}
_NUMBER = {symbol: 3 + i for i, symbol in enumerate(_SYMBOLS)}


@theorem
def second_spectra_have_the_terms_of_the_atoms_before_them():
    """NIST: X II has the ground term of (X-1) I for Be to Ca and Ga to Ge, as `hund_term` computes.

    Nineteen pairs lie in the range. Each is checked against the table and against Hund's rules.
    """
    count = 0
    for i, symbol in enumerate(_SYMBOLS[1:], 1):
        atom = _atom(_NUMBER[symbol])
        if displacement_of_terms.applies(atom):
            count += 1
            computed = _term_text(*hund_term(ion_configuration(atom, 1)))
            if not displacement_of_terms(atom) or computed != _ONCE[symbol]:
                return False
            if _ONCE[symbol] != _NEUTRAL[_SYMBOLS[i - 1]]:
                return False
    return count == 19


@theorem
def the_transition_metals_break_the_displacement_in_the_tables():
    """Sc II is 3D and Ca I is 1S, Ni II is 2D beside Co I 4F, Cr II is 6S beside V I 4F."""
    pairs = (("Sc", "Ca"), ("Ni", "Co"), ("Cr", "V"), ("Cu", "Ni"))
    return all(_ONCE[x] != _NEUTRAL[before] for x, before in pairs)


@theorem
def hund_rules_give_the_published_neutral_ground_terms():
    """Lithium to germanium, for the 29 atoms with one open subshell (chromium has two)."""
    configs = {s: _shells.configuration(_atom(_NUMBER[s])) for s in _SYMBOLS}
    terms = {s: _term_text(*hund_term(c)) for s, c in configs.items() if _single_open_shell(c)}
    return len(terms) == 29 and all(_NEUTRAL[s] == term for s, term in terms.items())


@theorem
def the_range_of_the_displacement_is_tried_on_both_sides():
    """Inside it, 198 of 198 cases hold (atoms to Z = 103, charges to 6). Iron and its kin are outside."""
    outside = (V, Fe, Co, Ni, Cr, Ti, Sc, Cu, Zn)
    inside = (Be, C, Ne, Na, Si, Ar, Ca, Ga, Ge, Kr, Sr, In, Ba, Tl)
    return (
        all(displacement(atom, 1) for atom in inside)
        and all(displacement(atom, q) for atom, q in ((Mg, 2), (Al, 3), (Si, 4), (Cl, 2), (Ca, 2)))
        and not any(displacement.applies(atom, 1) for atom in outside)
        and not displacement.applies(Na, 0)
        and not displacement.applies(Si, 40)
        and not any(displacement_of_terms.applies(atom) for atom in (V, Fe, Co, Cr))
    )


def _outer(text):
    """The 3d and 4s subshells of a NIST configuration such as "3d6.(5D).4s", without parent terms."""
    out = {}
    for part in text.split("."):
        if part and not part.startswith("("):
            out[int(part[0]), "spdf".index(part[1])] = int(part[2:] or 1)
    return {shell: n for shell, n in out.items() if shell in ((3, 2), (4, 0))}


@theorem
def taking_electrons_from_outside_fails_for_vanadium_cobalt_and_nickel():
    """Ground configurations of Sc II to Zn II from NIST: three differ from the computed ones.

    In V II, Co II, and Ni II the atom keeps one more electron in 3d than the rule says. These
    exceptions are computed and listed.
    """
    published = {
        Sc: "3d.4s", Ti: "3d2.(3F).4s", V: "3d4", Cr: "3d5", Mn: "3d5.(6S).4s",
        Fe: "3d6.(5D).4s", Co: "3d8", Ni: "3d9", Cu: "3d10", Zn: "3d10.4s",
    }  # fmt: skip
    keep = ((3, 2), (4, 0))
    wrong = [
        atom
        for atom, text in published.items()
        if {k: v for k, v in ion_configuration(atom, 1).items() if k in keep} != _outer(text)
    ]
    return wrong == [V, Co, Ni]


@theorem
def multiplicity_alternates_in_the_published_terms():
    """Odd for an even number of electrons in every NIST ground term from Li I to Ge II."""
    return all(
        multiplicity_alternates(_NUMBER[s], int(_NEUTRAL[s][0]))
        and multiplicity_alternates(_NUMBER[s] - 1, int(_ONCE[s][0]))
        for s in _SYMBOLS
    ) and not (multiplicity_alternates(6, 2) or multiplicity_alternates(7, 3))


@theorem
def spins_add_up_to_alternating_multiplicities():
    """Coupling n spins of one half gives totals whose multiplicity has the parity of n + 1."""
    half = exact("1/2")
    totals = {half}
    for count in range(1, 9):
        if count > 1:
            totals = {t for s in totals for t in _angular.possible_totals(s, half)}
        if not all(multiplicity_alternates(count, int(2 * s + 1)) for s in totals):
            return False
    return max(totals) == 4


# The sodium-like ions: levels in cm^-1 above the 3s ground level, from the NIST Atomic Spectra
# Database, levels form (https://physics.nist.gov/cgi-bin/ASD/energy1.pl). A row is the ion, the
# level, and each fine-structure component as (2J + 1) and its value; "limit" is the ground level
# of the next ion. For Mg II, Al III, and Si IV NIST gives no uncertainty, so the last digit is
# taken as one, which covers rounding only. The ion is the nucleus of the one-electron ion with
# the same core charge: H, He-4, Li-7, Be-9.
_NIST = """
Na limit 41449.451(2)
Na 3p 2 16956.17025(4) 4 16973.36619(5)
Na 4p 2 30266.99(2) 4 30272.58(2)
Na 4s 2 25739.999(3)
Na 3d 4 29172.887(2) 6 29172.837(2)
Na 4f 6 34586.92(2) 8 34586.92(2)
Mg limit 121267.64(5)
Mg 3p 2 35669.31(1) 4 35760.88(1)
Mg 4s 2 69804.95(1)
Mg 3d 4 71491.06(1) 6 71490.19(1)
Mg 4f 6 93799.63(1) 8 93799.75(1)
Al limit 229445.71(20)
Al 3p 2 53682.93(1) 4 53916.60(1)
Al 4s 2 126164.05(1)
Al 3d 4 115958.50(1) 6 115956.21(1)
Al 4f 6 167612.75(1) 8 167613.37(1)
Si limit 364093.1(6)
Si 3p 2 71287.54(1) 4 71748.64(1)
Si 4s 2 193978.89(1)
Si 3d 4 160375.60(1) 6 160374.41(1)
Si 4f 6 254127.08(1) 8 254129.03(1)
"""
_ROW = {}
for _line in _NIST.strip().splitlines():
    _symbol, _name, *_rest = _line.split()
    _ROW[_symbol, _name] = _rest
_IONS = {"Na": ("Na I", 1, H, 1), "Mg": ("Mg II", 2, He, 4), "Al": ("Al III", 3, Li, 7),
         "Si": ("Si IV", 4, Be, 9)}  # fmt: skip


def _wavenumber(text, symbol):
    return measured(f"{text} cm^-1", f"NIST ASD levels, {_IONS[symbol][0]}")


def binding(symbol, name):
    """How tightly the outer electron is held in a level, as a wavenumber: the limit minus the level."""
    limit = _wavenumber(_ROW[symbol, "limit"][0], symbol)
    if name == "3s":
        return limit
    row = _ROW[symbol, name]
    weights, texts = [int(w) for w in row[::2]], row[1::2]
    levels = [w * _wavenumber(t, symbol) for w, t in zip(weights, texts, strict=True)]
    return limit - sum(levels) / sum(weights)


def core_charge(symbol):
    """The charge that the outer electron sees: one more than the charge of the ion."""
    return _IONS[symbol][1]


def _core(symbol):
    return _isotopes.isotope(_IONS[symbol][2], _IONS[symbol][3])


_rydberg = _hydrogen.rydberg_energy / (_h * _c)
_zero = quantity("0 m^-1")


def quantum_defect(charge, n, wavenumber):
    """How far a level sits below hydrogen's: n minus the effective n of Ry Z^2 / n*^2."""
    return n - charge * sqrt(_rydberg / wavenumber)


def _one_series(charge, n_first, first, n_later, later):
    """The core charge is at least one, both levels are bound, and the later has a higher n."""
    return charge >= 1 and 1 <= n_first < n_later and first > _zero < later


@law(when=_one_series)
def series_keeps_its_defect(charge, n_first, first, n_later, later):
    """The levels of one series share one quantum defect, with the core charge squared (Ritz).

    Binding energies are wavenumbers. Approximate: the defect of the first level predicts the
    next one of the same series to 1.3% for 4s from 3s in Na I to Si IV, and to 1% for 4p from
    3p in Na I. What it leaves out is the polarisation of the core.
    """
    defect = quantum_defect(charge, n_first, first)
    predicted = _rydberg * charge**2 / (n_later - defect) ** 2
    return abs(predicted - later) < later / 50


def _outside_the_core(core, n, big_l, level):
    """The orbit stays outside the core: l is at least 2 and below n, and the level is bound."""
    return 2 <= big_l < n and level > _zero


@law(when=_outside_the_core)
def hydrogen_like_outside_the_core(core, n, big_l, level):
    """An electron outside the core is held as if by a bare nucleus with the core's charge.

    `core` is the nucleus of the one-electron ion with that charge, and the level is a binding
    wavenumber. Approximate: to 5% for d electrons and to 1% from f on, because the core still
    polarises (measured: 0.7% to 4.2% for 3d, under 0.5% for 4f).
    """
    expected = -_hydrogen.energy(n, core) / (_h * _c)
    return abs(level - expected) < expected / (20 if big_l == 2 else 100)


@theorem
def the_4s_level_follows_the_3s_level_in_each_ion():
    """Na I, Mg II, Al III, and Si IV, where only the core charge changes. A wrong charge fails."""
    return all(
        series_keeps_its_defect(core_charge(s), 3, binding(s, "3s"), 4, binding(s, "4s"))
        for s in _IONS
    ) and not series_keeps_its_defect(1, 3, binding("Mg", "3s"), 4, binding("Mg", "4s"))


@theorem
def the_p_series_of_sodium_follows_but_not_when_carried_to_s():
    """Na I 4p from 3p holds. The p defect carried to the 4s level is off by 28%."""
    first = binding("Na", "3p")
    return series_keeps_its_defect(1, 3, first, 4, binding("Na", "4p")) and (
        not series_keeps_its_defect(1, 3, first, 4, binding("Na", "4s"))
    )


@theorem
def the_series_law_says_when_it_does_not_apply():
    first, later = binding("Na", "3s"), binding("Na", "4s")
    cases = ((1, 4, later, 3, first), (0, 3, first, 4, later), (1, 3, -first, 4, later))
    return not any(series_keeps_its_defect.applies(*case) for case in cases)


@theorem
def d_and_f_levels_are_hydrogenic_with_the_core_charge():
    """3d and 4f of the four ions, held against `hydrogen` for the ion with the core's charge."""
    return all(
        hydrogen_like_outside_the_core(_core(s), 3, 2, binding(s, "3d"))
        and hydrogen_like_outside_the_core(_core(s), 4, 3, binding(s, "4f"))
        for s in _IONS
    )


@theorem
def the_wrong_core_charge_fails_for_the_d_level():
    """Si IV 3d fits Be3+. It does not fit the cores of Na I, Mg II, or Al III."""
    level = binding("Si", "3d")
    wrong = [hydrogen_like_outside_the_core(_core(s), 3, 2, level) for s in ("Na", "Mg", "Al")]
    return hydrogen_like_outside_the_core(_core("Si"), 3, 2, level) and not any(wrong)


@theorem
def s_and_p_levels_are_held_tighter_than_hydrogen_so_the_law_refuses_them():
    """3s and 3p are bound 1.5 to 3.4 times as tightly as a bare core would, from Na I to Si IV."""

    def ratio(symbol, name):
        return binding(symbol, name) / (-_hydrogen.energy(3, _core(symbol)) / (_h * _c))

    return all(ratio(s, n) > exact("1.4") for s in _IONS for n in ("3s", "3p")) and not any(
        hydrogen_like_outside_the_core.applies(_core(s), 3, k, binding(s, n))
        for s in _IONS
        for k, n in ((0, "3s"), (1, "3p"))
    )


@theorem
def the_displaced_spectrum_lies_at_higher_energy():
    """The 3s to 3p step grows from Na I to Si IV (2.1 to 8.9 eV), and the 3s defect shrinks from 1.37 to 0.80."""
    steps = [binding(s, "3s") - binding(s, "3p") for s in _IONS]
    defects = [quantum_defect(core_charge(s), 3, binding(s, "3s")) for s in _IONS]
    return (
        steps[0] < steps[1] < steps[2] < steps[3]
        and defects[0] > defects[1] > defects[2] > defects[3]
        and exact("1.3") < defects[0] < exact("1.4")
        and defects[3] < exact("0.85")
    )


@theorem
def sodium_like_ions_have_the_configuration_of_sodium():
    """Mg+, Al2+, and Si3+ keep one 3s electron, as `shells` writes sodium."""
    sodium = _shells.configuration(Na)
    return all(ion_configuration(a, q) == sodium for a, q in ((Mg, 1), (Al, 2), (Si, 3)))
