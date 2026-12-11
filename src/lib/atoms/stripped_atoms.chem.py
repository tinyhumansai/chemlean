"""An atom that lost electrons looks like the neutral atom before it (Sommerfeld and Kossel, 1919).

Sodium has one outer electron, and so do Mg+, Al2+, and Si3+. The claim is about kinds of terms
and multiplets, not wavelengths: the stripped atom has the configuration and the ground term of
the neutral atom before it, and its lines lie at higher energies. Where the configuration
differs (the transition metals), the program lists the exceptions. It holds this for ground
states, for the excited levels of Mg II beside Na I (doublets) and of Al II beside Mg I (singlets
and triplets), and for the sodium-like ions, which follow `hydrogen` with the core charge
squared, as far as each law says.
"""

from chemlean import *

_angular = use("angular_momentum")
_constants = use("constants")
_h, _c = _constants.planck, _constants.speed_of_light
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_shells = use("shells")

_rydberg = _hydrogen.rydberg_energy / (_h * _c)
_zero = quantity("0 m^-1")
_NUCLEUS = type(_isotopes.isotope(H, 1))
_NUMBER_TYPE = type(exact(1))


def _atom(protons):
    return _isotopes.elements[protons]


def _is_whole(value, least):
    """A whole number (not True or False) of at least `least`."""
    return type(value) is int and value >= least


def _whole(value, what, least):
    if not _is_whole(value, least):
        raise ChemError(f"{what} must be a whole number of at least {least}, not {value!r}")
    return value


def _is_element(atom):
    try:
        number = _isotopes.atomic_number(atom)
    except (AttributeError, TypeError, ChemError, StopIteration):
        return False
    return _isotopes.elements.get(number) == atom


def _element(atom):
    if not _is_element(atom):
        raise ChemError(f"{atom!r} is not an element; give one such as Na or Mg")
    return atom


def _is_wavenumber(value):
    """A quantity of the kind 'per length' that is above zero."""
    if not isinstance(value, Quantity) or value.dimension != _zero.dimension:
        return False
    try:
        return bool(value > _zero)
    except ChemError:
        return False


def _wavenumber_of(value, what):
    if not _is_wavenumber(value):
        raise ChemError(f"{what} must be a wavenumber above zero, such as 1000 m^-1, not {value!r}")
    return value


def _refuses(call, words):
    """Whether `call()` raises a ChemError that says `words`."""
    try:
        call()
    except ChemError as problem:
        return words in str(problem)
    return False


def ion_configuration(atom, charge):
    """The configuration of an atom without `charge` electrons, taken from the outside in.

    The highest n goes first, and among those the highest l. This is a rule of thumb, which the
    laws below test.
    """
    _element(atom)
    _whole(charge, "the charge", 0)
    filled = dict(_shells.configuration(atom))
    if charge > sum(filled.values()):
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
    """Every atom from `charge` places back up to this one follows the filling rule, in s and p."""
    if not _is_element(atom) or not _is_whole(charge, 1):
        return False
    number = _isotopes.atomic_number(atom)
    if number - charge < 1:
        return False
    return all(
        _no_open_d_or_f(_atom(z)) and _shells.filling_rule(_atom(z))
        for z in range(number - charge, number + 1)
    )


@law(when=_in_the_s_and_p_blocks)
def displacement(atom, charge):
    """An atom without `charge` electrons has the configuration of the neutral atom that far back.

    It holds across the s and p blocks: all 198 cases there (atoms to Z = 103, charges 1 to 6)
    hold, and 197 of them agree with the NIST ground configuration of the ion (barium three
    times ionised has no NIST table). It is a sufficient range, not a necessary one: Mn+ has the
    configuration of Cr, though both are outside it. Outside it the rule often fails: where a d
    subshell is open the electrons leave 4s first, as for V+, Co+, and Ni+, and Ga3+ or Zn2+ has
    3d10 where the atom before has 3d8 4s2.
    """
    before = _atom(_isotopes.atomic_number(atom) - charge)
    return ion_configuration(atom, charge) == _shells.configuration(before)


def _single_open_shell(filled):
    """A configuration with at most one subshell that is neither full nor empty."""
    return sum(1 for (_, k), n in filled.items() if 0 < n < _shells.capacity(k)) <= 1


def _is_configuration(filled):
    return (
        isinstance(filled, dict)
        and bool(filled)
        and all(
            isinstance(shell, tuple)
            and len(shell) == 2
            and _is_whole(shell[0], 1)
            and _is_whole(shell[1], 0)
            and shell[1] < shell[0]
            and _is_whole(number, 1)
            and number <= _shells.capacity(shell[1])
            for shell, number in filled.items()
        )
    )


def hund_term(filled):
    """The ground term (multiplicity, L) by Hund's first two rules, for one open subshell.

    Spins point the same way until the orbitals run out, then pair up. L is the sum of the
    orbital directions m of the electrons.
    """
    if not _is_configuration(filled):
        raise ChemError(
            "a configuration is a dictionary from (n, l) to a number of electrons, "
            f"such as {{(1, 0): 2}}, not {filled!r}"
        )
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
    _whole(electrons, "the number of electrons", 1)
    _whole(multiplicity, "the multiplicity", 1)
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
    """All 198 cases inside the range hold (Z to 103, charges to 6). Iron and its kin lie outside."""
    outside = (V, Fe, Co, Ni, Cr, Ti, Sc, Cu, Zn)
    inside = (Be, C, Ne, Na, Si, Ar, Ca, Ga, Ge, Kr, Sr, In, Ba, Tl)
    cases = [
        (z, q) for z in range(1, 104) for q in range(1, 7) if displacement.applies(_atom(z), q)
    ]
    return (
        len(cases) == 198
        and all(displacement(_atom(z), q) for z, q in cases)
        and all(displacement(atom, 1) for atom in inside)
        and all(displacement(atom, q) for atom, q in ((Mg, 2), (Al, 3), (Si, 4), (Cl, 2), (Ca, 2)))
        and not any(displacement.applies(atom, 1) for atom in outside)
        and not displacement.applies(Na, 0)
        and not displacement.applies(Si, 40)
        and not any(displacement_of_terms.applies(atom) for atom in (V, Fe, Co, Cr))
    )


def _closed_away(text):
    """A NIST configuration without its closed core (np6, 4f14) and without parent terms."""
    parts = text.replace("(", ".(").split(".")
    keep = [p for p in parts if p and not p.startswith("(") and p[1:] not in ("p6", "f14")]
    return ".".join(keep)


# The ground configuration of an ion and of the neutral atom that many places back, at the edges
# of the range of `displacement`: NIST ASD, levels form, the level at 0 cm^-1 of each spectrum
# (Ga II, Ga III, Ga IV, Zn II, Zn III, Zn IV, Ge III, Ge IV, La II, Lu II, Li II, Be III, He II,
# Li III, Mg II, Al III beside Zn I, Cu I, Ni I, Co I, Ba I, Yb I, He I, H I, Na I).
_EDGES = (
    (Ga, 1, "3d10.4s2", "3d10.4s2"),
    (Ga, 2, "3d10.4s", "3d10.4s"),
    (Ga, 3, "3d10", "3d8.(3F).4s2"),
    (Zn, 1, "3d10.4s", "3d10.4s"),
    (Zn, 2, "3d10", "3d8.(3F).4s2"),
    (Zn, 3, "3p6.3d9", "3p6.3d7.4s2"),
    (Ge, 2, "3d10.4s2", "3d10.4s2"),
    (Ge, 3, "3d10.4s", "3d10.4s"),
    (La, 1, "5d2", "6s2"),
    (Lu, 1, "6s2", "4f14.6s2"),
    (Li, 1, "1s2", "1s2"),
    (Be, 2, "1s2", "1s2"),
    (He, 1, "1s", "1s"),
    (Li, 2, "1s", "1s"),
    (Mg, 1, "2p6.3s", "2p6.3s"),
    (Al, 2, "2p6.3s", "2p6.3s"),
)


@theorem
def the_displacement_is_tried_at_gallium_zinc_lanthanum_lutetium_and_the_helium_like_ions():
    """Inside the range every NIST pair agrees. Outside it some agree and four do not.

    Ga+ and Ge2+ lie inside and match Zn. Ga3+, Zn2+, and Zn3+ lose the 4s electrons and keep
    3d10 or 3d9, but Ni and Co before them have an open 3d: the range excludes them, and NIST
    shows them different. La+ is 5d2 where Ba is 6s2. Lu+ matches Yb, but Lu itself has an open
    5d, so the range excludes it all the same.
    """
    inside_agree, outside_agree, outside_differ = [], [], []
    for atom, charge, ion, before in _EDGES:
        same = _closed_away(ion) == _closed_away(before)
        if displacement.applies(atom, charge):
            if not (same and displacement(atom, charge)):
                return False
            inside_agree.append((atom, charge))
        else:
            (outside_agree if same else outside_differ).append((atom, charge))
    return (
        len(inside_agree) == 8
        and outside_agree == [(Ga, 2), (Zn, 1), (Ge, 3), (Lu, 1)]
        and outside_differ == [(Ga, 3), (Zn, 2), (Zn, 3), (La, 1)]
    )


def _outer(text):
    """The 3d and 4s subshells of a NIST configuration such as "3d6.(5D).4s"."""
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
# of the next ion. For Mg II, Al III, Si IV, and P V NIST gives no uncertainty for the levels, so
# the last digit is taken as one, which covers rounding only. The ion is the nucleus of the
# one-electron ion with the same core charge: H, He-4, Li-7, Be-9, B-11. P V is not one of the
# four ions of the laws: it is here to show where the 5% for d levels stops holding.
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
P limit 524462.9(10)
P 3d 4 204198.99(1) 6 204206.04(1)
P 4f 6 352594.24(1) 8 352594.24(1)
"""
_ROW = {}
for _line in _NIST.strip().splitlines():
    _symbol, _name, *_rest = _line.split()
    _ROW[_symbol, _name] = _rest
_IONS = {"Na": ("Na I", 1, H, 1), "Mg": ("Mg II", 2, He, 4), "Al": ("Al III", 3, Li, 7),
         "Si": ("Si IV", 4, Be, 9), "P": ("P V", 5, B, 11)}  # fmt: skip
_SODIUM_LIKE = ("Na", "Mg", "Al", "Si")


def _wavenumber(text, symbol):
    return measured(f"{text} cm^-1", f"NIST ASD levels, {_IONS[symbol][0]}")


def _ion(symbol):
    if not isinstance(symbol, str) or symbol not in _IONS:
        raise ChemError(f"{symbol!r} is not an ion here; choose one of {', '.join(_IONS)}")
    return symbol


def binding(symbol, name):
    """How tightly the outer electron is held in a level, as a wavenumber: limit minus level."""
    _ion(symbol)
    known = ["3s", *(n for s, n in _ROW if s == symbol and n != "limit")]
    if not isinstance(name, str) or name not in known:
        raise ChemError(f"{name!r} is not a level of {_IONS[symbol][0]}; choose one of {known}")
    limit = _wavenumber(_ROW[symbol, "limit"][0], symbol)
    if name == "3s":
        return limit
    row = _ROW[symbol, name]
    weights, texts = [int(w) for w in row[::2]], row[1::2]
    levels = [w * _wavenumber(t, symbol) for w, t in zip(weights, texts, strict=True)]
    return limit - sum(levels) / sum(weights)


def core_charge(symbol):
    """The charge that the outer electron sees: one more than the charge of the ion."""
    return _IONS[_ion(symbol)][1]


def _core(symbol):
    return _isotopes.isotope(_IONS[symbol][2], _IONS[symbol][3])


def quantum_defect(charge, n, wavenumber):
    """How far a level sits below hydrogen's: n minus the effective n of Ry Z^2 / n*^2."""
    _whole(charge, "the core charge", 1)
    _whole(n, "n", 1)
    _wavenumber_of(wavenumber, "the binding wavenumber")
    return n - charge * sqrt(_rydberg / wavenumber)


def predicted_binding(charge, n_first, first, n_later):
    """The binding wavenumber of a later level, from the quantum defect of an earlier one.

    The defect of the first level is kept, and the core charge squared sets the scale.
    """
    defect = quantum_defect(charge, n_first, first)
    _whole(n_later, "the later n", n_first + 1)
    return _rydberg * charge**2 / (n_later - defect) ** 2


def _one_series(charge, big_l, n_first, first, n_later, later):
    """The core charge is 1 to 4, l is 0 to 3, the first n is at least 3 and above l, the later n is higher, and both levels are bound."""
    return (
        _is_whole(charge, 1)
        and charge <= 4
        and _is_whole(big_l, 0)
        and big_l <= 3
        and _is_whole(n_first, 3)
        and big_l < n_first
        and _is_whole(n_later, 1)
        and n_first < n_later
        and _is_wavenumber(first)
        and _is_wavenumber(later)
    )


@law(when=_one_series)
def series_keeps_its_defect(charge, big_l, n_first, first, n_later, later):
    """The levels of one series, one value of l, share one quantum defect, with the core charge squared (Rydberg and Ritz).

    Binding energies are wavenumbers; `big_l` names the series and is not used in the formula.
    Approximate: to 1.5%. Measured against Na I to Si IV with 3s to 4s, 3p to 4p, and 3d to 4d
    type steps up to n = 7, the defect of one level predicts the next to 1.05% to 1.24% for
    3s to 4s, to 1.36% at most for p, and to 0.7% at most for d and 0.1% for f. The disagreement
    is the energy dependence of the defect, which one number cannot hold. P V to Cl VII stay
    within 1.1%.
    """
    predicted = predicted_binding(charge, n_first, first, n_later)
    return abs(predicted - later) < later * exact("0.015")


def _is_core(core):
    return isinstance(core, _NUCLEUS) and core.protons in (1, 2, 3, 4)


def _outside_the_core(core, n, big_l, level):
    """The core charge is 1 to 4, the orbit stays outside the core (l is at least 2 and below n), and the level is bound."""
    return (
        _is_core(core)
        and _is_whole(n, 3)
        and _is_whole(big_l, 2)
        and big_l < n
        and _is_wavenumber(level)
    )


def _hydrogenic(core, n):
    return -_hydrogen.energy(n, core) / (_h * _c)


@law(when=_outside_the_core)
def hydrogen_like_outside_the_core(core, n, big_l, level):
    """An electron outside the core is held as if by a bare nucleus with the core's charge.

    `core` is the nucleus of the one-electron ion with that charge, and the level is a binding
    wavenumber. Approximate: to 5% for d electrons and to 0.5% from f on, because the core still
    polarises. Measured for Na I to Si IV up to n = 8: 3d is 0.74%, 2.1%, 3.4%, and 4.4% deeper
    than hydrogen's (growing with the core charge), 4f is 0.11% to 0.21%. The sodium-like
    sequence goes on to 5.1% for 3d of P V, so the range stops at core charge 4. The nuclear
    mass of the real core is not used: that is under 0.06%.
    """
    expected = _hydrogenic(core, n)
    return abs(level - expected) < expected * exact("0.05" if big_l == 2 else "0.005")


@theorem
def the_4s_level_follows_the_3s_level_in_each_ion():
    """Na I to Si IV: the 3s binding of each ion predicts its 4s level to under 1%. A wrong charge fails.

    One measured number goes in for each ion, the 3s binding, which is the ionization energy, and
    the core charge. What comes out is the 4s binding, 1.0% to 1.3% too deep, and so the 4s level
    above the ground, to 0.7% to 0.95%. The 4s level itself did not go in.
    """
    gaps, level_gaps = [], []
    for s in _SODIUM_LIKE:
        limit = binding(s, "3s")
        actual = binding(s, "4s")
        predicted = predicted_binding(core_charge(s), 3, limit, 4)
        gaps.append(abs(predicted - actual) / actual)
        level_gaps.append(abs(predicted - actual) / (limit - actual))
    return (
        all(
            series_keeps_its_defect(core_charge(s), 0, 3, binding(s, "3s"), 4, binding(s, "4s"))
            for s in _SODIUM_LIKE
        )
        and all(exact("0.01") < g < exact("0.013") for g in gaps)
        and all(exact("0.007") < g < exact("0.0095") for g in level_gaps)
        and not series_keeps_its_defect(1, 0, 3, binding("Mg", "3s"), 4, binding("Mg", "4s"))
        and not any(
            series_keeps_its_defect(
                core_charge(s), 0, 3, binding(s, "3s"), 4, binding(s, "4s") * exact("0.995")
            )
            for s in _SODIUM_LIKE
        )
    )


@theorem
def each_value_of_l_has_its_own_defect_in_sodium():
    """Na I: the 3p defect predicts 4p to 1.0%, but carried to the 4s level it is off by 28%.

    The defects of 3s, 3p, and 3d are 1.37, 0.88, and 0.01, so one series is one value of l.
    """
    first = binding("Na", "3p")
    wrong = predicted_binding(1, 3, first, 4)
    miss = abs(wrong - binding("Na", "4s")) / binding("Na", "4s")
    defects = [quantum_defect(1, 3, binding("Na", n)) for n in ("3s", "3p", "3d")]
    return (
        series_keeps_its_defect(1, 1, 3, first, 4, binding("Na", "4p"))
        and exact("0.27") < miss < exact("0.29")
        and defects[0] - defects[1] > exact("0.3")
        and defects[1] - defects[2] > exact("0.3")
    )


@theorem
def the_series_law_says_when_it_does_not_apply():
    first, later = binding("Na", "3s"), binding("Na", "4s")
    cases = (
        (1, 0, 4, later, 3, first),
        (0, 0, 3, first, 4, later),
        (1, 0, 3, -first, 4, later),
        (1, 4, 5, first, 6, later),
        (1, 3, 3, first, 4, later),
        (5, 0, 3, first, 4, later),
        (1, 0, 2, first, 4, later),
        ("1", 0, 3, first, 4, later),
        (True, 0, 3, first, 4, later),
        (1, 0, 3, None, 4, later),
        (1, 0, 3, quantity("1 m"), 4, later),
    )
    return not any(series_keeps_its_defect.applies(*case) for case in cases) and (
        series_keeps_its_defect.applies(1, 0, 3, first, 4, later)
    )


def _gap(core, n, level):
    return abs(level - _hydrogenic(core, n)) / _hydrogenic(core, n)


@theorem
def d_and_f_levels_are_hydrogenic_with_the_core_charge():
    """3d and 4f of the four ions, held against `hydrogen` for the ion with the core's charge.

    The gaps are what the docstring of the law says, and a level moved by half a percent for f
    or by 1.5% for Si IV 3d is refused, so the tolerances are not looser than the data.
    """
    f_gaps = [_gap(_core(s), 4, binding(s, "4f")) for s in _SODIUM_LIKE]
    d_gaps = [_gap(_core(s), 3, binding(s, "3d")) for s in _SODIUM_LIKE]
    return (
        all(
            hydrogen_like_outside_the_core(_core(s), 3, 2, binding(s, "3d"))
            and hydrogen_like_outside_the_core(_core(s), 4, 3, binding(s, "4f"))
            for s in _SODIUM_LIKE
        )
        and exact("0.007") < d_gaps[0] < exact("0.008")
        and exact("0.043") < d_gaps[3] < exact("0.045")
        and d_gaps == sorted(d_gaps)
        and all(exact("0.001") < g < exact("0.0025") for g in f_gaps)
        and not any(
            hydrogen_like_outside_the_core(_core(s), 4, 3, binding(s, "4f") * exact("1.005"))
            for s in _SODIUM_LIKE
        )
        and not hydrogen_like_outside_the_core(
            _core("Si"), 3, 2, binding("Si", "3d") * exact("1.015")
        )
    )


@theorem
def phosphorus_four_times_ionised_is_outside_the_range_because_3d_is_5_percent_deeper():
    """P V 3d is 5.1% deeper than hydrogen's, beyond the 5% of the law, so core charge 5 is refused."""
    core, level = _core("P"), binding("P", "3d")
    return (
        not hydrogen_like_outside_the_core.applies(core, 3, 2, level)
        and exact("0.05") < _gap(core, 3, level) < exact("0.052")
        and _gap(core, 4, binding("P", "4f")) < exact("0.003")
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
        return binding(symbol, name) / _hydrogenic(_core(symbol), 3)

    return all(ratio(s, n) > exact("1.4") for s in _SODIUM_LIKE for n in ("3s", "3p")) and not any(
        hydrogen_like_outside_the_core.applies(_core(s), 3, k, binding(s, n))
        for s in _SODIUM_LIKE
        for k, n in ((0, "3s"), (1, "3p"))
    )


@theorem
def the_displaced_spectrum_lies_at_higher_energy():
    """The 3s to 3p step grows from 2.1 to 8.9 eV, and the 3s defect shrinks from 1.37 to 0.80."""
    steps = [binding(s, "3s") - binding(s, "3p") for s in _SODIUM_LIKE]
    defects = [quantum_defect(core_charge(s), 3, binding(s, "3s")) for s in _SODIUM_LIKE]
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


# Levels of the spectra whose multiplets are compared, in cm^-1 above each ground level, from the
# NIST Atomic Spectra Database, levels form (https://physics.nist.gov/cgi-bin/ASD/energy1.pl,
# spectrum "Na I", "Mg II", "Mg I", "Al II", "Ca I", "Sc II"). Each row is the spectrum, the
# configuration without its closed core, the term, J, and the level. NIST gives these levels no
# uncertainty, so the last digit is taken as one, which covers rounding only. Mg II and Na I, and
# Al II and Mg I, hold every level of the configurations 3s to 4f (and 3s2 to 3s.4f). Ca I and
# Sc II hold every level of 4s2, 3d.4s, and 4s.4p.
_LEVEL_TEXT = """
Na_I 3s 2S 1/2 0
Na_I 3p 2P* 1/2 16956.17025(1)
Na_I 3p 2P* 3/2 16973.36619(1)
Na_I 4s 2S 1/2 25739.999(1)
Na_I 3d 2D 5/2 29172.837(1)
Na_I 3d 2D 3/2 29172.887(1)
Na_I 4p 2P* 1/2 30266.99(1)
Na_I 4p 2P* 3/2 30272.58(1)
Na_I 4d 2D 5/2 34548.729(1)
Na_I 4d 2D 3/2 34548.764(1)
Na_I 4f 2F* 7/2 34586.92(1)
Na_I 4f 2F* 5/2 34586.92(1)
Mg_II 3s 2S 1/2 0
Mg_II 3p 2P* 1/2 35669.31(1)
Mg_II 3p 2P* 3/2 35760.88(1)
Mg_II 4s 2S 1/2 69804.95(1)
Mg_II 3d 2D 5/2 71490.19(1)
Mg_II 3d 2D 3/2 71491.06(1)
Mg_II 4p 2P* 1/2 80619.50(1)
Mg_II 4p 2P* 3/2 80650.02(1)
Mg_II 4d 2D 5/2 93310.59(1)
Mg_II 4d 2D 3/2 93311.11(1)
Mg_II 4f 2F* 5/2 93799.63(1)
Mg_II 4f 2F* 7/2 93799.75(1)
Mg_I 3s2 1S 0 0
Mg_I 3s.3p 3P* 0 21850.405(1)
Mg_I 3s.3p 3P* 1 21870.464(1)
Mg_I 3s.3p 3P* 2 21911.178(1)
Mg_I 3s.3p 1P* 1 35051.264(1)
Mg_I 3s.4s 3S 1 41197.403(1)
Mg_I 3s.4s 1S 0 43503.333(1)
Mg_I 3s.3d 1D 2 46403.065(1)
Mg_I 3s.4p 3P* 0 47841.119(1)
Mg_I 3s.4p 3P* 1 47844.414(1)
Mg_I 3s.4p 3P* 2 47851.162(1)
Mg_I 3s.3d 3D 2 47957.027(1)
Mg_I 3s.3d 3D 3 47957.045(1)
Mg_I 3s.3d 3D 1 47957.058(1)
Mg_I 3s.4p 1P* 1 49346.729(1)
Mg_I 3s.4d 1D 2 53134.642(1)
Mg_I 3s.4d 3D 3 54192.256(1)
Mg_I 3s.4d 3D 2 54192.294(1)
Mg_I 3s.4d 3D 1 54192.335(1)
Mg_I 3s.4f 1F* 3 54676.438(1)
Mg_I 3s.4f 3F* 2 54676.654(1)
Mg_I 3s.4f 3F* 3 54676.701(1)
Mg_I 3s.4f 3F* 4 54676.755(1)
Al_II 3s2 1S 0 0
Al_II 3s.3p 3P* 0 37393.03(1)
Al_II 3s.3p 3P* 1 37453.91(1)
Al_II 3s.3p 3P* 2 37577.79(1)
Al_II 3s.3p 1P* 1 59852.02(1)
Al_II 3s.4s 3S 1 91274.50(1)
Al_II 3s.4s 1S 0 95350.60(1)
Al_II 3s.3d 3D 3 95549.42(1)
Al_II 3s.3d 3D 2 95550.51(1)
Al_II 3s.3d 3D 1 95551.44(1)
Al_II 3s.4p 3P* 0 105427.52(1)
Al_II 3s.4p 3P* 1 105441.50(1)
Al_II 3s.4p 3P* 2 105470.93(1)
Al_II 3s.4p 1P* 1 106920.56(1)
Al_II 3s.3d 1D 2 110089.83(1)
Al_II 3s.4d 3D 3 121483.50(1)
Al_II 3s.4d 3D 2 121483.92(1)
Al_II 3s.4d 3D 1 121484.252(1)
Al_II 3s.4f 3F* 2 123418.48(1)
Al_II 3s.4f 3F* 3 123420.45(1)
Al_II 3s.4f 3F* 4 123423.36(1)
Al_II 3s.4f 1F* 3 123470.5(1)
Al_II 3s.4d 1D 2 124794.13(1)
Ca_I 4s2 1S 0 0
Ca_I 4s.4p 3P* 0 15157.901(1)
Ca_I 4s.4p 3P* 1 15210.063(1)
Ca_I 4s.4p 3P* 2 15315.943(1)
Ca_I 3d.4s 3D 1 20335.360(1)
Ca_I 3d.4s 3D 2 20349.260(1)
Ca_I 3d.4s 3D 3 20371.000(1)
Ca_I 3d.4s 1D 2 21849.634(1)
Ca_I 4s.4p 1P* 1 23652.304(1)
Sc_II 3d.4s 3D 1 0
Sc_II 3d.4s 3D 2 67.72(1)
Sc_II 3d.4s 3D 3 177.76(1)
Sc_II 3d.4s 1D 2 2540.95(1)
Sc_II 4s2 1S 0 11736.36(1)
Sc_II 4s.4p 3P* 0 39002.20(1)
Sc_II 4s.4p 3P* 1 39115.04(1)
Sc_II 4s.4p 3P* 2 39345.52(1)
Sc_II 4s.4p 1P* 1 55715.36(1)
"""
_SPECTRA = {
    "Na I": (11, 11), "Mg II": (12, 11), "Mg I": (12, 12), "Al II": (13, 12),
    "Ca I": (20, 20), "Sc II": (21, 20),
}  # fmt: skip
_LEVELS = {}
for _line in _LEVEL_TEXT.strip().splitlines():
    _code, _config, _term, _j, _text = _line.split()
    _name = _code.replace("_", " ")
    _value = _zero if _text == "0" else measured(f"{_text} cm^-1", f"NIST ASD levels, {_name}")
    _LEVELS.setdefault(_name, []).append((_config, _term, exact(_j), _value))


def spectrum(name):
    """The tabulated levels of a spectrum: (protons, electrons, levels).

    Each level is (configuration, term, J, energy above the ground level).
    """
    if not isinstance(name, str) or name not in _SPECTRA:
        raise ChemError(f"{name!r} is not in the tables; choose one of {', '.join(_SPECTRA)}")
    protons, electrons = _SPECTRA[name]
    return protons, electrons, tuple(_LEVELS[name])


def _is_level(level):
    return (
        isinstance(level, tuple)
        and len(level) == 4
        and isinstance(level[0], str)
        and isinstance(level[1], str)
        and isinstance(level[2], _NUMBER_TYPE)
        and isinstance(level[3], Quantity)
        and level[3].dimension == _zero.dimension
    )


def _is_spectrum(items):
    return (
        isinstance(items, tuple)
        and len(items) == 3
        and _is_whole(items[0], 1)
        and _is_whole(items[1], 1)
        and isinstance(items[2], tuple)
        and bool(items[2])
        and all(_is_level(level) for level in items[2])
    )


def _stripped_pair(before, after):
    """The first spectrum is a neutral atom, and the second is that of the next atom without one
    electron: one more proton, the same electrons."""
    return (
        _is_spectrum(before)
        and _is_spectrum(after)
        and before[0] == before[1]
        and after[0] == before[0] + 1
        and after[1] == before[1]
    )


def _ground(levels):
    return min(levels, key=lambda level: level[3])[:3]


@law(when=_stripped_pair)
def displaced_levels(before, after):
    """The atom without one electron has the same terms as the neutral atom before it, and its levels lie higher.

    Every configuration, term, and J of the first spectrum is in the second, and nothing else;
    the ground level is the same one; every other level lies at a higher energy above the
    ground. The claim is about the kinds of levels, not their wavelengths and not their order:
    in Mg I the 3s.3d singlet lies below the triplet, in Al II the triplet is below.
    """
    old = {level[:3]: level[3] for level in before[2]}
    new = {level[:3]: level[3] for level in after[2]}
    ground = _ground(before[2])
    return (
        set(old) == set(new)
        and ground == _ground(after[2])
        and all(new[key] > old[key] for key in old if key != ground)
    )


@theorem
def the_doublets_of_mg_ii_are_those_of_sodium_at_higher_energy():
    """Na I and Mg II: 12 levels each, all doublets, the 3s ground level, every other one higher.

    The levels are 3s, 3p, 4s, 3d, 4p, 4d, and 4f of each spectrum, with their fine structure.
    Mg II 3p lies at 35669 cm^-1 where Na I has 16956. The multiplicity is even for eleven
    electrons, as `multiplicity_alternates` says.
    """
    sodium, magnesium = spectrum("Na I"), spectrum("Mg II")
    terms = {level[1][0] for level in sodium[2] + magnesium[2]}
    return (
        displaced_levels(sodium, magnesium)
        and len(sodium[2]) == len(magnesium[2]) == 12
        and terms == {"2"}
        and multiplicity_alternates(11, 2)
        and not displaced_levels.applies(sodium, spectrum("Mg I"))
    )


@theorem
def the_singlets_and_triplets_of_al_ii_are_those_of_magnesium_at_higher_energy():
    """Mg I and Al II: 23 levels each, only singlets and triplets, every one but the ground higher.

    The levels are 3s2 and 3s.nl for 3s.3p to 3s.4f. The multiplicity is odd for twelve
    electrons. Al II 3s.3p 3P is at 37393 cm^-1 where Mg I has 21850.
    """
    magnesium, aluminium = spectrum("Mg I"), spectrum("Al II")
    terms = {level[1][0] for level in magnesium[2] + aluminium[2]}
    return (
        displaced_levels(magnesium, aluminium)
        and len(magnesium[2]) == len(aluminium[2]) == 23
        and terms == {"1", "3"}
        and multiplicity_alternates(12, 1)
        and multiplicity_alternates(12, 3)
        and not displaced_levels.applies(magnesium, spectrum("Mg II"))
        and not displaced_levels.applies(aluminium, magnesium)
    )


@theorem
def the_level_law_refuses_a_missing_level_a_wrong_ground_level_and_a_wrong_table():
    """A table that lacks a level, Sc II after Ca I (3d4s drops to the ground), and bad input."""
    sodium, magnesium = spectrum("Na I"), spectrum("Mg II")
    missing = (magnesium[0], magnesium[1], magnesium[2][:-1])
    calcium, scandium = spectrum("Ca I"), spectrum("Sc II")
    same_terms = {level[:3] for level in calcium[2]} == {level[:3] for level in scandium[2]}
    return (
        displaced_levels.applies(sodium, missing)
        and not displaced_levels(sodium, missing)
        and displaced_levels.applies(calcium, scandium)
        and same_terms
        and not displaced_levels(calcium, scandium)
        and not any(
            displaced_levels.applies(*case)
            for case in ((None, None), ("Na I", "Mg II"), (sodium, True), ((), ()), (1, 2))
        )
        and _refuses(lambda: spectrum("Fe II"), "choose one of")
        and _refuses(lambda: displaced_levels(sodium, sodium), "does not cover")
    )


def _lowest(levels, config, term):
    return min(level[3] for level in levels if level[0] == config and level[1] == term)


@theorem
def the_order_of_singlet_and_triplet_3d_is_not_displaced():
    """Mg I 3s.3d has the singlet below the triplet, Al II the triplet below. The law does not claim order."""
    magnesium, aluminium = spectrum("Mg I")[2], spectrum("Al II")[2]
    return (
        _lowest(magnesium, "3s.3d", "1D") < _lowest(magnesium, "3s.3d", "3D")
        and _lowest(aluminium, "3s.3d", "3D") < _lowest(aluminium, "3s.3d", "1D")
        and _lowest(magnesium, "3s.4s", "3S") < _lowest(magnesium, "3s.4s", "1S")
        and _lowest(aluminium, "3s.4s", "3S") < _lowest(aluminium, "3s.4s", "1S")
    )


@theorem
def public_functions_refuse_senseless_input_in_words():
    """Text, None, True, zero, a negative number, and a wrong unit give a ChemError that says what to change."""
    tiny = quantity("5 m")
    return (
        _refuses(lambda: ion_configuration("Na", 1), "not an element")
        and _refuses(lambda: ion_configuration(Na, True), "whole number")
        and _refuses(lambda: ion_configuration(Na, -1), "at least 0")
        and _refuses(lambda: ion_configuration(Na, 12), "cannot lose")
        and _refuses(lambda: hund_term("text"), "dictionary from (n, l)")
        and _refuses(lambda: hund_term({(2, 1): 9}), "dictionary from (n, l)")
        and _refuses(lambda: multiplicity_alternates(None, 2), "whole number")
        and _refuses(lambda: multiplicity_alternates(3, 0), "at least 1")
        and _refuses(lambda: binding("Fe", "3p"), "not an ion here")
        and _refuses(lambda: binding("Na", None), "not a level")
        and _refuses(lambda: core_charge(None), "not an ion here")
        and _refuses(lambda: quantum_defect(0, 3, quantity("5 m^-1")), "at least 1")
        and _refuses(lambda: quantum_defect(1, True, quantity("5 m^-1")), "whole number")
        and _refuses(lambda: quantum_defect(1, 3, tiny), "wavenumber above zero")
        and _refuses(lambda: quantum_defect(1, 3, quantity("0 m^-1")), "wavenumber above zero")
        and _refuses(lambda: predicted_binding(1, 3, quantity("5 m^-1"), 3), "at least 4")
        and not displacement.applies("Na", 1)
        and not displacement.applies(Na, True)
        and not displacement.applies(None, 1)
        and not displacement_of_terms.applies("Na")
        and not hydrogen_like_outside_the_core.applies(None, 3, 2, tiny)
        and not hydrogen_like_outside_the_core.applies(_core("Na"), 3, 2, 0)
        and not hydrogen_like_outside_the_core.applies(_core("Na"), 3, 2, -quantity("5 m^-1"))
    )
