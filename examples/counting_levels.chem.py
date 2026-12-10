"""A search for laws about how many levels a flat molecule can have, and what became of them.

`searching_graphs` guesses at energies. This program counts instead: levels above 1, between -1 and
1, and at zero. Counts are whole numbers, so every guess is decided and none is left open.

The guesses are tried on every way to link up to 6 atoms, and on two larger molecules that were
found by hunting for trouble. Six that are left were proved, and are laws in `flat_molecules`. Two
are open: nobody here could prove them or break them. `docs/research/flat-molecules` tells the story.
"""

from chemlean import *

_flat = use("flat_molecules")


def _numbers(count, links):
    """What the guesses may speak of."""
    return {
        "atoms": count,
        "links": len(links),
        "bonds": _flat.double_bonds(count, links),
        "high": _flat.high_levels(count, links),
        "low": _flat.low_levels(count, links),
        "weak": _flat.weak_levels(count, links),
        "zero": _flat.levels_at_zero(count, links),
    }


# One of only three molecules with 16 atoms that break `links <= zero + 3 * bonds + 1`. All
# 1,375,630 with 2 to 15 atoms obey it.
_links = """
    0-6 0-9 0-10 1-7 1-10 1-11 2-8 2-12 2-13 3-12 3-13 3-15 4-13 4-14 4-15 5-14 6-9 6-10 7-11 7-14
    8-12 8-15 9-11
"""
_stubborn = (16, [tuple(int(atom) for atom in link.split("-")) for link in _links.split()])


@question(
    # No atom can be in two double bonds.
    holds=["2 * bonds <= atoms"],
    # A ring of four has two levels at zero, although two double bonds leave no atom over.
    fails=["zero + 2 * bonds <= atoms"],
)
def counted_levels():
    """How do the links and double bonds of a flat molecule limit where its levels lie?"""
    cases = {}
    for count, links in _flat.skeletons(6):
        if links:  # an atom on its own is no molecule, and it breaks one law that is open
            cases[" ".join(f"{a}-{b}" for a, b in links)] = _numbers(count, links)
    cases["Heawood's graph"] = _numbers(*_flat.heawood)
    cases["the stubborn one"] = _numbers(*_stubborn)
    return cases


def guesses():
    """Every guess of a few simple shapes. They are written down before any is tried."""
    for levels in ("high", "low", "weak", "zero"):
        for b in range(4):
            yield f"{levels} <= bonds + {b}"
            yield f"3 * {levels} <= atoms + 2 * bonds + {b}"
            yield f"links <= {levels} + 3 * bonds + {b}"
            for a in (1, 2, 3):
                for c in (0, 1, 2):
                    yield f"{a} * {levels} + {c} * bonds <= links + {b}"


tried = record(counted_levels, "counting_levels.jsonl")

_PROVED = {
    "3 * high <= links + 1": "one_high_level_takes_three_links",
    "3 * low <= links + 1": "one_high_level_takes_three_links",
    "weak + bonds <= links + 1": "weak_levels_and_double_bonds_share_the_links",
    "2 * weak <= links + 2": "weak_levels_take_two_links",
    "3 * zero <= links + 3": "levels_at_zero_take_three_links",
    "2 * zero + bonds <= links + 2": "levels_at_zero_cost_double_bonds",
    "high <= bonds": "outer_levels_need_double_bonds",
    "low <= bonds": "outer_levels_need_double_bonds",
}
_OPEN = ("zero <= bonds + 1", "3 * weak <= atoms + 2 * bonds")


@main
def go():
    for guess in guesses():
        tried.try_claim(guess)
    print(tried)
    for e in tried:
        if e.verdict.fate=="holds" and counted_levels.judge(str(e.verdict.claim).replace("<=","<")).fate=="rejected": print(e)
    for c in (*_PROVED,*_OPEN): print(c, tried[c].verdict.fate, tried[c].verdict.why)
    print([ (str(e.verdict.claim)) for e in tried if e.verdict.case=="the stubborn one"], [ (str(e.verdict.claim)) for e in tried if e.verdict.case=="Heawood's graph"])
