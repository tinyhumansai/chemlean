"""One molecule can be drawn in several ways, and a mechanism must not care which was used."""

import time

import pytest

from chemlean import (
    Br,
    C,
    ChemError,
    H,
    Mechanism,
    O,
    Species,
    arrow,
    double,
    ion,
    mechanism,
    read_smiles,
    site,
)
from chemlean.drawings import standard
from chemlean.graphs import Graph

BROMIDE, PROTON = ion(Br, -1), ion(H, 1)


def _ways(text: str) -> int:
    graph = read_smiles(text).graph
    assert isinstance(graph, Graph)
    count = 1
    for part in standard(graph, text):
        count *= len(part.ways)
    return count


def _diene_closes_with_ethylene() -> Mechanism:
    a, b = [site(C) for _ in range(4)], [site(C) for _ in range(2)]
    return mechanism(
        (a[0] - double - a[1] - a[2] - double - a[3], b[0] - double - b[1]),
        arrow(a[0] - a[1], a[1] - a[2]),
        arrow(a[2] - a[3], a[3] - b[0]),
        arrow(b[0] - b[1], b[1] - a[0]),
    )


def _same(found: list[Species], others: list[Species]) -> bool:
    return len(found) == len(others) and all(any(x == y for y in others) for x in found)


def _made(kind: Mechanism, *molecules: Species) -> list[Species]:
    return [s for way in kind(*molecules) for s in way.products.amounts]


@pytest.mark.parametrize(
    ("text", "ways"),
    [
        ("c1ccccc1", 2),
        ("Cc1ccccc1", 2),
        ("c1ccc2ccccc2c1", 3),
        ("c1ccc(cc1)-c1ccccc1", 4),
        ("C=CC=C", 1),
        ("CC(=O)[O-]", 2),
        ("C=C[CH2+]", 2),
        ("C[N+](=O)[O-]", 2),
        ("CC(=O)N", 1),
        ("c1ccsc1", 1),
        ("CS(C)=O", 1),
        ("[O-]c1ccccc1", 5),
        ("C=[N+]=[N-]", 3),
        ("CC(=O)C", 1),
    ],
)
def test_a_molecule_is_drawn_in_every_standard_way(text: str, ways: int) -> None:
    """Counted by hand.

    Phenolate has two with O-, and C- at two ortho places and one para. Diazomethane has the minus
    at N or at C, and a third with six electrons around C+.
    """
    assert _ways(text) == ways


@pytest.mark.parametrize(
    ("one", "other"),
    [
        ("CC1=CC=CC=C1", "CC1C=CC=CC=1"),
        ("CC1=C(C)C=CC=C1", "CC1C(C)=CC=CC=1"),
        ("CC1=C(Cl)C=CC=C1", "CC1=CC=CC=C1Cl"),
    ],
)
def test_two_drawings_of_one_ring_react_alike(one: str, other: str) -> None:
    """They were equal, but a mechanism found its double bonds only where they were drawn."""
    first, second, ethylene = read_smiles(one), read_smiles(other), read_smiles("C=C")
    assert first == second
    closes = _diene_closes_with_ethylene()
    made = _made(closes, first, ethylene)
    assert made
    assert _same(made, _made(closes, second, ethylene))


def test_a_charge_shared_by_two_atoms_is_found_on_both() -> None:
    """The two drawings of this cation are equal, so each must give both bromides."""
    coming, charged = site(Br, charge=-1), site(C, charge=1)
    capture = mechanism((coming, charged), arrow(coming, coming - charged))
    both = [read_smiles("CC(Br)C=C"), read_smiles("CC=CCBr")]
    for text in ("C[CH+]C=C", "CC=C[CH2+]"):
        assert _same(_made(capture, BROMIDE, read_smiles(text)), both)


def test_a_proton_joins_either_oxygen_of_a_carboxylate_once() -> None:
    proton, oxygen = site(H, charge=1), site(O, charge=-1)
    join = mechanism((proton, oxygen), arrow(oxygen, oxygen - proton))
    assert _made(join, PROTON, read_smiles("CC(=O)[O-]")) == [read_smiles("CC(=O)O")]


def test_a_drawing_with_more_charges_than_needed_is_refused() -> None:
    coming, carbon = site(H, charge=1), site(C, charge=-1)
    join = mechanism((coming, carbon), arrow(carbon, carbon - coming))
    with pytest.raises(ChemError, match="draw C2H4 with fewer charges"):
        join(PROTON, read_smiles("[CH2+][CH2-]"))


def test_the_drawings_of_large_molecules_are_found_quickly() -> None:
    """Rings apart from each other are taken apart, so ten of them are not 1024 drawings."""
    start = time.perf_counter()
    assert _ways("C(c1ccccc1)" * 10) == 2**10
    assert _ways("Cc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]") == 16
    proton, near, far = site(H, charge=1), site(C, hydrogens=1), site(C, hydrogens=1)
    add = mechanism((proton, near - double - far), arrow(near - far, near - proton))
    assert add(PROTON, read_smiles("C" + "C(c1ccccc1)" * 6))
    assert time.perf_counter() - start < 10
