"""Densities of electrons: columns of numbers, points in space, and the rules that use them."""

import pytest

from chemlean import ChemError, H, He, Li, N, O, exact, use


def test_functionals_agree_with_an_independent_program() -> None:
    """As computed once with PySCF 2.15, with over 10,000 points for each atom."""
    correlation, functionals = use("electron_correlation"), use("density_functionals")
    rules = (functionals.local, functionals.sloped, functionals.mixed)
    for molecule, expected in (
        (correlation.rich_water, ("-75.8415725", "-76.3218460", "-76.3255812")),
        (functionals.rich_atoms[O], ("-74.4857554", "-74.9737961", "-74.9849993")),
        (functionals.rich_oxygen, ("-149.2535485", "-150.1800207", "-150.1683971")),
    ):
        for rule, energy in zip(rules, expected, strict=True):
            found = functionals.Density(molecule, rule)
            assert abs(found.energy - exact(energy)) < exact("1e-4")


def test_more_points_come_closer_to_the_independent_program() -> None:
    functionals, correlation = use("density_functionals"), use("electron_correlation")
    nitrogen = correlation.rich_nitrogen
    found = functionals.Density(nitrogen, functionals.sloped, radii=50, angles=194)
    assert abs(found.energy - exact("-109.4043206")) < exact("1e-5")


def test_the_search_for_orbitals_settles_where_it_used_to_swing() -> None:
    """Mixing in a quarter of the last field let water swing for ever, a quarter hartree off."""
    correlation, functionals = use("electron_correlation"), use("density_functionals")
    found = functionals.Density(correlation.rich_water, functionals.local, rounds=15)
    assert found.settled
    assert abs(found.energy - exact("-75.8415725")) < exact("1e-4")


def test_molecules_say_whether_they_settled() -> None:
    orbitals = use("molecular_orbitals")
    place = [(O, (0, 0, 0)), (H, (0, exact("1.4"), exact("1.1"))), (H, (0, exact("-1.4"), 1))]
    assert orbitals.Molecule(place).settled
    assert not orbitals.Molecule(place, rounds=2).settled


def test_functionals_explain_what_is_wrong() -> None:
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    hydrogen = orbitals.in_pairs(H, H, exact("1.4"))
    with pytest.raises(ChemError, match="did not settle in 1 rounds; give more"):
        functionals.Density(hydrogen, functionals.local, rounds=1)
    with pytest.raises(ChemError, match="there is no atom of He here"):
        functionals.alone(He, functionals.local)
    with pytest.raises(ChemError, match="110 and 194 points, not 100"):
        functionals.Density(hydrogen, functionals.local, angles=100)


def test_a_cloud_that_leans_gets_points_on_all_sides() -> None:
    """The nucleus looks the same in every mirror, but a slanted orbital on it does not."""
    orbitals, grids = use("molecular_orbitals"), use("molecular_grids")
    atom = orbitals.Molecule([(O, (0, 0, 0))], unpaired=2)
    grid = grids.Grid(atom.integrals)
    assert grid.flipped == [0, 1, 2]
    straight = [atom._cloud(shapes) for shapes in atom.shapes]
    assert grid.suits(straight)
    n, one = atom.integrals.count, 2**128
    slanted = [[0] * n for _ in range(n)]
    for i in (2, 3):
        for j in (2, 3):
            slanted[i][j] = one // 2  # One electron in x + y.
    assert not grid.suits([straight[0], slanted])


def test_an_atom_with_a_leaning_cloud_has_the_same_energy() -> None:
    """Turning the empty place of nitrogen's ion costs nothing but the error of the points."""
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")

    class Turned(functionals.Density):  # type: ignore[misc, name-defined]
        """Starts with the electrons of one spin in x + y and z."""

        def _start(self) -> list[list[list[int]]]:
            clouds: list[list[list[int]]] = super()._start()
            up = clouds[0]
            for i in (2, 3):
                for j in (2, 3):
                    up[i][j] = 2**128 // 2
            return [up, clouds[1]]

    ion = orbitals.Molecule([(N, (0, 0, 0))], charge=1, unpaired=2)
    straight = functionals.Density(ion, functionals.sloped)
    turned = Turned(ion, functionals.sloped)
    assert not turned._grid.flipped
    assert abs(straight.energy - turned.energy) < exact("2e-4")


def test_columns_explain_what_is_wrong() -> None:
    columns = use("columns")
    x = columns.Column([1, 2])
    with pytest.raises(ChemError, match="columns of 2 and 3 numbers do not match"):
        x * columns.Column([1, 2, 3])
    with pytest.raises(ChemError, match="whole powers from 1 up"):
        x**-1
    with pytest.raises(ChemError, match="with a zero in it cannot divide"):
        1 / columns.Column([1, 0])
    for function, name in (
        (columns.logarithm, "the logarithm"),
        (columns.root, "the square root"),
        (columns.cube_root, "the cube root"),
    ):
        with pytest.raises(ChemError, match=f"{name} of a column needs numbers above zero"):
            function(columns.Column([1, -1]))


def test_slopes_by_what_did_not_matter_are_zero() -> None:
    columns = use("columns")
    x, y = columns.Column([2, 3]), columns.Column([5, 7])
    by_x, by_y = columns.slopes(x * x + x, x, y)
    assert by_x.numbers() == [5, 7]
    assert by_y.numbers() == [0, 0]


def test_lithium_hydride_leans_less_with_functionals() -> None:
    """Dipoles come with the density, and the gas spreads the cloud more evenly than orbitals."""
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    molecule = orbitals.in_pairs(Li, H, exact(3))
    found = functionals.Density(molecule, functionals.local)
    assert abs(found.dipole[2]) < abs(molecule.dipole[2])
