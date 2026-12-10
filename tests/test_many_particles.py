"""What the programs on many particles, spins in a row, light, and real qubits refuse."""

import pytest

from chemlean import ChemError, exact, quantity, turn, use

HALF = exact("1/2")


def test_a_place_must_be_there() -> None:
    many = use("many_particles")
    for make in (many.add_fermion, many.remove_fermion, many.add_boson, many.remove_boson):
        for place in (-1, 2):
            with pytest.raises(ChemError, match="no place"):
                make(place)(many.empty(2))


def test_an_operator_needs_every_state_it_leads_to() -> None:
    many = use("many_particles")
    with pytest.raises(ChemError, match="not in the list"):
        many.as_matrix(many.add_fermion(0), [(0, 0)])


def test_a_wave_fills_a_state_for_one_particle_only() -> None:
    """A second fermion in the same wave cancels completely, whatever the wave."""
    many = use("many_particles")
    add = many.in_wave([turn(0), turn(exact("1/5")), turn(exact("3/7"))], many.add_fermion)
    once = add(many.empty(3))
    assert len(once) == 3
    assert add(once) == {}


def test_light_refuses_what_makes_no_sense() -> None:
    light = use("quantum_light")
    with pytest.raises(ChemError, match="no beams with"):
        light.photons(1, -1)
    with pytest.raises(ChemError, match="a share from 0 to 1"):
        light.mirror(light.photons(1, 0), exact("3/2"))
    with pytest.raises(ChemError, match="no light here"):
        light.companions({0: 1})


def test_a_mirror_leaves_other_beams_alone() -> None:
    light = use("quantum_light")
    after = light.chances(light.mirror(light.photons(0, 2, 1), HALF, 1, 2))
    assert sum(after.values()) == 1
    assert all(numbers[0] == 0 and sum(numbers) == 3 for numbers in after)


def test_only_two_levels_make_a_qubit() -> None:
    physical, particles = use("physical_qubits"), use("particles")
    field = quantity("1 T")
    with pytest.raises(ChemError, match="has 3 levels"):
        physical.frequency(particles.w_boson, exact(2), field)
    with pytest.raises(ChemError, match="needs 1 or -1"):
        physical.levels(particles.neutron, exact(2), field)


def test_a_gate_is_the_same_whatever_the_phase_of_the_whole() -> None:
    physical, m = use("physical_qubits"), use("matrices")
    one = m.identity(2)
    assert physical.same_but_for_a_phase(one * turn(exact("1/3")), one)
    assert not physical.same_but_for_a_phase(m.pauli_z, one)
    assert not physical.same_but_for_a_phase(one * 2, one)


def test_large_rings_have_a_formula_only_where_it_was_compared() -> None:
    chains = use("spin_chains")
    for case in ((8, exact(1)), (2, exact(1)), (5, exact("1/20")), (HALF, exact(1))):
        with pytest.raises(ChemError, match="does not cover this case"):
            chains.lowest_energy(*case)
