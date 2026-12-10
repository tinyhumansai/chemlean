"""What the programs on many particles, spins in a row, light, and real qubits refuse."""

from typing import Any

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


def test_operators_for_fermions_refuse_a_place_with_two() -> None:
    """Such a state belongs to bosons, and used to lose both particles at once."""
    many = use("many_particles")
    for make in (many.add_fermion, many.remove_fermion):
        for place in (0, 1):
            with pytest.raises(ChemError, match="at most one fermion"):
                make(place)({(2, 0): turn(0)})


def test_places_and_particles_are_counted_from_zero() -> None:
    many, light = use("many_particles"), use("quantum_light")
    for places in (-1, HALF):
        with pytest.raises(ChemError, match="whole number of places"):
            many.empty(places)
        with pytest.raises(ChemError, match="whole number of places"):
            many.fillings(places, 1)
    with pytest.raises(ChemError, match="no beams with"):
        light.photons(HALF)


def test_a_determinant_needs_as_many_rows_as_columns() -> None:
    many = use("many_particles")
    with pytest.raises(ChemError, match="as many rows as columns"):
        many.determinant([[1, 2, 3], [4, 5, 6]])
    with pytest.raises(ChemError, match="at most 7 rows"):
        many.determinant([[1] * 8] * 8)
    assert many.determinant([[1, 2], [3, 4]]) == -2


def test_a_ring_has_at_least_two_spins_one_half() -> None:
    chains = use("spin_chains")
    with pytest.raises(ChemError, match="at least two spins"):
        chains.swapping({(0,): turn(0)})
    with pytest.raises(ChemError, match="0 for up or 1 for down"):
        chains.swapping({(0, 2): turn(0)})


def test_only_whole_waves_fit_a_ring() -> None:
    chains = use("spin_chains")
    with pytest.raises(ChemError, match="whole number of waves"):
        chains.one_flipped(4, HALF)
    assert not chains.flips_travel.applies(2, 1, -1)
    assert chains.flips_travel.applies(3, 1, -1)


def test_the_gap_does_not_depend_on_which_way_the_field_points() -> None:
    chains = use("spin_chains")
    assert chains.gap(exact(-1)) == 0
    assert chains.gap(exact(-3)) == chains.gap(exact(3)) == 4


def test_a_mirror_joins_two_beams_that_are_there() -> None:
    light = use("quantum_light")
    pair = light.photons(1, 0)
    for first, second in ((0, 0), (0, -1), (0, 2)):
        with pytest.raises(ChemError, match="two different beams"):
            light.mirror(pair, HALF, first, second)
    for beam in (-1, 2):
        with pytest.raises(ChemError, match="no beam"):
            light.delayed(pair, HALF, beam)
    with pytest.raises(ChemError, match="nothing is in this state"):
        light.mirror({}, HALF)


def test_chances_of_light_are_chances() -> None:
    light = use("quantum_light")
    for wrong in ({1: exact(3)}, {1: exact(2), 2: exact(-1)}, {}):
        with pytest.raises(ChemError, match="chances"):
            light.companions(wrong)


def test_warm_light_leaves_out_no_more_than_it_says() -> None:
    """The first 200 numbers hold only 86% of all chances if the mean is 100."""
    light = use("quantum_light")
    assert abs(sum(light.warm(exact(2)).values()) - 1) < exact("1e-25")
    assert abs(sum(light.warm(exact(20)).values()) - 1) < exact("1e-25")
    assert light.warm(exact(0)) == {0: 1}
    with pytest.raises(ChemError, match="at most 20"):
        light.warm(exact(100))
    with pytest.raises(ChemError, match="at most 20"):
        light.warm(-HALF)


def test_two_photons_cannot_be_more_than_alike() -> None:
    with pytest.raises(ChemError, match="from 0 to 1"):
        use("quantum_light").alike(2)


def test_a_box_holds_at_least_one_quantum() -> None:
    with pytest.raises(ChemError, match="at least one"):
        use("quantum_light").atom_in_a_box(exact(1), exact(0), 0)


def test_a_pulse_needs_a_wave_and_a_share() -> None:
    physical = use("physical_qubits")
    for share, rate in ((HALF, exact(0)), (-HALF, exact(1)), (HALF, quantity("-1 s^-1"))):
        with pytest.raises(ChemError, match="above zero"):
            physical.pulse_time(share, rate)
    assert not physical.circuit_gap.applies(exact(0), exact(0))


def test_the_sum_over_paths_refuses_what_it_cannot_settle() -> None:
    paths = use("path_integrals")

    def spring(x: Any) -> Any:
        return x**2 / 2

    for reach, slice_, message in (
        (exact(1), exact("1/10"), "reach the edge"),
        (exact(20), exact("1/10"), "too far apart"),
        (exact(4), exact(0), "above zero"),
        (exact(4), exact("-1/10"), "above zero"),
    ):
        with pytest.raises(ChemError, match=message):
            paths.energy_from_paths(spring, reach, slice_)
    # A well so wide and flat that nothing settles within 400 short slices.
    with pytest.raises(ChemError, match="do not settle"):
        paths.energy_from_paths(lambda x: x**2 / 2000, exact(8), exact("1/10"))


def test_there_are_not_too_many_ways_to_add_up() -> None:
    paths = use("path_integrals")
    steps = {1: turn(0) / 2, -1: turn(0) / 2}
    with pytest.raises(ChemError, match="too many ways"):
        paths.every_way(steps, 0, 17)
    with pytest.raises(ChemError, match="whole number of slices"):
        paths.every_way(steps, 0, -1)
    with pytest.raises(ChemError, match="between its two ends"):
        paths.phase_stands_still([exact(0), exact(1)], lambda x: x, exact(1))


def test_the_chance_to_arrive_stops_before_all_paths_meet() -> None:
    chance = use("path_integrals").chance_to_arrive
    for time in (exact(0), exact("31/10"), exact(4)):
        with pytest.raises(ChemError, match="does not cover this case"):
            chance(time)


def test_short_waves_are_refused_for_low_levels_and_odd_wells() -> None:
    wells = use("wells")
    for case in ((0, 4), (1, 6), (2, 3), (9, 2)):
        with pytest.raises(ChemError, match="does not cover this case"):
            wells.level_by_area(*case)
