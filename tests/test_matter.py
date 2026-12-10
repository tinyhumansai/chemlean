"""What the matter programs of the library refuse, and the cases that they used to get wrong."""

import pytest

from chemlean import ChemError, exact, pi, quantity, use

NM = quantity("1 nm")
EV = quantity("1 eV")
ROOM = quantity("300 K")


def test_a_ring_needs_cells_and_a_band_needs_a_hop_and_a_spacing() -> None:
    bands = use("bands")
    with pytest.raises(ChemError, match="whole number of cells, at least 1: it is 0"):
        bands.bloch_wave(1, 0)
    with pytest.raises(ChemError, match="the hop must be above zero"):
        bands.band_mass(0 * EV, NM)
    with pytest.raises(ChemError, match="the spacing must be above zero"):
        bands.band_energy(1 / NM, -NM, -6 * EV, EV)
    with pytest.raises(ChemError, match="at least one cell"):
        bands.bloch([], 1 / NM, NM)


def test_a_temperature_below_zero_gives_no_thermal_voltage_and_no_carriers() -> None:
    bands = use("bands")
    with pytest.raises(ChemError, match="the temperature must be above zero: it is -300 K"):
        bands.thermal_voltage(-ROOM)
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        bands.silicon_gap(0 * ROOM)
    with pytest.raises(ChemError, match="donors and the acceptors cannot be fewer than none"):
        bands.doped_electrons(-quantity("1e16 cm^-3"), quantity("0 cm^-3"), quantity("1e10 cm^-3"))
    with pytest.raises(ChemError, match="the current must be above zero"):
        bands.forward_voltage(0 * quantity("1 mA"), quantity("1 pA"), ROOM)


def test_a_band_bottom_at_exactly_zero_wave_number_is_within_its_law() -> None:
    """The law used to say False at k = 0, where both sides are 0 and `<` is never true."""
    bands = use("bands")
    on_site, hop, spacing = quantity("-6 eV"), EV, quantity("0.3 nm")
    bottom = on_site - 2 * hop
    assert bands.effective_mass(bottom, 0 / spacing, spacing, on_site, hop)


def test_ranges_are_false_and_do_not_raise_for_sizes_that_make_no_sense() -> None:
    bands = use("bands")
    near, far = quantity("1.5 eV"), quantity("0.5 eV")
    assert not bands.counting.applies(-1, near, far, True)
    assert not bands.counting.applies(5, near, far, True)
    assert not bands.counting.applies(1, -near, far, True)
    assert bands.counting.applies(4, near, far, False)
    assert not bands.band_states.applies(use("particles").electron.mass, -ROOM)
    assert not bands.shockley.applies(
        0, quantity("1 pA"), quantity("0.1 V"), -ROOM, quantity("0.7 V")
    )


def test_a_chain_needs_positive_masses_springs_and_spacings() -> None:
    waves = use("waves_of_atoms")
    gram, spring, metre = quantity("1 g"), quantity("10 N/m"), quantity("1 m")
    with pytest.raises(ChemError, match="the stiffness must be above zero: it is 0"):
        waves.chain_frequency(gram, 0 * spring, metre, 1 / metre)
    with pytest.raises(ChemError, match="the mass_ must be above zero"):
        waves.chain_speed_of_sound(-gram, spring, metre)
    with pytest.raises(ChemError, match="the heavy must be above zero"):
        waves.diatomic_frequency(gram, 0 * gram, spring, 2 * metre, 1 / metre, True)
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        waves.debye_heat_capacity(0 * ROOM, quantity("300 K"))


def test_the_speed_of_sound_law_was_not_asked_about_a_wave_of_no_length() -> None:
    """A wavenumber of zero divided by zero, where the range now says no."""
    waves = use("waves_of_atoms")
    metre = quantity("1 m")
    assert not waves.sound_speed.applies(
        quantity("1 s^-1"), 0 / metre, metre / quantity("1 s"), metre
    )
    assert not waves.sound_speed.applies(
        quantity("1 s^-1"), 1 / metre / 100, -metre / quantity("1 s"), metre
    )


def test_the_range_of_the_crystal_does_not_raise_at_its_edge() -> None:
    """At exactly half the Debye temperature the two bounds overlapped, and the range raised."""
    waves = use("waves_of_atoms")
    mass, spring, spacing = (
        quantity("63.5 g/mol") / use("constants").avogadro,
        quantity("14 N/m"),
        quantity("255 pm"),
    )
    debye = waves.debye_temperature(
        waves.chain_speed_of_sound(mass, spring, spacing), 1 / spacing**3
    )
    assert isinstance(waves.crystal_heat_capacity.applies(mass, spring, spacing, debye / 2), bool)


def test_a_bond_with_a_faint_lopsided_part_is_outside_the_range_of_its_steps() -> None:
    """With a shift of 1e-7 the steps are off by 7%, so the range stops at 1e-4 of the spring."""
    waves = use("waves_of_atoms")
    gram, spring = quantity("1 g"), quantity("10 N/m")
    assert not waves.lopsided_stretch.applies(
        gram, spring, quantity("1e-3 N/m^2"), quantity("1e-3 m")
    )
    assert not waves.lopsided_stretch.applies(gram, spring, quantity("0 N/m^2"), quantity("0.1 m"))
    assert waves.lopsided_stretch.applies(gram, spring, quantity("1e-2 N/m^2"), quantity("1 m"))


def test_a_plasma_needs_a_density_and_a_temperature_above_zero() -> None:
    plasma = use("plasma")
    with pytest.raises(ChemError, match="the density must be above zero: it is 0"):
        plasma.plasma_frequency(0 * quantity("1 m^-3"))
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        plasma.debye_length(quantity("1e19 m^-3"), -quantity("1 eV") / use("constants").boltzmann)
    with pytest.raises(ChemError, match="the mass_density must be above zero"):
        plasma.alfven_speed(quantity("1 T"), 0 * quantity("1 kg m^-3"))
    assert not plasma.plasma_period.applies(-quantity("1e12 m^-3"))


def test_a_field_pointing_the_other_way_has_the_same_alfven_speed() -> None:
    plasma = use("plasma")
    field, density = quantity("13 T"), quantity("6370 kg m^-3")
    assert plasma.alfven_speed(-field, density) == plasma.alfven_speed(field, density)


def test_a_fully_ionized_gas_keeps_its_digits() -> None:
    """The old form subtracted a number near 1e30 from one almost as big."""
    plasma = use("plasma")
    share = plasma.saha_share(quantity("1e20 m^-3"), quantity("1e6 K"))
    assert 1 - share < exact("1e-9")


def test_a_hard_ball_of_a_high_orbital_is_outside_the_range_of_its_steps() -> None:
    scattering, k = use("scattering"), quantity("1 nm^-1")
    assert scattering.hard_ball_tan_shift.applies(6, k, 2 * NM)
    assert not scattering.hard_ball_tan_shift.applies(7, k, 3 * NM)
    assert not scattering.hard_ball_tan_shift.applies(-1, k, NM)
    with pytest.raises(ChemError, match="the orbital must be a whole number, 0 or more"):
        scattering.hard_ball_tan_shift.raw(-1, k, NM)


def test_a_faint_well_is_outside_the_range_of_its_steps() -> None:
    """With k = 0.01 / nm and k0 = 0.001 / nm the steps were off by 4%."""
    scattering = use("scattering")
    assert not scattering.square_well_tan_shift.applies(
        quantity("0.01 nm^-1"), quantity("0.001 nm^-1"), NM
    )
    assert scattering.square_well_tan_shift.applies(
        quantity("0.01 nm^-1"), quantity("0.1 nm^-1"), NM
    )


def test_the_crowd_of_the_golden_rule_stops_at_a_hundred_states() -> None:
    """With 400 states a step is too long for the fastest level and the sum blows up."""
    scattering = use("scattering")
    link, spacing = quantity("0.3 meV"), quantity("1 meV")
    assert scattering.golden_rate.applies(link, spacing, 61)
    assert not scattering.golden_rate.applies(link, spacing, 400)
    assert not scattering.golden_rate.applies(link, spacing, 0)


def test_the_sum_over_angles_needs_enough_slices_for_its_waves() -> None:
    scattering = use("scattering")
    shifts = [exact("1/2")] * 5
    with pytest.raises(ChemError, match="5 partial waves need at least 75 slices"):
        scattering.area_by_angle(shifts, quantity("1 nm^-1"), 60)
    with pytest.raises(ChemError, match="even number of slices"):
        scattering.area_by_angle(shifts, quantity("1 nm^-1"), 0)


def test_scattering_refuses_an_angle_or_energy_that_makes_no_sense() -> None:
    scattering = use("scattering")
    energy, coupling = quantity("2.5 MeV"), quantity("1 MeV fm")
    with pytest.raises(ChemError, match="the angle must be above 0 and at most pi"):
        scattering.rutherford_area(coupling, energy, 0 * pi)
    with pytest.raises(ChemError, match="the energy must be above zero"):
        scattering.rutherford_area(coupling, -energy, pi / 2)
    with pytest.raises(ChemError, match="the k must be above zero"):
        scattering.area_of_partial_waves([exact(1)], 0 * quantity("1 nm^-1"))


def test_a_deuteron_needs_a_scattering_length_above_twice_the_range() -> None:
    scattering = use("scattering")
    mass = use("particles").proton.mass / 2
    with pytest.raises(ChemError, match="more than twice the effective range"):
        scattering.deuteron_binding(quantity("3 fm"), quantity("2 fm"), mass)


def test_a_gas_of_bosons_needs_a_real_atom_and_a_spectrum_that_is_not_empty() -> None:
    cold = use("cold_atoms")
    with pytest.raises(ChemError, match="whole number of protons, 1 or more"):
        cold.atom_is_boson(0, 1)
    with pytest.raises(ChemError, match="at least one excitation"):
        cold.landau_speed([])
    with pytest.raises(ChemError, match="at least one excitation"):
        cold.landau_criterion(quantity("1 m/s"), [], False)
    with pytest.raises(ChemError, match="the speed cannot be below zero"):
        cold.landau_criterion(-quantity("1 m/s"), [(quantity("1 kg m/s"), quantity("1 J"))], False)
    with pytest.raises(ChemError, match="the gap must be above zero"):
        cold.roton_spectrum(
            0 * quantity("1 J"),
            quantity("1.9e10 m^-1"),
            exact("0.16"),
            quantity("1 kg"),
            quantity("240 m/s"),
        )


def test_a_condensate_needs_a_critical_temperature_and_a_temperature_that_is_not_below_zero() -> (
    None
):
    cold = use("cold_atoms")
    with pytest.raises(ChemError, match="the temperature cannot be below zero"):
        cold.condensed_share(-quantity("1 nK"), quantity("1 uK"))
    with pytest.raises(ChemError, match="the critical must be above zero"):
        cold.condensed_share(quantity("1 nK"), 0 * quantity("1 uK"))
    assert not cold.trap_condensate_fraction.applies(0, 30_000, -quantity("1 nK"), quantity("1 uK"))


def test_a_trap_with_too_many_atoms_to_count_is_outside_the_range() -> None:
    cold, frequency = use("cold_atoms"), 2 * pi * quantity("60 Hz")
    assert cold.critical_temperature.applies(100_000_000, frequency)
    assert not cold.critical_temperature.applies(100_000_001, frequency)
    assert not cold.critical_temperature.applies(30_000, -frequency)


def test_a_charge_moving_backwards_fast_is_not_slow() -> None:
    """The range read `speed * 40 < c`, which a speed of -2 c passed."""
    radiating = use("radiating_charges")
    charge, push, c = (
        use("constants").elementary_charge,
        quantity("1e20 m/s^2"),
        use("constants").speed_of_light,
    )
    assert not radiating.larmor_power.applies(charge, push, -2 * c)
    assert radiating.larmor_power.applies(charge, push, -c / 50)


def test_a_velocity_needs_three_components_and_a_ring_needs_a_moving_particle() -> None:
    radiating, constants = use("radiating_charges"), use("constants")
    charge, rest = constants.elementary_charge, use("particles").electron.mass
    with pytest.raises(ChemError, match="the velocity needs three components"):
        radiating.lienard_power(
            charge, (quantity("1 m/s"), quantity("0 m/s")), (quantity("0 m/s^2"),) * 3
        )
    with pytest.raises(ChemError, match="must be above m c"):
        radiating.energy_lost_per_turn(
            charge, rest * constants.speed_of_light**2, rest, quantity("1 m")
        )
    with pytest.raises(ChemError, match="the energy must be above zero"):
        radiating.energy_lost_per_turn(charge, -quantity("1 GeV"), rest, quantity("1 m"))
    with pytest.raises(ChemError, match="the field must be above zero"):
        radiating.thomson_area_from_radiation(0 * quantity("1 V/m"), quantity("500 nm"))


def test_an_antenna_cut_into_pieces_longer_than_a_fifth_of_a_wavelength_is_refused() -> None:
    radiating = use("radiating_charges")
    with pytest.raises(ChemError, match="each piece must be at most a fifth of a wavelength"):
        radiating.radiation_resistance(quantity("10 m"), quantity("1 m"), lambda u: 1)
    with pytest.raises(ChemError, match="the length must be above zero"):
        radiating.radiation_resistance(0 * quantity("1 m"), quantity("1 m"), lambda u: 1)


def test_the_classical_fall_range_does_not_raise_at_its_edge_and_refuses_a_negative_radius() -> (
    None
):
    radiating = use("radiating_charges")
    assert not radiating.fall_time.applies(100 * radiating.classical_electron_radius)
    assert not radiating.fall_time.applies(-radiating.classical_electron_radius)
