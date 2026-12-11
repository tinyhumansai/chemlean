"""Programs for the laws that are named after people: cases that they do not try, and refusals."""

from collections.abc import Callable
from typing import Any

import pytest

from chemlean import ChemError, agrees, exact, pi, quantity, sqrt, use

G = quantity("9.81 m/s^2")


def test_a_heavier_wheel_slows_an_atwood_machine_and_an_empty_side_falls_freely() -> None:
    motion = use("guided_motion")
    light, heavy = quantity("1 kg"), quantity("3 kg")
    assert motion.atwood_acceleration(heavy, light, G) == G / 2
    slowed = motion.atwood_with_pulley(heavy, light, quantity("1 kg"), G)
    assert slowed == 2 * G / 5  # the wheel turns as one more kilogram would move
    assert motion.atwood_acceleration(light, light, G) == 0 * G


def test_a_wave_keeps_its_height_where_nothing_changes() -> None:
    waves, depth = use("shoaling_waves"), quantity("50 m")
    one = quantity("1 m")
    assert waves.step_height(one, depth, depth) == one
    grown = waves.step_height(one, 4 * depth, depth)
    assert agrees(grown, one * 4 / 3)  # twice as fast before the step: 2 * 2 / (2 + 1)


def test_sand_of_twice_the_grain_lets_four_times_the_water_through() -> None:
    sand = use("seeping_flow")
    porosity = exact("2/5")
    fine, coarse = (sand.carman_permeability(porosity, quantity(f"{d} mm")) for d in (1, 2))
    assert coarse == 4 * fine
    # 0.4^3 (1 mm)^2 / (180 * 0.6^2), worked out by hand
    assert fine == quantity("1 mm^2") * exact("0.064") / exact("64.8")


def test_a_strong_enough_shock_squeezes_air_at_most_six_times() -> None:
    shocks, air = use("leaning_shocks"), exact("7/5")
    assert shocks.density_jump(air, 5) == 5
    assert exact("5.99") < shocks.density_jump(air, 100) < 6
    assert shocks.pressure_jump(air, 5) == 29
    assert agrees(shocks.mach_behind(air, 5) ** 2, exact("5/29"))


def test_a_lone_whirl_in_still_fluid_stays_where_it_is() -> None:
    flow = use("ideal_flow")
    here = (quantity("1 m"), quantity("2 m"))
    states = flow.follow_whirls([quantity("3 m^2/s")], [here], quantity("0.1 s"), 5)
    assert all(tuple(state) == here for state in states)


def test_molecules_four_times_as_heavy_leave_through_a_hole_half_as_fast() -> None:
    gas = use("escaping_gas")
    density, hole = quantity("1e20 m^-3"), quantity("1 um^2")
    light, heavy = (
        gas.effusion_rate(density, hole, quantity(f"{m}e-27 kg"), quantity("300 K"))
        for m in (4, 16)
    )
    assert agrees(light, 2 * heavy)


def test_a_balanced_mix_of_velocities_is_left_alone_by_collisions_and_another_is_not() -> None:
    gas, rate = use("gas_out_of_balance"), quantity("1 s^-1")
    shares = gas.discrete_maxwellian(exact("1/7"), exact("3/2"), exact("2/3"), exact("1/4"))
    assert all(
        change == 0 * rate for change in gas.collision_change(gas.nine, shares, rate).values()
    )
    shares[(1, 0)] *= 2
    moved = gas.collision_change(gas.nine, shares, rate)
    assert any(change != 0 * rate for change in moved.values())
    assert sum(moved.values()) == 0 * rate  # no molecule is lost


def test_sheets_of_charge_spread_evenly_do_not_push_each_other() -> None:
    plasma = use("charged_crowds")
    assert plasma.sheet_pushes([exact(n) / 6 for n in (1, 3, 5)]) == [0, 0, 0]
    assert sum(plasma.sheet_pushes([exact("0.1"), exact("0.2"), exact("0.9")])) == 0


def test_a_steady_coefficient_gives_a_voltage_in_proportion_to_the_span() -> None:
    metals, s = use("heat_to_voltage"), quantity("40e-6 V/K")
    voltage = metals.pair_voltage(s, s, s, quantity("300 K"), quantity("350 K"))
    assert voltage == s * quantity("50 K")


def test_a_bar_whose_stress_grows_with_its_strain_necks_when_stretched_e_times() -> None:
    metals = use("bent_metals")
    assert abs(metals.peak_load(lambda strain: strain) - 1) < exact("1e-5")


def test_light_takes_longer_around_a_corner_and_in_glass() -> None:
    light, m = use("least_time"), quantity("1 m")
    start, corner, end = (0 * m, 0 * m), (3 * m, 0 * m), (3 * m, 4 * m)
    straight = light.light_time([start, end], [1])
    assert agrees(light.light_time([start, corner, end], [1, 1]) / straight, exact("7/5"))
    assert agrees(light.light_time([start, end], [exact("3/2")]) / straight, exact("3/2"))


def test_twice_the_turns_give_four_times_the_inductance_and_a_flux_pulls_either_way() -> None:
    iron = use("magnetic_circuits")
    path = quantity("1e6 H^-1")
    assert iron.inductance(200, path) == 4 * iron.inductance(100, path)
    flux, area = quantity("1 mT m^2"), quantity("10 cm^2")
    assert agrees(iron.pull(flux, area), iron.pull(-flux, area))


def test_a_matte_ball_half_lit_looks_a_third_as_bright_as_a_full_one() -> None:
    ground = use("rough_surfaces")
    assert agrees(ground.ball_phase(0), 1)
    assert agrees(ground.ball_phase(pi / 2) * pi, 1)  # 1 / pi, and not a half
    assert ground.albedo(0, 0, 1) == 1  # grains that absorb nothing send all light back


def test_twice_the_wavelength_is_twice_the_photons_and_twice_the_current() -> None:
    metal, power = use("photocurrents"), quantity("1 mW")
    short, long = (metal.saturation_current(power, quantity(f"{n} nm"), 1) for n in (200, 400))
    assert agrees(long, 2 * short)


def test_half_the_light_of_a_galaxy_is_inside_its_half_light_radius() -> None:
    galaxy = use("galaxy_shapes")
    for n in (1, 2, exact("5/2"), 6):
        # the program says that its constant is off by up to 4e-6 of itself
        assert abs(galaxy.light_inside(n, 1) - exact("1/2")) < exact("1e-5")
    assert agrees(galaxy.brightness_ratio(25, 15), 10000)


def test_a_ladder_with_slow_steps_glows_from_above_too() -> None:
    glow = use("glowing_molecules")
    per_s = quantity("1 s^-1")
    rungs = glow.ladder(glow.state(per_s, per_s, 0 * per_s), glow.state(0 * per_s, per_s, per_s))
    assert glow.photons(rungs) == [exact("1/2"), exact("1/4")]
    assert glow.share_from_lowest(rungs) == exact("1/3")
    assert glow.lowest_yield(rungs) == exact("1/2")


def test_a_slow_excitation_is_sound_and_a_fast_one_is_a_free_atom() -> None:
    pairs, push = use("paired_excitations"), quantity("1 peV")
    assert agrees(pairs.excitation_energy(2 * push, push), sqrt(exact(8)) * push)
    slow, fast = push / 10**6, push * 10**6
    assert abs(pairs.excitation_energy(slow, push) / sqrt(2 * slow * push) - 1) < exact("1e-6")
    assert abs((pairs.excitation_energy(fast, push) - fast) / push - 1) < exact("1e-5")
    assert agrees(pairs.quasiparticle_energy(-3 * push, 4 * push), 5 * push)


def test_levels_and_averages_of_an_ion_grow_with_its_charge() -> None:
    slopes = use("energy_slopes")
    assert slopes.hydrogen_level(1, 2, 3) == exact("-9/32")  # n = 4, so -z^2 / 32
    assert slopes.radial_average(1, 2, 3, -1) == exact("3/16")  # z / n^2


def test_a_beam_settles_32_times_sooner_at_twice_the_energy() -> None:
    beams, radius = use("self_polarizing_beams"), quantity("500 m")
    slow, fast = (beams.build_up_time(quantity(f"{e} GeV"), radius) for e in (10, 20))
    assert agrees(slow, 32 * fast)
    toward, away = beams.flip_rates(quantity("10 GeV"), radius)
    assert agrees((toward - away) / (toward + away), beams.polarization_limit)


def test_a_tensor_of_rank_one_turns_at_most_half_a_helicity() -> None:
    limits = use("massless_limits")
    assert [limits.survives(1, exact(n) / 2) for n in range(4)] == [True, True, False, False]
    assert [limits.survives(2, n) for n in range(3)] == [True, True, False]


def test_levels_may_carry_whole_numbers() -> None:
    atoms = use("stripped_atoms")
    (protons, electrons, levels), after = atoms.spectrum("Mg I"), atoms.spectrum("Al II")
    whole = tuple((name, term, int(j), energy) for name, term, j, energy in levels)
    assert atoms.displaced_levels((protons, electrons, whole), after)
    assert atoms.hund_term({(2, 1): 3}) == (4, 0)  # nitrogen: three spins one way


def test_the_faces_of_a_cube_meet_at_the_angles_of_a_cube() -> None:
    crystals, edge = use("crystal_shapes"), quantity("3 angstrom")
    cube = (edge, edge, edge)
    assert agrees(crystals.plane_spacing("orthorhombic", cube, (1, 2, 2)), edge / 3)
    cosine = crystals.face_cosine("orthorhombic", cube, (1, 1, 1), (1, 0, 0))
    assert agrees(cosine**2, exact("1/3"))


def test_a_formula_twice_as_long_holds_twice_the_heat() -> None:
    heats = use("heat_of_compounds")
    assert heats.kopp_sum({"Na": 2, "Cl": 2}) == 2 * heats.kopp_sum({"Na": 1, "Cl": 1})


REFUSED: list[tuple[str, Callable[[Any], object], str]] = [
    ("guided_motion", lambda p: p.atwood_acceleration(-1, 2, G), "first mass must be a quantity"),
    ("guided_motion", lambda p: p.wedge_accelerations(0, 3, 1, 0, 10), "mass must be above zero"),
    ("shoaling_waves", lambda p: p.step_height(quantity("1 m"), 4, 1), "must be a quantity in m"),
    (
        "ideal_flow",
        lambda p: p.sphere_pressure_force(quantity("1 s"), 1, 1),
        "radius must be a quantity in m",
    ),
    ("seeping_flow", lambda p: p.carman_permeability(1, quantity("1 mm")), "between 0 and 1"),
    ("seeping_flow", lambda p: p.bundle_permeability((), quantity("1 m^2")), "a bundle needs"),
    ("uneven_flow", lambda p: p.poiseuille(True, quantity("1 m")), "speed on the axis must be"),
    (
        "settling",
        lambda p: p.spreading_cloud("x", None, None, None),
        "must be a quantity in s or a unit of its kind",
    ),
    ("leaning_shocks", lambda p: p.pressure_jump(1, 2), "heat capacities must be above 1"),
    ("leaning_shocks", lambda p: p.density_jump(exact("7/5"), exact("1/2")), "Mach"),
    ("hovering_drops", lambda p: p.puddle_thickness(None), "give a liquid"),
    ("escaping_gas", lambda p: p.mean_free_path(None, quantity("1 nm")), "density must be a"),
    ("gas_out_of_balance", lambda p: p.discrete_maxwellian(1, 0, 1, 1), "above zero, not 0"),
    ("gas_out_of_balance", lambda p: p.collide_row([], 1), "give a row as a tuple of places"),
    ("crowd_correlations", lambda p: p.stiffening_spring(True), "a stiffness above zero"),
    ("crowd_correlations", lambda p: p.crowd({}, 4, "4"), "total of the places must be a whole"),
    ("charged_crowds", lambda p: p.sheet_pushes([exact("3/2")]), "must be in the box"),
    ("charged_crowds", lambda p: p.sheet_energy([0], None), "speeds must be a list of numbers"),
    ("charged_crowds", lambda p: p.langmuir_wave(1), "above 1/2"),
    ("heat_to_voltage", lambda p: p.peltier_coefficient(1, quantity("300 K")), "a quantity in V/K"),
    ("bent_metals", lambda p: p.true_strain(-1), "a bar cannot shrink to nothing"),
    ("bent_metals", lambda p: p.peak_load(3), "give the curve as a function"),
    ("least_time", lambda p: p.light_time([], [1]), "stops must be a non-empty list"),
    ("least_time", lambda p: p.into_glass(0), "index must be"),
    ("magnetic_circuits", lambda p: p.in_series(), "at least one reluctance"),
    ("magnetic_circuits", lambda p: p.pull(True, quantity("1 m^2")), "flux must be a quantity"),
    ("rough_surfaces", lambda p: p.ball_phase(4), "from 0 .full. to pi .new."),
    ("rough_surfaces", lambda p: p.albedo(0, 0, 0), "light must be able to leave"),
    ("photocurrents", lambda p: p.saturation_current(1, 1, 1), "power must be a quantity in W"),
    ("galaxy_shapes", lambda p: p.light_inside(0, 1), "Sersic index n must be above zero"),
    ("galaxy_shapes", lambda p: p.light_inside(4, 0), "radius must be above zero"),
    ("glowing_molecules", lambda p: p.ladder(), "at least two states"),
    ("glowing_molecules", lambda p: p.crossing_coupled("n", ("pi", "pi*")), "two orbital kinds"),
    ("paired_excitations", lambda p: p.sound_speed(0, 1, 1), "density must be a quantity"),
    ("paired_excitations", lambda p: p.excitation_energy(1, 1), "kinetic must be an energy"),
    ("energy_slopes", lambda p: p.hydrogen_level(-1, 0, 1), "need whole nodes"),
    ("energy_slopes", lambda p: p.radial_average(0, 0, 1, -3), "the integral blows up"),
    ("self_polarizing_beams", lambda p: p.build_up_time(45, 3000), "energy must be a quantity"),
    ("massless_limits", lambda p: p.survives(3, 1), "a current has rank 1"),
    ("massless_limits", lambda p: p.survives(1, exact("1/3")), "a helicity is 0, 1/2, 1"),
    ("stripped_atoms", lambda p: p.spectrum("Xx I"), "not in the tables"),
    ("stripped_atoms", lambda p: p.ion_configuration(None, 1), "is not an element"),
    ("crystal_shapes", lambda p: p.edge_shares("NaCl2", "NaCl"), "not a listed salt"),
    ("heat_of_compounds", lambda p: p.kopp_sum({"Na": 0}), "whole numbers above zero"),
]


@pytest.mark.parametrize(("program", "call", "message"), REFUSED)
def test_what_makes_no_sense_is_refused(
    program: str, call: Callable[[Any], object], message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        call(use(program))
