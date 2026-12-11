"""Programs for the laws that are named after people: cases that they do not try, and refusals."""

from collections.abc import Callable
from typing import Any

import pytest

from chemlean import ChemError, exact, quantity, sqrt, use

G = quantity("9.81 m/s^2")


def test_a_heavier_wheel_slows_an_atwood_machine_and_an_empty_side_falls_freely() -> None:
    motion = use("guided_motion")
    light, heavy = quantity("1 kg"), quantity("3 kg")
    assert motion.atwood_acceleration(heavy, light, G) == G / 2
    slowed = motion.atwood_with_pulley(heavy, light, quantity("2 kg"), G)
    assert slowed == 2 * G / 5  # a solid wheel counts for half its mass
    assert motion.atwood_acceleration(light, light, G) == 0 * G


def test_a_wave_keeps_its_height_where_nothing_changes() -> None:
    waves, depth = use("shoaling_waves"), quantity("50 m")
    one = quantity("1 m")
    assert waves.step_height(one, depth, depth) == one
    grown = waves.step_height(one, 4 * depth, depth)
    assert grown == quantity(exact("4/3"), "m")  # twice as fast before the step: 2 * 2 / (2 + 1)


def test_sand_of_twice_the_grain_lets_four_times_the_water_through() -> None:
    sand = use("seeping_flow")
    porosity = exact("2/5")
    fine, coarse = (sand.carman_permeability(porosity, quantity(f"{d} mm")) for d in (1, 2))
    assert coarse == 4 * fine
    # 0.4^3 (1 mm)^2 / (180 * 0.6^2), worked out by hand
    assert fine == quantity(exact("64000/64800"), "m^2") * exact("1e-9")


def test_a_strong_enough_shock_squeezes_air_at_most_six_times() -> None:
    shocks, air = use("leaning_shocks"), exact("7/5")
    assert shocks.density_jump(air, 5) == 5
    assert exact("5.99") < shocks.density_jump(air, 100) < 6
    assert shocks.pressure_jump(air, 5) == 29
    assert shocks.mach_behind(air, 5) ** 2 == exact("5/29")


def test_a_lone_whirl_in_still_fluid_stays_where_it_is() -> None:
    flow = use("ideal_flow")
    here = (quantity("1 m"), quantity("2 m"))
    (_, (places, _)) = (None, _last(flow, [quantity("3 m^2/s")], [here]))
    assert tuple(places[0]) == here


def _last(flow: Any, strengths: list[Any], places: list[Any]) -> Any:
    out = flow.follow_whirls(strengths, places, quantity("0.1 s"), 5, ())
    return out if len(out) == 2 else (out[-1], None)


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
]


@pytest.mark.parametrize(("program", "call", "message"), REFUSED)
def test_what_makes_no_sense_is_refused(
    program: str, call: Callable[[Any], object], message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        call(use(program))
