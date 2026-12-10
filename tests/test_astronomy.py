"""Stars and black holes on cases that the library does not try, and what they refuse."""

from fractions import Fraction

import pytest

from chemlean import ChemError, Quantity, exact, quantity, use
from chemlean.checker import check

SOLAR = use("stars").solar_mass
interiors = use("star_interiors")
dead = use("compact_stars")
paths = use("black_hole_paths")
accretion = use("accretion")


def close(a: object, b: object, share: str) -> bool:
    """Whether two numbers differ by at most a share of the second, leaving out their bounds."""
    one, two = (Fraction(x.value if isinstance(x, Quantity) else x) for x in (a, b))  # type: ignore[arg-type]
    return abs(one / two - 1) < exact(share)


# From table 4 of Chandrasekhar, An Introduction to the Study of Stellar Structure (1939).
@pytest.mark.parametrize(
    ("index", "radius", "mass"),
    [("1/2", "2.7528", "3.7871"), ("3/2", "3.65375", "2.71406"), ("2", "4.35287", "2.41105")],
)
def test_stars_have_the_published_shapes(index: str, radius: str, mass: str) -> None:
    made = interiors.ball(index)
    assert close(made.radius, exact(radius), "1e-4")
    assert close(made.mass, exact(mass), "1e-4")


@pytest.mark.parametrize("index", ["5", "-1", "1/3"])
def test_a_star_needs_an_index_that_can_be_built(index: str) -> None:
    with pytest.raises(ChemError, match="the index must be 0, 1/2, 1, and so on up to 9/2"):
        interiors.ball(index)


def test_the_binding_formula_holds_for_an_index_that_was_not_tried() -> None:
    assert interiors.binding_number.gap(exact("2")) < exact("0.0001")


def test_a_white_dwarf_weighs_what_was_asked_for() -> None:
    made = dead.white_dwarf_of(exact("0.8") * SOLAR)
    assert close(made.mass / SOLAR, exact("0.8"), "0.001")


def test_electrons_cannot_hold_more_than_their_limit() -> None:
    with pytest.raises(ChemError, match="cannot hold up this much mass"):
        dead.white_dwarf_of(exact("1.43") * SOLAR)
    with pytest.raises(ChemError, match="weighs less than a tenth of the Sun"):
        dead.light_white_dwarf_radius(SOLAR)


def test_light_neutron_stars_follow_newton() -> None:
    """With weak gravity, the stars of Einstein and Newton are the same one of index 3/2.

    Cold and slow fermions then have a radius that goes as 1 / mass^(1/3).
    """
    one, other = (dead.neutron_star(exact(x)) for x in ("1/50", "1/40"))
    assert close((one.radius / other.radius) ** 3 * one.mass / other.mass, 1, "0.002")


@pytest.mark.parametrize(("turn", "way"), [("1/4", 1), ("1/4", -1), ("99/100", 1)])
def test_the_shadow_formula_holds_for_turns_that_were_not_tried(turn: str, way: int) -> None:
    assert paths.shadow_edge.gap(exact(turn), way) < exact("0.0001")


def test_the_last_orbit_of_a_fast_hole_is_found_by_nudging() -> None:
    assert paths.last_orbit.gap(exact("9/10"), 1) < exact("0.005")


def test_half_the_step_bends_light_the_same(monkeypatch: pytest.MonkeyPatch) -> None:
    """The steps are short enough that the angle has settled, even close to the shadow."""

    def bent(steps: int) -> Quantity:
        follow = paths.follow.__globals__
        made = follow["_steps"]
        with monkeypatch.context() as patch:
            patch.setitem(follow, "_steps", lambda *a: made(*a[:6], steps))
            angle: Quantity = paths.bend(exact("5.5"))
        return angle

    assert close(bent(32), bent(64), "1e-5")


def test_light_that_is_caught_has_no_way_out() -> None:
    with pytest.raises(ChemError, match="falls in, so it has no way out"):
        paths.bend(exact(5))
    with pytest.raises(ChemError, match="sent at the middle"):
        paths.light_path(0)


@pytest.mark.parametrize(("start", "end"), [(2, 1), (10, 10), (10, 0)])
def test_a_fall_starts_outside_and_ends_before_the_middle(start: int, end: int) -> None:
    with pytest.raises(ChemError, match="must start outside the edge"):
        paths.time_to_fall(start, end)


def test_a_body_that_stays_put_is_not_moved_by_symmetry() -> None:
    """Circles of any size leave nothing that pulls in or out, and a wrong turning does."""
    energy, turning = paths.circle(exact(12), exact("1/2"))
    states = paths.approach(exact("1/12"), exact(0), energy, turning, 1, exact("1/2"))
    for _ in range(100):
        near, _ = next(states)
    assert close(near, exact("1/12"), "1e-9")


def test_a_disc_is_four_times_hotter_for_256_times_the_power() -> None:
    size = quantity("100 km")
    low, high = (
        accretion.hottest(10 * SOLAR, power * quantity("1e30 W"), size) for power in (1, 256)
    )
    assert close(high / low, 4, "1e-9")
    with pytest.raises(ChemError, match="no heat further in"):
        accretion.disc_heat(SOLAR, quantity("1 kg/s"), size, size)


def test_stars_are_found_by_name_wherever_they_are_kept() -> None:
    """`stars` moved from one folder to another, and programs must not notice."""
    result = check(
        "from chemlean import *\nstars = use('stars')\n"
        "@theorem\ndef it_shines():\n    return stars.sun.brightness > quantity('1 W')\n"
    )
    assert result.ok, result.problems
