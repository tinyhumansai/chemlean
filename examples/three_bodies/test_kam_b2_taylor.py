"""Tests of the Taylor models of `kam_b2_taylor`. CI does not run them; run them by hand:

    uv run pytest examples/three_bodies/test_kam_b2_taylor.py

They take under a minute.
"""

import runpy
import sys
from fractions import Fraction
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import kam_b2_fence as fence  # noqa: E402
import kam_b2_taylor as tm  # noqa: E402


def _model(s: tm.Shape, c0: Fraction, linear: tuple[Fraction, Fraction]) -> tm.Model:
    c = [0] * s.size
    c[0] = tm._down(c0)
    c[s.place[(1, 0, 0)]] = tm._down(linear[0])
    c[s.place[(0, 1, 0)]] = tm._down(linear[1])
    return tm.Model(s, tuple(c), 0)


CORNERS = [(Fraction(a), Fraction(b)) for a in (-1, 0, 1) for b in (-1, 0, 1)]


def test_a_product_holds_the_product_at_every_corner() -> None:
    """A product holds the product at every corner."""
    s = tm.shape(2, 1)
    a = _model(s, Fraction(2), (Fraction(1, 3), Fraction(1, 5)))
    b = _model(s, Fraction(-1, 2), (Fraction(1, 7), Fraction(-1, 4)))
    product = tm.times(tm.times(a, b), a)  # degree 3 is left out, so the rest is not 0
    assert product.e > 0
    for xi in CORNERS:
        x = 2 + xi[0] / 3 + xi[1] / 5
        y = Fraction(-1, 2) + xi[0] / 7 - xi[1] / 4
        value, rest = product.at(xi)
        assert abs(value - x * y * x) <= rest


def test_one_over_a_model_holds_one_over_each_value() -> None:
    """One over a model holds one over each value."""
    s = tm.shape(4, 2)
    a = _model(s, Fraction(5, 2), (Fraction(1, 2), Fraction(-1, 3)))
    for f, exact in (
        (tm.inverse, lambda x: 1 / x),
        (tm.inverse_root_cubed, lambda x: x**-1.5),
    ):
        model = f(a)
        for xi in CORNERS:
            x = Fraction(5, 2) + xi[0] / 2 - xi[1] / 3
            value, rest = model.at(xi)
            assert abs(float(value) - exact(float(x))) <= float(rest) + 1e-12


def test_refuses_a_power_of_a_model_that_may_be_0() -> None:
    """Refuses a power of a model that may be 0."""
    s = tm.shape(2, 1)
    with pytest.raises(ValueError, match="too wide"):
        tm.inverse(_model(s, Fraction(1, 2), (Fraction(1, 3), Fraction(1, 4))))


def test_kantorovich_refuses_a_slope_that_is_too_flat() -> None:
    """Kantorovich refuses a slope that is too flat."""
    assert tm._kantorovich(tm.ONE, tm.ONE // 100, Fraction(10)) is None
    assert tm._kantorovich(tm.ONE // 10**6, tm.ONE, Fraction(10)) is not None


@pytest.fixture
def named(monkeypatch: pytest.MonkeyPatch) -> dict[str, object]:
    """The functions of `for_ever_fence_named`, without checking its theorems (that takes long)."""
    import chemlean

    monkeypatch.setattr(chemlean, "use", lambda name: None)
    monkeypatch.setattr(chemlean, "theorem", lambda claim: claim)
    return runpy.run_path(str(HERE / "for_ever_fence_named.chem.py"))


def test_a_point_agrees_with_the_200_bit_stepper_of_the_named_start(
    named: dict[str, object],
) -> None:
    """A point agrees with the 200 bit stepper of the named start."""
    """A point agrees with the 200 bit stepper of the named start."""
    setting = tm.Setting(Fraction(named["_ENERGY"]), Fraction(named["_SCALE"]), 36, Fraction(1, 5))
    start = (Fraction(1, 10), Fraction(1, 50))
    mine = tm.point_return(start, Fraction(0), setting)
    theirs = named["_return"](*start)  # type: ignore[operator]
    for (middle, radius), q in zip(mine, theirs, strict=True):
        assert radius < Fraction(1, 10**20)
        assert abs(middle - (q.least + q.most) / 2) <= radius + (q.most - q.least) / 2


def _small_disc() -> tuple[tm.Disc, tm.Setting]:
    setting = tm.Setting(fence.ENERGY, fence.SCALE, 16, Fraction(1, 4))
    centre = (Fraction(1779, 10000), Fraction(0))
    until = tm.return_time(centre, setting)
    disc = tm.disc(centre, Fraction(1, 100), setting, 3, 1, until, tm.rotation())
    return disc, setting


def test_a_disc_holds_the_return_of_each_point_and_a_wrong_rest_is_caught() -> None:
    """A disc holds the return of each point and a wrong rest is caught."""
    disc, _ = _small_disc()
    points = tm.Setting(fence.ENERGY, fence.SCALE, 30, Fraction(1, 5))
    wrong = tm.Model(disc.x.s, disc.x.c, 0)  # the rest of degree 4 and beyond, dropped
    caught = False
    for xi in [
        (Fraction(1), Fraction(0)),
        (Fraction(-1), Fraction(1)),
        (Fraction(0), Fraction(-1)),
    ]:
        start = (disc.centre[0] + xi[0] / 100, disc.centre[1] + xi[1] / 100)
        point = tm.point_return(start, Fraction(0), points)
        assert tm.encloses(disc.x, xi, point[0])
        assert tm.encloses(disc.y, xi, point[1])
        caught = caught or not tm.encloses(wrong, xi, point[0])
    assert caught


def test_the_discs_cover_the_region_with_room() -> None:
    """The discs cover the region with room."""
    radius = fence.needed_radius(20)
    assert Fraction(74, 1000) < radius < Fraction(76, 1000)
    assert fence.needed_radius(40) < radius


def test_refuses_a_return_that_is_not_the_next_nearest_moment() -> None:
    """Refuses a return that is not the next nearest moment."""
    setting = tm.Setting(fence.ENERGY, fence.SCALE, 24, Fraction(1, 5))
    centre = (Fraction(1779, 10000), Fraction(0))
    first = tm.return_time(centre, setting)
    state, steps = tm.integrate(tm.start(centre, Fraction(0), setting, 0), 2 * first, setting)
    _, window = tm._event(state, setting)
    with pytest.raises(ValueError, match="nearest moment may come sooner"):
        tm._next_check(steps, window, 2 * first)


def test_a_bound_with_a_huge_denominator_is_written_as_a_short_one_above_it() -> None:
    """A bound with thousands of digits is rounded up to one that `str` can write."""
    huge = Fraction(3**9000 + 1, 3**9000 * 7)
    short = fence._rounded_up(huge)
    assert short >= huge
    assert short - huge <= Fraction(1, 2**64)
    assert len(str(short)) < 60
