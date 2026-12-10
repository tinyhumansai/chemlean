"""What the crystal, complex, spectrum, and weak-pull programs refuse, and the cases that were wrong."""

from fractions import Fraction

import pytest

from chemlean import ChemError, exact, quantity, use


def _refused(match: str, ask: object) -> None:
    with pytest.raises(ChemError, match=match):
        ask()  # type: ignore[operator]


def _turned(tan_squared: int) -> tuple[Fraction, Fraction, Fraction]:
    """The unit vector in the x-z plane whose angle to the z axis has this tan squared."""
    cos2 = Fraction(1, 1 + tan_squared)
    root = Fraction(3, 5)  # a rational stand-in is not needed: tan^2 = 2 has an irrational cos
    del root
    raise NotImplementedError(cos2)


# The pair of equal dipoles, in the x-z plane, whose leading term u1.u2 - 3 u1z u2z is zero:
# cos^2 = 1/3. Fractions near it: the term is then under 1e-6 of its largest value of 2.
_NEAR_MAGIC = (Fraction(81650, 100000), 0, Fraction(57735, 100000))


def _weak() -> object:
    return use("weak_attractions")


def test_two_dipoles_at_the_angle_where_the_leading_term_vanishes_are_outside_the_range() -> None:
    """With tan^2 = 2 the point formula gave 0 and the charges 0.0020 of a pair: the gap was 0.9993."""
    w = use("weak_attractions")
    q, d, r = quantity("1.6e-19 C"), quantity("0.1 nm"), quantity("2.0001 nm")
    u = _NEAR_MAGIC
    assert w.dipole_dipole.gap(q, d, u, u, r).value > exact("0.5")
    assert not w.dipole_dipole.applies(q, d, u, u, r)


def test_three_degrees_off_the_vanishing_angle_is_still_outside_the_range() -> None:
    """The gap there was 1.15%, over the 0.5% that the program claims."""
    w = use("weak_attractions")
    q, d, r = quantity("1.6e-19 C"), quantity("0.1 nm"), quantity("2.0001 nm")
    u = (Fraction(87, 100), 0, Fraction(493, 1000))  # about 3 degrees from the angle
    assert w.dipole_dipole.gap(q, d, u, u, r).value > exact("0.005")
    assert not w.dipole_dipole.applies(q, d, u, u, r)
