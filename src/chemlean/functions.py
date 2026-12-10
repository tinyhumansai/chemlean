"""Roots, exponentials, logarithms, and waves, each with a guaranteed error bound.

Each function works on whole numbers scaled by a power of two, called ulps below. The
working precision has `_GUARD` bits to spare, and the bounds on lost ulps are generous, so
that they are easy to check by hand:

- Dropping the fraction of a division loses less than 1 ulp, and a term takes two of them.
  Later terms carry that error on, multiplied by at most e^|x| in total. Arguments are
  first reduced to |x| < 4, so each term costs under 2 * e^4 < 128 ulps.
- A series stops once its terms are at most 1 ulp and at least halving, so the terms left
  out add up to about 1 ulp. Because each term of a longer series gains bits faster, one
  needs far fewer than 2^12 terms, and loses fewer than the 2^20 ulps that `_LOST` allows.
"""

from fractions import Fraction
from functools import cache
from math import isqrt

from chemlean.errors import ChemError
from chemlean.balls import PRECISION
from chemlean.units import Quantity, as_quantity

_GUARD = 48
_LOST = 2**20


def _plain(x: object, name: str) -> Quantity:
    """Read an argument that must have no unit."""
    value = as_quantity(x)
    if value is None:
        raise ChemError(f"cannot take {name} of {x!r}: it is not an exact number or quantity")
    if any(value.dimension):
        raise ChemError(f"cannot take {name} of {value}: divide by a unit first")
    return value


def _result(value: Fraction, error: Fraction) -> Quantity:
    return Quantity.bounded(value, (0,) * 7, error)


def _smallness(x: Fraction) -> int:
    """How many leading zero bits `x` has, so that small results keep their precision."""
    return max(0, x.denominator.bit_length() - abs(x.numerator).bit_length() + 1)


def _arctan_inverse(n: int, sign: int, bits: int) -> int:
    """The sum of n^-k / k for odd k, with signs alternating if `sign` is -1."""
    power = total = (1 << bits) // n
    k, factor = 1, 1
    while power:
        power //= n * n
        k, factor = k + 2, factor * sign
        total += factor * (power // k)
    return total


@cache
def _pi(bits: int) -> int:
    """Pi in ulps of 2^-bits, within 2 ulps (Machin's formula)."""
    wide = bits + _GUARD
    quarter = 4 * _arctan_inverse(5, -1, wide) - _arctan_inverse(239, -1, wide)
    return 4 * quarter >> _GUARD


@cache
def _log_2(bits: int) -> int:
    """The natural logarithm of 2 in ulps of 2^-bits, within 2 ulps."""
    return 2 * _arctan_inverse(3, 1, bits + _GUARD) >> _GUARD


def _series(x: int, bits: int) -> tuple[int, int, int]:
    """The cosine, sine, and exponential of `x`, all in ulps of 2^-bits, for |x| < 4.

    They share the terms x^n / n!, and differ only in which they take and with what sign.
    """
    one = 1 << bits
    cosine, sine, exponential = one, 0, one
    term, n = one, 0
    while abs(term) > 1 or n < 8:
        n += 1
        term = (term * x >> bits) // n
        exponential += term
        signed = -term if n % 4 in (2, 3) else term
        if n % 2:
            sine += signed
        else:
            cosine += signed
    return cosine, sine, exponential


def _wave(x: Fraction) -> tuple[Fraction, Fraction, Fraction]:
    """The cosine and sine of an exact angle, and a bound on the error of both."""
    bits = PRECISION + _GUARD + int(abs(x)).bit_length() + _smallness(x)
    angle = round(x * 2**bits)
    # Enough bits that subtracting every full turn leaves an angle between -pi and pi.
    turns = round(Fraction(angle, 2 * _pi(bits)))
    angle -= 2 * turns * _pi(bits)
    cosine, sine, _ = _series(angle, bits)
    ulp = Fraction(1, 2**bits)
    return cosine * ulp, sine * ulp, (_LOST + 4 * abs(turns)) * ulp


def _sine_or_cosine(x: object, name: str) -> Quantity:
    angle = _plain(x, name)
    if not angle.value and not angle.error:
        return _result(Fraction(name == "cos"), Fraction(0))
    cosine, sine, lost = _wave(angle.value)
    # Neither function is ever steeper than 1, so an error in the angle does not grow.
    error = lost + angle.error
    if error >= 1:
        return _result(Fraction(0), Fraction(1))
    return _result(cosine if name == "cos" else sine, error)


def cos(x: object) -> Quantity:
    """The cosine of an angle in radians."""
    return _sine_or_cosine(x, "cos")


def sin(x: object) -> Quantity:
    """The sine of an angle in radians."""
    return _sine_or_cosine(x, "sin")


_LARGEST_POWER = 60_000


def _exp(x: Fraction) -> tuple[Fraction, Fraction]:
    """e to an exact power, and a bound on the error."""
    if x < -_LARGEST_POWER:
        # e^-60000 is below 2^-80000.
        return Fraction(0), Fraction(1, 2**80_000)
    bits = PRECISION + _GUARD + 20
    doublings = round(x * 2**bits / _log_2(bits))
    rest = round(x * 2**bits) - doublings * _log_2(bits)
    scale = Fraction(2) ** (doublings - bits)
    return _series(rest, bits)[2] * scale, (_LOST + 4 * abs(doublings)) * scale


def exp(x: object) -> Quantity:
    """The number e raised to the power `x`."""
    power = _plain(x, "exp")
    if power.most > _LARGEST_POWER:
        raise ChemError(f"exp({power}) is too large to compute")
    if not power.value and not power.error:
        return _result(Fraction(1), Fraction(0))
    value, lost = _exp(power.value)
    if not power.error:
        return _result(value, lost)
    # The curve only steepens, so the upper end of the bounds is the furthest away.
    high, high_lost = _exp(power.most)
    return _result(value, high - value + high_lost + 2 * lost)


def log(x: object) -> Quantity:
    """The natural logarithm of a positive number. `log(x) / log(10)` is base ten."""
    number = _plain(x, "log")
    if number.least <= 0:
        raise ChemError(f"cannot take log of {number}: it must be above zero")
    value = number.value
    if value == 1 and not number.error:
        return _result(Fraction(0), Fraction(0))
    halvings = value.numerator.bit_length() - value.denominator.bit_length()
    rest = value / Fraction(2) ** halvings
    if rest > Fraction(4, 3):
        halvings, rest = halvings + 1, rest / 2
    elif rest < Fraction(2, 3):
        halvings, rest = halvings - 1, rest * 2
    bits = PRECISION + _GUARD + (_smallness(value - 1) if value != 1 else 0)
    # log(m) = 2 (z + z^3/3 + z^5/5 + ...) where z = (m - 1) / (m + 1), so |z| <= 1/5.
    z = round((rest - 1) / (rest + 1) * 2**bits)
    square = z * z >> bits
    power, total, k = z, z, 1
    while abs(power) > 1:
        power = power * square >> bits
        k += 2
        total += power // k
    ulp = Fraction(1, 2**bits)
    result = (2 * total + halvings * _log_2(bits)) * ulp
    # The curve is steepest at the lower end: -log(1 - r) <= r / (1 - r).
    ratio = number.error / value
    return _result(result, (_LOST + 4 * abs(halvings)) * ulp + ratio / (1 - ratio))


def sqrt(x: object) -> Quantity:
    """The square root of a number or quantity, such as `sqrt(quantity("9 m^2"))`.

    The root of a perfect square is exact.
    """
    square = as_quantity(x)
    if square is None:
        raise ChemError(f"cannot take sqrt of {x!r}: it is not an exact number or quantity")
    if any(power % 2 for power in square.dimension):
        raise ChemError(f"cannot take sqrt of {square}: its unit is not the square of a unit")
    if square.least < 0:
        raise ChemError(f"cannot take sqrt of {square}: it could be below zero")
    dimension = tuple(power // 2 for power in square.dimension)
    top, bottom = square.value.numerator, square.value.denominator
    exact = Fraction(isqrt(top), isqrt(bottom))
    if exact**2 == square.value:
        root, lost = exact, Fraction(0)
    else:
        shift = PRECISION + _GUARD + max(0, bottom.bit_length() - top.bit_length())
        root = Fraction(isqrt((top << 2 * shift) // bottom), 2**shift)
        lost = Fraction(1, 2**shift)
    # |sqrt(v + d) - sqrt(v)| = |d| / (sqrt(v + d) + sqrt(v)) <= |d| / sqrt(v).
    error = lost + (square.error / root if square.error else 0)
    return Quantity.bounded(root, dimension, error)


pi = _result(
    Fraction(_pi(PRECISION + _GUARD), 2 ** (PRECISION + _GUARD)), Fraction(1, 2**PRECISION)
)
"""The circumference of a circle over its diameter."""
