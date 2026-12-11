"""What a KAM theorem asks of a closed curve, as one inequality between exact numbers.

A closed curve that a map of the plane takes to itself is a fence: what starts inside stays inside.
A computer can never find such a curve exactly. It finds a curve K that the map takes *nearly* to
itself, turned by a share w of a turn. The theorem of Figueras, Haro, and Luque then says when a true
curve is near K. It asks for a list of bounds, and one inequality between them.

1. `KamNumbers` holds the bounds. Each is a fraction, and a program that fills them in has to say
   why each holds.
2. `what_the_kam_theorem_asks` puts them into the inequality of the paper. It is the same arithmetic
   as the paper's section 5.6, for a curve in the plane, written out line by line.
3. `the_kam_theorem_of_figueras_haro_luque` is the theorem itself. It is the one step that is not
   shown: a `sorry` that names the paper.

`for_ever_fence_named` fills in the numbers for one start, and the inequality holds there. This file
also holds what is exact about start B2 of note 4, where the third moves at 1/2: its energy, and a
share w that is far from all fractions. What is still missing for B2 is a bound on the return map
over complex points around its curve. Note 9 says why, with the numbers that were measured.

**What it does not say.** Nothing here bounds a map. The numbers come from elsewhere.
"""

from dataclasses import dataclass as _dataclass
from fractions import Fraction

from chemlean import *

_fence = use("for_ever_fence")

_ONE = quantity("1")

# --- 1. The theorem, and its constants. ---

_SHRINK, _END = 2, 10  # a1 and a2 of the paper: how fast the strips shrink, and how much is left.
_RUSSMANN = exact("0.0905")
_EXTRA = exact("1/50")  # How much more than each bound the theorem may let the true curve have.


@theorem
def the_constant_of_russmann():
    """c = sqrt(2^(n - 3) zeta(2, 2^t) Gamma(2 t + 1)) / (2 pi)^t is below 0.0905 for n = t = 1.

    zeta(2, 2) is 1 / 4 + 1 / 9 + ... = pi^2 / 6 - 1. This is equation (96) of the paper, the plain
    one, without the help of a computer.
    """
    return (pi**2 / 6 - 1) * 2 / 4 / (2 * pi) ** 2 < _RUSSMANN**2


@theorem
def the_kam_theorem_of_figueras_haro_luque():
    """If `what_the_kam_theorem_asks` gives a number below 1, a true closed curve is near K.

    Let P keep area on a ring, without moving the ring in or out. Let it have the bounds of
    `KamNumbers`, for complex numbers near the ring, and let K turn by a share w with
    |k w - l| >= gamma / k for all whole k > 0 and l. If the number that has to be below 1 is below
    1, then P has a closed curve that it turns by w exactly. It is within `near` of K, in a strip of
    a tenth of the width.
    """
    return the_constant_of_russmann() and sorry(
        "known: J.-Ll. Figueras, A. Haro and A. Luque, Rigorous computer-assisted application of"
        " KAM theory: a modern approach, Found. Comput. Math. 17 (2017) 1123-1193, Theorem 2.5,"
        " with the constants of its section 5.6, equations (108) and (109) (arXiv:1601.00084)"
    )


@_dataclass(frozen=True)
class KamNumbers:
    """The bounds that the theorem asks for, for a map P of the plane and a curve K.

    The coordinates are an angle, in turns, and a size J, with P near the plain turn by w at
    J = 1. Area in them is a fixed multiple of area in the plane.

    - `rest_angle`, `rest_size`: bounds on how far P is from the plain turn, in the angle and in J,
      for all angles with an imaginary part up to `far`, and all complex J within `band` of 1.
    - `strip`: K is looked at for t with an imaginary part up to this. It is rho of the paper.
    - `waves`, `sizes`: how far K(t) is from (t, 1) in that strip, in the angle and in J.
    - `steep`, `steeper`: the same for the rates of the two parts of K.
    - `twist`: a lower bound on the size of the average of T, the twist along K.
    - `gamma`: |k w - l| >= gamma / k for all whole k > 0 and l (tau = 1).
    - `miss`: a bound on P(K(t)) - K(t + w), in both parts, in the strip.
    """

    rest_angle: Fraction
    rest_size: Fraction
    far: Fraction
    band: Fraction
    strip: Fraction
    waves: Fraction
    sizes: Fraction
    steep: Fraction
    steeper: Fraction
    twist: Fraction
    gamma: Fraction
    miss: Fraction


@_dataclass(frozen=True)
class KamAnswer:
    """What the theorem makes of `KamNumbers`.

    `dist` is how far K is from the edge of the region where P is bounded; it has to be above 0.
    `asked` has to be below 1. `near` bounds how far the true curve is from K. `allowed` is the
    largest `miss` for which `asked` is still 1, with all the other numbers as they are. `near`
    holds for t with an imaginary part up to `narrow`, which is `strip` / a2.
    """

    dist: Fraction
    asked: Fraction
    near: Fraction
    narrow: Fraction
    allowed: Fraction


def what_the_kam_theorem_asks(numbers):
    """The inequality of Theorem 2.5, in the form of the paper's section 5.6, for n = 1 and tau = 1.

    The names are those of the paper. Our coordinates are the angle and J. The matrix of the area
    is constant, so it counts 1 and its rates 0. The 1-form is J times the angle, so the norm of
    its rate is 1, and of its second rate 0. N0 is the direction of J, so N0' Omega N0 = 0 and
    c_A = 0. The paper (Remark 5.4) allows C1 = 0 then; the larger C1 is kept here. sigma is not a
    factor, as in (99), but each bound plus `_EXTRA` (and the twist times 1 + `_EXTRA`).

    P is bounded on the region of `rest_angle` and `rest_size`. B, the region of the theorem, is
    half as wide, so that Cauchy has the other half to bound DP and D2P with.
    """
    n = numbers
    tilt, band = (n.far + n.strip) / 2, n.band / 2
    far, high = n.far - tilt, n.band - band
    dist = min(tilt - n.strip - n.waves, band - n.sizes)
    angle, size = n.rest_angle, n.rest_size
    # DP is the plain turn, which counts 1, and the rest, by Cauchy in each direction.
    c_df = max(1 + angle / far + angle / high, 1 + size / far + size / high)
    c_d2f = max(2 * x / far**2 + 2 * x / (far * high) + 2 * x / high**2 for x in (angle, size))

    norm_dk, norm_dkt = max(1 + n.steep, n.steeper), 1 + n.steep + n.steeper
    norm_b, norm_t = 1 / (1 - n.steep), 1 / n.twist
    s_dk, s_dkt, s_b = norm_dk + _EXTRA, norm_dkt + _EXTRA, norm_b + _EXTRA
    s_t = norm_t * (1 + _EXTRA)

    a1, a2 = _SHRINK, _END
    a3 = 3 * Fraction(a1, a1 - 1) * Fraction(a2, a2 - 1)
    g, c_r, delta = n.gamma, _RUSSMANN, n.strip / a3
    gd = g * delta
    c_n = c_nt = s_b  # c_A = 0 and c_N0 = 1, so N = N0 B.
    c_p, c_t = s_dk + c_n, c_nt * c_df * c_n
    # (109): beta2 = 0 for n = 1, so beta3 = beta4 = beta1.
    beta1 = 4 * s_b**2
    beta5 = 2 * s_t**2 * (c_nt * c_n * c_d2f * delta + c_df * (c_nt * beta1 + c_n * beta1))
    worst = max(1 / _EXTRA, 2 / _EXTRA, beta1 / _EXTRA, beta5 / (norm_t * _EXTRA))
    c1 = s_dkt + 2 * c_df * s_dk
    c2 = c_r * c1
    c3 = c2
    c4 = c_nt * gd
    c5 = c2 + s_dkt * gd
    c6 = 2 * c_df * c_n * gd
    c7 = max(c4, c5 + c6)
    c8 = 2 * c_r * s_dkt
    c9 = c8 + s_t * (c_nt * gd + c_t * c8)
    c10 = c_r * (c_nt * gd + c_t * c9)
    hat2 = s_dk * c10 + c_n * c9 * gd
    c15 = (c3 + c7) * max(c9 * gd, c10) + 2 * gd**3
    hat5 = 2 * c_p * c15 * g
    hat5 += c_d2f * hat2**2 / 2
    late = 1 - Fraction(1, a1)
    # (108): the four terms of C1, each over gamma^4 rho^4 times the miss.
    first = max(
        2 * a3**2 * g**3 * n.strip**2 * c3,
        (a1 * a3) ** 4 * hat5,
        worst * a3**3 * g**2 * n.strip * hat2 / late,
        a3**2 * g**2 * n.strip**2 * hat2 / (dist * (1 - Fraction(1, a1**2))),
    )
    scale = g**4 * n.strip**4
    asked = first * n.miss / scale
    near = a3**2 * hat2 / late * n.miss / (g**2 * n.strip**2)
    return KamAnswer(dist, asked, near, n.strip / a2, scale / first)


# --- 2. Start B2 of note 4: what is exact about it. ---

_K = exact("1/20")  # M / (2 m)
_G = 1 + 8 * _K
_GAP, _PACE, _PUSH = exact(1), exact("11/10"), exact("1/2")
_SPIN = 2 * _PACE * _GAP
_NEAREST = _SPIN**2 / (2 * _GAP)
_WEIGHT = 4 * _K / (1 + _K)
_HIGH = _NEAREST * _PUSH * _GAP / _SPIN
_ENERGY = _NEAREST**2 - (2 + 16 * _K) * _NEAREST + _WEIGHT * _HIGH**2


@theorem
def start_b2_could_part():
    """Masses 1, 1, 1/10, the pair 1 apart at 11/10 each way, and the third at 1/2 along the axis.

    H is as in `for_ever_fence_named`, and it is above -1, so the third has energy enough to leave.
    """
    return _fence.above_this_energy_the_third_could_leave() and -1 < _ENERGY < 0


def _share():
    """w for B2: (5 + sqrt(5)) / 10, which is [0; 1, 2, 1, 1, 1, ...] as a chain of fractions."""
    return (5 + sqrt(5 * _ONE)) / 10


@theorem
def a_product_of_two_gaps_for_b2():
    """Let w = (5 + sqrt(5)) / 10 and v = (5 - sqrt(5)) / 10. Then for whole k and l

        5 (k w - l) (k v - l) = k^2 - 5 k l + 5 l^2, a whole number.

    It is not 0 for k > 0, as 4 times it is (2 k - 5 l)^2 - 5 l^2, and no fraction has the square
    5 (and l = 0 gives k^2). So it is at least 1 in size.
    """
    k, whole, five = unknown("k"), unknown("l"), unknown("sqrt(5)")
    w, v = (5 + five) / 10, (5 - five) / 10
    number = k**2 - 5 * k * whole + 5 * whole**2
    return (
        show(5 * (k * w - whole) * (k * v - whole) - number == k**2 * (5 - five**2) / 20)
        and show(4 * number == (2 * k - 5 * whole) ** 2 - 5 * whole**2)
        and use("for_ever_staying").no_fraction_is_the_root_of_5()
    )


@theorem
def the_share_of_b2_is_far_from_fractions():
    """|k w - l| >= 1 / (4 k) for all whole k > 0 and l.

    With t = |k w - l|, the other gap is at most t + (w - v) k, where w - v = sqrt(5) / 5. So
    t (t + sqrt(5) k / 5) >= 1 / 5, by the theorem before. If t were below 1 / (4 k), the left side
    would be below 1 / 16 + sqrt(5) / 20, which is below 1 / 5.
    """
    k, five = unknown("k", above=0), unknown("sqrt(5)", above=0)
    with given(k >= 1, five <= exact("2.2361")):
        small = show(1 / k**2 <= 1) and show(
            1 / (4 * k) * (1 / (4 * k) + five * k / 5) < exact("1/5"),
            using=[1 / k**2 <= 1],
        )
    return a_product_of_two_gaps_for_b2() and sqrt(5 * _ONE) < exact("2.2361") and small


# --- 3. What the theorem would ask of B2. ---

# A guess, not a bound: these are what floating-point runs measured for B2's curve with this w, in
# coordinates where J = 1 is its mean size. Note 9 says how. Each is rounded away from what helps.
# They show how small the miss would have to be **if** bounds this tight were proved. None is.
_MEASURED_FOR_B2 = KamNumbers(
    rest_angle=exact("29/1000"),
    rest_size=exact("14/100"),
    far=exact("1/20"),
    band=exact("3/20"),
    strip=exact("1/125"),
    waves=exact("8/1000"),
    sizes=exact("52/1000"),
    steep=exact("1/10"),
    steeper=exact("72/100"),
    twist=exact("6/100"),
    gamma=exact("1/4"),
    miss=exact(0),
)


# Prints:
#
#     B2: H is -0.8619809524, above the -1 at which the third could leave
#     its curve would turn by 0.7236067977 ± 5e-11 of a turn, with |k w - l| >= 1 / (4 k)
#     if P were bounded as the floats say, K would be 0.013 from the edge of the region,
#     and the miss would have to be below 1.59390846e-22
#     no bound on P over complex points near that curve is proved: that is the missing step
@main
def what_b2_would_need():
    """B2's exact numbers, and how small its miss would have to be if the floats were bounds."""
    answer = what_the_kam_theorem_asks(_MEASURED_FOR_B2)
    print(f"B2: H is {_ENERGY * _ONE}, above the -1 at which the third could leave")
    print(f"its curve would turn by {_share()} of a turn, with |k w - l| >= 1 / (4 k)")
    print("if P were bounded as the floats say,", end=" ")
    print(f"K would be {answer.dist * _ONE} from the edge of the region,")
    print(f"and the miss would have to be below {answer.allowed * _ONE}")
    print("no bound on P over complex points near that curve is proved: that is the missing step")
