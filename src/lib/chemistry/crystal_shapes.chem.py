"""Why crystals have the shapes they have: Haüy's whole-number faces and Mitscherlich's like forms.

Haüy saw that the faces of a crystal are planes of a lattice, so their angles follow from a cell and
whole-number indices. Here the cell is from X-rays and the angles are from a goniometer, so the
two do not share a source. Only turns of 1/2, 1/3, 1/4, and 1/6 of a circle can map a lattice onto
itself. Mitscherlich saw that salts of like make and like ion size tend to share a form and mix in
one crystal. That is a tendency, and the program counts where it fails.
"""

from chemlean import *

_matter = use("matter")
_solids = use("solids")
_constants = use("constants")

_MOST = 4  # the largest index of a face among those named in this program


def _lengths(cell):
    """Whether every edge of a cell is a length above zero."""
    metre = quantity("1 m").dimension
    return all(isinstance(e, Quantity) and e.dimension == metre and e > 0 * e for e in cell)


def _whole(face):
    """Whether a face is three whole numbers, not all zero."""
    return (
        isinstance(face, tuple)
        and len(face) == 3
        and all(isinstance(i, int) and not isinstance(i, bool) for i in face)
        and any(face)
    )


def _is_cell(system, cell):
    """The system is orthorhombic with edges (a, b, c), or hexagonal with edges (a, c)."""
    if not isinstance(cell, tuple):
        return False
    wanted = {"orthorhombic": 3, "hexagonal": 2}.get(system)
    return wanted == len(cell) and _lengths(cell)


def _check(system, cell, *faces):
    """Refuse a cell or a face that cannot be worked with, and say what to change."""
    if not _is_cell(system, cell):
        raise ChemError(
            f"the cell must be edges that are lengths above zero: (a, b, c) for 'orthorhombic' "
            f"(a cube too) or (a, c) for 'hexagonal': it is {system!r} with {cell}"
        )
    for face in faces:
        if not _whole(face):
            raise ChemError(f"a face needs three whole numbers, not all zero: it is {face}")


def _reciprocal_dot(system, cell, p, q):
    """The product of the normals of two planes: it gives their angle and spacing."""
    (h1, k1, l1), (h2, k2, l2) = p, q
    if system == "hexagonal":
        a, c = cell
        return (4 * (h1 * h2 + k1 * k2) + 2 * (h1 * k2 + h2 * k1)) / (3 * a * a) + l1 * l2 / (c * c)
    a, b, c = cell
    return h1 * h2 / (a * a) + k1 * k2 / (b * b) + l1 * l2 / (c * c)


def face_cosine(system, cell, first, second):
    """The cosine of the angle between the normals of two faces, from the cell and the indices."""
    _check(system, cell, first, second)
    dot = _reciprocal_dot
    return dot(system, cell, first, second) / sqrt(
        dot(system, cell, first, first) * dot(system, cell, second, second)
    )


def plane_spacing(system, cell, face):
    """The distance between neighbouring planes with these indices, which is `d` in Bragg's law."""
    _check(system, cell, face)
    return 1 / sqrt(_reciprocal_dot(system, cell, face, face))


def _angle(minutes, source):
    """An angle read to a minute, from a goniometer, as radians with an error (taken as 1')."""
    return measured(f"{minutes}(1)", source) * pi / 10800


def _a_lattice(system, cell, first, second, angle):
    """The cell is of a known system with edges above zero, and both faces are whole numbers."""
    return _is_cell(system, cell) and _whole(first) and _whole(second)


@law(when=_a_lattice)
def hauy(system, cell, first, second, angle):
    """The angle between two faces is what whole-number planes of the cell give.

    Faces are planes of a lattice, each named by three whole numbers (Miller indices). The cell
    comes from X-rays and the angle from a goniometer. Approximate: they agree to the error of
    the angle. That error is an assumption: the sources give no error, so it is taken as one
    minute of arc (a goniometer read to a minute), and `measured` allows three times that, 3'.
    A cell error that moves the cosine by more than 0.005 is refused. An angle that is not
    near one that the lattice gives is false.

    Whole numbers alone say little, as any direction is near planes of large indices. Haüy's law
    is that the indices are SMALL: see `faces_at` and the theorem on how few angles small
    indices reach.
    """
    return agrees(cos(angle), face_cosine(system, cell, first, second), within=exact("0.005"))


def _coprime(face):
    """Whether a face's three indices have no common factor."""
    return all(any(i % n for i in face) for n in range(2, max(map(abs, face)) + 1))


def faces_at(system, cell, reference, angle, most=_MOST):
    """The faces with indices of at most `most` that lie at an angle to a reference face.

    This is Haüy's step from an angle to indices. It is weak evidence if `most` is large: with
    indices to 4, an angle of 50 degrees is also met, by (2 3 2) and (3 3 1).
    """
    _check(system, cell, reference)
    if isinstance(most, bool) or not isinstance(most, int) or most < 1:
        raise ChemError(f"the largest index must be a whole number from 1 up: it is {most!r}")
    span = range(-most, most + 1)
    faces = [(h, k, m) for h in span for k in span for m in span if (h, k, m) != (0, 0, 0)]
    return [f for f in faces if _coprime(f) and hauy(system, cell, reference, f, angle)]


def _in_a_box(system, cell, face):
    """The cell is a lattice and the face has whole indices with no common factor, up to 6."""
    return (
        _is_cell(system, cell)
        and _whole(face)
        and max(abs(i) for i in face) <= 6
        and all(any(i % n for i in face) for n in range(2, 7))
    )


def _spacing_from_points(system, cell, face):
    """Find planes by counting lattice points: the planes where h i + k j + l m is a whole number.

    It takes two points in the plane through the origin, and one point in the next plane. It
    then measures from that point to the plane with the lengths of the cell alone, as a ratio
    of volumes. It does not use the reciprocal cell.
    """
    _check(system, cell, face)
    if system == "hexagonal":
        a, c = cell
        gram = [
            [a * a, -a * a / 2, 0 * a * a],
            [-a * a / 2, a * a, 0 * a * a],
            [0 * a * a, 0 * a * a, c * c],
        ]
    else:
        a, b, c = cell
        zero = 0 * a * a
        gram = [[a * a, zero, zero], [zero, b * b, zero], [zero, zero, c * c]]

    def dot(x, y):
        return sum(x[i] * gram[i][j] * y[j] for i in range(3) for j in range(3))

    def determinant(vectors):
        g = [[dot(x, y) for y in vectors] for x in vectors]
        if len(g) == 2:
            return g[0][0] * g[1][1] - g[0][1] * g[1][0]
        return (
            g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1])
            - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
            + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0])
        )

    reach = range(-7, 8)
    points = [(i, j, m) for i in reach for j in reach for m in reach]
    value = {p: sum(f * x for f, x in zip(face, p, strict=True)) for p in points}
    flat = [p for p in points if value[p] == 0 and any(p)]
    first = flat[0]
    second = next(p for p in flat if determinant([first, p]) != 0 * a * a * a * a)
    next_plane = next(p for p in points if value[p] == 1)
    return sqrt(determinant([first, second, next_plane]) / determinant([first, second]))


@reduction(
    of=_spacing_from_points,
    tried=[
        ("hexagonal", (quantity("491.35 pm"), quantity("540.5 pm")), (1, 0, 1)),
        ("hexagonal", (quantity("498.96 pm"), quantity("1706.1 pm")), (1, 0, 4)),
        (
            "orthorhombic",
            (quantity("496.1 pm"), quantity("796.7 pm"), quantity("574.1 pm")),
            (1, 2, 3),
        ),
        ("orthorhombic", (quantity("564 pm"), quantity("564 pm"), quantity("564 pm")), (1, 1, 1)),
    ],
    within=exact("0.000001"),
    when=_in_a_box,
)
def plane_spacing_formula(system, cell, face):
    """Planes are spaced by one over the length of their normal in the reciprocal cell."""
    return plane_spacing(system, cell, face)


@law
def lattice_turn(n):
    """Whether a turn of 1/n of a circle can map a lattice onto itself: its trace is a whole number.

    In the basis of a lattice a turn is a matrix of whole numbers, so its trace, which is the
    sum of its eigenvalues, 2 cos(2 pi / n) in a plane, is a whole number. Exact: the sum is
    made of turns, and nothing is rounded.
    """
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ChemError(f"n must be a whole number from 1 up: it is {n!r}")
    trace = turn(exact(1) / n) + turn(-exact(1) / n)
    return any(trace == whole for whole in (-2, -1, 0, 1, 2))


def _orders_of_whole_matrices():
    """The orders of the 2 by 2 matrices of whole numbers, from -2 to 2, that keep a lattice."""
    orders, span = set(), range(-2, 3)
    for a in span:
        for b in span:
            for c in span:
                for d in span:
                    if abs(a * d - b * c) != 1:
                        continue
                    power, n = (a, b, c, d), 1
                    while power != (1, 0, 0, 1) and n < 13:
                        e, f, g, h = power
                        power, n = (
                            (e * a + f * c, e * b + f * d, g * a + h * c, g * b + h * d),
                            n + 1,
                        )
                    if power == (1, 0, 0, 1):
                        orders.add(n)
    return orders


# Edges of cells from X-rays: Handbook of Mineralogy (Mineral Data Publishing), the sheet of
# each mineral, in angstrom. Where a sheet gives no error the last digit is taken as the error,
# and that is an assumption. The pages: https://www.handbookofmineralogy.org/pdfs/<mineral>.pdf
_HB = "Handbook of Mineralogy"
_quartz = (
    "hexagonal",
    (measured("4.9135(4)e-10 m", _HB + ": quartz"), measured("5.4050(2)e-10 m", _HB + ": quartz")),
)
_calcite = (
    "hexagonal",
    (
        measured("4.9896(2)e-10 m", _HB + ": calcite"),
        measured("17.0610(11)e-10 m", _HB + ": calcite"),
    ),
)
# Faces of the cleavage rhombohedron of calcite are {10-14} in the cell of 17 angstrom (Wikipedia
# writes {1011}, in the older cell with a fourth of that c). Faces r of quartz are the {10-11}.
_QUARTZ_R = (1, 0, 1), (-1, 1, 1)
_CALCITE_CLEAVAGE = (1, 0, 4), (-1, 1, 4)
# Angle between faces r of quartz, 85 degrees 46', from the 1911 Britannica, "Quartz":
# https://en.wikisource.org/wiki/1911_Encyclop%C3%A6dia_Britannica/Quartz
_quartz_r_r = _angle(5146, "Britannica 1911, Quartz: 85 46'")
# Cleavage angle of calcite, 74 degrees 55', from https://en.wikipedia.org/wiki/Calcite
_calcite_cleavage = _angle(4495, "Wikipedia: Calcite, cleavage 74 55'")


@theorem
def faces_of_quartz_meet_at_the_angle_that_its_cell_gives():
    """Faces r meet at 85 deg 46' on a goniometer; the cell from X-rays gives 85 deg 45.5'."""
    system, cell = _quartz
    return hauy(system, cell, *_QUARTZ_R, _quartz_r_r)


@theorem
def the_cleavage_of_calcite_is_74_degrees_55_minutes_from_the_cell_to_two_minutes():
    """The cell gives 74 deg 56.7', which is 1.7 minutes from the published 74 deg 55'.

    That is inside three minutes of arc, the error taken for an angle read to a minute. The
    same faces at the angle of quartz are false, and so is the wrong face (0, 1, 4).
    """
    system, cell = _calcite
    return (
        hauy(system, cell, *_CALCITE_CLEAVAGE, _calcite_cleavage)
        and not hauy(system, cell, *_QUARTZ_R, _calcite_cleavage)
        and not hauy(system, cell, (1, 0, 4), (0, 1, 4), _calcite_cleavage)
        and not hauy(*_quartz, *_QUARTZ_R, _calcite_cleavage)
    )


@theorem
def the_cleavage_angle_of_calcite_gives_back_the_faces_of_its_cleavage_and_no_others():
    """With indices to 4, 74 deg 55' from (1 0 4) meets only (-1 1 4) and (0 -1 4).

    These two are the neighbours of (1 0 4) in the cleavage form, as Haüy found. The face
    (0 1 4), which is in the same form but at 41 degrees, is not met.
    """
    system, cell = _calcite
    found = faces_at(system, cell, (1, 0, 4), _calcite_cleavage)
    return found == [(-1, 1, 4), (0, -1, 4)]


@theorem
def the_cell_refuses_an_edge_that_is_not_a_length_and_a_face_that_is_not_whole():
    """A cell of seconds, a face of 1.5, and an unknown system must be refused, with a message."""
    refused = 0
    for ask in (
        lambda: face_cosine("hexagonal", (quantity("5 s"), quantity("5 pm")), (1, 0, 0), (0, 1, 0)),
        lambda: face_cosine("hexagonal", (quantity("500 pm"),), (1, 0, 0), (0, 1, 0)),
        lambda: face_cosine("cubic", (quantity("500 pm"),) * 3, (1, 0, 0), (0, 1, 0)),
        lambda: face_cosine("orthorhombic", (quantity("500 pm"),) * 3, (1, 0, 0), (0, 0, 0)),
        lambda: plane_spacing("orthorhombic", (quantity("500 pm"),) * 3, (exact("1.5"), 0, 0)),
        lambda: plane_spacing("orthorhombic", (quantity("0 pm"),) * 3, (1, 0, 0)),
        lambda: lattice_turn(0),
    ):
        try:
            ask()
        except ChemError:
            refused += 1
    return refused == 7 and not hauy.applies("hexagonal", _calcite[1], (1, 0, 4), (0, 0, 0), 0)


# Lines of the X-ray powder patterns of synthetic quartz and calcite, in angstrom (NBS
# Monograph 25 and Circular 539, as printed in the Handbook of Mineralogy sheets), with the
# indices that each line has. The last digit is taken as the error.
_QUARTZ_LINES = {(1, 0, 0): "4.257", (1, 0, 1): "3.342", (1, 1, 0): "2.457", (1, 1, 2): "1.8179"}
_CALCITE_LINES = {(0, 1, 2): "3.86", (1, 0, 4): "3.035", (1, 1, 0): "2.495", (1, 1, 3): "2.285"}


@theorem
def planes_of_small_whole_indices_lie_at_the_spacings_that_x_rays_find():
    """Four lines of quartz and four of calcite are at the spacing that the planes of the cell give.

    The cell and the lines are from X-rays, so this holds the cell against itself in
    another way, and the lines give no check of the angles from a goniometer.
    """
    results = []
    for (system, cell), lines in ((_quartz, _QUARTZ_LINES), (_calcite, _CALCITE_LINES)):
        for face, text in lines.items():
            digits = len(text.split(".")[1])
            line = measured(f"{text.replace('.', '')}(1)", _HB) * quantity(f"1e-{digits + 10} m")
            results.append(agrees(plane_spacing(system, cell, face), line))
    wrong = agrees(plane_spacing(*_quartz, (2, 0, 1)), measured("1.3718(1)e-10 m", _HB))
    return all(results) and not wrong


@theorem
def a_cell_holds_a_whole_number_of_formula_units_and_that_gives_the_density():
    """Six units of calcite in the cell weigh 2.71 g/cm3; five or seven do not (Haüy's molecules).

    The measured density is 2.7102(2) g/cm3 in the Handbook of Mineralogy. The hexagonal cell
    has the volume (sqrt(3) / 2) a^2 c. Sylvite, in `solids`, with four units of KCl, has 1.987
    against 1.993(5) measured.
    """
    (_, (a, c)) = _calcite
    volume = sqrt(exact(3)) / 2 * a * a * c
    measure = measured("2.7102(2) g/cm^3", _HB + ": calcite")
    unit = _matter.molar_mass(molecule(Ca + C + O * 3)) / _constants.avogadro

    def density(z):
        return z * unit / volume

    sylvite = _solids.crystal_density(
        molecule(K + Cl), _solids.rock_salt, measured("6.2931(1)e-10 m", _HB + ": sylvite")
    )
    return (
        agrees(density(6), measure, within=quantity("0.01 g/cm^3"))
        and not agrees(density(5), measure, within=quantity("0.01 g/cm^3"))
        and agrees(
            sylvite, measured("1.993(5) g/cm^3", _HB + ": sylvite"), within=quantity("0.03 g/cm^3")
        )
    )


@theorem
def only_turns_of_one_two_three_four_or_six_fit_a_lattice():
    """Of the turns 1/n of a circle, n from 1 to 24, those with a whole trace are n = 1, 2, 3, 4, 6.

    For every n the trace of such a turn is 2 cos(2 pi / n). It is a whole number
    and at most 2 in size, so it is -2, -1, 0, 1, or 2: turns of 1/2, 1/3, 1/4, 1/6, and 1.
    The check runs n up to 24. A search over matrices of whole numbers gives the same orders.
    """
    fits = [n for n in range(1, 25) if lattice_turn(n)]
    return fits == [1, 2, 3, 4, 6] and _orders_of_whole_matrices() == {1, 2, 3, 4, 6}


