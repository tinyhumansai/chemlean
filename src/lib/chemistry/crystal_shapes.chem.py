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
    comes from X-rays and the angle from a goniometer. Approximate: they agree to the
    error of the angle, which is taken as one minute of arc (read to a minute) and counted three
    times. An angle that is not near one that the lattice gives is false.
    """
    return agrees(cos(angle), face_cosine(system, cell, first, second), within=exact("0.005"))


def _coprime(face):
    """Whether a face's three indices have no common factor."""
    return all(any(i % n for i in face) for n in range(2, _MOST + 3))


def faces_at(system, cell, reference, angle):
    """The faces with indices of at most 4 that lie at an angle to a reference face.

    This is Haüy's step from an angle to indices. It is weak evidence by itself: with indices
    to 4 an angle of 50 degrees is also met, by (2 3 2) and (3 3 1).
    """
    _check(system, cell, reference)
    span = range(-_MOST, _MOST + 1)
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
def a_second_order_reflection_is_a_first_order_one_of_planes_half_as_far_apart():
    """For quartz, Bragg's law holds at order 2 on (1 0 1) and at order 1 on (2 0 2) at one angle.

    Take 30 degrees and a wave as long as the spacing of (2 0 2). Then order 2 on (1 0 1) holds
    only if planes of (1 0 1) are twice as far apart as those of (2 0 2), as `plane_spacing`
    gives from the cell. Order 1 on (1 0 1) is false at that angle.
    """
    system, cell = _quartz
    wide, narrow = plane_spacing(system, cell, (1, 0, 1)), plane_spacing(system, cell, (2, 0, 2))
    return (
        _solids.bragg(1, narrow, narrow, pi / 6)
        and _solids.bragg(2, narrow, wide, pi / 6)
        and not _solids.bragg(1, narrow, wide, pi / 6)
    )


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


# Salts, from the Handbook of Mineralogy: its cell in angstrom, by space group. The radii are
# Shannon's effective radii for six neighbours in picometres, from
# https://en.wikipedia.org/wiki/Ionic_radius (Fe and Mn with high spin).
_RADII = {
    "Mg": 72, "Zn": 74, "Fe": 78, "Mn": 83, "Ca": 100, "Sr": 118, "Pb": 119, "Ba": 135,
    "Na": 102, "K": 138, "Rb": 152, "Cs": 167,
}  # fmt: skip


def _edges(system, *texts):
    """Edges in angstrom as measured numbers, with the last digit as their error."""
    return system, tuple(measured(f"{t}e-10 m", _HB) for t in texts)


def _hex(a, c):
    return _edges("hexagonal", a + "(1)", c + "(1)")


def _box(a, b, c):
    return _edges("orthorhombic", a + "(1)", b + "(1)", c + "(1)")


salts = {
    "MgCO3": ("Mg", "CO3", {"R3c": _hex("4.6632", "15.015")}),
    "ZnCO3": ("Zn", "CO3", {"R3c": _hex("4.6526", "15.0257")}),
    "FeCO3": ("Fe", "CO3", {"R3c": _hex("4.6916", "15.3796")}),
    "MnCO3": ("Mn", "CO3", {"R3c": _hex("4.777", "15.67")}),
    "CaCO3": (
        "Ca",
        "CO3",
        {"R3c": _hex("4.9896", "17.061"), "Pmcn": _box("4.9611", "7.9672", "5.7407")},
    ),
    "SrCO3": ("Sr", "CO3", {"Pmcn": _box("5.1059", "8.4207", "6.0319")}),
    "PbCO3": ("Pb", "CO3", {"Pmcn": _box("5.179", "8.492", "6.141")}),
    "BaCO3": ("Ba", "CO3", {"Pmcn": _box("5.314", "8.904", "6.430")}),
    "NaNO3": ("Na", "NO3", {"R3c": _hex("5.070", "16.829")}),
    "KNO3": ("K", "NO3", {"Pmcn": _box("5.414", "9.164", "6.431")}),
}
# Halides, from Handbook of Mineralogy (halite, sylvite) and Ahtee 1969 (RbCl, CsCl), as read
# from the Crystallography Open Database entries 9009736 and 9009743.
salts["NaCl"] = ("Na", "Cl", {"Fm3m": _edges("orthorhombic", *(["5.6404(1)"] * 3))})
salts["KCl"] = ("K", "Cl", {"Fm3m": _edges("orthorhombic", *(["6.2931(1)"] * 3))})
salts["RbCl"] = ("Rb", "Cl", {"Fm3m": _edges("orthorhombic", *(["6.5790(1)"] * 3))})
salts["CsCl"] = ("Cs", "Cl", {"Pm3m": _edges("orthorhombic", *(["4.1150(1)"] * 3))})


def _like_in_size(first, second):
    """Both salts are listed, have one anion, and their cations' radii differ by under a fifth.

    The larger radius is at most 6/5 of the smaller. The bound is not from a source: it is
    chosen to keep the carbonates and chlorides that are close in size, and to leave out pairs
    such as sodium and potassium.
    """
    if first not in salts or second not in salts or first == second:
        return False
    (c1, x1, _), (c2, x2, _) = salts[first], salts[second]
    big, small = max(_RADII[c1], _RADII[c2]), min(_RADII[c1], _RADII[c2])
    return x1 == x2 and big * 5 <= small * 6


def edge_shares(first, second):
    """How far apart the cell edges of two salts are, in each form they share.

    The result is a dictionary from the name of a form to the shares of its edges, each a share
    of the smaller edge, in the order of the cell. It is empty if no form is shared.
    """
    for name in (first, second):
        if name not in salts:
            raise ChemError(f"{name} is not a listed salt: use one of {', '.join(salts)}")
    forms1, forms2 = salts[first][2], salts[second][2]
    return {
        form: [
            abs(e1 - e2) / min(e1, e2)
            for e1, e2 in zip(forms1[form][1], forms2[form][1], strict=True)
        ]
        for form in forms1
        if form in forms2
    }


@law(when=_like_in_size)
def mitscherlich(first, second):
    """Salts of like make and like ions share a crystal form.

    Two salts of one anion, whose cations differ in radius by under a fifth, share at least one
    form: the same space group, so also the same system. This is a tendency and not a rule, and
    it is false for rubidium and caesium chloride. A salt of two forms, such as calcium
    carbonate, needs only one of them in common (Mitscherlich's isodimorphism).
    """
    return bool(edge_shares(first, second))


def _like_mixed_crystal(share, first, second, mixed):
    """The share is from 0 to 1, both salts are of one form, and their edges differ by under 10%.

    Each of first and second is (form, edge) for a cubic salt. The 10% is the size of the
    mismatch beyond which this program has no case: the cases tried are 4.5% and 7.1% apart.
    """
    try:
        (f1, e1), (f2, e2) = first, second
        return (
            0 < share < 1
            and f1 == f2
            and _lengths((e1, e2, mixed))
            and abs(e1 - e2) < min(e1, e2) / 10
        )
    except (TypeError, ValueError):
        return False


@law(when=_like_mixed_crystal)
def vegard(share, first, second, mixed):
    """The edge of a mixed crystal is the average of the edges of its salts, by their shares.

    `share` is the fraction of the second salt. Approximate: the edge is within a half of one
    percent of the average. The departure measured here is 0.1% to 0.3%, and always above the
    line, and the guess with the shares swapped is off by 0.6% to 1.5%.
    """
    average = (1 - share) * first[1] + share * second[1]
    return abs(mixed - average) < average / 200


def _lattice(text):
    return (
        "Fm3m",
        measured(f"{text}(1)e-10 m", "Ahtee 1969, via the Crystallography Open Database"),
    )


@theorem
def a_mixed_crystal_of_potassium_bromide_and_iodide_is_near_the_average_of_its_salts():
    """K(Br 0.4, I 0.6) has an edge of 6.8717 angstrom, 0.12% over the mean of 6.5847 and 7.0491.

    Ahtee measured all three at one temperature (COD entries 9009734, 9009735, 9009742),
    with the last digit as the error. The rubidium crystal Rb(Br 0.4, Cl 0.6), 6.7149 between
    RbCl at 6.5790 and RbBr at 6.8768, is 0.25% above. Swapping the shares is false for both.
    """
    kbr, ki, mixed = (
        _lattice("6.5847"),
        _lattice("7.0491"),
        measured("6.8717(1)e-10 m", "Ahtee 1969"),
    )
    rbcl, rbbr = _lattice("6.5790"), _lattice("6.8768")
    rb_mixed = measured("6.7149(1)e-10 m", "Ahtee 1969")
    average = exact("0.4") * kbr[1] + exact("0.6") * ki[1]
    return (
        vegard(exact("0.6"), kbr, ki, mixed)
        and vegard(exact("0.4"), rbcl, rbbr, rb_mixed)
        and exact("0.0005") * average < mixed - average < exact("0.002") * average
        and not vegard(exact("0.4"), kbr, ki, mixed)
        and not vegard(exact("0.6"), rbcl, rbbr, rb_mixed)
        and not vegard.applies(exact("0.4"), ("Fm3m", mixed), ("Pm3m", mixed), mixed)
        and not vegard.applies(exact(1), kbr, ki, mixed)
    )


@theorem
def calcium_carbonate_has_two_forms_and_each_is_shared_with_a_like_salt():
    """Calcite (R3c) is the form of the Fe, Mg, Mn, and Zn carbonates; aragonite (Pmcn) is that
    of the Sr, Pb, and Ba carbonates.

    Mitscherlich's isodimorphism: calcium carbonate has both forms, and the law asks for one.
    Magnesium and barium carbonate are 29% apart in radius ratio, outside the range, and share none.
    """
    calcite_like = ("MgCO3", "ZnCO3", "FeCO3", "MnCO3")
    aragonite_like = ("SrCO3", "PbCO3", "BaCO3")
    return (
        all(mitscherlich("CaCO3", s) for s in ("SrCO3", "PbCO3"))
        and all(mitscherlich(a, b) for a in calcite_like for b in calcite_like if a < b)
        and all(mitscherlich(a, b) for a in aragonite_like for b in aragonite_like if a < b)
        and set(salts["CaCO3"][2]) == {"R3c", "Pmcn"}
        and not mitscherlich.applies("MgCO3", "BaCO3")
        and not edge_shares("MgCO3", "BaCO3")
        and not mitscherlich.applies("MgCO3", "NaNO3")
    )


@theorem
def cells_of_like_salts_differ_by_a_few_percent_in_each_edge():
    """In a shared form, edges differ from 0.07% (Mg and Zn) to 7.0% (Ca and Pb, c of the cell).

    The cells come from X-rays, not from the law. The ions of Sr and Pb are 1% apart in
    radius but their cells are 0.8% to 1.8% apart, so cells do not follow radii closely.
    """
    most = max(edge_shares("CaCO3", "PbCO3")["Pmcn"])
    least = min(edge_shares("MgCO3", "ZnCO3")["R3c"])
    strontium_lead = edge_shares("SrCO3", "PbCO3")["Pmcn"]
    return (
        exact("0.069") < most < exact("0.071")
        and least < exact("0.001")
        and all(exact("0.008") < x < exact("0.019") for x in strontium_lead)
    )


@theorem
def the_tendency_fails_for_rubidium_chloride_and_caesium_chloride():
    """Rb+ and Cs+ are 10% apart; RbCl has the rock-salt form and CsCl does not: the law is false.

    Of the 13 pairs of listed salts that are inside the range, 12 share a form and 1 does not,
    so the law is a tendency. It does not cover sodium and potassium nitrate (35% apart in
    radius), which have different forms at room conditions, nor sodium and potassium chloride,
    which share one.
    """
    names = list(salts)
    pairs = [(a, b) for i, a in enumerate(names) for b in names[i + 1 :] if _like_in_size(a, b)]
    holds = [p for p in pairs if mitscherlich(*p)]
    return (
        not mitscherlich("RbCl", "CsCl")
        and mitscherlich("KCl", "RbCl")
        and not mitscherlich.applies("NaNO3", "KNO3")
        and not edge_shares("NaNO3", "KNO3")
        and bool(edge_shares("NaCl", "KCl"))
        and len(pairs) == 13
        and len(holds) == 12
    )


@theorem
def potassium_phosphate_and_arsenate_have_the_same_form_to_two_percent():
    """KH2PO4 and KH2AsO4, Mitscherlich's own pair, are both tetragonal I-42d with cells 2% apart.

    Edges of KH2PO4 are 7.44 and 6.97 angstrom (Wikipedia, 0.744 and 0.697 nm, three digits)
    and of KH2AsO4 7.5973 and 7.0966 (Ichikawa 2001, COD 1526422), in the paraphase.
    """
    pa = [measured("7.44(1)e-10 m", "Wikipedia: KDP"), measured("6.97(1)e-10 m", "Wikipedia: KDP")]
    ar = [
        measured("7.5973(1)e-10 m", "Ichikawa 2001, COD 1526422"),
        measured("7.0966(1)e-10 m", "COD 1526422"),
    ]
    return all(abs(x - y) / x < exact("0.03") for x, y in zip(pa, ar, strict=True)) and all(
        abs(x - y) / x > exact("0.01") for x, y in zip(pa, ar, strict=True)
    )


@theorem
def the_spacing_formula_is_tried_on_both_sides_of_its_range_and_near_its_edges():
    """Indices with a common factor, or above 6, are outside the range; the formula keeps near its edges.

    Planes of (6 5 1), (6 6 5), (1 -6 5), (-6 1 6), (5 6 6), and (4 5 6), at the edge of the box
    of 6, are as close to the points as the cases tried, and the gap is below 1e-9 in each.
    Planes of (2 0 0) are half as far apart as (1 0 0), and the points give the same.
    """
    system, cell = "hexagonal", (quantity("491.35 pm"), quantity("540.5 pm"))
    edge = [(6, 5, 1), (6, 6, 5), (1, -6, 5), (-6, 1, 6), (5, 6, 6), (4, 5, 6)]
    return (
        all(plane_spacing_formula.gap(system, cell, face) < exact("0.000000001") for face in edge)
        and not plane_spacing_formula.applies(system, cell, (2, 0, 0))
        and not plane_spacing_formula.applies(system, cell, (7, 0, 1))
        and agrees(
            plane_spacing(system, cell, (2, 0, 0)) * 2, plane_spacing(system, cell, (1, 0, 0))
        )
    )
