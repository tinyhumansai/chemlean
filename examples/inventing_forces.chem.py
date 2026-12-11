"""A search for forces that make two bodies keep a rhythm, and what became of the guesses.

`invented_forces` describes the forces. A rhythm is a beat that paths near it are drawn to or pushed
from. A part of a force is a twist if a mirror would change it. The guesses say how many rhythms a
force can have for its parts. Random forces agreed with the first ones, and it took a climb to find
the forces here that break them. The story is told in `docs/research/invented-forces`.
"""

from chemlean import *

_invented = use("invented_forces")
_force = _invented.force

_steady = (-2, 1)
_two = _force(
    {"1": exact("-2.9799"), "u": exact("-4.01"), "uu": -1, "ww": 2},
    {"w": exact("-2.0301"), "uu": 1, "uw": 3},
)
# Each force, with a steady pair and where fences around it go.
_fenced = {
    "a spring with drag": (_force({"1": -4, "u": -1}), (0, 2), ("1", "2")),
    "a drag that turns around": (_invented.turning_drag, (0, 2), ("1", "2.5")),
    "two parts": (
        _force(sideways={"w": -2, "uu": exact("3/2")}),
        (exact("-4/7"), exact("4/7")),
        ("0.25", "0.35"),
    ),
    "a neighbour of one_twist": (_two, (exact("-2.01"), 1), ("0.5", "1.5", "2.355")),
    "three_rhythms": (_invented.three_rhythms, _steady, ("0.1", "0.4", "1.1", "2")),
}
# Four cycles were found around two steady pairs by Kuznetsov, Kuznetsova, and Leonov, and a
# program outside this one found the same four: https://doi.org/10.1142/S0218127413300024
_four = _force(
    {"w": 1, "uu": 2, "uw": 1, "ww": -1},
    {"u": exact("-437.5"), "w": exact("0.003"), "uu": -10, "uw": exact("4.7"), "ww": exact("0.4")},
)


def _numbers(one, rhythms):
    return {
        "parts": len(one.along) + len(one.sideways),
        "sideways": len(one.sideways),
        "twists": len(_invented.twists(one)),
        "rhythms": rhythms,
    }


@question(holds=["twists <= parts"], fails=["rhythms <= 0"])
def invented_forces():
    """How many rhythms can two bodies have, for the parts of the force between them?

    For forces with fences, this counts the rhythms that the fences show. There may be more.
    """
    cases = {
        name: _numbers(one, _invented.rhythms_shown(one, centre, [exact(s) for s in starts], 200))
        for name, (one, centre, starts) in _fenced.items()
    }
    return cases | {
        "three_beats": _numbers(_invented.three_beats, 1),  # a circle, as a theorem there shows
        "the force with four": _numbers(_four, 4),
    }


_SHAPES = [(much, more) for much in (1, 2, 3) for more in (0, 1)]


def guesses():
    """Every guess of one shape. They are written down before any is tried."""
    yield from (f"rhythms <= {most}" for most in range(1, 5))
    for number in ("parts", "sideways", "twists"):
        yield from (f"rhythms <= {much} * {number} + {more}" for much, more in _SHAPES)


tried = record(invented_forces, "inventing_forces.jsonl")


def tightest(number):
    """The guesses about this number that are left, without those that follow from another."""
    left = [
        shape
        for shape in _SHAPES
        if tried[f"rhythms <= {shape[0]} * {number} + {shape[1]}"].verdict.fate == "holds"
    ]
    for much, more in left:
        if not any((a, b) != (much, more) and a <= much and b <= more for a, b in left):
            yield tried[f"rhythms <= {much} * {number} + {more}"].verdict.claim


# Prints:
#
#     22 claims tried: 9 rejected, 0 undecided, 13 hold
#
#     Broken by:
#       rhythms <= 1: a neighbour of one_twist
#       rhythms <= 2: three_rhythms
#       rhythms <= 3: the force with four
#       rhythms <= sideways: a drag that turns around
#       rhythms <= 2 * sideways: a drag that turns around
#       rhythms <= 3 * sideways: a drag that turns around
#       rhythms <= twists: a neighbour of one_twist
#       rhythms <= 1 + twists: three_rhythms
#       rhythms <= 2 * twists: three_rhythms
#
#     Left, and not proved:
#       rhythms <= 4, which others have guessed for a long time
#       rhythms <= parts
#       rhythms <= 1 + sideways
#       rhythms <= 1 + 2 * twists
#       rhythms <= 3 * twists
#
@main
def search_and_say_what_is_left():
    for guess in guesses():
        tried.try_claim(guess)
    tried.note(
        "rhythms <= 4", "known", where="a conjecture: https://doi.org/10.1142/S0218127413300024"
    )
    print(tried)
    print()
    print("Broken by:")
    for entry in tried:
        if entry.verdict.fate == "rejected":
            print(f"  {entry.verdict.claim}: {entry.verdict.case}")
    print()
    print("Left, and not proved:")
    print("  rhythms <= 4, which others have guessed for a long time")
    for number in ("parts", "sideways", "twists"):
        for claim in tightest(number):
            print(f"  {claim}")
