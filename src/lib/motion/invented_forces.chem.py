"""Two bodies under forces that nature does not have, and what their motion must obey anyway.

Two numbers describe how a pair moves. `u` is how fast the distance grows, as a share of itself, and
`w` is how fast the pair turns, both per second. The push between them is made of steady parts, of
parts that grow with `u` or `w`, and of parts that grow with their squares. It is multiplied by the
distance, so a small pair and a large one move alike.

Then `u` and `w` follow a rule of their own, which holds no distance, no direction, and no mass. If
they come back to where they were, the pair moves to a beat: each beat repeats the last one, turned
and perhaps grown. A beat with no others beside it is a *rhythm*. Paths near it are drawn to it, or
pushed away. Springs and gravity have no rhythm.

No such force is known between two bodies on their own. Most of these take energy from nowhere, as
living or driven things seem to. An AI wrote the proofs that a theorem here does not hold, and no
mathematician has checked them. They are in `docs/research/invented-forces`, with what was known.
"""

from chemlean import *

_moving = use("moving_bodies")
_follow = use("simulation").follow
_second = quantity("1 s")
_PARTS = ("1", "u", "w", "uu", "uw", "ww")
_TWISTED = {"along": ("w", "uw"), "sideways": ("1", "u", "uu", "ww")}


def force(along=None, sideways=None):
    """A push with a part along the line between the bodies, and one sideways to it.

    Each names how much there is of `1`, `u`, `w`, `uu`, `uw`, and `ww`. For a distance r, the push
    along `{"1": -3, "u": 2}` changes the relative speed by (-3 + 2 u) r per second: a spring that
    pulls, and a push that grows as they part.
    """
    parts = {}
    for name, given_parts in (("along", along or {}), ("sideways", sideways or {})):
        for part, much in given_parts.items():
            if part not in _PARTS:
                raise ChemError(f"{part!r} is not one of the parts {', '.join(_PARTS)}")
            if isinstance(much, bool) or not isinstance(much * _second / _second - much, object):
                raise ChemError(f"how much there is of {part!r} is a number, and not {much!r}")
        parts[name] = {part: given_parts[part] for part in _PARTS if given_parts.get(part, 0) != 0}
    return thing("force", **parts)


def _sum(parts, u, w):
    sizes = {"1": 1, "u": u, "w": w, "uu": u * u, "uw": u * w, "ww": w * w}
    return sum((much * sizes[part] for part, much in parts.items()), start=0 * u)
