"""One step: if the bounds hold the true motion before it, they do after it.

A part of `for_ever.chem.py`, which says how the parts fit together. A step that nobody has shown is a
`sorry`. Split it into smaller ones until each can be shown.
"""

from chemlean import *


@theorem
def one_step_keeps_the_bounds():
    """The true error at the end of a step is inside the ellipsoid that `_push` gives."""
    return sorry(
        "`_Run._one` in three_body_ellipsoid: from the true error inside the ellipsoid before, the "
        "defects, and the linear part, to the true error inside the ellipsoid after"
    )
