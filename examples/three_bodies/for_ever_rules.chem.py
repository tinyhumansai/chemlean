"""The older solver adds no more error in a step than the rules that Lean starts from.

A part of `for_ever.chem.py`, which says how the parts fit together. A step that nobody has shown
is a `sorry`. Split it into smaller ones until each can be shown.
"""

from chemlean import *


@theorem
def each_coefficient_follows_the_rules():
    """`_dot`, `_first`, `_later`, `_series`, and `_shorten` follow `ErrorRules`, for any order."""
    return sorry(
        "`_dot`, `_first`, `_later`, `_series`, and `_shorten` in three_body_fates add no more than "
        "`ErrorRules` in lean/StoppingDigits.lean says, for any number of terms"
    )
