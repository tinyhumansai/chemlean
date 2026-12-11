"""Steps reach every time: the time that they cover does not stop short.

A part of `for_ever.chem.py`, which says how the parts fit together. A step that nobody has shown is a
`sorry`. Split it into smaller ones until each can be shown.
"""

from chemlean import *


@theorem
def steps_reach_every_time():
    """While distances have a floor and speeds a ceiling, steps have a least length. So n of them pass T."""
    return sorry(
        "while all distances are at least d, a step that the checks accept is never shorter than some "
        "h > 0 that depends on d, the masses, and the energy alone"
    )
