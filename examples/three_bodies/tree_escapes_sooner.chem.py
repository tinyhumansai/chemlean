"""Question 6, sooner: one body leaves with speed to spare. A test that says yes earlier.

A part of `for_ever_cases.chem.py`, the tree of yes-or-no questions. Question 6 is only-yes: following
the motion finds a yes some day, if there is one. So what counts is how soon. `least_speed` in
`three_body_fates` is the test now. `leaves_sooner` below says yes at the same moments or earlier,
and every yes is shown for every case, from the gravity of the library.

```text
6.  Does one ever leave with speed to spare?                            yes: thrown out
    |
    6a. Is the leaver going out, with the pair smaller than some A,      (a state: places, speeds)
        and A smaller than R, its distance from the pair's centre?
        no: nothing is said, try another A, or a later step.
    6b. Is w^2 = R'^2 - 2 G M / (R - A) above 0?                          (a state)
        no: the pull of the pair, as bad as it can be, may stop the leaver.
    6c. Is n w^2 / 2 - E above G m1 m2 / A?                               (a state, and the energy)
        no: the pair may still take back enough energy to grow to A.
    yes to 6a, 6b and 6c: R' > w and r < A for ever, until two of the pair collide.
```

**What `least_speed` does differently.** It asks 6c about `n w^2 / 2 - G m3 (m1 + m2) / (R - A) - E`.
The middle term is the energy that the pair can take back from the leaver, as the leaver is now. But
the leaver is faster later, and the speed that it gains pays for exactly that, so the term cancels.
The proof is in `the_second_term_pays_for_itself`. With it gone, 6c holds sooner. Each step is
weaker, and so the test says yes at the same states and at earlier ones.

**Measured.** On 207 starts that `fate` called "thrown out" (the table of
`notes/6-how-many-starts-are-settled.md`), with the proposal's rounded motion, the first step at which
the test says yes fell by about a third to a half. The numbers are in the report that came with this
file, and are not part of what is shown here. Nothing about them is shown by this program.

**Not shown here.** Two more ideas, each a `sorry` with its statement: the pull of each of the pair
on its own, and the spin of the pair.
"""

from chemlean import *

_after = use("for_ever_after")
_fates = use("three_body_fates")

# --- The test, as code. ---


def leaves_sooner(bodies, strength, leaver, total=None):
    """A speed that the body numbered `leaver` keeps for ever as it leaves, or `None`.

    The same as `least_speed`, with its energy step weakened as in the docstring above. `None` says
    that this test does not show that it leaves. `total` is the energy, if it is known better.

    For a length A with r < A < R, let w^2 = R'^2 - 2 G M / (R - A), and n = m3 (m1 + m2) / M. If
    w^2 > 0 and K = n w^2 / 2 - E is above G m1 m2 / A, the answer is w. Any A is safe, so several
    are tried: shares of R, and some multiples of r. All arithmetic is on bounds, and each
    comparison is made for the worst ends of them.
    """
    near, far, leaving = _fates._pair_and_leaver(bodies, leaver)
    if not near.most < far.least or not leaving.least > 0:
        return None
    total = _fates.energy(bodies, strength) if total is None else total
    third = bodies[leaver].mass
    pair = [b.mass for i, b in enumerate(bodies) if i != leaver]
    inner, every = pair[0] + pair[1], pair[0] + pair[1] + third
    share = third * inner / every
    reaches = [far * j / 32 for j in range(1, 32)]
    reaches += [near * k / 8 for k in (9, 10, 12, 16, 24, 32)]
    for reach in reaches:
        if not (near.most < reach.least and reach.most < far.least):
            continue
        kept = leaving**2 - 2 * strength * every / (far - reach)
        if not kept.least > 0:
            continue
        spare = share * kept / 2 - total
        if spare.least > 0 and (strength * pair[0] * pair[1] / spare).most < reach.least:
            return sqrt(kept)
    return None
