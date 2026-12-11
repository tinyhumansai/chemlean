# 8. What would a kept quantity be, and which candidates fail?

**The question.** `what_staying_rests_on.chem.py` (reason 8) leaves one leaf open, Leaf B here. For a
start with E < 0 and no hit, find a statement J on the state at each turn of the far body with

1. J at the first turn,
2. J at a turn gives a next turn, and J there, and
3. J gives u >= e for one fixed e > 0, where u = (E of the pair - E) / W and W = -E.

Then u >= e at every turn, and the three stay together (`at_a_turn_the_pair_keeps_back`; the
iff there speaks of turns beyond the size S1 of `fact_what_is_left`). By Liouville
(`no_wall_is_crossed_one_way_only`), a J that is a region with an inside cannot be carried strictly
into itself: it has to be made of whole motions.

**Verdict.**

- **No candidate J was found that is both kept and can be checked.** Every J below that a run can
  judge failed on some named start. The ones that are left are either Leaf B said again, or a
  symmetry that none of the 195 starts that are left has, or a torus that no finite number of
  digits can put a start on.
- **Nothing here says that any start stays, or that one leaves.** A refutation is of a J for one
  start: J at the first turn that the run placed, and not J at a later turn.
- The open question is not solved, and this note does not make it smaller. It says which roads are
  closed, with a witness for each.

Tags as in note 7: **proved** (by the program, up to what it says it rests on), **mine** (my own
step in words, not checked by anyone else), **textbook** (standard, not re-read here).

PLACEHOLDER
