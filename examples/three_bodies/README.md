# Three bodies: what can be proved about their fate?

Three bodies pull on each other by gravity. Their start is known exactly. Does one of them leave for
ever, or do they stay together? No formula answers this, and no method is known that always does.
This folder tries to prove as much of it as it can. It is open research, so **CI does not run it**.

```sh
uv run chemlean examples/three_bodies/three_body_fates.chem.py   # about half a minute
```

## What there is

[`three_body_fates.chem.py`](three_body_fates.chem.py) follows three bodies with a proven bound on the
error, and stops when their fate is certain:

| Answer | What is proved |
| --- | --- |
| flies apart | The energy is above zero, so the three cannot stay together. |
| thrown out | One body is so far and so fast that the others can never pull it back. |
| undecided | Nothing. It says only that the steps ran out, or that two bodies came too close. |

The proofs are in the docstrings. They are written by hand, and not checked by a proof assistant.

## The problem in pieces

The goal is a method that decides the fate of *every* exact start. That splits into these questions.
Each has a note of its own in [`notes/`](notes/).

| # | Question | Status |
| --- | --- | --- |
| 1 | Is every "thrown out" and "flies apart" answer right? | being reviewed |
| 2 | Does the method stop for *every* start from which a body is thrown out with speed to spare? | being worked on |
| 3 | What does it cost, in terms of the steps followed? | being worked on |
| 4 | Can a finite proof ever show that three bodies stay together for ever? | being worked on |
| 5 | Is there a method for every start at all, or can that be ruled out? | being worked on |
| 6 | How many starts does the method settle in practice? | being worked on |
