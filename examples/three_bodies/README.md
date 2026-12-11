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
| flies apart | The energy is above zero, so the three part, unless they collide first. |
| thrown out | One body is so far and so fast that the others can never pull it back, for as long as those two do not collide. |
| stays together | Two equal bodies mirror each other, and there is too little energy for any to leave. |
| undecided | Nothing. It says only that the steps or the bits ran out. |

The start has to be exact. One with an error, such as a state that `follow` gave, is refused.

[`three_body_ellipsoid.chem.py`](three_body_ellipsoid.chem.py) gives the same kinds of answers much faster. It
follows the shape of the error, and not only its size. Masses of 3, 4, and 5 at rest, a well-known hard start,
took it 8 to 14 seconds, where the first program took 806. Its bounds are argued in its docstrings.
[`proof_of_the_ellipsoid.chem.py`](proof_of_the_ellipsoid.chem.py) shows 12 of those arguments for every case, and
lists what is still by hand. Use the first program where that matters.

## The proof, in open steps

[`the_plan.chem.py`](the_plan.chem.py) states the goal, and splits it into parts and steps. A step that nobody
has shown yet is a [`sorry`](../../docs/specs/sorry.md). To see what is left, and what waits for it:

```sh
uv run chemlean --sorries examples/three_bodies/the_plan.chem.py
```

| Part | What it is about |
| --- | --- |
| [`proof_bounds`](proof_bounds.chem.py) | why the bounds of a run hold the true motion |
| [`proof_leaving`](proof_leaving.chem.py) | why "thrown out" and "flies apart" are right |
| [`proof_together`](proof_together.chem.py) | why "stays together" is right, and what could go beyond it |
| [`proof_stopping`](proof_stopping.chem.py) | which fates are always found |

A step about every case is closed only by a proof that [Lean](https://lean-lang.org/) has checked, in
[`lean/`](lean/). [`proofs_in_lean.chem.py`](proofs_in_lean.chem.py) says what that trusts. After changing a
Lean file, check it again in a built project that has Mathlib:

```sh
uv run python examples/three_bodies/check_lean.py PATH_TO_THAT_PROJECT Together.lean
```

[`proof_in_python.chem.py`](proof_in_python.chem.py) shows the heart of "thrown out" again without Lean, with
`unknown` and `lasts`. The two facts of physics that it starts from are shown in
[`proof_of_the_facts.chem.py`](proof_of_the_facts.chem.py), from the gravity of the library. It assumes that the
pair never meets, that the motion goes on, and that distances change without a jump. The two programs are joined by hand. The second takes about 8 minutes. The plan still rests on
Lean, and the aim is to move more steps to Python.

On 2026-12-11, 8 steps that the plan waits for were open. Six more, on rare kinds of motion and one harder
start, are stated beside it. None of the 8 is about whether an answer is right: 7 are about starts that the
method does not settle yet, and one is about whether the program keeps to the rules that Lean starts from when
it asks for more digits. What Lean proves is about formulas. That the program computes those formulas was
checked by reading, and by tests. `chemlean --evidence` does not show this: for a step that Lean has shown, it says
"nothing but its own numbers", as it does not know about Lean.

## The questions

The goal is a method that decides the fate of *every* exact start. Each question has a note.

| # | Question | Answer so far |
| --- | --- | --- |
| [1](notes/1-are-the-answers-right.md) | Is every answer right? | For `three_body_fates`: yes, in Lean, for the formulas that it computes. The faults that the note lists are mended. For the faster program the bounds are argued by hand, and 12 of the arguments are shown in Python. |
| [2](notes/2-every-escape-is-found.md) | Does it stop for *every* start from which a body is thrown out with speed to spare? | Yes for an ideal method, by a proof whose main steps Lean has checked. How they join is argued by hand. That the program follows the rules is an open step, and starts that need over 3000 digits are left out. |
| [3](notes/3-what-it-costs.md) | What does it cost? | A power of the number of steps. The steps can grow exponentially with the digits of the start. This is a proof by hand. |
| [4](notes/4-can-staying-together-be-proved.md) | Can a finite proof show that three bodies stay together for ever? | Yes for some starts with a mirror. Open for ordinary ones. |
| [5](notes/5-is-there-a-method-for-every-start.md) | Is there a method for every start? | Open for exact starts. Impossible if a start is known only by approximations. By hand, and not checked by an expert. |
| [6](notes/6-how-many-starts-are-settled.md) | How many starts does it settle in practice? | Of 1,600 starts with equal masses and no spin, 44% within 2,000 steps: 34.5% fly apart by their energy alone, and 9.1% are shown to throw a body out. Measured with the program as it was before its faults were mended. |
