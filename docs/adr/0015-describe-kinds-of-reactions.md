# 15. Describe kinds of reactions by the electrons that move

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

Until now, "predicting which reactions happen" was out of scope, and that kept out all of organic
chemistry. [The audit](../research/coverage/README.md) listed it as the one large part of chemistry
that needed a decision before a program. The owner of the project has decided to bring it in.

Two questions hide behind "which reactions happen", and they differ in how well they can be answered:

1. **What can this kind of reaction make of these molecules?** This is a question about bonds. It
   has an exact answer: a finite list.
2. **Which of them happens, and how fast?** This is a question about energy. It has an answer only
   as good as the energies, which are measured for some reactions and worked out roughly for others.

[Our research](../research/molecules/README.md) recommends describing reactions as changes to
drawings with the atoms paired up, as SMIRKS and MOD do. It also warns that SMIRKS rules can make
things that no reaction makes, since the two sides are written separately.

## Decision

- **A kind of reaction is a `mechanism`:** the atoms that take part, each a `site`, and the electrons
  that move, each an `arrow`. These are the curly arrows of chemistry books.
- **What comes out is never written down.** New bonds and charges follow from counting the electrons
  that moved. So no mechanism can lose an atom, an electron, or a charge, and nobody can state
  a product that the arrows do not give.
- **Calling a mechanism gives every different way** it can happen to the molecules given, as ordinary
  balanced reactions. It says that they are possible on paper, and not that they happen.
- **Which one wins is a law in `src/lib/`.** It has a range and is held against measured numbers, as any
  other law is. A program says where its energies come from, and how far off they are.
- **Hands are lost unless the mechanism says otherwise.** If an atom with a hand has a neighbour
  replaced, `flips` and `keeps` say what becomes of it. Without either, the product says nothing.

Still out of scope: a program that is given any flask and says what will happen in it, and
the yield of a reaction in a laboratory.

## What was decided against

- **Writing the molecule before and after.** It is the usual way, and easy to read. But then both sides
  can be wrong separately, and balance has to be checked instead of following from the rule.
- **Learned models,** which predict products well on reactions like those that they were trained on. They
  cannot say why, and have no bound on how wrong they are.
- **Text such as SMIRKS.** Chemistry is built from variables here ([ADR 5](0005-build-chemistry-from-variables.md)).

## Consequences

- A mechanism is one step. Several steps are several mechanisms, each fed with what the last made.
- Equal molecules react alike. Equality leaves out where double bonds and charges are drawn, so a
  mechanism goes through every standard drawing (`drawings.py`). Reading only the one that was typed
  came first. It made a theorem hold for one drawing of toluene and fail for another that is equal to
  it. Refusing such molecules was the other choice, and would have refused every benzene ring.
- A drawing in which a C+ has six electrons counts as a standard one, even if another has eight around
  every atom. Leaving it out was tried. It refused `CO[CH2+]`, which is what a mechanism makes when
  chloride leaves `COCCl`, so the second step could not take the product of the first.
- A drawing with more charges than needed is refused, such as S+ and O- in place of S=O. To read it as the
  standard one would find nothing for a site that asks for the charge that was drawn.
- It cannot yet say from which side something adds to a double bond, or which side the groups of a new
  double bond are on. The products then say nothing about it.
- Every joined group of sites must be reached by an arrow, and the bonds that are left must be whole pairs.
  This is checked when the mechanism is written, so a slip is not mistaken for "no reaction".
- An atom cannot give more electrons than it has. For metals, all those outside the noble gas core count,
  since which of them bond is not known. So a metal may be let give a pair that it would hold on to.
- Two lone electrons left on one atom are taken to be apart, as in the ground state of CH2.
- Bonds shared by three atoms cannot be drawn, so steps through them cannot be either.
