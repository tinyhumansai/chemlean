# 11. Draw molecules with bonds

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

A substance was an ordered list of atoms. That made `H * 2 + O` and `O + H * 2` different, gave
ethanol and dimethyl ether different names only by convention, and said nothing about shape,
handedness, or which bonds a reaction breaks.

[The research](../research/molecules/README.md) covers how other systems describe molecules.
Two lessons matter most here. Canonical text, where each molecule has one spelling, has a long
history of bugs: the two spellings of one molecule do not always come out the same. And which
rings count as aromatic differs between programs, because it is a convention.

## Decision

This replaces the parts of [ADR 5](0005-build-chemistry-from-variables.md) on what `+` means
and on text.

- **`-` draws a bond**, and calling an atom hangs others from it: `C(H * 3) - C(H * 2) - O - H`.
  Every hydrogen is drawn. An atom that cannot form its bonds is an error.
- **`+` gives a formula**, which says what a substance is made of and not how it is joined. Two
  formulas are equal when they have the same atoms and charge, in any order.
- **Two drawings are equal when their atoms can be paired up** so that the same ones are joined,
  with the same net charge, unpaired electrons, and stated handedness. The pairing is found by a
  search and then checked by separate, simple code, so a mistake in the search cannot make two
  different molecules equal.
- **Double bonds and the places of charges are not compared.** They say how one drawing shares
  out electrons. So both drawings of benzene are equal, and no rule about aromatic rings is
  needed. Moving a hydrogen does change the molecule.
- **A formula and a drawing with the same atoms cannot be compared.** Saying yes would make
  ethanol equal to a formula that dimethyl ether equals too. Saying no would be a guess. The
  same goes for two drawings when only one states a handedness.
- **Handedness is the order of neighbours**, as in SMILES, and not the labels R and S. Stating
  one that makes no difference is an error.
- **Text can be read at a named door:** `read_smiles` and `read_inchi`. It is still rejected
  everywhere else. `write_smiles` writes one spelling of many and promises nothing about which.
- **InChI is read and not written.** What counts as right is defined by what 8 MB of C prints.

## Consequences

- `water == H * 2 + O` used to be true and is now an error. Write `formula(water) == H * 2 + O`
  or `water == H - O - H`. Formulas of isomers used to differ and are now equal.
- Molecules that differ only in where their double bonds sit are equal, even where they could
  be separated, as may be possible for some large rings whose double bonds cannot move freely.
- Every drawn molecule can be wrong in more ways than a formula, which is why a formula is still
  enough for balancing and weighing.
- Metals are not checked for how many bonds they form, and bonds shared by three atoms, as in
  diborane, cannot be drawn. Nor can shapes such as square planar, or crystals and polymers.
- InChI often leaves open which atoms some hydrogens are on. The reader tries each choice and
  refuses the text if they give different molecules, so it refuses amides and urea.
- A drawing has no distances or angles. Those are left for a later decision.
