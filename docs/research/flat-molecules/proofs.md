# Proofs of six laws about flat molecules

Part of [the search for laws about flat molecules](README.md).

**Who wrote and read these.** An AI agent, Claude, wrote them. Two more AI agents were asked to find faults in them, and found steps to spell
out and reasons to correct, but no step that fails. **No mathematician has read them, and no proof checker has.** Steps that a machine can test on examples were
tested, as said [below](#what-was-tested).

**Mind the signs.** The program counts energies, and these proofs count eigenvalues, which have the opposite sign. So `high` is the number of
levels *above* 1 in the program, and of eigenvalues *under* -1 here.

## Words and tools

A molecule is a set of atoms and links between pairs of them. `m` is the number of links. Its levels are the
numbers that `conjugation` finds, in units of one step. Flip the sign of all of them and they are the eigenvalues of
the table with a 1 for each link, which is what mathematicians study. Below, `A` is that table, and "level" means
its eigenvalue, so the law about `high` is about eigenvalues under -1.

- `high`, `low`: levels under -1, and over 1. `weak`: strictly between. `zero`: at 0. `bonds`: the most double bonds.
- **Interlacing.** Take one atom away. Then the number of levels in any one of these ranges falls by at most one. The number on one side
  of a value never rises.
- **Pivots** (Sylvester). Take an atom, or a group, whose own part of `A - x` has no level at zero. Then the count of
  levels under, at, and over `x` is that of the part, plus that of what is left after it is eliminated.
- A **leaf** is an atom with one link. A **ring atom** lies on a ring.
- **Ring atoms leave few pieces.** Two links of a ring atom lead into the same piece once it is gone. So a ring atom with `d`
  links leaves at most `d - 1` pieces.

Each proof goes by size: suppose that the law holds for all smaller molecules.

## 1. `3 * high <= m + 1`, for every molecule in one piece

Here two atoms may have several links, and an atom may be linked to itself, which adds 2 to its place in `A` and counts as one link. That
makes the law stronger, and the proof needs it.

Walk from any atom as deep as possible, going back only when stuck. This gives a tree in which every other link
joins an atom to one above it. Take the deepest leaf `w` of the tree, and `u` above it.

It is enough to take atoms away so that at least 3 links go for each, what is left has one piece that matters,
and the other pieces have no level under -1. A single atom has none, whatever its links to itself. Two atoms with
one link between them have none either.

- **`w` is alone.** There are no levels under -1.
- **`u` has two or more below it.** Take `u` away. Each atom below it is now alone or tied to one above `u`. At least 3
  links went. If nothing is above `u`, then `high <= 1` and `m >= 2`.
- **`u` has only `w` below it, and nothing above it.** Then there are two atoms. `high` is at most 1, and is 0 unless
  they have two links between them.
- **`u` has 3 links or more.** Take it away.
- **`w` has 3 links or more.** Take it away.
- **Otherwise** `u` has two links, to `w` and to `v` above it, and `w` has at most one more, which we call `f`. The same is true
  for any other pair below `v`, or one of the cases above applies to it. Single atoms below `v` end up alone or tied to one above.
  - If `f` does not lead above `v`, take `v` away. The links `v-u` and `u-w` go, and one that leads up from `v`. The pair `u`, `w` has
    no level under -1. If nothing is above `v`, then `high <= 1` and `m >= 2`.
  - If `f` leads above `v` and `v` has 3 links or more, take `v` away.
  - If `f` leads above `v` and `v` has two links, then `v`, `u`, `w` is a row between two atoms `p` and `q`, which may be the same.
    Eliminate all three. Their part of `A + 1` has one level under zero, and what is left is `A + 1` **with one link more
    from `p` to `q`**. So `high` falls by exactly 1, and `m` by exactly 3. ∎

The last step is `three_atoms_inside_a_link_add_one_high_level` in `flat_molecules`. Run the other way, it shows that the bound is
reached at endless sizes: start from three atoms in a row, and put three more into any link.

Levels over 1 can break this bound. A ring of seven has three of them, and only seven links. Of the 358,890
molecules with 2 to 14 atoms, 11 break it. But in a molecule with no odd ring the levels lie evenly around zero, so there
it holds for both sides. For a tree it says that **at most a third of the atoms** is the number of levels over 1.

## 2. `weak + bonds <= m + 1`, for every molecule in one piece

**With a ring.** Take a ring atom away, with `d` links. `weak` falls by at most 1, and so does `bonds`. What is left has `m - d` links in at
most `d - 1` pieces, so `weak + bonds <= 2 + (m - d) + (d - 1) = m + 1`.

**Without a ring** there are `m + 1` atoms, and levels lie evenly around zero. Let `s` be the number of levels at or over 1. Then
`weak = m + 1 - 2 * s`, so the claim is `bonds <= 2 * s`. A single atom has no bonds, and a star has one bond and `s >= 1`. Otherwise
take a deepest leaf, and the atom `v` two above it. Take `v` away. That leaves the part above `v`, which we call `T` and which may be empty, and what was below `v`:
single atoms, and `k >= 1` stars with a link. Each such star has one bond and a level at or over 1. Compare the whole with `T` alone:

- `bonds` is at most that of `T` plus `k + 1`, since `v` is in one bond at most.
- `s` is at least that of `T` plus `k`. The pieces together have that many levels at or over 1, and by interlacing the whole has no fewer.

For `T` the claim holds. So `bonds <= 2 * s(T) + k + 1 <= 2 * (s(T) + k) <= 2 * s`. ∎

## 3. `2 * weak <= m + 2`, in one piece with at most three links for each atom

Taking an atom away is enough if `g` links are lost, `c` pieces that matter are left, and the other pieces have `e` weak levels, with
`2 * (1 + e) + 2 * c <= g + 2`. Links inside the other pieces count as lost.

**A.** A ring atom with two links, or with three but leaving one piece: `c = 1` and `g >= 2`.

**B.** Suppose that there is no such ring atom. Then each ring atom has a third link that leads to a part of its own, and no two rings
touch, as an atom in both would leave one piece. Some ring has at most one atom whose part contains a ring. The other parts are trees. If there is no ring at
all, start from a leaf as the top of the tree.

**Cut a tree back.** Let `w` be the deepest leaf in such a tree, and `v` two above it, if `v` has a link that leads up. Below `v` are one or two of these:
a single atom (one weak level), a pair (none), a fork of three (one). Take `v` away. In each case the sum above holds, apart from a
single atom together with a fork. There `2 * (1 + 2) + 2 = 8`, and `g + 2 = 7`. So for that case eliminate all but `v`, at 1 and at -1.
What is left is the molecule in which **`v` is a leaf**. Four links went, and exactly two weak levels.

What remains for a tree is one, two, three, or four atoms, which are quickly checked. What remains on each ring atom, but
perhaps one, is a single atom, a pair, or a fork.

- **A pair:** take the ring atom away. `c = 1`, `e = 0`, and `g = 4`.
- **A fork:** the same, with `e = 1` and `g = 5`.
- **All are single atoms.** The ring has `k` atoms. Take away the one that may have more on it, or any if none has. It leaves its own part, and a
  **comb**: a row of `k - 1` atoms with one more on each, the teeth. A comb with `n` teeth has `2 * n` levels. Eliminate the teeth at 1, and at -1. Each time
  the plain row of `n` atoms is left, with its levels compared with zero. So the comb has as many levels at or over 1 as the row has at or over 0, and as many at or under -1 as
  the row has at or under 0. Together these are `n` plus the number of levels of the row at zero, which is 1 if `n` is odd and 0 if not. The rest are weak: `n`, or
  `n - 1` if `n` is odd. So `weak` is at most `k` more than in the part, and `2 * k` links went. ∎

## 4. `3 * zero <= m + 3`, in one piece with at most three links for each atom

- **One atom:** 1 level at zero.
- **There is a leaf** on an atom `y` with `d` links. Eliminate both. `zero` stays the same. There are `c <= d - 1 <= 2` pieces left, with `m - d` links. So
  `3 * zero <= m - d + 3 * c <= m + 3`.
- **Some atom with three links can go without leaving more than one piece.** `3 * zero <= 3 + (m - 3) + 3`.
- **Otherwise** all atoms have two links or three, and those with three hold the molecule together. If there are none, it is a ring, with at
  most two levels at zero and at least three links. If there are some, cut the molecule into blocks that no single atom holds
  together. One at the end has only one atom `y` with three links, so it is a ring of `k` atoms, and the third link of `y` leads to the rest, `H`.
  - `k` odd: take `y` away. A row of `k - 1` atoms has no level at zero. `4` links or more went.
  - `k >= 6` and even: the row has one. `3 * zero <= 6 + (m - k - 1) + 3 <= m + 2`.
  - `k = 4`: the two neighbours of `y` in the ring are alike, so take one away, and `zero` falls by exactly 1. What is left there ends in a leaf.
    Eliminate twice, which takes the rest of the ring, `y`, and its neighbour `z` in `H`. With `d` links at `z`, `3 * zero <= 3 + (m - 4 - d) + 3 * (d - 1) <= m + 2`. ∎

No atom has more than three links, so `m <= 3 * atoms / 2`, and this gives `zero <= atoms / 2 + 1`. That was
[known](README.md#what-was-known), and this law says more when enough atoms have fewer than three links. For trees it was known too.

## 5. `2 * zero + bonds <= m + 2`, in one piece with at most three links for each atom

The cases are those of law 4. Each time, count what the left side loses and how many links go. A piece with `m'` links has at most `m' + 2` on the
left side.

- **One atom:** both sides are 2.
- **There is a leaf** on an atom `y` with `d` links. Eliminate both. `zero` stays the same, and `bonds` falls by exactly 1, as some best drawing has a double
  bond between them. There are `c <= d - 1` pieces left, with `m - d` links. So the left side is at most `1 + (m - d) + 2 * c <= m + d - 1 <= m + 2`.
- **Some atom with three links can go without leaving more than one piece.** `zero` and `bonds` each fall by at most 1. So the left side is at most `3 + (m - 3) + 2`.
- **A ring alone, of `k` atoms.** `bonds <= k / 2`. If 4 divides `k`, then `zero` is 2, and `4 + k / 2 <= k + 2`. Otherwise `zero` is 0.
- **A ring of `k` atoms at the end,** held by `y`, whose third link leads to `z` in the rest, `H`.
  - `k` odd: take `y` away, which costs at most 1 of `zero` and 1 of `bonds`. The row of `k - 1` atoms has no level at zero and `(k - 1) / 2` bonds. `k + 1` links went.
    The left side is at most `2 + 1 + (k - 1) / 2 + (m - k - 1) + 2 <= m + 2`, as `k >= 3`.
  - `k >= 6` and even: the same, but the row has one level at zero and `(k - 2) / 2` bonds. The left side is at most
    `2 + 1 + 2 + (k - 2) / 2 + (m - k - 1) + 2 = m + 5 - k / 2 <= m + 2`.
  - `k = 4`: compare the molecule with `H` without `z`. Let `z` have `d` links, one of them to `y`. Then `H` without `z` has `c <= d - 1` pieces and `m - 4 - d` links: four
    went with the ring and `d` with `z`. As in the proof of law 4, `zero` is exactly 1 more than there. And `bonds` is at most 3 more, since each link that went meets `y`, `z`, or the atom across
    the ring from `y`, and each of those three is in one double bond at most. So the left side is at most
    `2 + 3 + (m - 4 - d) + 2 * c <= m - 1 + d <= m + 2`. ∎

## 6. `high <= bonds` and `low <= bonds`, with at most three links for each atom

This one rests on a [theorem of 2025](https://arxiv.org/abs/2502.13139): apart from Heawood's graph, the middle levels of a molecule in one piece
lie from -1 to 1. So a piece with `n` atoms has at most `n / 2` levels over 1, and at most `(n - 1) / 2` if `n` is odd. Heawood's graph has 7 of 14.

By the theorem of Tutte and Berge there is a set `S` of atoms, so that `bonds` is the size of `S` plus half the atoms of each piece that is left
without it, rounded down. Put `S` back. Each atom adds at most one level over 1. ∎

The limit on links is needed. `flat_molecules` has a molecule of 15 atoms with at most 4 links each, 8 levels under -1, and only 7 double
bonds. For levels over 1 we know only an example with 7 links for each atom, by Hoffman and Singleton. It has 50 atoms and levels 7
(once), 2 (28 times), and -3 (21 times). So 29 lie over 1, and there are at most 25 double bonds. We do not know whether 4, 5, or 6 links can break `low <= bonds`.

## What was tested

| Step | Tested on | Failures |
| --- | --- | --- |
| Law 1 | all 273,192 ways to link 2 to 9 atoms in one piece, any number of links each, with floats | 0 |
| Law 1, with double links and links to itself | 72,000 made at random, exactly; 8,534 reach the bound | 0 |
| Three atoms inside a link | the same 72,000, exactly | 0 |
| Law 2 | all 12,112 with 2 to 8 atoms, with floats | 0 |
| Law 3, and that it needs the limit | the same; 2 break it at each of 6, 7, and 8 atoms without the limit | 0 |
| A leaf that grows an atom and a fork adds two weak levels | 2,991 at random, with floats | 0 |
| Combs | 1 to 39 teeth, with floats | 0 |
| `bonds <= 2 * s` for trees | all 32,506 trees with 3 to 16 atoms, with floats | 0 |
| All six | every way to link 2 to 17 atoms with at most three links each | 0 |

The first version of the proofs of laws 2 and 3 was wrong, although both laws are true and passed every test. It said that a
molecule with a ring has an atom with two links or more that can go without leaving several pieces. A triangle with one
atom hanging on each corner has none.
