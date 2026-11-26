# The null: level-set jitter

Level-set jitter is the multi-level extension of pattern jitter (Harrison & Geman 2009; Amarasingham et al. 2012). It is implemented
in `symmetros/null.py`; its settings are fields of `symmetros.Config` (the defaults are the declared form: `bin_width = log(1.02)`,
`anchor = 0`, `grid_cell = 0.5`, `cell_fixed = True`, `cell_start = False`, `rigid_above = -6`, `sampling = 'serial'`,
`serial_step = 10`).

## 1. The hypothesis

H0: given the record's level sets, every placement of them that the moves below allow was equally likely. Values independent and
uniform on the written range are one case of H0 (a sufficient condition, not the hypothesis). Under H0 the record and its copies are
exchangeable, so the p-value, the record's rank among its copies, is exact for any statistic.

## 2. The objects of the construction

- **The values.** The written values, on a fine log grid (a 200th of a bin; `symmetros.precision`).
- **Bins.** Width τ = 2 % on the log axis, anchored at the record's smallest value. The count profile c(b) is the number of objects
  in bin b.
- **Level sets.** A level set at height h is a maximal stretch of bins with c(b) ≥ h. The level sets at all heights form a tree: those
  at height h + 1 lie inside those at height h. With a cut at every height, each level set is a flat slab one object thick, and the
  profile is exactly the level sets piled on each other.
- **Cells.** A fixed grid of half an octave, anchored at the start of each level set's parent (at the bottom level, the record's
  smallest value). The grid is a function of the tree alone and is never redrawn.

## 3. The rules

1. **Held:** the root and the spines (the level sets touching the first or the last bin, on held ground). Every other level set moves,
   at every level: single weights, humps, and the piles and spikes on them.
2. **A moving level set** is re-placed inside its parent's stretch, keeping its order among its siblings and at least one empty bin
   between neighbours, with its centre in its cell of the fixed half-octave grid. A held parent touching an end keeps its free children
   off the end bins, so that no new spine can form.
3. **A move** redraws all free level sets at once, uniformly among the allowed placements (a forward count over the children in order,
   then a backward draw); there is no acceptance step.
4. **The objects travel with what they belong to:** every object belongs to the level set at its height in its bin (the heights within
   a bin a uniformly random permutation, drawn afresh at every move) and moves with it, keeping its position inside its bin.
5. **Serial copies** (Besag & Clifford 1989): one chain of moves through the record, the record at a uniformly random position in it,
   ten moves between consecutive copies. 1999 copies for the published records, 199 for the simulated ones.

A record whose null class holds fewer than 2^7 configurations (`Config.min_bits`) is flagged as not readable.

## 4. Why it is exact

- **The class is fixed.** Which level sets move, their stretches and their cells depend only on the tree of level sets and the record's
  smallest value, and every move preserves both. So every move is a uniform draw over a fixed set of placements.
- **The count profile.** The multiset of counts and the tree are preserved, and every child lands on its parent's flat surface.
- **The objects.** Every move is a whole-bin translation that keeps each object's position inside its bin. The kernel on labelled
  configurations is symmetric: a placement and its inverse have equal probability, the assignment of heights within the bins has
  probability ∏ 1/c(b)! in both directions, and the pairing of (placement, heights) with its inverse is one to one. (A height assignment
  by the objects' rank inside the bin would not be exact.)
- **The chain.** With a symmetric kernel, a serial chain with the record at a uniformly random position makes the record and its copies
  exchangeable under H0, so p = (1 + #{copies ≥ record}) / (B + 1) is valid for any statistic.

The exactness is checked by enumeration on toy profiles (`tests/test_exact_enumeration.py`) and by the invariants of every copy on real
and dense records (`tests/test_null.py`: the multiset of counts, the shape of every level set, the extremes).

## 5. The resolution

- **Exactness holds under H0;** whether records without a unit system behave as H0 requires is measured, not assumed (the level
  studies, `reproduce/03_level.py`, `13_copy_level.py`, `31_dense.py`).
- **Inside a bin everything is interchangeable.** That is exactly right under a flat density and is the null's resolution: structure
  finer than τ is not represented. A pile narrower than τ can be loosened in some copies, so a statistic that looked at sub-bin
  concentration would find the record more concentrated than its copies. The statistic therefore sees only the bin counts
  (`Config.blind`: the objects of each bin are spread evenly inside it before scoring), and its narrowest tolerance is half a bin
  (`Config.floor_bins`).
- **The bin width** is a constant: 1 % and 4 % bins keep the construction and its exactness unchanged (`reproduce/02_stability.py`).
  A finer bin gives a finer tree and a larger null class (more mobility).
