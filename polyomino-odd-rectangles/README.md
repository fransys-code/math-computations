# No polyomino with at most 24 cells tiles a rectangle with exactly 5, 7 or 9 copies

A polyomino *tiles a rectangle with k copies* when k congruent copies of it (rotations and
reflections allowed) fill a rectangle exactly. The smallest such k is the *order* of the polyomino,
the smallest odd one its *odd-order*. Rectangles have order 1. For non-rectangular polyominoes, 3
copies are impossible (Stewart and Wormstein, 1992), and the known odd numbers of copies start at 11
(Klarner, 1969), then 15, 21, 27, … (Golomb), 35, 49, 221 (Reid, 1997). For 5 copies,
T. B. Hughes announced in November 2026 a proof of impossibility for all non-rectangular polyominoes, formalized in Lean and
[not yet refereed](https://github.com/mathdiscoveries/polyomino-odd-order); it supersedes our computation for 5 copies. For
7 and 9 copies the question is open, to our knowledge (see OEIS [A126140](https://oeis.org/A126140) and [A126141](https://oeis.org/A126141), and
[MathOverflow question 11753](https://mathoverflow.net/questions/11753)).

This repository contains an exhaustive computer search:

**No non-rectangular polyomino with n ≤ 24 cells tiles a rectangle with exactly 5, 7 or 9 copies.**

All 881,235,386,135 non-rectangular free polyominoes with at most 24 cells were tested against every
rectangle of area 5n, 7n and 9n. In particular none of them has order or odd-order 5, 7 or 9.

> **Status.** Not checked by a third party; novelty not confirmed (unpublished computations may
> exist). This is a negative result: there is no witness to check, and the claim relies on the
> correctness of the search program `search/oi.c` and of the runs summarised in `results/`. The
> program is cross-checked against an independent Python solver for small sizes, on positive
> controls, and its shape counts agree with OEIS for every size; that is evidence, not a proof.
> Earlier computations: a comment by "Zomulgustar" on the MathOverflow question
> (April 2016) reporting no 5-, 7- or 9-copy rectangle for n ≤ 13, with a few 13-ominoes left;
> and A. Talon's thesis ([arXiv:2002.11615](https://arxiv.org/abs/2002.11615), 2020), which computed orders up to 18 cells
> and found no odd order greater than 1.
> Corrections and pointers to prior work
> are welcome: please open an issue.

*Résumé en français : aucun polyomino non rectangulaire d'au plus 24 cases ne pave un rectangle avec
exactement 5, 7 ou 9 copies (recherche exhaustive sur 881 milliards de formes). Résultat négatif : il
repose sur le programme de recherche publié ici, recoupé par un solveur Python indépendant sur les
petites tailles. Pas encore vérifié par un tiers ; nouveauté non confirmée. Pour 5 copies, une preuve
générale a été annoncée par T. B. Hughes en novembre 2026.*

Interactive figure (French): https://totocaedres.fransys.io/pistes/polyominos-rectangles/notre-travail

## Files

- `search/oi.c`, `search/Makefile` — the search program (C, no dependency).
- `results/summary.csv` and `results/per_size/nNN.json` — for each n from 1 to 24, the totals of the
  run: polyominoes enumerated, shapes tested, rectangles tested, search nodes, tilings found (0).
- `verification/check_summaries.py` — checks the summaries against OEIS and, optionally, against a
  fresh local run of `oi` for small n.
- `verification/crosscheck.py` — independent Python enumeration and tiling solver, compared with `oi`.
- `verification/verify_tilings.py` — checks tilings written by `oi` (used for the positive controls).
- `verification/controls.sh`, `verification/controls/positive_tilings.jsonl` — positive controls.

## Method

`oi n task ntasks k1,k2,... hitsfile` enumerates all fixed n-cell polyominoes (Redelmeier's
algorithm), keeps one representative per free polyomino (canonical under the 8 symmetries, bounding
box at least as wide as high), and discards rectangles. For each remaining shape and each rectangle
a × b with a ≤ b, a ≥ 2 and a·b = k·n, a depth-first search places a copy on the first empty cell in
row-major order, in each of the up to 8 orientations, until the rectangle is full or all possibilities
are exhausted. There is no node limit: every search runs to completion.

Only two prunings are used, both exact:

- a shape with no cell in a corner of its bounding box is skipped (the piece covering a corner of
  the rectangle has a cell in a corner of its own bounding box);
- a rectangle in which the bounding box of the shape does not fit is skipped.

Rectangles 1 × kn are omitted: they can only be tiled by straight polyominoes, which are rectangles.
For n > 13 the enumeration was split into 960 tasks (`task`, `ntasks`: the prefixes of size 10 of the
enumeration tree are dealt round-robin); each task prints its counts as JSON and writes any tiling
found to `hitsfile`. The per-size files in `results/` are the sums over all tasks.

## Results

| n | free polyominoes | non-rectangular, tested | (shape, rectangle) searches | tilings with 5, 7 or 9 copies |
|---|---|---|---|---|
| 1–13 | 325,737 | 325,717 | 1,055,326 | 0 |
| 14 | 901,971 | 901,969 | 4,006,038 | 0 |
| 15 | 3,426,576 | 3,426,574 | 10,458,499 | 0 |
| 16 | 13,079,255 | 13,079,252 | 75,333,594 | 0 |
| 17 | 50,107,909 | 50,107,908 | 85,774,962 | 0 |
| 18 | 192,622,052 | 192,622,049 | 855,332,540 | 0 |
| 19 | 742,624,232 | 742,624,231 | 1,090,129,008 | 0 |
| 20 | 2,870,671,950 | 2,870,671,947 | 13,270,659,257 | 0 |
| 21 | 11,123,060,678 | 11,123,060,676 | 25,346,649,100 | 0 |
| 22 | 43,191,857,688 | 43,191,857,686 | 136,312,033,269 | 0 |
| 23 | 168,047,007,728 | 168,047,007,727 | 178,466,267,777 | 0 |
| 24 | 654,999,700,403 | 654,999,700,399 | 3,079,859,900,746 | 0 |
| total | 881,235,386,179 | 881,235,386,135 | 3,435,377,600,116 | 0 |

For every n ≤ 24 the number of free polyominoes found equals OEIS
[A000105](https://oeis.org/A000105)(n) and the number of fixed polyominoes enumerated equals
[A001168](https://oeis.org/A001168)(n), so no shape was lost in the enumeration or in the split into
tasks. The whole run took about 218 CPU-hours. Field names in the JSON files:
`shapes_with_bbox_corner` is the number of shapes passing the corner test, `shapes_searched` those
that also fit in at least one rectangle, `rectangles_tested` the number of (shape, rectangle)
searches, `search_nodes` the total number of search nodes.

## Verification

```bash
make -C search
verification/controls.sh
python3 verification/check_summaries.py --rerun 16
python3 verification/crosscheck.py 11 5,7,9
python3 verification/crosscheck.py 6 2,4,10,15,21
python3 verification/verify_tilings.py verification/controls/positive_tilings.jsonl
```

Python 3 standard library only; about 2.5 minutes in total on one core. Output obtained:

```
CONTROL OK   : L-tromino, 15 copies, 5x9
CONTROL OK   : P-pentomino, 21 copies, 7x15
CONTROL OK   : Y-pentomino, 10 copies, 5x10
CONTROL OK   : L-tetromino, 2 copies, 2x4
CONTROL OK   : split into 7 tasks = single run (n=12, 63600 free shapes)
```

`check_summaries.py --rerun 16` (published totals against OEIS, and against a fresh single-task
local run for n ≤ 16; for n = 14, 15, 16 this compares a single run with the 960-task run):

```
 n  free polyominoes  fixed polyominoes  shapes tested  rectangles tested  tilings  rerun
 1                 1                  1              0                  0        0  identical
 ...
16          13079255          104592937       13079252           75333594        0  identical
17          50107909          400795844       50107908           85774962        0
 ...
23      168047007728      1344372335524   168047007727       178466267777        0
24      654999700403      5239988770268   654999700399      3079859900746        0
total: 881235386135 non-rectangular free polyominoes, 3435377600116 (shape, rectangle) searches, 0 tilings
ALL SUMMARIES CONSISTENT
```

`crosscheck.py` (independent Python enumeration of free polyominoes and bitmask tiling solver,
without the corner pruning; the sets of (shape, k, rectangle) admitting a tiling must coincide):

```
n=11 k=5,7,9 python=0 C=0 IDENTICAL            (and likewise for n = 1 … 10)
n=3 k=2,4,10,15,21 python=8 C=8 IDENTICAL
n=4 k=2,4,10,15,21 python=7 C=7 IDENTICAL
n=5 k=2,4,10,15,21 python=13 C=13 IDENTICAL
n=6 k=2,4,10,15,21 python=39 C=39 IDENTICAL
```

`verify_tilings.py` on the control tilings: `3 tiling(s) checked, 0 invalid`; it rejects a
deliberately corrupted tiling (two cells swapped).

What is *not* re-verified here: the runs for n = 17 to 24 are only reported through their totals
(reproducing them needs about 218 CPU-hours: run `oi n t 960 5,7,9 hits` for t = 0 … 959 and add up),
and the Python cross-check covers the claim itself only for n ≤ 11.

## References

- D. A. Klarner, Packing a rectangle with congruent N-ominoes, J. Combin. Theory 7 (1969) 107–115.
- S. W. Golomb, Polyominoes, 2nd edition, Princeton University Press, 1994, chapter 8.
- I. N. Stewart and A. Wormstein, Polyominoes of order 3 do not exist, J. Combin. Theory Ser. A 61 (1992) 130–136.
- M. Reid, Tiling rectangles and half strips with congruent polyominoes, J. Combin. Theory Ser. A 80 (1997) 106–123.

The attributions above are taken from the MathOverflow answer and the OEIS entries cited; we have
not re-read the original papers.

## Acknowledgements

The search and verification code was written with the help of Claude (Anthropic).

## Licence

Code: MIT (`LICENSE`). Data in `results/`: CC BY 4.0 (`LICENSE-DATA.md`).
