# Mrs. Perkins's quilt: the minimum for every side up to 832, and 81 improved quilts

*Mrs. Perkins's quilt* asks for the smallest number f(n) of integer-sided squares, with no common
divisor of their sides, into which an n × n square can be cut
([OEIS A005670](https://oeis.org/A005670)). The *order* of a dissection is its number of squares.

- **f(n) for every n from 1 to 832**, by computer. Up to 832, 26 squares are always enough.
- **81 sides up to 40,000 with one square fewer** than in the catalogue we consulted (E. Pegg Jr. and
  R. K. Guy, [Mrs. Perkins's Quilts](https://demonstrations.wolfram.com/MrsPerkinssQuilts/)). A more
  recent catalogue may exist.

> **Status.** Obtained with the help of an AI system (Claude). Not checked by a third party or reviewed
> by a mathematician; novelty not confirmed. All the lists up
> to order 25 were obtained by **two programs** with identical results; both use the same mathematical method
> and were written with the same AI system. This is a computation, not a formal proof.
> Corrections and pointers to prior work are welcome: please open an issue.

## Results

| Order k | Sides n ≤ 832 with a dissection into exactly k squares | Largest such side |
|---|---|---|
| 21 | 205 | 216 |
| 22 | 270 | 276 |
| 23 | 370 | 386 |
| 24 | 481 | 488 |
| 25 | 655 | 675 |

Only sides up to 832 were searched: a larger side at order 25 is not excluded.

- f(n) = 25 for 173 sides: 483, 487, 489 to 641, 643 to 645, 647 to 650, 653 to 659, 661, 664, 672, 675.
- f(n) = 26 for the 173 other sides from 642 to 832: they are in none of the lists up to order 25, and a
  26-square dissection is known.
- f is not monotonic: f(642) = 26 but f(675) = 25.

Earlier work: E. Wynn ([arXiv:1308.5420](https://arxiv.org/abs/1308.5420)) for n ≤ 120, n = 122 and 126;
A. Henriksson ([Zenodo](https://doi.org/10.5281/zenodo.23757265)) for n = 121, 123, 124, 125 and 127;
[our enumeration of orders 19 and 20](../mrs-perkins-quilt-order-20) up to n = 154.

Among the 81 improved quilts, those of side 266, 270 (22 squares), 476, 478, 482 and 484 (24 squares) are
minimal according to the lists above. For the other 75, we do not know.

## Files

- `results/minimum_squares_1_832.txt`: f(n), one side per line.
- `results/sides_by_order_1_25.txt`: for each order, all the sides up to 832.
- `results/optimal_quilts_1_832.txt`: one minimal quilt per side. The 26-square quilts come from Ed Pegg
  Jr.'s catalogue; the others from our lists.
- `results/record_quilts_81.txt`: the 81 improved quilts.
- `verification/check_quilts.py`: independent checker (no code shared with the search).
- `search/`: the first program that computes the lists. Its comments are in French.
- `second-search/`: a second program, with exact arithmetic and its own graph generator. Comments in French.

## Verify

```bash
python3 verification/check_quilts.py results/optimal_quilts_1_832.txt results/record_quilts_81.txt
```

This takes a few seconds and proves the **upper bounds**: every quilt is a valid dissection. It also checks
that the three result files agree. The **lower bounds** rest on the completeness of the lists.

## Method

A dissection corresponds to a planar electrical network (Brooks, Smith, Stone and Tutte, 1940). Each network
splits into series, parallel and 3-connected parts. The first program lists the rectangles that j squares can form,
order by order, by filling the edges of the 3-connected planar graphs produced by
[plantri](https://users.cecs.anu.edu.au/~bdm/plantri/) (Brinkmann and McKay) with smaller rectangles. For
squares, the last edge is solved for directly. This gives the possible *sides*, not the number of dissections.

Each solution kept is confirmed in exact integers. The first search itself uses double-precision numbers with a
tolerance of 10⁻⁹, so on its own it could miss a solution because of rounding.

The second program uses no floating-point numbers. It works modulo the prime p = 1,073,741,827, and tests all
positions of the outer edge of a graph at once. An equality between fractions stays true modulo p as long as no
denominator vanishes. Here, up to factors of at most 832, the denominators count spanning trees of a planar
network with at most 26 edges: there are fewer than 2²⁶ of them, less than p. So the arithmetic loses no
solution. It does not use plantri either: `graphs3c.cpp` builds the 3-connected planar graphs by adding edges
and by the dual operation (Tutte's wheel theorem).

Checks made:

- The second program gives the same lists of sides for every order from 1 to 25, and the same rectangles for
  every order from 1 to 21 (629,501 at order 21).
- Orders up to 23 were also computed by two other programs, with the same lists. All four programs use the same
  decomposition; only the second program above does without plantri.
- The lists at orders 19 and 20 agree with our separate enumeration of all dissections, for the sides that
  matter there (92 and more, 121 and more).
- The numbers of graphs with 24, 25 and 26 edges (5,623,571, 19,358,410 and 67,078,828) agree with
  [A002840](https://oeis.org/A002840), with plantri and with our generator.
- No value is above the catalogue, and all 655 quilts of order 25 were rebuilt and checked.

## Recompute

Needs Linux, g++ with OpenMP, Python 3 and plantri 5.5.

```bash
search/run.sh /path/to/plantri work 17 832 8     # orders 1 to 17: under a minute
search/run.sh /path/to/plantri work25 25 832 28  # orders 1 to 25: about 6.5 hours, 8 GB of disk

second-search/run.sh second 17 832 8     # second program (AVX-512, no plantri)
second-search/run.sh second25 25 832 28  # about 1 h 45 min, under 14 GB of memory, 4 GB of disk
```

The result is `sides_by_order.txt` in the work folder, to compare with `results/sides_by_order_1_25.txt`.
The scripts of `search/` were rearranged for this folder. This version was rerun up to order 17 (same lists); the run up to order
25 used the same program with our original scripts.

*Résumé en français : nombre minimal de carrés pour tous les côtés de 1 à 832, et 81 découpages avec une pièce de
moins que le catalogue consulté. Les listes jusqu'à l'ordre 25 ont été obtenues par deux programmes, avec les mêmes
résultats ; pas encore vérifié par un tiers.*

## Licence

Code: MIT (`LICENSE`). Data: CC BY 4.0 (`LICENSE-DATA.md`). Written with the help of Claude.
