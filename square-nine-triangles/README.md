# Dissections of the square into 9, 11, 13 and 15 triangles with small area range

- **9 triangles:** range 7.26 × 10⁻⁶ (previous best we know of: 1.2735 × 10⁻⁴, Li 2026).
- **11 triangles** (added 24 November 2026): range 5.68 × 10⁻⁸ (previous best we know of:
  4.152 × 10⁻⁶, Mansow 2003). See [below](#11-triangles).
- **13 triangles** (added 1 January 2027): range 1.4503 × 10⁻¹² (previous best we know of:
  3.595 × 10⁻⁹, W. Ji, 16 December 2026). See [below](#13-triangles).
- **15 triangles** (added 1 January 2027): range 1.8080 × 10⁻¹⁴ (previous best we know of:
  7.940 × 10⁻¹², W. Ji, 16 December 2026). See [below](#15-triangles).

W. Ji published the same values for 9 and 11 triangles on 16 December 2026
([9](https://doi.org/10.5281/zenodo.25288391), [11](https://doi.org/10.5281/zenodo.25292557)). Our dissections date
from 23 and 24 November 2026.

By Monsky's theorem (1970) a square cannot be cut into an odd number of triangles of equal area. The
*quantitative Monsky problem* asks how close one can get: for odd n, let Δ(n) be the smallest possible
difference between the largest and the smallest area in a dissection of the unit square into n
triangles (the *range*). Dissections need not be triangulations: a vertex of one triangle may lie
inside a side of another (a T-junction).

## 9 triangles

This repository contains a dissection of the unit square into 9 triangles with range

**r\* = 0.000007260055905125091533427947563555… ,** hence **Δ(9) ≤ r\* ≈ 7.26 × 10⁻⁶.**

The best value we know of in the literature is r₉ ≈ 1.2735 × 10⁻⁴ (M. Li, September 2026), which is
17.5 times larger; before that, 1.408 × 10⁻⁴ (Mansow, 2003, for triangulations).

r\* is an algebraic number of degree 15: it is the root near 7.26 × 10⁻⁶ (isolating interval in `data/`) of

```
1762174503485440 x^15 + 9384905784950784 x^14 - 1450028572016640 x^13 - 22938112675151872 x^12
- 16522678856503296 x^11 + 6876918830696448 x^10 + 196125996929536 x^9 - 1324337677445376 x^8
+ 449362778047488 x^7 - 32849666181632 x^6 - 28437474328128 x^5 + 11041953479328 x^4
- 1960197746992 x^3 + 175596564600 x^2 - 6931111182 x + 50311
```

The dissection has 11 nodes. Five triangles have area (1 + 4r\*)/9 and four have area (1 − 5r\*)/9.
Three geometrically distinct dissections (up to the symmetries of the square) reach the same range;
all three are given.

> **Status.** Not checked by a third party; novelty not confirmed by experts. This is an **upper
> bound only**: the exact value of Δ(9) remains open. (Ji also announces that every minimiser for
> 9 triangles has 11 nodes and at least two T-junctions; we have not checked this.) The dissection itself is verified exactly
> (see below), so the bound Δ(9) ≤ r\* does not depend on the search. That r\* is the minimum is a
> plausible conjecture, not a theorem: the search optimises each combinatorial type numerically from
> several starting points, which is a heuristic, and it gives no lower bound. Novelty was checked by
> a web search on 23 November 2026 (MathWorld's "Quantitative Monsky Problem" entry still lists Li's
> r₉; arXiv shows a single version of Li's paper); unpublished or more recent results may exist.
> Li's paper is a preprint. Corrections and pointers to prior work are welcome: please open an issue.

*Résumé en français : un découpage du carré unité en 9 triangles dont les aires diffèrent d'au plus
r\* ≈ 7,26 × 10⁻⁶, soit 17,5 fois mieux que la meilleure valeur publiée à notre connaissance
(1,2735 × 10⁻⁴, M. Li, septembre 2026). r\* est un nombre algébrique de degré 15 ; cinq triangles ont
pour aire (1 + 4r\*)/9 et quatre (1 − 5r\*)/9. Le découpage est vérifié en arithmétique exacte par un
programme indépendant. C'est un majorant seulement : la valeur exacte de Δ(9) reste ouverte. Pas
encore vérifié par un tiers ; nouveauté non confirmée par des spécialistes.*

Figures (French / English): https://totocaedres.fransys.io/pistes/triangles-aires-egales/notre-travail

## 11 triangles

`data/n11/dissection_A.json` is a dissection of the unit square into 11 triangles with range

**r₁₁\* = 0.000000056822524812112744160621111804545307… ,** hence **Δ(11) ≤ r₁₁\* ≈ 5.6823 × 10⁻⁸.**

The best value we know of in the literature is 4.152 × 10⁻⁶ (Mansow, 2003, a triangulation with 10
vertices, reported by Labbé, Rote and Ziegler, Table 1 and Section 7.6), which is 73 times larger.
r₁₁\* is an algebraic number of degree 30 (polynomial in `data/n11/range_polynomial.json`; it is
irreducible modulo 37, hence over Q). The dissection has 11 nodes, 6 of them on the boundary of the
square (the 4 corners included) and 3 T-junctions; six triangles have area (1 + 5r₁₁\*)/11 and five
(1 − 6r₁₁\*)/11. The data files have the same format as for 9 triangles (coordinates in Q(r₁₁\*) are
lists of 30 rationals).

```
nodes      0 (0, 0.35690)        1 (0, 1)              2 (0.28272, 1)        3 (0.17128, 0.74652)
           4 (0.50944, 0.45420)  5 (0, 0)              6 (1, 1)              7 (0.81818, 0.72499)
           8 (0.93924, 0.24227)  9 (0.20393, 0.18182) 10 (1, 0)
triangles  0-2-1  0-4-3  0-5-4  2-3-6  3-4-7  3-7-6  4-8-7  4-9-8  5-10-9  6-7-10  8-9-10
T-junctions: 3 on 0–2, 8 on 7–10, 9 on 5–4
```

**Consequence for 13 triangles.** By Lemma 7.1 of Labbé–Rote–Ziegler (an observation of Thomas, 1968),
adding two triangles of area 1/n along one side of the square and rescaling turns a dissection into n
triangles with range R into one into n + 2 triangles with range n R/(n + 2). Hence
**Δ(13) ≤ (11/13) r₁₁\* ≈ 4.8081 × 10⁻⁸** (the same lemma applied to Mansow's dissection gives
3.51 × 10⁻⁶). A direct search gives much less: see [13 triangles](#13-triangles).

**How it was found.** Same method as for 9 triangles. A dissection into 11 triangles with N nodes, B of
them on the boundary, has 2N − B − 13 T-junctions, so 9 ≤ N ≤ 13 and 4 ≤ B ≤ 2N − 13: 30 layers (N, B).
Every disc triangulation of each layer was generated with plantri and every combinatorial type was
optimised numerically (3.2 × 10⁹ types). All 30 layers are complete; the last one (N = 13, B = 4, all nine
interior nodes T-junctions) finished on 24 November 2026, with best range 5.70 × 10⁻⁶. The best
value per number of nodes: 1.3980 × 10⁻⁶ (N = 10), **5.6823 × 10⁻⁸ (N = 11)**, 6.8644 × 10⁻⁸
(N = 12), 1.4273 × 10⁻⁷ (N = 13). A second run of all 30 layers with other random seeds
(30–31 December 2026) gave the same best value in every layer. The best triangulation found (no T-junction,
N = 10) has range 4.1479 × 10⁻⁶, slightly below Mansow's 4.152 × 10⁻⁶, which serves as a calibration.

> **Status.** Same caveats as for 9 triangles: this is an **upper bound only**; the dissection is
> verified exactly, but the claim that r₁₁\* is the minimum is not proved (each combinatorial type is
> optimised from a few starting points, a heuristic). Not checked by a
> third party; novelty not confirmed by experts. Novelty was checked by a web search on 24 November
> 2026: MathWorld's "Quantitative Monsky Problem" entry gives no value for 11 triangles, and the only
> 2026 arXiv paper on the problem we found (Li, arXiv:2609.22693) treats 5, 7 and 9 triangles.
> Outside arXiv, D. Chen ([Zenodo](https://doi.org/10.5281/zenodo.24724797), December 2026) and W. Ji announce that
> log log(1/Δ(n)) grows linearly in n; we have not checked their proofs.

*En français : un découpage du carré unité en 11 triangles d'écart d'aires r₁₁\* ≈ 5,68 × 10⁻⁸,
73 fois moins que la meilleure valeur publiée à notre connaissance (4,152 × 10⁻⁶, Mansow 2003) ;
r₁₁\* est algébrique de degré 30. On en déduit Δ(13) ≤ (11/13) r₁₁\* ≈ 4,81 × 10⁻⁸. Majorant
seulement, vérifié en arithmétique exacte, non relu par un tiers.*

## 13 triangles

*Added 1 January 2027.* `data/n13/dissection_A.json` is a dissection of the unit square into 13 triangles with range below
1.4503 × 10⁻¹², hence

**Δ(13) ≤ 1.4503 × 10⁻¹².**

The best published value we know of is 3.595 × 10⁻⁹ (W. Ji, 16 December 2026,
[Zenodo](https://doi.org/10.5281/zenodo.25292557)), about 2,480 times larger. The dissection has 13 nodes, 7 of them on the
boundary of the square (the 4 corners included), 4 T-junctions and 2 other interior nodes. Seven triangles have an area
slightly above 1/13 and six slightly below; within each group the areas agree to within 10⁻⁵⁰. The coordinates are exact
rationals. We have not identified the limiting range as an algebraic number.

```
nodes      0 (0.95489, 0.30075)  1 (0.39454, 0.72545)  2 (0.19726, 0.61006)  3 (1, 0)
           4 (0, 0)              5 (0.69898, 0.22015)  6 (0, 0.22010)        7 (1, 1)
           8 (0.39453, 0.22013)  9 (1, 0.15385)       10 (0.81818, 0.74590) 11 (0, 1)
          12 (0.39454, 1)
triangles  4-5-6  4-3-9  12-1-0  10-9-7  2-6-8  0-4-9  0-10-12  11-2-12  5-1-8  7-12-10  1-5-0  2-8-12  2-11-6
T-junctions: 0 on 10–9, 1 on 8–12, 5 on 4–0, 8 on 6–5
```

**How it was found.** Not by enumeration, which seems out of reach for 13 triangles, but by a local search (simulated
annealing) over combinatorial types, started from random types, each type being optimised numerically. With the same
parameters the search recovers the values above for 9 triangles (24 runs out of 24) and for 11 triangles (12 runs out of 18).
For 13 triangles, 2 runs out of 11 reached this value; the others stopped at 4.4774 × 10⁻¹¹ or higher.

> **Status.** An **upper bound only**, verified exactly (see below). Since most runs stop at larger values, a smaller range may
> well exist: we do not claim that this one is the minimum. Not checked by a third party; novelty not confirmed by experts. On
> 1 January 2027 we searched the web, arXiv, Zenodo and W. Ji's repository and found no smaller value for 13 triangles.

*En français : un découpage du carré unité en 13 triangles d'écart d'aires inférieur à 1,4503 × 10⁻¹², environ 2 480 fois moins
que la meilleure valeur publiée à notre connaissance (3,595 × 10⁻⁹, W. Ji, décembre 2026). Majorant seulement, vérifié en
arithmétique exacte, non relu par un tiers ; une valeur plus petite existe peut-être.*

## 15 triangles

*Added 1 January 2027.* `data/n15/dissection_A.json` is a dissection of the unit square into 15 triangles with range below
1.8080 × 10⁻¹⁴, hence

**Δ(15) ≤ 1.8080 × 10⁻¹⁴.**

The best published value we know of is 7.940 × 10⁻¹² (W. Ji, 16 December 2026,
[Zenodo](https://doi.org/10.5281/zenodo.25292557)), about 440 times larger. The dissection has 15 nodes, 9 of them on the
boundary of the square (the 4 corners included), 4 T-junctions and 2 other interior nodes. Seven triangles have an area
slightly above 1/15 and eight slightly below; within each group the areas agree to within 10⁻⁶⁰. The coordinates are exact
rationals.

```
nodes      0 (0.24001, 1)  1 (1, 1)  2 (0.66662, 0.44447)  3 (0, 0)  4 (0.55295, 0.90504)
           5 (0, 0.53333)  6 (0, 1)  7 (1, 0.26668)  8 (0, 0.79999)  9 (0.5, 0.26667)
           10 (1, 0)  11 (0.81818, 0.82456)  12 (0.50003, 0.53332)  13 (0.25, 0.26667)  14 (0.5, 0)
triangles  0-6-2  11-4-7  2-7-4  2-4-0  11-1-0  2-6-8  11-7-1  8-5-12
           5-9-12  12-9-10  7-12-10  13-3-14  13-5-3  14-9-5  14-10-9
T-junctions: 2 on 12–7, 4 on 0–11, 12 on 8–2, 13 on 5–14
```

Same search as for 13 triangles, with the same parameters; the best type was then refined with 90 digits, since double
precision is not sufficient at this scale. 3 runs out of 6 reached this value; the others stopped at 2.49 × 10⁻¹³ or higher.

> **Status.** Same as for 13 triangles: an **upper bound only**, verified exactly, with no claim of minimality. Not checked by a
> third party; novelty not confirmed by experts (same searches, 1 January 2027).

*En français : un découpage du carré unité en 15 triangles d'écart d'aires inférieur à 1,8080 × 10⁻¹⁴, environ 440 fois moins
que la meilleure valeur publiée à notre connaissance (7,940 × 10⁻¹², W. Ji, décembre 2026). Majorant seulement, vérifié en
arithmétique exacte, non relu par un tiers.*

## Files

- `data/range_polynomial.json` — the polynomial above (integer coefficients, highest degree first), a
  rational interval of width 10⁻³⁰ isolating r\*, and 60 decimal digits of r\*.
- `data/dissection_A.json`, `dissection_B.json`, `dissection_C.json` — the three dissections. Fields:
  - `triangles` — nine triples of node indices, counter-clockwise;
  - `high_area` — 1 for the triangles of area (1 + 4r\*)/9, 0 for those of area (1 − 5r\*)/9;
  - `t_junctions` — triples `[a, v, b]`: node `v` lies on the segment from node `a` to node `b`;
  - `nodes_in_Q_r` — exact coordinates: each coordinate is a list of 15 rationals c₀, …, c₁₄ standing
    for c₀ + c₁ r\* + … + c₁₄ r\*¹⁴;
  - `nodes_rational` — rational coordinates of a nearby dissection (a rational perturbation that keeps
    the T-junctions exact), usable without any algebraic number arithmetic; its range exceeds r\* by
    less than 10⁻³⁸;
  - `nodes_decimal` — the exact coordinates to 50 decimal places.
- `data/n11/` — the same two kinds of files for the 11-triangle dissection.
- `data/n13/dissection_A.json`, `data/n15/dissection_A.json` — the 13- and 15-triangle dissections, in rational
  coordinates only (`nodes_rational`).
- `verify.py` — standalone verifier (Python 3 standard library only).

Dissection A, to 5 decimal places (nodes 2, 3, 4 and 8 are T-junctions):

```
nodes      0 (0, 0.71945)        1 (0, 1)              2 (0.79211, 0.55557)  3 (0.67246, 0.29979)
           4 (0.19382, 0.26802)  5 (0.30889, 0)        6 (0, 0)              7 (1, 1)
           8 (0.89605, 0.77779)  9 (1, 0.32153)       10 (1, 0)
triangles  0-2-1  0-3-2  0-4-3  0-6-5  1-2-8  1-8-7  3-9-7  4-5-9  5-10-9
```

## Verification

```bash
python3 verify.py        # all sets; `python3 verify.py 13`, for example, for one
```

`verify.py` knows nothing about how the dissections were found. For each dissection it checks, in
exact arithmetic:

1. with the rational coordinates: every node is in the closed unit square, every triangle is
   counter-clockwise with positive area, the interiors are pairwise disjoint (separating edge test) and
   the areas sum to exactly 1, so the triangles tile the square; the exact range is below 7.261 × 10⁻⁶;
2. with the coordinates in Q[x]/(P): P has exactly one root r\* in the isolating interval (P changes
   sign, P′ does not vanish); the same tiling checks hold at r\* (equalities are identities in
   Q[x]/(P), signs are decided by rational interval arithmetic); the T-junction nodes lie on their
   segments; each area equals (1 + 4r\*)/9 or (1 − 5r\*)/9 exactly, so the range is exactly r\*;
3. P is irreducible modulo a prime, hence over Q: r\* has degree 15 (for 11 triangles: 30, modulo 37).

For 13 and 15 triangles only the first check applies, with the bounds 1.4503 × 10⁻¹² and 1.8080 × 10⁻¹⁴; the T-junction nodes are also checked to lie
strictly inside their segments.

Output obtained (about 30 seconds):

```
=== 9 triangles (data)
P has degree 15 and exactly one root r* in [7260055905125091533427947/1000000000000000000000000000000, 1815013976281272883356987/250000000000000000000000000000]
P is irreducible modulo 19, hence over Q: r* is algebraic of degree 15
dissection_A.json: 9 triangles, 11 nodes, 4 T-junctions
  rational check : valid dissection of the unit square, range = 0.000007260055905125091533427947563555... < 0.000007261
  algebraic check: valid dissection of the unit square at r = r*; 5 areas (1 + 4 r*)/9, 4 areas (1 - 5 r*)/9; range = r* exactly
dissection_B.json: 9 triangles, 11 nodes, 4 T-junctions
  rational check : valid dissection of the unit square, range = 0.000007260055905125091533427947563555... < 0.000007261
  algebraic check: valid dissection of the unit square at r = r*; 5 areas (1 + 4 r*)/9, 4 areas (1 - 5 r*)/9; range = r* exactly
dissection_C.json: 9 triangles, 11 nodes, 3 T-junctions
  rational check : valid dissection of the unit square, range = 0.000007260055905125091533427947563555... < 0.000007261
  algebraic check: valid dissection of the unit square at r = r*; 5 areas (1 + 4 r*)/9, 4 areas (1 - 5 r*)/9; range = r* exactly
r* = 0.000007260055905125091533427947563555...
r* < 0.00012735 (previous record, Li 2026): ratio 17.54
=== 11 triangles (data/n11)
P has degree 30 and exactly one root r* in [56822524812112744160621/1000000000000000000000000000000, 28411262406056372080311/500000000000000000000000000000]
P is irreducible modulo 37, hence over Q: r* is algebraic of degree 30
dissection_A.json: 11 triangles, 11 nodes, 3 T-junctions
  rational check : valid dissection of the unit square, range = 0.000000056822524812112744160621111804... < 0.000000056823
  algebraic check: valid dissection of the unit square at r = r*; 6 areas (1 + 5 r*)/11, 5 areas (1 - 6 r*)/11; range = r* exactly
r* = 0.000000056822524812112744160621111804...
r* < 0.000004152 (previous record, Mansow 2003): ratio 73.07
=== 13 triangles (data/n13)
dissection_A.json: 13 triangles, 13 nodes, 4 T-junctions
  rational check : valid dissection of the unit square, range = 0.000000000001450290856427035683044283... < 0.0000000000014503
  7 areas above 1/13, 6 below; ratio to the previous bound (Ji 2026): 2479
=== 15 triangles (data/n15)
dissection_A.json: 15 triangles, 15 nodes, 4 T-junctions
  rational check : valid dissection of the unit square, range = 0.000000000000018079967767469228033705... < 0.00000000000001808
  7 areas above 1/15, 8 below; ratio to the previous bound (Ji 2026): 439
ALL CHECKS PASSED (6 dissection(s))
```

The verifier rejects deliberately corrupted data (a moved node, a changed coefficient, a reversed
triangle).

## How it was found (9 triangles)

The search program is not published here; the bound does not depend on it. In outline: every
triangulation of a disc with 8 to 11 vertices was generated (with
[plantri](https://users.cecs.anu.edu.au/~bdm/plantri/)), and for each one every choice of the four
corners of the square and of the vertices flattened into T-junctions giving 9 triangles was
considered: 9,244,008 combinatorial types. For each type the range was minimised numerically from
several starting points. The best candidate was refined to high precision, its coordinates were
identified as elements of Q(r\*) by lattice reduction, and the result was verified exactly.
As a calibration, the same program recovers Δ(5) = (5√5 − 11)/8, Δ(7) ≈ 2.01176 × 10⁻⁴ and Li's r₉.

## References

- P. Monsky, On dividing a square into triangles, Amer. Math. Monthly 77 (1970) 161–164.
- K. Mansow, Ungerade Triangulierungen eines Quadrats von kleiner Diskrepanz, Diplomarbeit, TU Berlin, 2003.
- J.-P. Labbé, G. Rote, G. M. Ziegler, Area difference bounds for dissections of a square into an odd
  number of triangles, Experimental Mathematics (2018), [arXiv:1708.02891](https://arxiv.org/abs/1708.02891).
- M. Li, [arXiv:2609.22693](https://arxiv.org/abs/2609.22693) (19 September 2026): Δ(5), Δ(7) and the
  upper bound r₉ for 9 triangles.
- E. W. Weisstein, [Quantitative Monsky Problem](https://mathworld.wolfram.com/QuantitativeMonskyProblem.html), MathWorld.

We have read the abstracts and the tables of values, not checked the proofs.

## Acknowledgements

The search and verification code was written with the help of Claude (Anthropic).

## Licence

Code: MIT (`LICENSE`). Data in `data/`: CC BY 4.0 (`LICENSE-DATA.md`).
