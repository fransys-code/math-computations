# Plesiohedra with many faces, group by group: 34 faces in I-42d (No. 122), 30 in I4₁/a (No. 88), 27 in R-3c (No. 167)

A *plesiohedron* is the Dirichlet–Voronoi cell of a point in an orbit of a space group (a
crystallographic group of 3-space); it is a convex polyhedron that tiles space. The largest known
number of faces is 38 (P. Engel, 1981, group I4₁32, No. 214), and the best proven upper bound is 92
(Bochiş, Sabariego and Santos). M. W. Schmitt's thesis (FU Berlin, 2016) explored the tetragonal,
trigonal, hexagonal and cubic groups on rational grids and tabulated the cells found for each group.

This repository gives, for the 26 space-group types in which more than 38 faces is not excluded, for
points with trivial stabilizer, by the bounds quoted in that thesis, the cell with the most faces found by a guided computer search, with
exact rational data and an exact verifier. No cell with more than 38 faces was found. Four per-group
values are larger than the largest ones in Schmitt's tables; the other 22 are equal to his:

| Group | Faces found | f-vector (V, E, F) | c/a | Schmitt (2016) | Our c/a within Schmitt's range [0.5, 3.5] |
|---|---|---|---|---|---|
| I-42d (No. 122) | **34** | (64, 96, 34) | √(5373/6301) ≈ 0.9234 | 31, p. 66 | yes: improvement |
| I4₁/a (No. 88) | **30** | (56, 84, 30) | √(406693/256671) ≈ 1.2588 | 23, p. 37 | yes: improvement |
| R-3c (No. 167) | **27** | (48, 73, 27) | √(20031/6155) ≈ 1.8040 | 26, p. 102 | yes: improvement |
| I4₁cd (No. 110) | **24** | (44, 66, 24) | √(62682/660757) ≈ 0.3080 | 22, p. 55 | no: region not explored by Schmitt |

See also T. S. Orden's plesiohedron-census ([Zenodo](https://doi.org/10.5281/zenodo.22502081), 2026), whose per-group
maxima do not exceed Schmitt's in these four groups.

"Schmitt (2016)" is the best value found by Schmitt's grid search (not a proven maximum), with
the printed page of the table of that group in his thesis.

> **Status.** Not checked by a third party; novelty not confirmed. The cells themselves are
> certified in exact arithmetic by the verifier in `verification/` (and agree with a second
> implementation used in the search), so "group 122 has an orbit whose cell has 34 faces" does not
> depend on floating point. What is **not** certified:
> (1) *maximality* — our values, like Schmitt's, are lower bounds on the per-group maxima obtained
> by sampling, not proven maxima;
> (2) *the comparison* — Schmitt's values were extracted by a script from the text of the per-group
> tables of his thesis (section 2.2; page numbers are the printed ones). His best points for groups
> 88, 110, 122 and 167, and for 98, 178 and 214, are recomputed exactly here and give his f-vectors;
> the other values were not re-read by eye;
> (3) *robustness* — several cells live in very small regions of the parameter space, which a
> uniform grid cannot see. The 34-face cell of group 122 has a shortest edge of about 1.2·10⁻⁶ of
> the lattice parameter a, and a random perturbation of relative size 10⁻⁵ of the point usually
> gives 30 or 32 faces; the 30-face cell of group 88 is thinner still (shortest edge about 10⁻¹¹).
> The 27-face cell of group 167 is stable under perturbations of size 10⁻³. The cell of group 110
> is at c/a ≈ 0.31, outside the interval [0.5, 3.5] scanned by Schmitt.
> Corrections and pointers to prior work are welcome: please open an issue.

*Résumé en français : pour 26 types de groupes d'espace, la cellule de Dirichlet–Voronoï (plésioèdre)
ayant le plus de faces trouvée par notre recherche, avec données rationnelles exactes et vérificateur
exact. Aucune cellule à plus de 38 faces. Quatre valeurs dépassent les plus grandes des tables de la
thèse de Schmitt (2016) : 34 faces dans le groupe 122 (31 chez Schmitt), 30 dans le groupe 88 (23),
27 dans le groupe 167 (26) et 24 dans le groupe 110 (22, mais à un rapport c/a hors de l'intervalle
qu'il a balayé). Les cellules sont certifiées en arithmétique exacte ; la maximalité ne l'est pas, et
plusieurs cellules occupent des régions minuscules de l'espace des paramètres. Pas encore vérifié par
un tiers ; nouveauté non confirmée.*

## Results

Best cell found per group. `c/a` is the axial ratio (none for cubic groups); "shortest edge" is in
units of the lattice parameter a and indicates how thin the region is; "evaluations" is the number
of cells evaluated by the search, in millions.

| No. | Group | Faces | f-vector | c/a | c/a in Schmitt's range | Shortest edge | Evaluations (10⁶) | Schmitt (2016) |
|---|---|---|---|---|---|---|---|---|
| 88 | I4₁/a | **30** | (56, 84, 30) | 1.2588 | yes | 9.5e-12 | 135 | 23, p. 37 |
| 91 | P4₁22 | 26 | (48, 72, 26) | 1.5591 | yes | 3.9e-11 | 7 | 26, p. 40 |
| 92 | P4₁2₁2 | 29 | (54, 81, 29) | 1.4173 | yes | 1.5e-10 | 81 | 29, p. 42 |
| 98 | I4₁22 | 35 | (66, 99, 35) | 1.5869 | yes | 4.2e-08 | 82 | 35, p. 49 |
| 110 | I4₁cd | **24** | (44, 66, 24) | 0.3080 | **no** | 2.9e-10 | 7 | 22, p. 55 |
| 120 | I-4c2 | 19 | (34, 51, 19) | 0.9669 | yes | 1.7e-14 | 7 | 19, p. 63 |
| 122 | I-42d | **34** | (64, 96, 34) | 0.9234 | yes | 1.2e-06 | 138 | 31, p. 66 |
| 133 | P4₂/nbc | 19 | (34, 51, 19) | 0.8496 | yes | 5.4e-15 | 7 | 19, p. 73 |
| 142 | I4₁/acd | 25 | (46, 69, 25) | 0.3922 | **no** | 1.9e-10 | 7 | 25, p. 81 |
| 148 | R-3 | 26 | (46, 70, 26) | 0.9852 | yes | 6.2e-03 | 7 | 26, p. 86 |
| 151 | P3₁12 | 22 | (40, 60, 22) | 0.4738 | **no** | 5.8e-09 | 7 | 22, p. 88 |
| 152 | P3₁21 | 25 | (46, 69, 25) | 0.6029 | yes | 1.8e-13 | 7 | 25, p. 90 |
| 155 | R32 | 27 | (48, 73, 27) | 1.0709 | yes | 7.4e-03 | 76 | 27, p. 92 |
| 161 | R3c | 20 | (32, 50, 20) | 0.3113 | **no** | 1.2e-03 | 7 | 20, p. 96 |
| 167 | R-3c | **27** | (48, 73, 27) | 1.8040 | yes | 4.0e-04 | 76 | 26, p. 102 |
| 169 | P6₁ | 26 | (48, 72, 26) | 0.6226 | yes | 6.7e-11 | 8 | 26, p. 103 |
| 178 | P6₁22 | 34 | (64, 96, 34) | 0.6220 | yes | 3.1e-12 | 76 | 34, p. 109 |
| 180 | P6₂22 | 30 | (56, 84, 30) | 1.4576 | yes | 1.2e-06 | 78 | 30, p. 111 |
| 198 | P2₁3 | 24 | (40, 62, 24) | – | – | 4.9e-03 | 7 | 24, p. 122 |
| 199 | I2₁3 | 24 | (43, 65, 24) | – | – | 4.2e-04 | 7 | 24, p. 123 |
| 205 | Pa-3 | 18 | (28, 44, 18) | – | – | 7.8e-03 | 7 | 18, p. 127 |
| 206 | Ia-3 | 28 | (50, 76, 28) | – | – | 7.1e-05 | 75 | 28, p. 129 |
| 212 | P4₃32 | 29 | (52, 79, 29) | – | – | 1.0e-03 | 76 | 29, p. 135 |
| 214 | I4₁32 | 38 | (70, 106, 38) | – | – | 4.3e-04 | 7 | 38, p. 138 |
| 220 | I-43d | 25 | (44, 67, 25) | – | – | 1.5e-03 | 7 | 25, p. 143 |
| 230 | Ia-3d | 27 | (48, 73, 27) | – | – | 3.5e-05 | 7 | 27, p. 150 |

The last column is the best value found by Schmitt's grid search (not a proven maximum): the
largest number of faces in the table of that group in his thesis (for an enantiomorphic pair, the
table of the pair), with its printed page. Schmitt scanned c/a from 0.5 to 3.5; "c/a in Schmitt's
range" says whether our point lies in that interval. For groups 142, 151 and 161 our point is
outside it and only equals his value. Groups searched with 7–8 million evaluations received a single
short campaign and are certainly not optimised. One representative is listed per enantiomorphic pair.

The 34-face cell of group 122 has 10 triangles, 11 quadrilaterals, 2 pentagons, 5 hexagons,
2 heptagons, two 13-gons, one 14-gon and one 24-gon; all 64 vertices are trivalent, each
equidistant from exactly four orbit points, so the face count is constant in an open (but tiny)
neighbourhood. The 27-face cell of group 167 has faces 3⁶ 4¹¹ 5² 6² 8⁵ 22¹ and two vertices of degree 4, each equidistant from six orbit points (the other 46 are trivalent).

## Files

- `results/maxima.json` — one entry per group: `group` (number), `hm`, `point` (fractional
  coordinates of the generating point, rationals as strings), `c_over_a_squared` (rational; absent
  for cubic groups), `f_vector`, `face_sizes` (number of faces with each number of sides),
  `search_tasks`, `search_evaluations`.
- `results/cells/group88.json`, `group110.json`, `group122.json`, `group167.json` — the four
  improved cells in full:
  `neighbours` (for each face, the vector q − p from the generating point p to the orbit point q
  whose bisector plane carries the face, in fractional coordinates), `neighbour_distances_squared`,
  `vertices` (relative to p, fractional coordinates), `faces` (cyclic vertex lists, same order as
  `neighbours`), `circumradius_squared`.
- `data/groups.json` — the symmetry operations (rotation part, translation part) modulo lattice
  translations of the groups used, centring translations included, in the standard setting of the
  *International Tables for Crystallography* (hexagonal axes for R groups, origin choice 1 for
  groups 88, 133 and 142); Hall symbols are given.
- `verification/verify.py` — the verifier (Python 3, standard library only, rational arithmetic);
  `verification/controls.json` — control cases; `verification/run_all.sh` runs everything.

Conventions: lattice parameter a = 1; the metric tensor is diag(1, 1, (c/a)²) for tetragonal
groups, the identity for cubic groups, and [[1, −1/2, 0], [−1/2, 1, 0], [0, 0, (c/a)²]] for
trigonal and hexagonal groups. Since only (c/a)² occurs, all computations are rational.

## Verify

```bash
verification/run_all.sh
```

For each entry, `verify.py` recomputes the cell from the group operations, the metric and the
point only, then certifies it:

1. the operations preserve the metric and are closed under composition modulo the lattice;
2. all orbit points within a radius R of the generating point p are enumerated (the box of lattice
   translations is derived from the inverse metric, so the list is provably complete), and the cell
   is obtained by cutting a large box with their bisector planes;
3. the final cell has circumradius ρ about p with 2ρ ≤ R; an orbit point farther than 2ρ cannot
   contribute, so no neighbour is missing (otherwise R is enlarged);
4. independently of how the cell was computed: every vertex is at least as close to p as to every
   enumerated orbit point; every face is a strictly convex polygon lying in the bisector plane of
   an orbit point; every edge belongs to exactly two faces; the faces form a connected surface
   with V − E + F = 2. The first two properties show that each listed face is a genuine face of
   the cell, the others that there is no further face;
5. the f-vector, face sizes and, when given, the neighbours and vertices equal the published ones.

Output (about 25 s):

```
OK    group 88 I 41/a: 30 faces, f-vector (56, 84, 30), faces by size 3^12 4^7 6^3 7^4 12^3 22^1; 430 orbit points within the certified radius, 0.8 s
OK    group 91 P 41 2 2: 26 faces, f-vector (48, 72, 26), faces by size 3^6 4^8 5^4 6^4 9^2 16^2; 173 orbit points within the certified radius, 0.3 s
… (one line per group, all OK)
OK    group 110 I 41 c d: 24 faces, f-vector (44, 66, 24), faces by size 3^8 4^7 5^2 6^1 7^2 10^2 15^2; 200 orbit points within the certified radius, 0.3 s
OK    group 122 I -4 2 d: 34 faces, f-vector (64, 96, 34), faces by size 3^10 4^11 5^2 6^5 7^2 13^2 14^1 24^1; 70 orbit points within the certified radius, 0.2 s
OK    group 167 R -3 c: 27 faces, f-vector (48, 73, 27), faces by size 3^6 4^11 5^2 6^2 8^5 22^1; 102 orbit points within the certified radius, 0.3 s
OK    group 88 I 41/a: 30 faces, f-vector (56, 84, 30), faces by size 3^12 4^7 6^3 7^4 12^3 22^1; 430 orbit points within the certified radius, 1.0 s
OK    control: group 214, point printed by Schmitt for Engel's record (expected 38 faces): 38 faces, f-vector (70, 106, 38), faces by size 3^12 4^11 5^6 6^5 8^1 16^1 20^1 28^1; 227 orbit points within the certified radius, 0.5 s
OK    control: group 98, c/a = 727/500, Schmitt's point (expected 35 faces): 35 faces, f-vector (66, 99, 35), faces by size 3^12 4^4 5^6 6^7 8^2 14^3 16^1; 368 orbit points within the certified radius, 0.6 s
OK    control: group 178, c/a = 163/200, Schmitt's point in our axes (expected 34 faces): 34 faces, f-vector (64, 96, 34), faces by size 3^10 4^7 5^8 6^4 7^2 12^1 18^1 26^1; 583 orbit points within the certified radius, 1.0 s
OK    control: group 122, c/a = 5/4, Schmitt's best point (expected 31 faces): 31 faces, f-vector (58, 87, 31), faces by size 3^10 4^12 5^2 6^1 8^2 12^1 13^2 26^1; 423 orbit points within the certified radius, 0.7 s
OK    control: group 167, c/a = 323/250, Schmitt's best point in our axes (expected 26 faces): 26 faces, f-vector (46, 70, 26), faces by size 3^6 4^10 5^2 6^1 7^4 8^2 22^1; 125 orbit points within the certified radius, 0.3 s
OK    control: group 88, c/a = 3497/1000, Schmitt's best point moved to origin choice 1 (expected 23 faces): 23 faces, f-vector (42, 63, 23), faces by size 3^8 4^3 5^4 6^2 8^3 10^2 14^1; 158 orbit points within the certified radius, 0.2 s
OK    control: group 110, c/a = 527/1000, Schmitt's best point (expected 22 faces): 22 faces, f-vector (40, 60, 22), faces by size 3^6 4^5 5^2 6^5 9^2 12^2; 118 orbit points within the certified radius, 0.2 s
OK    control: group 221 at the origin, cube: 6 faces, f-vector (8, 12, 6), faces by size 4^6; 32 orbit points within the certified radius, 0.4 s
OK    control: group 229 at the origin, truncated octahedron: 14 faces, f-vector (24, 36, 14), faces by size 4^6 6^8; 64 orbit points within the certified radius, 1.1 s
OK    control: group 225 at the origin, rhombic dodecahedron: 12 faces, f-vector (14, 24, 12), faces by size 4^12; 18 orbit points within the certified radius, 1.5 s
OK    control: group 191 at the origin, hexagonal prism: 8 faces, f-vector (12, 18, 8), faces by size 4^6 6^2; 46 orbit points within the certified radius, 0.2 s
OK (rejected as expected) negative control: group 122 point shifted by 1/1000, 34 faces claimed: 30 faces, f-vector (56, 84, 30), faces by size 3^12 4^3 5^4 6^3 7^2 8^2 9^2 12^1 22^1; 70 orbit points within the certified radius, 0.2 s
      - f-vector [56, 84, 30] differs from the stated [64, 96, 34]
42 cells checked, 0 failure(s)
```

The controls reproduce Engel's 38-face cell at the point printed by Schmitt, including its face
sizes, Schmitt's best cells for groups 98, 178, 122, 167, 88 and 110, and four classical cells.
His points for trigonal and hexagonal groups are transformed to our axes by
(x, y, z) ↦ (2x, x + y, z), and his point for group 88 (origin choice 2) is shifted by
(0, 1/4, 1/8). The verifier does not check that the
operations in `data/groups.json` are those of the stated space-group type beyond the closure and
metric tests; they can be compared with any crystallographic table.

## Search method

For each group and each of many random seeds: uniform sampling of the point in the unit cell and
of log(c/a) in [log 0.3, log 4], with a fast floating-point face count (convex hull of the dual
points), followed by local ascent from the best samples. The ascent maximises, lexicographically,
the number of faces and then a measure of how close the nearest non-contributing bisector plane
is to cutting the cell, which leads to the appearance of an additional face and reaches regions
too small for uniform sampling. The best points are rounded to rationals and recomputed exactly;
only exact values are reported. The search code is not published; the data and the verifier are
sufficient to check every cell independently of it.

## References

- P. Engel, Über Wirkungsbereichsteilungen von kubischer Symmetrie, Z. Kristallogr. 154 (1981) 199–215.
- M. W. Schmitt, On Space Groups and Dirichlet–Voronoi Stereohedra, dissertation, Freie Universität Berlin, 2016.
- D. Bochiş and F. Santos, On the number of facets of three-dimensional Dirichlet stereohedra I and II; P. Sabariego and F. Santos, III and IV (arXiv:math/0204231, math/0608039, 0708.2114).

## Acknowledgements

The search and verification code was written with the help of Claude (Anthropic).

## Licence

Code: MIT (`LICENSE`). Data in `results/`: CC BY 4.0 (`LICENSE-DATA.md`).
