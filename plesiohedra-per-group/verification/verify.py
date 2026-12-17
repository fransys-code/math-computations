#!/usr/bin/env python3
"""Exact recomputation and certification of Dirichlet-Voronoi cells of space-group orbits.

Standard library only; all arithmetic is rational (fractions.Fraction).
Usage: verify.py [--groups data/groups.json] FILE.json [FILE.json ...]
"""
import argparse
import json
import sys
import time
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

BOX = "box"


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def mat_vec(m, v):
    return tuple(dot(row, v) for row in m)


def metric(system, c2):
    one, zero = Fr(1), Fr(0)
    if system == "cubic":
        return ((one, zero, zero), (zero, one, zero), (zero, zero, one))
    if system == "tetragonal":
        return ((one, zero, zero), (zero, one, zero), (zero, zero, c2))
    if system in ("trigonal", "hexagonal"):
        h = Fr(-1, 2)
        return ((one, h, zero), (h, one, zero), (zero, zero, c2))
    raise ValueError(f"unsupported lattice system {system}")


def inverse_diagonal(g):
    det = (g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1])
           - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
           + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]))
    if det <= 0:
        raise ValueError("metric is not positive definite")
    return ((g[1][1] * g[2][2] - g[1][2] * g[2][1]) / det,
            (g[0][0] * g[2][2] - g[0][2] * g[2][0]) / det,
            (g[0][0] * g[1][1] - g[0][1] * g[1][0]) / det)


def check_group(ops, g):
    """The operations must preserve the metric and be closed under composition modulo the lattice."""
    def key(rot, tr):
        return (rot, tuple(x - (x.numerator // x.denominator) for x in tr))

    known = {key(r, t) for r, t in ops}
    if len(known) != len(ops):
        return "duplicate operations"
    identity = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    if key(identity, (Fr(0),) * 3) not in known:
        return "identity missing"
    for rot, _ in ops:
        cols = [tuple(rot[i][j] for i in range(3)) for j in range(3)]
        for i in range(3):
            for j in range(3):
                if dot(cols[i], mat_vec(g, cols[j])) != g[i][j]:
                    return "an operation does not preserve the metric"
    for r1, t1 in ops:
        for r2, t2 in ops:
            r = tuple(tuple(sum(r1[i][k] * r2[k][j] for k in range(3)) for j in range(3)) for i in range(3))
            t = tuple(dot(r1[i], t2) + t1[i] for i in range(3))
            if key(r, t) not in known:
                return "operations are not closed under composition"
    return None


def orbit_differences(ops, g, ginv_diag, p, radius2):
    """All q - p, q in the orbit of p, q != p, with |q - p|^2 <= radius2 (certified complete)."""
    bounds = []
    for i in range(3):
        n = 1
        while Fr(2 * n - 1, 2) ** 2 < radius2 * ginv_diag[i]:
            n += 1
        bounds.append(n)
    found = {}
    for rot, tr in ops:
        d0 = tuple(dot(rot[i], p) + tr[i] - p[i] for i in range(3))
        d0 = tuple(x - ((x + Fr(1, 2)).numerator // (x + Fr(1, 2)).denominator) for x in d0)
        for k in product(*(range(-n, n + 1) for n in bounds)):
            d = (d0[0] + k[0], d0[1] + k[1], d0[2] + k[2])
            if d in found or not any(d):
                continue
            n2 = dot(d, mat_vec(g, d))
            if n2 <= radius2:
                found[d] = n2
    return found


def planar_hull(points, normal):
    k = max(range(3), key=lambda i: abs(normal[i]))
    i, j = [x for x in range(3) if x != k]
    pts = sorted(set(points), key=lambda v: (v[i], v[j]))
    if len(pts) < 3:
        return []

    def turn(o, a, b):
        return (a[i] - o[i]) * (b[j] - o[j]) - (a[j] - o[j]) * (b[i] - o[i])

    lower, upper = [], []
    for v in pts:
        while len(lower) >= 2 and turn(lower[-2], lower[-1], v) <= 0:
            lower.pop()
        lower.append(v)
    for v in reversed(pts):
        while len(upper) >= 2 and turn(upper[-2], upper[-1], v) <= 0:
            upper.pop()
        upper.append(v)
    hull = lower[:-1] + upper[:-1]
    return hull if len(hull) >= 3 else []


def clip(faces, a, b, name):
    """Intersect the polytope (dict face name -> cyclic vertex list) with the half-space a.x <= b."""
    side = {}

    def s(v):
        if v not in side:
            side[v] = dot(a, v) - b
        return side[v]

    if all(s(v) <= 0 for poly in faces.values() for v in poly):
        return faces
    result, cut = {}, []
    for key, poly in faces.items():
        kept = []
        for idx, v in enumerate(poly):
            w = poly[(idx + 1) % len(poly)]
            sv, sw = s(v), s(w)
            if sv <= 0:
                kept.append(v)
                if sv == 0:
                    cut.append(v)
            if (sv < 0 < sw) or (sw < 0 < sv):
                t = sv / (sv - sw)
                x = tuple(v[c] + t * (w[c] - v[c]) for c in range(3))
                side[x] = Fr(0)
                kept.append(x)
                cut.append(x)
        if len(kept) >= 3 and any(s(v) < 0 for v in kept):
            result[key] = kept
    cap = planar_hull(cut, a)
    if cap:
        result[name] = cap
    return result


def big_box(size):
    faces = {}
    for axis in range(3):
        u, v = [i for i in range(3) if i != axis]
        for sign in (-1, 1):
            quad = []
            for su, sv in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
                c = [Fr(0)] * 3
                c[axis], c[u], c[v] = sign * size, su * size, sv * size
                quad.append(tuple(c))
            faces[(BOX, axis, sign)] = quad
    return faces


def certify(faces, diffs, g):
    """Checks that do not depend on how the cell was computed. Returns a list of failures."""
    errors = []
    vertices = {v for poly in faces.values() for v in poly}
    gv = {v: mat_vec(g, v) for v in vertices}
    for d, n2 in diffs.items():
        for v in vertices:
            if 2 * dot(d, gv[v]) > n2:
                errors.append("a vertex is closer to another orbit point than to p")
                break
    edges = {}
    for d, poly in faces.items():
        if d not in diffs:
            errors.append("a face is not carried by a bisector of an orbit point")
            continue
        if any(2 * dot(d, gv[v]) != diffs[d] for v in poly):
            errors.append("a face vertex is not on its bisector plane")
        if len(set(poly)) != len(poly) or planar_hull(poly, mat_vec(g, d)) == [] or len(planar_hull(poly, mat_vec(g, d))) != len(poly):
            errors.append("a face is not a strictly convex polygon")
        for i, v in enumerate(poly):
            edges.setdefault(frozenset((v, poly[i - 1])), []).append(d)
    if any(len(e) != 2 for e in edges.values()):
        errors.append("an edge does not belong to exactly two faces")
    names = list(faces)
    seen, todo = {names[0]}, [names[0]]
    adjacent = {}
    for pair in edges.values():
        if len(pair) == 2:
            adjacent.setdefault(pair[0], set()).add(pair[1])
            adjacent.setdefault(pair[1], set()).add(pair[0])
    while todo:
        for other in adjacent.get(todo.pop(), ()):
            if other not in seen:
                seen.add(other)
                todo.append(other)
    if len(seen) != len(names):
        errors.append("the faces do not form a connected surface")
    if len(vertices) - len(edges) + len(faces) != 2:
        errors.append("Euler relation fails")
    return errors, len(vertices), len(edges)


def cell(ops, g, p):
    ginv_diag = inverse_diagonal(g)
    radius2 = g[0][0]
    while True:
        diffs = orbit_differences(ops, g, ginv_diag, p, radius2)
        faces = big_box(Fr(10 ** 6))
        for d, n2 in sorted(diffs.items(), key=lambda item: item[1]):
            faces = clip(faces, mat_vec(g, d), n2 / 2, d)
        bounded = not any(key[0] == BOX for key in faces)
        if bounded:
            rho2 = max(dot(v, mat_vec(g, v)) for poly in faces.values() for v in poly)
            if 4 * rho2 <= radius2:
                return faces, diffs, rho2, radius2
        radius2 *= 4


def fmt(x):
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def vec_key(v):
    return tuple(fmt(Fr(x)) for x in v)


def verify_entry(entry, groups):
    grp = groups[str(entry["group"])]
    ops = [(tuple(tuple(row) for row in rot), tuple(Fr(x) for x in tr)) for rot, tr in grp["operations"]]
    c2 = Fr(entry["c_over_a_squared"]) if entry.get("c_over_a_squared") else None
    g = metric(grp["lattice_system"], c2)
    p = tuple(Fr(x) for x in entry["point"])
    problems = []
    bad = check_group(ops, g)
    if bad:
        problems.append(bad)
    faces, diffs, rho2, radius2 = cell(ops, g, p)
    errors, nv, ne = certify(faces, diffs, g)
    problems += errors
    fvec = [nv, ne, len(faces)]
    sizes = {}
    for poly in faces.values():
        sizes[str(len(poly))] = sizes.get(str(len(poly)), 0) + 1
    if "f_vector" in entry and list(entry["f_vector"]) != fvec:
        problems.append(f"f-vector {fvec} differs from the stated {entry['f_vector']}")
    if "face_sizes" in entry and {str(k): v for k, v in entry["face_sizes"].items()} != sizes:
        problems.append("face sizes differ from the stated ones")
    if "neighbours" in entry and {vec_key(d) for d in entry["neighbours"]} != {vec_key(d) for d in faces}:
        problems.append("the face-defining neighbours differ from the stated ones")
    if "vertices" in entry and {vec_key(v) for v in entry["vertices"]} != {vec_key(v) for poly in faces.values() for v in poly}:
        problems.append("the vertices differ from the stated ones")
    return fvec, sizes, len(diffs), rho2, radius2, problems, faces


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("files", nargs="+")
    parser.add_argument("--groups", default=str(here.parent / "data" / "groups.json"))
    args = parser.parse_args()
    groups = json.loads(Path(args.groups).read_text())
    failures = total = 0
    for name in args.files:
        data = json.loads(Path(name).read_text())
        for entry in data if isinstance(data, list) else [data]:
            start = time.time()
            fvec, sizes, npts, rho2, radius2, problems, _ = verify_entry(entry, groups)
            expect_fail = entry.get("expect") == "fail"
            ok = bool(problems) if expect_fail else not problems
            total += 1
            failures += not ok
            label = entry.get("label") or f"group {entry['group']} {groups[str(entry['group'])]['hm']}"
            sz = " ".join(f"{k}^{v}" for k, v in sorted(sizes.items(), key=lambda kv: int(kv[0])))
            status = ("OK (rejected as expected)" if expect_fail else "OK") if ok else "FAIL"
            print(f"{status:5s} {label}: {fvec[2]} faces, f-vector ({fvec[0]}, {fvec[1]}, {fvec[2]}), faces by size {sz}; "
                  f"{npts} orbit points within the certified radius, {time.time() - start:.1f} s")
            for msg in problems:
                print(f"      - {msg}")
    print(f"{total} cells checked, {failures} failure(s)")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
