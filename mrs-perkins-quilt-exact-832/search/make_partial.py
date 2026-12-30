#!/usr/bin/env python3
"""P<j> partiel : réunion des TG_k<j>_<p>_<q>.txt (formes W H de rapport H/W = p/q) et de leurs transposées.
usage : make_partial.py <data> <j> p/q [p/q ...]"""
import sys, os
D, j, seen, first = sys.argv[1], int(sys.argv[2]), {}, []
for r in sys.argv[3:]:
    p, q = r.split("/")
    for l in open(f"{D}/TG_k{j}_{p}_{q}.txt"):
        w, h, prov = l.rstrip("\n").split(None, 2)
        w, h = int(w), int(h)
        assert h * int(q) == w * int(p)
        if (w, h) not in seen:
            seen[(w, h)] = prov; first.append((w, h))
for w, h in first:
    if (h, w) not in seen: seen[(h, w)] = f"T {w} {h}"
tmp = f"{D}/P/P{j}.txt.tmp"
with open(tmp, "w") as f:
    for (w, h), pv in seen.items(): f.write(f"{w} {h} {pv}\n")
os.replace(tmp, f"{D}/P/P{j}.txt")
print("P", j, len(seen), "formes")
