#!/usr/bin/env python3
"""Independent checker (exact integers, standard library only).

usage: python3 check_quilts.py FILE...
Each line of a file is "order side x,y,size x,y,size ...". For each line: the number of pieces is the stated order,
the pieces lie in the square, no two overlap, their areas add up to side^2, and the gcd of their sides is 1.
A file named optimal_quilts_1_832.txt is also compared with minimum_squares_1_832.txt and sides_by_order_1_25.txt."""
import os, sys
from math import gcd

def check(order, n, sq):
    if len(sq) != order or sum(s * s for _, _, s in sq) != n * n: return False
    g = 0
    for x, y, s in sq:
        if s < 1 or x < 0 or y < 0 or x + s > n or y + s > n: return False
        g = gcd(g, s)
    if g != 1: return False
    return all(x + s <= u or u + t <= x or y + s <= v or v + t <= y
               for i, (x, y, s) in enumerate(sq) for u, v, t in sq[i + 1:])

bad = 0
for path in sys.argv[1:]:
    orders, ko = {}, 0
    for line in open(path):
        if line.startswith("#"): continue
        t = line.split(); k, n = int(t[0]), int(t[1])
        if n in orders or not check(k, n, [tuple(map(int, p.split(","))) for p in t[2:]]): ko += 1; print("FAILED", path, k, n)
        orders[n] = k
    print(f"{path}: {len(orders)} quilts, {ko} failures"); bad += ko
    if os.path.basename(path) == "optimal_quilts_1_832.txt":
        d = os.path.dirname(path) or "."
        table = dict(tuple(map(int, l.split())) for l in open(d + "/minimum_squares_1_832.txt") if l[0] != "#")
        sides = {int(l.split(":")[0]): set(map(int, l.split(":")[1].split())) for l in open(d + "/sides_by_order_1_25.txt") if l[0] != "#"}
        lists = {n: min((k for k in sides if n in sides[k]), default=26) for n in range(1, 833)}
        same = orders == table == lists
        print("table, lists and quilts agree for 1..832:", same); bad += not same
sys.exit(bad > 0)
