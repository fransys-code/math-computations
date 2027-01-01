#!/usr/bin/env python3
"""Standalone exact verifier for the dissections of the unit square into 9 triangles (data/), into 11
triangles (data/n11/), into 13 triangles (data/n13/) and into 15 triangles (data/n15/).

Python 3 standard library only; knows nothing about how the dissections were found.

For each dissection, two independent checks (for 13 and 15 triangles, only the first one: the data are rational).

1. Rational check. The nodes are given as exact rationals (a rational perturbation of the optimal
   dissection). Checks, in exact rational arithmetic: every node is in the closed unit square, every
   triangle is counter-clockwise with positive area, interiors are pairwise disjoint (separating edge
   test), the areas sum to exactly 1. Triangles inside the square with disjoint interiors and total area 1
   tile the square. The exact range max - min of the areas is then compared with the bounds.

2. Algebraic check. The nodes are given in the ring Q[x]/(P), P the polynomial of
   data/range_polynomial.json, as polynomials in r of degree < deg P. P has exactly one root r* in the
   given rational interval (P changes sign and P' does not vanish there). The same checks are made at
   r = r*: an identity that holds in Q[x]/(P) holds at r*, and signs are decided by rational interval
   arithmetic on a (refined) isolating interval. In addition every area equals (1 + (n - h) r)/n or
   (1 - h r)/n in the ring (h = number of large triangles), so the range is exactly r*.

P is also checked to be irreducible over Q (it is irreducible modulo a prime), so r* is algebraic of
degree deg P.

usage: verify.py [9] [11] [13] [15]      (default: all sets)
"""
import glob
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
# n: (data directory, claimed bound, previous record, its source)
SETS = {
    9: ('data', Fraction(7261, 10 ** 9), Fraction(12735, 10 ** 8), 'Li 2026'),
    11: (os.path.join('data', 'n11'), Fraction(56823, 10 ** 12), Fraction(4152, 10 ** 9), 'Mansow 2003'),
}
# sets given by rational coordinates only (no range polynomial)
RATIONAL_SETS = {
    13: (os.path.join('data', 'n13'), Fraction(14503, 10 ** 16), Fraction(3595, 10 ** 12), 'Ji 2026'),
    15: (os.path.join('data', 'n15'), Fraction(18080, 10 ** 18), Fraction(7940, 10 ** 15), 'Ji 2026'),
}


def decimal(q, digits):
    """Decimal expansion of a positive rational below 1, truncated."""
    return '0.' + str(q.numerator * 10 ** digits // q.denominator).zfill(digits)


def orient(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def check_tiling(nodes, triangles, sign, zero, one, two):
    """Exact check that the triangles tile the unit square; returns twice the areas."""
    for x, y in nodes:
        for c in (x, y):
            assert sign(c) >= 0 and sign(one - c) >= 0, 'node outside the square'
    tris = [[nodes[i] for i in t] for t in triangles]
    twice = [orient(*t) for t in tris]
    assert all(sign(a) > 0 for a in twice), 'degenerate or clockwise triangle'
    total = zero
    for a in twice:
        total = total + a
    assert sign(total - two) == 0, 'areas do not sum to 1'
    for i in range(len(tris)):
        for j in range(i + 1, len(tris)):
            assert any(all(sign(orient(a[k], a[(k + 1) % 3], p)) <= 0 for p in b)
                       for a, b in ((tris[i], tris[j]), (tris[j], tris[i])) for k in range(3)), \
                'triangles %d and %d overlap' % (i, j)
    return twice


def poly_eval(coeffs_low_first, x):
    v = Fraction(0)
    for c in reversed(coeffs_low_first):
        v = v * x + c
    return v


def poly_range(coeffs_low_first, lo, hi):
    """Enclosure of a polynomial on [lo, hi], 0 < lo <= hi."""
    a = b = Fraction(0)
    pl = ph = Fraction(1)
    for c in coeffs_low_first:
        if c > 0:
            a += c * pl
            b += c * ph
        else:
            a += c * ph
            b += c * pl
        pl *= lo
        ph *= hi
    return a, b


class Field:
    """Q[x]/(P) with a rational isolating interval of the chosen root of P."""

    def __init__(self, coefficients_highest_first, lo, hi):
        self.P = [Fraction(c) for c in reversed(coefficients_highest_first)]
        self.deg = len(self.P) - 1
        self.lo, self.hi = lo, hi
        assert 0 < lo < hi
        assert poly_eval(self.P, lo) * poly_eval(self.P, hi) < 0, 'P does not change sign on the interval'
        dP = [i * c for i, c in enumerate(self.P)][1:]
        a, b = poly_range(dP, lo, hi)
        assert a > 0 or b < 0, 'P may have several roots in the interval'

    def refine(self):
        mid = (self.lo + self.hi) / 2
        if poly_eval(self.P, self.lo) * poly_eval(self.P, mid) <= 0:
            self.hi = mid
        else:
            self.lo = mid

    def reduce(self, c):
        c = list(c)
        while len(c) > self.deg:
            lead = c.pop()
            if lead:
                k = len(c) - self.deg
                for i in range(self.deg):
                    c[k + i] -= lead * self.P[i] / self.P[self.deg]
        return c + [Fraction(0)] * (self.deg - len(c))

    def element(self, c):
        return Element(self, self.reduce([Fraction(x) for x in c]))


class Element:
    def __init__(self, field, c):
        self.f, self.c = field, c

    def lift(self, o):
        return o if isinstance(o, Element) else self.f.element([o])

    def __add__(self, o):
        return Element(self.f, [a + b for a, b in zip(self.c, self.lift(o).c)])

    def __sub__(self, o):
        return Element(self.f, [a - b for a, b in zip(self.c, self.lift(o).c)])

    def __rsub__(self, o):
        return self.lift(o) - self

    def __mul__(self, o):
        o = self.lift(o)
        out = [Fraction(0)] * (2 * len(self.c))
        for i, a in enumerate(self.c):
            if a:
                for j, b in enumerate(o.c):
                    out[i + j] += a * b
        return Element(self.f, self.f.reduce(out))

    def sign(self):
        if not any(self.c):
            return 0
        for _ in range(400):
            a, b = poly_range(self.c, self.f.lo, self.f.hi)
            if a > 0:
                return 1
            if b < 0:
                return -1
            self.f.refine()
        raise ArithmeticError('sign undecided')


def irreducible_mod(coefficients_highest_first, p):
    """True if the polynomial is irreducible modulo the prime p (then it is irreducible over Q)."""
    f = [c % p for c in reversed(coefficients_highest_first)]
    n = len(f) - 1
    assert f[n] != 0
    inv = pow(f[n], p - 2, p)
    f = [c * inv % p for c in f]

    def mulmod(a, b):
        out = [0] * (2 * n - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    out[i + j] = (out[i + j] + x * y) % p
        for k in range(2 * n - 2, n - 1, -1):
            lead = out[k]
            if lead:
                for i in range(n):
                    out[k - n + i] = (out[k - n + i] - lead * f[i]) % p
        return out[:n]

    def frobenius(a):
        r, e = [1] + [0] * (n - 1), p
        while e:
            if e & 1:
                r = mulmod(r, a)
            a = mulmod(a, a)
            e >>= 1
        return r

    def gcd_degree(a, b):
        a, b = a[:], b[:]
        while True:
            while b and b[-1] == 0:
                b.pop()
            if not b:
                while a and a[-1] == 0:
                    a.pop()
                return len(a) - 1
            while a and a[-1] == 0:
                a.pop()
            while len(a) >= len(b):
                q = a[-1] * pow(b[-1], p - 2, p) % p
                s = len(a) - len(b)
                for i, y in enumerate(b):
                    a[s + i] = (a[s + i] - q * y) % p
                a.pop()
                while a and a[-1] == 0:
                    a.pop()
            a, b = b, a

    x = [0, 1] + [0] * (n - 2)
    powers = [x]
    for _ in range(n):
        powers.append(frobenius(powers[-1]))
    if powers[n] != x:
        return False
    for q in range(2, n + 1):
        if n % q == 0 and all(q % t for t in range(2, q)):
            diff = [(a - b) % p for a, b in zip(powers[n // q], x)]
            if gcd_degree(f, diff) != 0:
                return False
    return True


def verify(path, field, r, claimed, previous):
    d = json.load(open(path))
    tri = d['triangles']
    print('%s: %d triangles, %d nodes, %d T-junctions' % (os.path.basename(path), len(tri), len(d['nodes_rational']), len(d['t_junctions'])))

    nodes = [(Fraction(x), Fraction(y)) for x, y in d['nodes_rational']]
    sgn = lambda v: (v > 0) - (v < 0)
    twice = check_tiling(nodes, tri, sgn, Fraction(0), Fraction(1), Fraction(2))
    areas = [a / 2 for a in twice]
    rng = max(areas) - min(areas)
    assert rng < claimed < previous
    print('  rational check : valid dissection of the unit square, range = %s... < %s' % (decimal(rng, 36), decimal(claimed, 12).rstrip('0')))

    nodes = [(field.element(x), field.element(y)) for x, y in d['nodes_in_Q_r']]
    zero, one, two = field.element([0]), field.element([1]), field.element([2])
    twice = check_tiling(nodes, tri, lambda v: v.sign(), zero, one, two)
    for a, v, b in d['t_junctions']:
        assert orient(nodes[a], nodes[v], nodes[b]).sign() == 0, 'T-junction node not on its segment'
    n = len(tri)
    high = sum(d['high_area'])
    low = n - high
    for a, z in zip(twice, d['high_area']):
        target = (one + r * low) if z else (one - r * high)
        assert (a * n - target * 2).sign() == 0, 'area not at its level'
    print('  algebraic check: valid dissection of the unit square at r = r*; %d areas (1 + %d r*)/%d, %d areas (1 - %d r*)/%d; range = r* exactly'
          % (high, low, n, low, high, n))
    for (xr, yr), (xk, yk) in zip([(Fraction(x), Fraction(y)) for x, y in d['nodes_rational']], nodes):
        for q, k in ((xr, xk), (yr, yk)):
            assert abs(q - poly_eval(k.c, field.lo)) < Fraction(1, 10 ** 20), 'rational and algebraic nodes differ'


def verify_set(n):
    folder, claimed, previous, source = SETS[n]
    print('=== %d triangles (%s)' % (n, folder))
    pol = json.load(open(os.path.join(HERE, folder, 'range_polynomial.json')))
    coeffs = pol['coefficients_highest_degree_first']
    lo, hi = (Fraction(s) for s in pol['isolating_interval'])
    field = Field(coeffs, lo, hi)
    r = field.element([0, 1])
    print('P has degree %d and exactly one root r* in [%s, %s]' % (field.deg, pol['isolating_interval'][0], pol['isolating_interval'][1]))
    prime = next((p for p in range(3, 2000) if all(p % t for t in range(2, int(p ** 0.5) + 1)) and coeffs[0] % p and irreducible_mod(coeffs, p)), None)
    if prime:
        print('P is irreducible modulo %d, hence over Q: r* is algebraic of degree %d' % (prime, field.deg))
    else:
        print('WARNING: no prime below 2000 modulo which P is irreducible; irreducibility not checked')
    files = sorted(glob.glob(os.path.join(HERE, folder, 'dissection_*.json')))
    assert files, 'no dissection file'
    for f in files:
        verify(f, field, r, claimed, previous)
        assert len(json.load(open(f))['triangles']) == n
    assert field.hi < claimed < previous
    while field.hi - field.lo > Fraction(1, 10 ** 40):
        field.refine()
    print('r* = %s...' % decimal(field.lo, 36))
    print('r* < %s (previous record, %s): ratio %.2f' % (decimal(previous, 9).rstrip('0'), source, float(previous / field.lo)))
    return len(files)


def verify_rational_set(n):
    folder, claimed, previous, source = RATIONAL_SETS[n]
    print('=== %d triangles (%s)' % (n, folder))
    files = sorted(glob.glob(os.path.join(HERE, folder, 'dissection_*.json')))
    assert files, 'no dissection file'
    for f in files:
        d = json.load(open(f))
        tri = d['triangles']
        assert len(tri) == n
        nodes = [(Fraction(x), Fraction(y)) for x, y in d['nodes_rational']]
        print('%s: %d triangles, %d nodes, %d T-junctions' % (os.path.basename(f), n, len(nodes), len(d['t_junctions'])))
        twice = check_tiling(nodes, tri, lambda v: (v > 0) - (v < 0), Fraction(0), Fraction(1), Fraction(2))
        for a, v, b in d['t_junctions']:
            assert orient(nodes[a], nodes[v], nodes[b]) == 0, 'T-junction node not on its segment'
            assert min(nodes[a], nodes[b]) < nodes[v] < max(nodes[a], nodes[b]), 'T-junction node outside its segment'
        rng = (max(twice) - min(twice)) / 2
        assert rng < claimed < previous
        high = [a / 2 > Fraction(1, n) for a in twice]
        assert high == [bool(z) for z in d['high_area']]
        print('  rational check : valid dissection of the unit square, range = %s... < %s' % (decimal(rng, 36), decimal(claimed, 18).rstrip('0')))
        print('  %d areas above 1/%d, %d below; ratio to the previous bound (%s): %.0f' % (sum(high), n, n - sum(high), source, float(previous / rng)))
    return len(files)


if __name__ == '__main__':
    wanted = [int(a) for a in sys.argv[1:]] or sorted([*SETS, *RATIONAL_SETS])
    total = sum(verify_set(n) if n in SETS else verify_rational_set(n) for n in wanted)
    print('ALL CHECKS PASSED (%d dissection(s))' % total)
