#!/usr/bin/env python3
# Reconstruit un pavage explicite à partir des provenances (P{j}.txt, S{k}.txt) et l'écrit
# au format de controle_pavage.py. Arithmétique exacte (Fraction). Indépendant du C++ sauf pour la provenance.
import sys, os, math
from fractions import Fraction as F
from functools import lru_cache
sys.setrecursionlimit(10000)
PD = sys.argv[1]          # dossier contenant P/P{j}.txt
_P = {}
def Pdict(j):
    if j not in _P:
        d = {}
        with open(f"{PD}/P/P{j}.txt") as fh:
            for l in fh:
                t = l.split(None, 2)
                W, H = int(t[0]), int(t[1])
                if (W, H) not in d: d[(W, H)] = t[2].strip() if len(t) > 2 else ""
        _P[j] = d
    return _P[j]

def place(rects, W, H):
    """rects: liste (w,h,ybas,idx). Remplissage exact du rectangle W x H, coin bas-gauche, retour arrière."""
    sky = [(0, W, 0)]  # segments (x, largeur, hauteur)
    used = [False]*len(rects); pos = [None]*len(rects)
    def rec(nleft):
        if nleft == 0: return True
        # segment le plus bas puis le plus à gauche
        i = min(range(len(sky)), key=lambda k: (sky[k][2], sky[k][0]))
        x, g, y = sky[i]
        tried = set()
        for r, (w, h, yb, idx) in enumerate(rects):
            if used[r] or w > g or yb != y or y + h > H or (w, h) in tried: continue
            tried.add((w, h))
            used[r] = True; pos[r] = (x, y)
            old = list(sky)
            # mise à jour de la ligne d'horizon
            new = sky[:i] + [(x, w, y + h)] + ([(x + w, g - w, y)] if g > w else []) + sky[i+1:]
            # fusion des segments de même hauteur
            m = []
            for s in new:
                if m and m[-1][2] == s[2]: m[-1] = (m[-1][0], m[-1][1] + s[1], s[2])
                else: m.append(s)
            sky[:] = m
            if rec(nleft - 1): return True
            sky[:] = old; used[r] = False; pos[r] = None
        return False
    ok = rec(len(rects))
    if not ok: raise RuntimeError("placement impossible")
    return pos

def solveR(prov):
    # "R n s t | a,b,j,W,H ..."
    head, body = prov.split("|")
    _, n, s, t = head.split(); n, s, t = int(n), int(s), int(t)
    E = []
    for tok in body.split():
        a, b, j, W, H = map(int, tok.split(","))
        E.append((a, b, j, W, H))
    # Kirchhoff exact : potentiels, phi[t]=0, courant unité injecté en s
    idx = {v: i for i, v in enumerate([v for v in range(n) if v != t])}
    N = n - 1
    A = [[F(0)]*N for _ in range(N)]; rhs = [F(0)]*N
    for a, b, j, W, H in E:
        c = F(W, H)
        for u, v in ((a, b), (b, a)):
            if u != t:
                A[idx[u]][idx[u]] += c
                if v != t: A[idx[u]][idx[v]] -= c
    rhs[idx[s]] = F(1)
    # Gauss exact
    M = [row[:] + [rhs[i]] for i, row in enumerate(A)]
    for c in range(N):
        p = next(r for r in range(c, N) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        iv = 1 / M[c][c]
        M[c] = [x * iv for x in M[c]]
        for r in range(N):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    phi = {t: F(0)}
    for v, i in idx.items(): phi[v] = M[i][N]
    # échelle : t_e = I_e / W_e ; lambda = ppcm des dénominateurs
    ts = []
    for a, b, j, W, H in E:
        I = F(W, H) * (phi[a] - phi[b])
        ts.append(abs(I) / W)
    lam = 1
    for x in ts: lam = lam * x.denominator // math.gcd(lam, x.denominator)
    T = [int(x * lam) for x in ts]
    assert all(x > 0 for x in T)
    g = 0
    for x in T: g = math.gcd(g, x)
    assert g == 1, "pgcd"
    Wt = lam; Ht = phi[s] * lam; assert Ht.denominator == 1; Ht = int(Ht)
    rects = []
    for e, (a, b, j, W, H) in enumerate(E):
        lo = min(phi[a], phi[b]) * lam; assert lo.denominator == 1
        rects.append((T[e] * W, T[e] * H, int(lo), e))
    pos = place(rects, Wt, Ht)
    return Wt, Ht, [(E[e][2], E[e][3], E[e][4], T[e], pos[e]) for e in range(len(E))]

@lru_cache(maxsize=None)
def tile(j, W, H):
    """pavage du rectangle primitif (W,H) de P(j) : liste de (x,y,c)."""
    if j == 1:
        assert (W, H) == (1, 1); return ((0, 0, 1),)
    prov = Pdict(j)[(W, H)]
    return tile_prov(j, W, H, prov)

def tile_prov(j, W, H, prov):
    tok = prov.split()
    if tok[0] == "Q": return ((0, 0, 1),)
    if tok[0] == "T":
        W0, H0 = int(tok[1]), int(tok[2]); assert (W0, H0) == (H, W)
        return tuple((y, x, c) for x, y, c in tile(j, W0, H0))
    if tok[0] in "SP":
        j1, Wa, Ha, j2, Wb, Hb = map(int, tok[1:7]); assert j1 + j2 == j
        out = []
        if tok[0] == "S":
            L = Wa * Wb // math.gcd(Wa, Wb); a, b = L // Wa, L // Wb
            for x, y, c in tile(j2, Wb, Hb): out.append((x * b, y * b, c * b))
            for x, y, c in tile(j1, Wa, Ha): out.append((x * a, b * Hb + y * a, c * a))
        else:
            L = Ha * Hb // math.gcd(Ha, Hb); a, b = L // Ha, L // Hb
            for x, y, c in tile(j1, Wa, Ha): out.append((x * a, y * a, c * a))
            for x, y, c in tile(j2, Wb, Hb): out.append((a * Wa + x * b, y * b, c * b))
        return tuple(out)
    if tok[0] == "R":
        Wt, Ht, parts = solveR(prov)
        assert (Wt, Ht) == (W, H), ((Wt, Ht), (W, H))
        out = []
        for je, We, He, Te, (px, py) in parts:
            for x, y, c in tile(je, We, He): out.append((px + x * Te, py + y * Te, c * Te))
        return tuple(out)
    raise ValueError(prov)

if __name__ == "__main__":
    # rebuild_quilts.py PD fichierS k sortie_dir [N...]
    Sfile, k, outdir = sys.argv[2], int(sys.argv[3]), sys.argv[4]
    want = set(map(int, sys.argv[5:])) if len(sys.argv) > 5 else None
    os.makedirs(outdir, exist_ok=True)
    for l in open(Sfile):
        t = l.split(None, 2); N = int(t[0])
        if want is not None and N not in want: continue
        sq = tile_prov(k, N, N, t[2].strip())
        assert len(sq) == k, (N, len(sq))
        with open(f"{outdir}/k{k}_N{N}.txt", "w") as fo:
            fo.write(f"N {N}\npieces {k}\n" + "".join(f"{x} {y} {c}\n" for x, y, c in sq))
    print("ok")
