import json, subprocess, sys, os, tempfile


def norm(cells):
    mx = min(x for x, y in cells)
    my = min(y for x, y in cells)
    return tuple(sorted((x - mx, y - my) for x, y in cells))


def images(cells):
    res = set()
    cur = list(cells)
    for _ in range(4):
        cur = [(-y, x) for x, y in cur]
        res.add(norm(cur))
        res.add(norm([(-x, y) for x, y in cur]))
    return res


def canon(cells):
    return min(images(cells))


def free_polyominoes(n):
    cur = {((0, 0),)}
    for _ in range(n - 1):
        nxt = set()
        for p in cur:
            s = set(p)
            for x, y in p:
                for c in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
                    if c not in s:
                        nxt.add(canon(list(p) + [c]))
        cur = nxt
    return cur


def tiles(shape, a, b):
    by_low = {}
    for im in images(shape):
        w = max(x for x, y in im) + 1
        h = max(y for x, y in im) + 1
        for ox in range(a - w + 1):
            for oy in range(b - h + 1):
                m = 0
                for x, y in im:
                    m |= 1 << ((y + oy) * a + x + ox)
                by_low.setdefault((m & -m).bit_length() - 1, []).append(m)
    full = (1 << (a * b)) - 1

    def go(board):
        if board == full:
            return True
        free = ~board & full
        low = (free & -free).bit_length() - 1
        for m in by_low.get(low, ()):
            if not m & board and go(board | m):
                return True
        return False

    return go(0)


nmax = int(sys.argv[1])
ks = [int(k) for k in sys.argv[2].split(",")]
oi = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "search", "oi")
okall = True
for n in range(1, nmax + 1):
    mine = set()
    for sh in free_polyominoes(n):
        w = max(x for x, y in sh) + 1
        h = max(y for x, y in sh) + 1
        if w * h == n:
            continue
        for k in ks:
            m = k * n
            for a in range(2, int(m ** 0.5) + 1):
                if m % a == 0 and tiles(sh, a, m // a):
                    mine.add((sh, k, a, m // a))
    with tempfile.TemporaryDirectory() as td:
        hp = os.path.join(td, "h")
        subprocess.run([oi, str(n), "0", "1", sys.argv[2], hp], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        theirs = set()
        for line in open(hp):
            d = json.loads(line)
            cells = [(x, y) for y, row in enumerate(d["shape"]) for x, ch in enumerate(row) if ch == "#"]
            theirs.add((canon(cells), d["k"], d["a"], d["b"]))
    same = mine == theirs
    okall &= same
    print(f"n={n} k={sys.argv[2]} python={len(mine)} C={len(theirs)} {'IDENTICAL' if same else 'DIFFERENT'}", flush=True)
sys.exit(0 if okall else 1)
