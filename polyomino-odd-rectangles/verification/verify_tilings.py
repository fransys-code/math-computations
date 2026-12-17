import json, sys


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


def connected(cells):
    s = set(cells)
    seen = {cells[0]}
    todo = [cells[0]]
    while todo:
        x, y = todo.pop()
        for c in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
            if c in s and c not in seen:
                seen.add(c)
                todo.append(c)
    return len(seen) == len(s)


def check(h):
    n, k, a, b = h["n"], h["k"], h["a"], h["b"]
    shape = [(x, y) for y, row in enumerate(h["shape"]) for x, ch in enumerate(row) if ch == "#"]
    assert len(shape) == n, "shape size"
    assert connected(shape), "shape not connected"
    w = max(x for x, y in shape) + 1
    hh = max(y for x, y in shape) + 1
    assert w * hh != n, "shape is a rectangle"
    assert a * b == k * n, "area"
    g = h["tiling"]
    assert sorted((len(g), len(g[0]))) == sorted((a, b)), "dimensions"
    assert all(len(r) == len(g[0]) for r in g), "grid not rectangular"
    pieces = {}
    for y, row in enumerate(g):
        for x, v in enumerate(row):
            pieces.setdefault(v, []).append((x, y))
    assert len(pieces) == k, "number of pieces"
    ref = images(shape)
    for v, cells in pieces.items():
        assert len(cells) == n, "piece size"
        assert norm(cells) in ref, "piece not congruent to the shape"
    return True


bad = 0
tot = 0
for path in sys.argv[1:]:
    for line in open(path):
        if not line.strip():
            continue
        h = json.loads(line)
        tot += 1
        try:
            check(h)
            print(f"OK   n={h['n']} k={h['k']} {h['a']}x{h['b']} shape={'/'.join(h['shape'])}")
        except AssertionError as e:
            bad += 1
            print(f"BAD  n={h['n']} k={h['k']} {h['a']}x{h['b']} : {e}")
print(f"{tot} tiling(s) checked, {bad} invalid")
sys.exit(1 if bad else 0)
