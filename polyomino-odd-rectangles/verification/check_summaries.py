import json, os, subprocess, sys, tempfile

A000105 = [0, 1, 1, 2, 5, 12, 35, 108, 369, 1285, 4655, 17073, 63600, 238591, 901971, 3426576, 13079255,
           50107909, 192622052, 742624232, 2870671950, 11123060678, 43191857688, 168047007728, 654999700403]
A001168 = [0, 1, 2, 6, 19, 63, 216, 760, 2725, 9910, 36446, 135268, 505861, 1903890, 7204874, 27394666,
           104592937, 400795844, 1540820542, 5940738676, 22964779660, 88983512783, 345532572678,
           1344372335524, 5239988770268]
RERUN = {"fixed": "fixed_polyominoes", "free": "free_polyominoes", "rect_shapes": "rectangular_shapes_skipped",
         "corner_shapes": "shapes_with_bbox_corner", "searched_shapes": "shapes_searched",
         "triples": "rectangles_tested", "nodes": "search_nodes", "max_nodes": "max_nodes_single_search",
         "hits": "successes"}

here = os.path.dirname(os.path.abspath(__file__))
rerun = 0
if "--rerun" in sys.argv:
    rerun = int(sys.argv[sys.argv.index("--rerun") + 1])
ok = True
tested = rects = 0
print(" n  free polyominoes  fixed polyominoes  shapes tested  rectangles tested  tilings  rerun")
for n in range(1, 25):
    d = json.load(open(os.path.join(here, "..", "results", "per_size", f"n{n:02d}.json")))
    good = (d["n"] == n and d["ks"] == [5, 7, 9] and d["missing_tasks"] == []
            and d["free_polyominoes"] == A000105[n] and d["fixed_polyominoes"] == A001168[n]
            and d["shapes_tested"] == d["free_polyominoes"] - d["rectangular_shapes_skipped"]
            and d["successes"] == 0 and d["hits"] == [])
    note = ""
    if n <= rerun:
        with tempfile.TemporaryDirectory() as td:
            out = subprocess.run([os.path.join(here, "..", "search", "oi"), str(n), "0", "1", "5,7,9",
                                  os.path.join(td, "h")], check=True, capture_output=True, text=True).stdout
        r = json.loads(out)
        same = all(r[a] == d[b] for a, b in RERUN.items())
        good = good and same
        note = "identical" if same else "DIFFERENT"
    ok = ok and good
    tested += d["shapes_tested"]
    rects += d["rectangles_tested"]
    print(f"{n:2d} {d['free_polyominoes']:17d} {d['fixed_polyominoes']:18d} {d['shapes_tested']:14d} "
          f"{d['rectangles_tested']:18d} {d['successes']:8d}  {note}{'' if good else ' FAIL'}")
print(f"total: {tested} non-rectangular free polyominoes, {rects} (shape, rectangle) searches, 0 tilings")
print("ALL SUMMARIES CONSISTENT" if ok else "INCONSISTENT SUMMARIES")
sys.exit(0 if ok else 1)
