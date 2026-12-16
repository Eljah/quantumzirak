"""Import Fig. 8 and the rightmost column of Fig. 2b, arXiv and PRX. PyMuPDF 1.26.6."""
import csv
import hashlib
from pathlib import Path
import sys

import fitz

# The indices are local to the exact PDFs below. Use the legends to assign colours
# and line styles in Fig. 8, shape and fill to assign widths and L in Fig. 2b.
sources = [
    # edition, digest, page8 (zero based), first curve, x/y ticks, page2, y ticks, marker ids
    ("arxiv", "d1af488df5f6aeb603d141f1101e4c12b717c775039f5723d013d6252f168430",
     11, 831, 706, 742, 3, 373, (148, 207, 255, 303, 188, 246, 293, 343)),
    ("prx", "9b8045ffa22c90d36d47a94c8969a7c03f6f6435e64a60b997dc2843a1daad63",
     10, 127, 2, 38, 4, 351, (171, 228, 254, 282, 211, 248, 274, 319)),
]


def import_benchmark(edition, g, start, xtick, ytick):
    xs = [g[xtick+4*i]["rect"].x0 for i in range(5)]
    ys = [g[ytick+4*i]["rect"].y0 for i in range(5)]
    for ticks in (xs, ys):
        for k, val in enumerate(ticks):
            assert abs(val - (ticks[0] + k/4*(ticks[-1]-ticks[0]))) < .003
    for c in range(6):
        name = ("PostBQP", "RNN", "Transformer")[c % 3]
        L = (10, 18)[c//3]
        line = g[start+c]
        assert line["dashes"].startswith(("[]", "[ 5.55", "[ 1.5")[c % 3])
        assert (line["color"][0] > .3) == (L == 10)
        vertices = [line["items"][0][1]] + [it[2] for it in line["items"]]
        # In PRX, superfluous vertices along horizontal segments disappear.
        for j in range(10):
            p = (j+1)/10
            bar = g[start-60 + 10*c+j]["rect"]
            assert abs(bar.width) < .0001
            assert abs(bar.x0 - (xs[0]+(p-.2)/.8*(xs[-1]-xs[0]))) < .004
            near = [v.y for v in vertices if abs(v.x-bar.x0) < .004]
            if near:
                y, derived = near[0], 0
            else:
                assert edition == "prx" and name == "PostBQP"
                a, b = vertices[-2:]
                assert a.x < bar.x0 < b.x and abs(a.y-b.y) < .0001
                y, derived = a.y, 1
            assert abs(y-(bar.y0+bar.y1)/2) < .003
            yield [edition, L, name, p, *[round(v, 7) for v in
                (bar.x0, y, bar.y0, bar.y1, ys[0], ys[-1])], derived]


def import_reference(edition, g, ytick, markers):
    low, high = [g[k]["rect"].y0 for k in (ytick, ytick+5)]
    for i, k in enumerate(markers):
        marker = g[k]
        box = marker["rect"]
        hidden = (64, 128, 256, 512)[i % 4]
        L = (10, 18)[i//4]
        assert len(marker["items"]) == (8, 3, 3, 10)[i % 4]
        assert (marker["fill"][0] > .3) == (L == 10)
        assert abs((box.x0+box.x1)/2 - {"arxiv": 549.186, "prx": 547.325}[edition]) < .003
        if hidden in (128, 256):
            assert (marker["items"][0][1].y - box.y0 > 1) == (hidden == 128)
        # The 5-pointed star shares the radius of the filled circular marker.
        center = box.y0 + g[140 if edition == "arxiv" else markers[0]]["rect"].height/2 if hidden == 512 else (box.y0+box.y1)/2
        yield [edition, L, hidden, 40000, *[round(v, 6) for v in (center, low, high)]]


def write(name, head, rows):
    with open("data/bench_" + name + ".csv", "w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(head.split())
        writer.writerows(rows)


if len(sys.argv) != 4:
    raise SystemExit("Usage: python checks/bench_import.py arxiv.pdf prx.pdf ../echo-scale/results/cost_floor.csv")
rows8, rows2 = [], []
for path, (edition, sha, p8, start, xtick, ytick, p2, tick2, markers) in zip(sys.argv[1:3], sources):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == sha
    with fitz.open(path) as pdf:
        rows8.extend(import_benchmark(edition, pdf[p8].get_drawings(), start, xtick, ytick))
        rows2.extend(import_reference(edition, pdf[p2].get_drawings(), tick2, markers))
assert len(rows8) == 120 and len(rows2) == 16
write("fig8", "edition L decoder p x y y_top y_bottom y_06 y_10 flat_interpolated", rows8)
write("fig2", "edition L hidden budget y y_mse_1e4_neg y_mse_1e3_neg", rows2)
with open(sys.argv[3], newline="") as stream:
    rows = [row[:7] for row in csv.reader(stream) if row[0] == "18" and row[1] in ("128", "512") and row[3] == "5"]
assert len(rows) == 6
write("models", "L hidden model train_n A p c", rows)
