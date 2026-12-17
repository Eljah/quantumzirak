"""Read maps and calibration markers from arXiv:1712.09514v2 (Fig. 2a,b and Fig. 3)."""
import csv
import hashlib
from pathlib import Path
import sys
import fitz
import numpy as np

pdf = Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest() == '706eb0379c06e9a2039480dd835bc7e380b3089c827a27c274524ec19a33414d'
doc = fitz.open(pdf)
data = Path("data")
data.mkdir(exist_ok=True)


def image(ref):
    im = fitz.Pixmap(doc, ref)
    assert im.n == 3
    return np.frombuffer(im.samples, dtype=np.uint8).reshape(im.height, im.width, 3)


def map_bins(ref, bar_ref):
    # The embedded map has one flat 8 x 8 block per cell. No rasterization of axes or labels.
    rgb = image(ref)
    cells = rgb[::8, ::8]
    assert cells.shape == (55, 25, 3)
    assert np.array_equal(cells.repeat(8, 0).repeat(8, 1), rgb)
    # Average each of the 64 expected levels of the JPEG color bar, counting upwards.
    bar = image(bar_ref)[::-1].mean(axis=1)
    assert len(bar) == 566
    k = np.arange(len(bar)) * 64 // len(bar)
    palette = np.array([bar[k == i].mean(axis=0) for i in range(64)])
    dist = np.linalg.norm(cells[:, :, None, :] - palette, axis=-1)
    bins = np.argmin(dist, axis=-1)
    assert len(np.unique(bins)) == len(np.unique(cells.reshape(-1, 3), axis=0)) == 47
    assert np.max(dist.min(axis=2)) < 4
    assert np.min(np.diff(np.sort(dist, axis=2)[:, :, :2], axis=2)) > 1
    return bins


assert [im[0] for im in doc[3].get_images() if im[2:4] == (200, 440)] == [180, 186]
with (data / "sr_map.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["ion", "row", "col", "t_us", "phi_deg", "bin", "p"])
    for ion, (ref, bar) in enumerate(((180, 181), (186, 187)), 1):
        for row, bins in enumerate(map_bins(ref, bar), 1):
            for col, k in enumerate(bins):
                # Cell centers on the published axes. The two end phases remain separate.
                out.writerow([ion, row, col, 600 * row, 15 * col, k, f"{(k+.5)/64:.7f}"])


def center(item):
    return np.array(item["rect"]).reshape(2, 2).mean(axis=0)


paths = doc[6].get_drawings()
with (data / "sr_rf.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["scan", "index", "x", "p"])
    for scan, axis, first, labels in [("time_us", 8, 11, [10, 20, 30, 40]),
                                     ("freq_MHz", 70, 73, [4.5, 4.6, 4.7, 4.8])]:
        box = paths[axis]["rect"]
        xticks = [center(i)[0] for i in paths[first:first + 4]]
        scale = np.polyfit(xticks, labels, 1)
        assert np.max(abs(np.polyval(scale, xticks) - labels)) < 0.001
        pts = sorted([tuple(center(i)) for i in paths if i["fill"] == (1, 0, 0)
                      and box.x0 - 0.01 < center(i)[0] < box.x1 + 0.01])
        assert len(pts) == 30
        for j, (u, v) in enumerate(pts, 1):
            x = np.polyval(scale, u)
            y = (box.y1 - v) / box.height
            out.writerow([scan, j, f"{x:.6f}", f"{y:.6f}"])
print("Shaniv et al.: 2 x 55 x 25 map bins, 30 Rabi markers per scan")

# Keep lines entirely separate from experimental markers. Sample the END of each path segment.
with (data / "sr_curves.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["scan", "index", "x", "p"])
    for scan, axis, first, labels, index in [("time_us", 8, 11, [10, 20, 30, 40], 38),
                                            ("freq_MHz", 70, 73, [4.5, 4.6, 4.7, 4.8], 98)]:
        box = paths[axis]["rect"]
        xticks = [center(i)[0] for i in paths[first:first + 4]]
        scale = np.polyfit(xticks, labels, 1)
        line = paths[index]
        assert line["color"] == (0, 0, 0) and len(line["items"]) == 1000
        for j, item in enumerate(line["items"], 1):
            assert item[0] == "l"
            u, v = item[-1]
            x = np.polyval(scale, u)
            y = (box.y1 - v) / box.height
            out.writerow([scan, j, f"{x:.6f}", f"{y:.6f}"])
print("Fig. 3: also extracted 1000 line vertices per panel for the separate calibration audit")
