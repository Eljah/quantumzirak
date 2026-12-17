"""Extract the vector marks and axis ticks of Figs 8, 9 (right), Schultze et al. 2023.
Run with path to the publisher's original PDF, from the module root. No raster OCR."""
import csv
import hashlib
import sys
from pathlib import Path
import fitz  # PyMuPDF

PDF_SHA256 = "3706e675619171f48abf5826ba67bd65ec26f434d89e96c3a4952a15a736b63e"
src = Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest() == PDF_SHA256
doc = fitz.open(src)
ds = doc[8].get_drawings()
palette = [(0, 0, 0), (255, 0, 0), (0, 255, 0), (0, 0, 255),
           (0, 255, 255), (255, 0, 255), (128, 128, 0)]
markers, ticks = [], []
for fig, (x0, y0, x1, y1) in [(8, (192, 254, 345, 362)), (9, (392, 520, 548, 570))]:
    counts = [0] * 7
    for d in ds:
        r = d['rect']
        if d['fill'] is None:
            if d['color'] == (0, 0, 0):
                if fig == 8 and 187.6 < r.x0 < 187.8 and 250 < r.y0 < 365:
                    ticks.append((fig, 'Hz', r.y0, 33600 - 200*round((r.y0-259.25)/19.96)))
                if fig == 8 and 369 < r.y0 < 369.1 and 371.4 < r.y1 < 371.5:
                    ticks.append((fig, 'deg', r.x0, 45 + 15*round((r.x0-195.45)/16.236)))
                if fig == 9 and 387.5 < r.x0 < 387.7 and 495 < r.y0 < 617:
                    ticks.append((fig, 'Hz', r.y0, 33350 - 50*round((r.y0-497.915)/16.894)))
                if fig == 9 and 616.1 < r.y0 < 616.2 and 618.5 < r.y1 < 618.6 and r.x0 > 389:
                    ticks.append((fig, 'deg', r.x0, 30 + 30*round((r.x0-389.958)/31.138)))
            continue
        if d['fill'] != d['color']:
            continue
        x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        if not (x0 < x < x1 and y0 < y < y1):
            continue
        if fig == 8 and abs(x - 202.53) < .15 and y < 320:
            continue  # legend
        idx = palette.index(tuple(round(255*v) for v in d['fill']))
        if len(d['items']) == 3:
            # Center of an equilateral triangle is one third of its height above the base.
            x, y = (sum(it[1][axis] for it in d['items'])/3 for axis in (0, 1))
        counts[idx] += 1
        markers.append((fig, idx*15, counts[idx], f'{x:.4f}', f'{y:.4f}'))
    assert counts == [23 + (fig == 9), 23, 24, 23, 21, 23, 23], counts
assert len(ticks) == 30, ticks

def store(name, header, records):
    with Path('data', 'cs_' + name + '.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(header.split(','))
        writer.writerows(records)

store('marks', 'figure,theta_deg,pdf_index,x_pt,y_pt', markers)
store('ticks', 'figure,unit,coord_pt,value', [(f, a, f'{x:.4f}', v) for f,a,x,v in sorted(ticks)])
print(len(markers), 'Cs markers and', len(ticks), 'tick marks')

