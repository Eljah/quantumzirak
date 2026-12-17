"""Independent SVD reconstruction, leave-one-angle-out and common-mode cancellation."""
import csv
import numpy as np


def table(path):
    with open(path, encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def cols(rows, names):
    return np.array([[float(row[k]) for k in names.split()] for row in rows])


def check(x, y, atol=1e-6):
    np.testing.assert_allclose(x, y, atol=atol, rtol=0)


def rms(x):
    return np.linalg.norm(x) / np.sqrt(len(x))


def solve(x, y):
    return np.linalg.lstsq(x, y, rcond=None)[0]


def loo(x, y):
    # PRESS by hat-matrix diagonals, versus separate QR refits in Java.
    hat = x @ np.linalg.pinv(x)
    return (y - hat @ y) / (1 - np.diag(hat))


ticks = table("data/cs_ticks.csv")
marks = table("data/cs_marks.csv")
pts = table("results/cs_points.csv")
assert len(pts) == len(marks) == 321 and len(ticks) == 30
info = "figure theta_deg pdf_index"
check(cols(marks, info), cols(pts, info))
ang = np.arange(0, 91, 15)
t = np.deg2rad(ang)
full = np.column_stack([t**0, np.cos(2*t), np.sin(2*t), np.cos(t), np.sin(t)])
h = np.column_stack([np.cos(4*t), np.sin(4*t)])
models = {"gain": 2, "quadratic": 3, "bias": 5}
counts = []
for fig in ("8", "9"):
    def rows(data):
        return [r for r in data if r["figure"] == fig]

    phi, freq = [], []
    for unit, name, col, out in [("deg", "x_pt", "xi_deg", phi), ("Hz", "y_pt", "freq_Hz", freq)]:
        tx, ty = cols([r for r in rows(ticks) if r["unit"] == unit], "coord_pt value").T
        a, b = np.polyfit(tx, ty, 1)
        check(a * tx + b, ty, 0.2 if unit == "Hz" else 0.02)
        values = a * cols(rows(marks), name) + b
        check(values, cols(rows(pts), col))
        out.extend(values.ravel())
    counts.append(len(phi))
    theta = cols(rows(marks), "theta_deg").ravel()
    mask = [theta == a for a in ang]
    refs = [m & (np.abs(np.array(phi)-135) <= 5) for m in mask]
    freq = np.array(freq)
    groups = np.array([[a, m.sum(), freq[m].mean(), np.median(freq[m]),
                        np.ptp(freq[m]), freq[m].mean()-freq[r].mean()]
                       for a, m, r in zip(ang, mask, refs)])
    check(groups, cols(rows(table("results/cs_groups.csv")),
                       "theta_deg n mean_Hz median_Hz range_Hz mean_minus_ref_Hz"))
    fits = rows(table("results/cs_fits.csv"))
    assert len(fits) == 6
    for row in fits:
        y = groups[:, 2 if row["stat"] == "mean" else 3]
        p = models[row["background"]]
        x = full[:, :p]
        yx = np.column_stack([x, h])
        b, c = solve(x, y), solve(yx, y)
        s = np.linalg.svd(h - x @ solve(x, h), compute_uv=False)
        check([7-p-2, s[-1], *c[-2:], np.linalg.norm(c[-2:]), rms(y-x@b),
               rms(y-yx@c), rms(loo(x,y))],
              cols([row],"df_with4 min_singular c4_Hz s4_Hz amp4_Hz rms_base_Hz rms_fit_Hz loo_base_Hz")[0])
        if p < 5:
            check(float(row["loo_fit_Hz"]), rms(loo(yx,y)))
        else:
            assert row["loo_fit_Hz"] == "NA"
        if p == 3 and row["stat"] == "mean":
            check(np.column_stack([ang, y, y-loo(x,y), y-loo(yx,y)]),
                  cols(rows(table("results/cs_predictions.csv")),
                       "theta_deg mean_Hz quadratic_loo_Hz quadratic_plus4_loo_Hz"))
            if fig == "8":
                ctrl = table("results/cs_controls.csv")
                assert len(ctrl) == 3
                for idx, shape in enumerate(h.T):
                    shifted = freq + shape[(theta/15).astype(int)]
                    means = np.array([shifted[m].mean() for m in mask])
                    change = solve(yx, means-y)[-2:]
                    # Include the common reference at theta=45 and remove a constant.
                    offset = np.array([shifted[r].mean()-freq[r].mean() for r in refs])
                    df = shifted - freq - (offset - offset[3])[(theta/15).astype(int)]
                    check(df, np.full_like(df, shape[3]), 1e-9)
                    check([*change, np.linalg.norm(change), rms(df-df.mean())],
                          cols([ctrl[idx]], "c4_Hz s4_Hz amplitude_Hz rms_change_after_reference_Hz")[0])
                model = np.sqrt(x @ solve(x, y**2))
                bc = solve(yx, model)[-2:]
                check([*bc, np.linalg.norm(bc)], cols(ctrl[2:], "c4_Hz s4_Hz amplitude_Hz")[0])
assert counts == [160, 161]
print("Cs: 321 plotted markers, seven directions, 12 fits and three controls verified")

