"""Validate forced sparse classical likelihoods by full-sector propagation."""

import csv
from pathlib import Path
import numpy as np


def full_sector(q):
    ix = np.arange(1 << 18)
    states = ix[np.bitwise_count(ix) == q]
    bonds = {}
    for j in range(17):
        a = np.flatnonzero((states >> j & 3) == 1)
        b = np.searchsorted(states, states[a] ^ (3 << j))
        bonds[j] = (a, b)
    return states, bonds


def likelihood(i, records, sector):
    rng = np.random.RandomState(10)
    marks = rng.binomial(1, i / 10, (17, 18))
    states, bonds = sector
    # Column groups carry dephased and SEP probabilities for every record.
    v = np.full((2, len(records), len(states)), 1 / len(states))
    k = 0
    for t, mask in enumerate(marks):
        for j in range(t % 2, 17, 2):
            theta = 4 * np.pi * rng.rand(6)[3]
            stay, swap = np.cos(2 * theta) ** 2, np.sin(2 * theta) ** 2
            left, right = bonds[j]
            e, s = v
            l, r = e[:, left], e[:, right]
            e[:, left], e[:, right] = l * stay + r * swap, l * swap + r * stay
            s[:, left] = s[:, right] = 0.5 * (s[:, left] + s[:, right])
        for j in np.flatnonzero(mask):
            for z, record in enumerate(records):
                v[:, z, (states >> j & 1) != (record >> k & 1)] = 0
            k += 1
    return v.sum(axis=-1)


def choose(x, y):
    return 2 if abs(x - y) <= 1.0e-10 * (x + y) else int(y > x)


def main():
    sectors = [full_sector(9), full_sector(10)]
    with open("classical_audit.csv", "w", newline="") as o:
        w = csv.writer(o, lineterminator="\n")
        w.writerow(
            [
                "p",
                "decoder",
                "test",
                "choose9",
                "choose10",
                "tie",
                "checked_likelihoods",
                "largest_relative_error",
            ]
        )
        for i in range(2, 6):
            path = Path("." if i == 2 else f"p{i}")
            with (path / "likelihoods.csv").open() as g:
                probe = list(csv.DictReader(g))
            indices = [int(r["row"]) for r in probe]
            assert indices == [0, 32000, 64000, 96000]
            with (path / "eval.csv").open() as g:
                records = [
                    int(r["record"])
                    for j, r in enumerate(csv.DictReader(g))
                    if j in indices
                ]
            independent = np.array(
                [likelihood(i, records, sector) for sector in sectors]
            )
            for j, name in enumerate(("erase", "sep")):
                pred = np.fromfile(path / f"{name}.bin", dtype=np.uint8)
                assert len(pred) == 128000 and np.all(pred <= 2)
                error = 0.0
                for k, row in enumerate(probe):
                    a, b = independent[:, j, k]
                    assert a + b > 0 and choose(a, b) == pred[indices[k]]
                    for q in (9, 10):
                        x = independent[q - 9, j, k]
                        y = float(row[name + str(q)])
                        if x == 0:
                            assert y == 0
                        else:
                            error = max(error, abs(x - y) / x)
                assert error < 1e-10
                out = [
                    i / 10,
                    name,
                    len(pred),
                    *np.bincount(pred, minlength=3).tolist(),
                    2 * len(indices),
                    format(error, ".3g"),
                ]
                w.writerow(out)
                print(out, flush=True)


if __name__ == "__main__":
    main()
