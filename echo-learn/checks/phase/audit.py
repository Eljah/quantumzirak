"""Independent dense evolution in chronological order and distribution checks."""

from pathlib import Path
import csv
import numpy as np

I = np.eye(2)
CX = np.eye(4)[[0, 1, 3, 2]]
XC = np.eye(4)[[0, 3, 2, 1]]


def rotation_z(a):
    return np.diag(np.exp(0.5j * a * np.array([-1, 1])))


def rotation_y(a):
    c, s = np.cos(a / 2), np.sin(a / 2)
    return np.array([[c, -s], [s, c]])


def gate(p):
    # Original gate sequence, independent of the analytic U(1) matrix in plan.py.
    rz, ry = rotation_z, rotation_y
    a, b, c, d, h, j = p
    f = np.pi / 2
    return (
        np.kron(rz(h), rz(j))
        @ np.kron(rz(-f), I)
        @ XC
        @ np.kron(I, ry(2 * d - f))
        @ CX
        @ np.kron(rz(2 * c - f), ry(f - 2 * d))
        @ XC
        @ np.kron(I, rz(f))
        @ np.kron(rz(a), rz(b))
    )


def circuit(rate):
    rng = np.random.RandomState(10)
    marks = rng.binomial(1, rate, (17, 18))
    layers = []
    for t in range(17):
        layers.append([(j, gate(4 * np.pi * rng.rand(6))) for j in range(t % 2, 17, 2)])
    return layers, marks


def evolve(state, gates):
    for j, u in gates:
        z = state.reshape(1 << j, 4, 1 << (16 - j))
        state = (u @ z).ravel()
    return state


def probability(circ, q, record, n):
    # Here q0 is most significant in the state-vector index.
    state = (np.bitwise_count(np.arange(1 << 18)) == q).astype(np.complex128)
    state /= np.linalg.norm(state)
    k = 0
    for gates, mask in zip(*circ):
        state = evolve(state, gates)
        for j in np.flatnonzero(mask):
            state.reshape(-1, 2, 1 << (17 - j))[:, 1 - ((record >> k) & 1), :] = 0
            k += 1
            if n == k:
                return np.vdot(state, state).real
    raise ValueError(n)


with open("phase_audit.csv", "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(
        [
            "p",
            "bits",
            "sector",
            "train_pool",
            "test",
            "correct",
            "mean_max_posterior",
            "first3_max_abs_z",
            "path9_relative_error",
            "path10_relative_error",
            "path_record",
        ]
    )
    for i, d, limbs in [(2, ".", 1), (3, "p3", 2), (4, "p4", 2), (5, "p5", 3)]:
        circ = circuit(i / 10)
        bits = int(circ[1].sum())
        with (Path(d) / "eval.csv").open() as g:
            rows = list(csv.DictReader(g))
        assert len(rows) == 128000
        for q in [9, 10]:
            a = np.fromfile(Path(d) / f"s{q}.bin", dtype="<u8").reshape(-1, limbs)[:, 0]
            assert len(a) == 320000
            block = rows[(q - 9) * 64000 : (q - 8) * 64000]
            assert all(
                int(r["sector"]) == q and int(r["record"]).bit_length() <= bits
                for r in block
            )
            y = np.array([float(r["p9"]) for r in block])
            z = np.array([float(r["p10"]) for r in block])
            assert np.all(np.isfinite(y + z)) and np.all(np.minimum(y, z) >= 0)
            assert ((y if q == 9 else z) > 0).all() and (y != z).all()
            hits = int(np.sum((y > z) == (q == 9)))
            post = np.mean(np.maximum(y, z) / (y + z))
            e = np.array([probability(circ, q, j, 3) for j in range(8)])
            assert abs(e.sum() - 1) < 1e-11
            counts = np.bincount((a & 7).astype(int), minlength=8)
            max_z = np.max(abs(counts - len(a) * e) / np.sqrt(len(a) * e * (1 - e)))
            assert max_z < 6
            first = block[0]
            rec = int(first["record"])
            errors = []
            for h in [9, 10]:
                expected = probability(circ, h, rec, bits)
                actual = float(first[f"p{h}"])
                if actual == 0:
                    assert expected < 1e-28
                    errors.append("zero")
                else:
                    err = abs(actual - expected) / actual
                    assert err < 1e-9, (i, q, h, err, actual, expected)
                    errors.append(format(err, ".3g"))
            out = [
                i / 10,
                bits,
                q,
                len(a),
                len(block),
                hits,
                format(post, ".12g"),
                format(max_z, ".6g"),
                *errors,
                rec,
            ]
            print(out, flush=True)
            w.writerow(out)
