"""Full 18-qubit calculation of the layer-1 marginals. Requires only NumPy."""
import csv
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

L = 18
SITES = (0, 14)


def gate(a, b, c, d, e, f):
    """Compose elementary gates from U1MRC.py with left qubit most significant."""
    def rz(x):
        return np.diag(np.exp(1j*x*np.array([-0.5, 0.5])))

    def ry(x):
        cs, sn = np.cos(x/2), np.sin(x/2)
        return np.array([[cs, -sn], [sn, cs]])

    cx = np.eye(4)[[0, 1, 3, 2]]
    xc = np.eye(4)[[0, 3, 2, 1]]
    return (np.kron(rz(e-np.pi/2), rz(f)) @ xc @
            np.kron(np.eye(2), ry(2*d-np.pi/2)) @ cx @
            np.kron(rz(2*c-np.pi/2), ry(np.pi/2-2*d)) @ xc @
            np.kron(rz(a), rz(b+np.pi/2)))


def evolve(state, layer, diagonal=False):
    # Disjoint pairs. On a fully dephased input the diagonal of the output
    # follows the product of the individual transition matrices |U|^2.
    for j, u in layer:
        matrix = np.abs(u)**2 if diagonal else u
        view = state.reshape(1 << j, 4, -1)
        state = (matrix @ view).ravel()
    return state


def marginal(prob):
    return np.array([prob.reshape(1 << j, 2, -1)[:, 1].sum() for j in SITES])


def compute():
    rng = np.random.RandomState(10)
    mask = rng.binomial(1, 0.1, L*(L-1)).reshape(L-1, L)
    assert np.argwhere(mask[:2]).tolist() == [[0, 11], [1, 0], [1, 14]]
    layers = [[(j, gate(*rng.uniform(0, 4*np.pi, 6))) for j in range(t, L-1, 2)]
              for t in (0, 1)]
    basis = np.arange(1 << L)
    weight = sum((basis >> j) & 1 for j in range(L))
    bit11 = (basis >> (L-1-11)) & 1
    result = {}
    for q in (9, 10):
        dicke = (weight == q).astype(np.complex128)
        state = evolve(dicke / np.linalg.norm(dicke), layers[0])
        absent = np.abs(evolve(state, layers[1]))**2
        # Project only wire 11 and sum the two unnormalized branches.
        usual = sum(np.abs(evolve(state*(bit11 == b), layers[1]))**2 for b in (0, 1))
        extra = evolve(np.abs(state)**2, layers[1], diagonal=True)
        for prob in (absent, usual, extra):
            assert abs(prob.sum()-1) < 1e-12
        assert np.max(np.abs(marginal(absent)-marginal(usual))) < 1e-12
        assert abs(marginal(usual)[0]-marginal(extra)[0]) < 1e-12
        for wire, a, b, c in zip(SITES, marginal(usual), marginal(extra), marginal(absent)):
            print(f"Q={q} wire={wire} usual={a:.14f} extra={b:.14f} absent={c:.14f} "
                  f"extra-usual={100*(b-a):+.10f} pp")
            result[q, wire] = [a, b, 100*(b-a)]
    return result


if __name__ == "__main__":
    expected = compute()
    path = Path(__file__).resolve().parents[1] / "results/witness.csv"
    if path.exists():
        with path.open(encoding="utf8") as stream:
            for row in csv.DictReader(stream):
                k = int(row["Q"]), int(row["wire"])
                observed = [float(row[c]) for c in ("usual", "extra", "deviation_pp")]
                np.testing.assert_allclose(observed, expected.pop(k), rtol=0, atol=1e-10)
        assert not expected
        print("Verified all four marginals against witness.csv.")
