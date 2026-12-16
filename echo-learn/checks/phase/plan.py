import numpy as np
import sys

rate = float(sys.argv[1])
rng = np.random.RandomState(10)
m = rng.binomial(1, rate, 306).reshape(17, 18)
d = {}
last = [None] * 18
meas = []
for t in range(17):
    for i in range(t % 2, 17, 2):
        p = rng.uniform(0, 4 * np.pi, 6)
        d[t, i, "g"] = (last[i : i + 2], p)
        last[i] = last[i + 1] = (t, i, "g")
    for i in np.flatnonzero(m[t]):
        d[t, i, "m"] = ([last[i]], len(meas))
        meas.append((t, i, "m"))
        last[i] = meas[-1]


def chain(x):
    if x == None or x in done:
        return []
    r = []
    for y in d[x][0]:
        for z in chain(y):
            if z not in r:
                r.append(z)
    return r + [x]


done = set()
order = []
for x in meas:
    for z in chain(x):
        if z not in done:
            done.add(z)
            order.append(z)


def write(o, name):
    with open(name, "w") as f:
        for x in o:
            t, i, g = x
            if g == "m":
                print("m", i, d[x][1], file=f)
            else:
                a, b, c, e, h, j = d[x][1]
                A = np.exp(1j * (np.pi / 4 - c))
                B = np.exp(1j * (c - np.pi / 4))
                U = np.array(
                    [
                        [A, 0, 0, 0],
                        [0, -1j * B * np.cos(2 * e), B * np.sin(2 * e), 0],
                        [0, B * np.sin(2 * e), -1j * B * np.cos(2 * e), 0],
                        [0, 0, 0, A],
                    ]
                )

                def R(x):
                    return np.diag(np.exp(np.array([-0.5j, 0.5j]) * x))

                U = np.kron(R(h), R(j)) @ U @ np.kron(R(a), R(b))
                assert np.linalg.norm(U @ U.conj().T - np.eye(4)) < 1e-12
                print(
                    "g",
                    i,
                    *[
                        y
                        for u in (U[0, 0], U[1, 1], U[1, 2], U[2, 1], U[2, 2], U[3, 3])
                        for y in (u.real, u.imag)
                    ],
                    file=f
                )


write(order, "ops")
