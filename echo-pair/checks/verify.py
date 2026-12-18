"""Independent raw-data check. From echo-pair run python checks/verify.py /path/to/hdf5.

Requires Python 3.11+, h5py, NumPy and SciPy. No imports from the primary analysis.
"""
import csv
import hashlib
import os
from pathlib import Path
import sys

for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[var] = '1'
import h5py
import numpy as np
from scipy import fft

RATE = 1024
B = 32 * 4096
D = 1.701156376 * RATE / 1000
SECONDS = np.arange(30)
COLS = (SECONDS[:, None] + SECONDS[None, :]) % 30
# A one-second raised cosine per edge. Use a time-domain implementation
# independent from the sin-squared expression used in the original pipeline.
DIST = np.minimum(np.arange(B), B - 1 - np.arange(B))
WIN = (1.0 - np.cos(np.pi * np.minimum(DIST, 4096) / 4096)) / 2


def filter_mask():
    freq = np.arange(1024 * 32, 1408 * 32) / 32
    keep = np.ones(len(freq), bool)
    with open('data/centres.csv') as fh:
        centres = [float(row['hz']) for row in csv.DictReader(fh)]
    assert len(centres) == 77
    for center in centres + [1083.1, 1083.7, 1153.1, 1220.435, 1390.807]:
        keep[(freq >= center - 2) & (freq <= center + 2)] = False
    return keep


def normalized_power(x, keep):
    # Equivalent analytic band under decimation by 4. The omitted factor
    # in amplitude cancels in the normalization by the median power.
    spectrum = fft.rfft(x * WIN)[32 * 1024:32 * 1408]
    spectrum[~keep] = 0
    baseband = fft.ifft(spectrum, n=32 * RATE)[RATE:-RATE]
    power = baseband.real**2 + baseband.imag**2
    y = np.log1p(power / np.median(power))
    centre = np.median(y)
    cap = 4 * 1.4826 * np.median(np.abs(y - centre))
    y = np.clip(y - centre, -cap, cap).reshape(30, RATE)
    y -= y.mean(1)[:, None]
    y -= y.mean(0)
    return y.ravel() / np.linalg.norm(y)


def direct(h, l):
    # For each fractional delay interpolate the samples themselves.
    # Matrix cell (i,j) is the dot product of H second i with delayed L
    # second j. Sum over j=i+s (mod 30) for each integer-second offset s.
    out = []
    for sign in (-1, 0, 1):
        shifted = (2 - D) * np.roll(l, -sign) + (D - 1) * np.roll(l, -2 * sign)
        dots = h.reshape(30, RATE) @ shifted.reshape(30, RATE).T
        out.append(dots[SECONDS, COLS].sum(axis=1))
    return np.array(out)


def sign_check():
    # A normalized synthetic power fluctuation arriving earlier at L.
    # The Fourier modes have integer frequencies per 30 s, not per 1 s.
    freq = np.arange(179, 7171, 203) / 30
    freq = freq[freq % 1 != 0]
    def wave(t):
        z = np.zeros_like(t)
        for f in freq:
            z += np.cos(2 * np.pi * f * t)
        return z / np.linalg.norm(z)
    t = np.arange(30 * RATE) / RATE
    h, l = wave(t), wave(t + D / RATE)
    check = direct(h, l)
    assert check[0, 0] > 0.9 and check[0, 0] > check[1, 0] > check[2, 0]
    assert check[0, 0] == check[0].max()
    np.testing.assert_allclose(direct(l, h)[:, 0], check[::-1, 0], atol=1e-13)
    np.testing.assert_allclose(direct(h, np.roll(l, RATE))[:, 1], check[:, 0], atol=1e-13)
    print('Artificial early L1 score, zero lag, late L1 score:', check[:, 0], flush=True)


def status(f, row):
    assert f['meta/Detector'][()].decode() == row['site']
    x = f['strain/Strain']
    assert x.attrs['Xspacing'] == 1 / 4096 and x.attrs['Xstart'] == int(row['gps'])
    assert x.shape == (128 * B,)
    good = np.ones(4096, dtype=bool)
    for key, flags in [('simple/DQ', 'DATA CBC_CAT1 CBC_CAT2 BURST_CAT1 BURST_CAT2'),
                       ('injections/Inj', 'NO_CBC_HW_INJ NO_BURST_HW_INJ NO_DETCHAR_HW_INJ NO_STOCH_HW_INJ')]:
        names = f['quality/' + key + 'Shortnames'].asstr()[:].tolist()
        bitfield = f['quality/' + key + 'mask'][:]
        for name in flags.split():
            good &= ((bitfield >> names.index(name)) & 1) != 0
    return good


def one_pair(root, pair, keep):
    assert [r['site'] for r in pair] == ['H1', 'L1'] and pair[0]['gps'] == pair[1]['gps']
    start = int(pair[0]['gps'])
    paths = [root / Path(row['url']).name for row in pair]
    for row, path in zip(pair, paths):
        with path.open('rb') as fh:
            assert hashlib.file_digest(fh, 'md5').hexdigest() == row['md5']
    blocks = {}
    with h5py.File(paths[0], 'r') as a, h5py.File(paths[1], 'r') as b:
        good = status(a, pair[0]) & status(b, pair[1])
        for i in range(1, 127):
            if not good[i * 32:(i + 1) * 32].all():
                continue
            z = [f['strain/Strain'][i * B:(i + 1) * B] for f in (a, b)]
            if not all(np.isfinite(y).all() for y in z):
                continue
            r = direct(*(normalized_power(y, keep) for y in z))
            np.testing.assert_allclose(r.sum(axis=1), 0, atol=1e-13)
            blocks[start + 32 * i] = r
    return blocks


def summarize(info, blocks):
    def group(label, starts):
        keys = [t for t in blocks if (t // 4096) * 4096 in starts]
        vec = np.mean([blocks[t][:, 0] for t in keys], axis=0)
        print(label, len(keys), ' '.join(f'{v:+.12f}' for v in vec))
    print('group n negative zero positive')
    group('all', set(info))
    for key in ('run', 'month'):
        for name in sorted({row[key] for row in info.values()}):
            group(name, {t for t, row in info.items() if row[key] == name})
    group('outside_O3a', {t for t, row in info.items() if row['run'] != 'O3a'})


def compare_profiles(blocks):
    with open('data/blocks.csv') as f:
        rows = list(csv.DictReader(f))
    assert [int(r['gps']) for r in rows] == sorted(blocks)
    got = np.array([blocks[t][:, 0] for t in sorted(blocks)])
    want = np.array([[float(r[k]) for k in ('lag', 'zero', 'reverse')] for r in rows])
    np.testing.assert_allclose(got, want, rtol=0, atol=1e-12)
    print('Block values checked:', got.size, 'max abs error:', np.max(np.abs(want - got)))
    with open('data/epochs.csv') as f:
        epochs = list(csv.DictReader(f))
    out = {}
    counts = {}
    for gps, block in sorted(blocks.items()):
        start = gps - gps % 256
        out.setdefault(start, np.zeros((30, 3)))[:] += block.T
        counts[start] = counts.get(start, 0) + 1
    assert [(int(r['gps']), int(r['blocks'])) for r in epochs] == sorted(counts.items())
    want = np.fromfile('data/slides.bin', dtype='>f8').reshape(-1, 30, 3)
    got = np.stack([out[t] for t in sorted(out)])
    np.testing.assert_allclose(got, want, rtol=0, atol=1e-12)
    print('Epoch values checked:', got.size, 'max abs error:', np.max(np.abs(want - got)))


def split_shifts(rows, cols, seed=291218):
    # Reproduce SplittableRandom.nextInt(30) using uint64 arithmetic,
    # including rejection of the last incomplete block of 30 values.
    start = 1
    while rows:
        batch = min(rows, 512)
        need = batch * cols
        count = need + 32
        while True:
            z = np.arange(start, start + count, dtype=np.uint64)
            z = z * np.uint64(0x9e3779b97f4a7c15) + seed
            z = (z ^ (z >> 33)) * np.uint64(0x62a9d9ed799705f5)
            v = ((z ^ (z >> 28)) * np.uint64(0xcb24d0a5c88c35b3)) >> 33
            usable = np.flatnonzero(v < ((1 << 31) // 30) * 30)
            if usable.size >= need:
                break
            count *= 2
        start += int(usable[need - 1]) + 1
        yield (v[usable[:need]] % 30).reshape(batch, cols)
        rows -= batch


def matching_randomization(spans, duration, seed):
    # Replay the published pseudorandom sequence alongside the PCG64 check.
    m = np.stack(list(spans.values())).transpose(0, 2, 1)
    m[:, :, 1:] = m[:, :, :1] - m[:, :, 1:]
    expected = m[:, 0, :].sum(axis=0)
    hits = np.zeros(3, dtype=np.int64)
    for sample in split_shifts(99999, len(m), seed):
        values = m[np.arange(len(m)), sample].sum(axis=1)
        hits += (values >= expected).sum(axis=0)
    p = (hits + 1) / 100000
    print('Java replay', duration, 's hits:', hits, 'one-sided p:', p)
    tests = Path('results/tests.csv')
    if tests.is_file():
        with tests.open() as f:
            subset = [r for r in csv.DictReader(f) if int(r['chunk_s']) == duration]
        assert [r['statistic'] for r in subset] == ['lag', 'lag_minus_zero', 'lag_minus_reverse']
        np.testing.assert_array_equal(hits, [int(r['hits']) for r in subset])
        np.testing.assert_allclose(p, [float(r['p']) for r in subset], rtol=0, atol=1e-15)


def randomization(blocks):
    # Deliberately different generator. Monte Carlo p-values may vary slightly.
    rng = np.random.Generator(np.random.PCG64(290018))
    spans = {}
    for gps, block in sorted(blocks.items()):
        spans.setdefault(gps // 256, np.zeros((3, 30)))[:] += block
    sums = np.zeros((3, 99999))
    real = np.zeros(3)
    for profile in spans.values():
        contrast = profile.copy()
        contrast[1:] = profile[0] - profile[1:]
        real += contrast[:, 0]
        sums += contrast[:, rng.integers(30, size=sums.shape[1])]
    p = (1 + (sums >= real[:, None]).sum(axis=1)) / (sums.shape[1] + 1)
    print('Epochs:', len(spans))
    print('Independent one-sided p (primary, vs zero lag, vs reverse lag):', p)
    matching_randomization(spans, 256, 291218)
    whole = {}
    for epoch, profile in spans.items():
        whole.setdefault(epoch // 16, np.zeros_like(profile))[:] += profile
    matching_randomization(whole, 4096, 291219)


if __name__ == '__main__':
    sign_check()
    mask = filter_mask()
    print('Spectral bins kept:', mask.sum(), flush=True)
    with open('data/files.csv') as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 60
    collected, info = {}, {}
    for a, b in zip(rows[::2], rows[1::2]):
        piece = one_pair(Path(sys.argv[1]), (a, b), mask)
        assert piece and not piece.keys() & collected.keys()
        print(a['start_utc'], len(piece), flush=True)
        info[int(a['gps'])] = a
        collected.update(piece)
    summarize(info, collected)
    randomization(collected)
    compare_profiles(collected)
