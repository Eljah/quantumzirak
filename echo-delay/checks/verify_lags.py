"""Check lag.bin from original h(t) using an independent full-size FFT.

Usage from echo-delay:
  python checks/verify_lags.py ../raw28
  python checks/verify_lags.py ../raw28 --all
  python checks/verify_lags.py ../raw28 --fresh
  python checks/verify_lags.py ../raw28 --repeat

Default: discovery dates only. Nothing here ranks or selects directions.
Verify HDF5 file checksums against the appropriate manifest first.
"""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
from scipy import fft, signal

RATE, SEC = 4096, 32
LENGTH = RATE * SEC
F = fft.fftfreq(LENGTH, 1 / RATE)


def passband(wide):
    centers = [1220.435, 1390.807]
    if wide:
        with open('data/centres.csv') as file:
            extra = [float(row['hz']) for row in csv.DictReader(file)]
        assert len(extra) == 77
        centers.extend(extra)
    else:
        centers.extend([1083.1, 1083.7, 1153.1])
    keep = (F >= 1024) & (F < 1408)
    for center in centers:
        keep[np.abs(F - center) <= 2] = False
    assert keep.sum() == (9597 if wide else 11757)
    return keep


# Symmetric one-second tapers at the two edges of the 32-second record.
TAPER = np.ones(LENGTH)
TAPER[:RATE] = np.hanning(2 * RATE + 1)[:RATE]
TAPER[-RATE:] = TAPER[:RATE][::-1]
PAIRS = [(0, 1), (0, 2), (1, 2)]
OFFSETS = (1024 * np.arange(30)[:, None] + np.arange(-60, 61)) % 30720
SPOTS = [(0, -60), (0, 0), (0, 60), (3, -19), (15, 4), (29, 33)]


def read_trace(folder, row):
    with h5py.File(folder / Path(row['url']).name) as h:
        s = h['strain/Strain']
        assert s.attrs['Xstart'] == int(row['gps']) and s.attrs['Xspacing'] == 1 / RATE
        assert h['meta/Detector'][()].decode() == row['site']
        x = s[:].reshape(-1, LENGTH)
        good = np.isfinite(x).all(axis=1)
        for group, prefix, flags in [
            ('simple', 'DQ', ['DATA', 'CBC_CAT1', 'CBC_CAT2', 'BURST_CAT1', 'BURST_CAT2']),
            ('injections', 'Inj', ['NO_CBC_HW_INJ', 'NO_BURST_HW_INJ',
                                    'NO_DETCHAR_HW_INJ', 'NO_STOCH_HW_INJ'])
        ]:
            d = h['quality/' + group]
            names = list(d[prefix + 'Shortnames'].asstr()[:])
            value = d[prefix + 'mask'][:].reshape(-1, SEC)
            for label in flags:
                good &= ((value >> names.index(label)) & 1).all(axis=1)
        good[[0, -1]] = False
        if 'blocks_ok' in row:
            assert good.sum() == int(row['blocks_ok'])
    return x, good


def envelope(x, keep):
    # Complex FFT at 4096 Hz, zero negative and out-of-band frequencies,
    # full-length iFFT, then take one sample in four of the analytic power.
    z = fft.fft(x * TAPER)
    z[~keep] = 0
    a = fft.ifft(z)[RATE:-RATE:4]
    power = a.real**2 + a.imag**2
    y = np.log(1 + power / np.median(power))
    m = np.median(y)
    limit = 4 * 1.4826 * np.median(abs(y-m))
    y = np.clip(y, m-limit, m+limit).reshape(30, 1024)
    y -= y.mean(axis=1, keepdims=True)
    y -= y.mean(axis=0, keepdims=True)
    return y.ravel() / np.sqrt(np.sum(y**2))


def verify(folder, include_all, held_only=False, fresh=False, repeat=False):
    wide = fresh or repeat
    def selected_date(date):
        return wide or include_all or ((date[:10] == '2019-04-04') == held_only)

    keep = passband(wide)
    prefix = 'data/repeat_' if repeat else 'data/fresh_' if fresh else 'data/'
    source = 'repeat' if repeat else 'recheck' if fresh else 'files'
    with open('data/' + source + '.csv') as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == (12 if wide else 18)
    with open(prefix + 'epochs.csv') as file:
        epochs = list(csv.DictReader(file))
    # Floor and ceil of the three preregistered delays at 1024 samples/s.
    if repeat:
        d = np.array([-1.701156376, 20.713451843, 22.414608219]) * 1024 / 1000
        lags = np.floor(d).astype(int)[:, None] + np.arange(2)
        assert lags.tolist() == [[-2,-1], [21,22], [22,23]]
        offsets = (1024*np.arange(30)[None,:,None] + lags[:,None,:]) % 30720
    else:
        offsets = np.tile(OFFSETS, (3, 1, 1))
    record = np.dtype(('>f4', offsets.shape))
    path = Path(prefix + 'lag.bin')
    assert path.stat().st_size == len(epochs) * record.itemsize
    lookup = {int(r['gps']): (i, r) for i, r in enumerate(epochs)}
    seen = set()
    nblocks = products = 0
    peak_direct = peak_stored = peak_f32 = 0.
    for gps in sorted(set(int(r['gps']) for r in rows)):
        selected = {r['site']: r for r in rows if int(r['gps']) == gps}
        if not selected_date(selected['H1']['start_utc']):
            continue
        loaded = [read_trace(folder, selected[site]) for site in ['H1', 'L1', 'V1']]
        ok = loaded[0][1] & loaded[1][1] & loaded[2][1]
        if not wide:
            assert ok.sum() == int(selected['H1']['common_blocks'])
        # Nearest 32 s block start containing the event; veto adjacent blocks.
        event = int(1238303737.2 // 32) * 32
        usable = [int(i) for i in np.flatnonzero(ok) if abs(gps + 32*i - event) > 32]
        for idx in range(0, 128, 8):
            start = gps + idx*32
            in_epoch = [i for i in usable if idx <= i < idx+8]
            if not in_epoch:
                assert start not in lookup
                continue
            position, epoch = lookup[start]
            assert int(epoch['blocks']) == len(in_epoch)
            assert [int(u) for u in epoch['included'].split('|')] == [gps+32*i for i in in_epoch]
            seen.add(start)
            sums = np.zeros(record.shape)
            for i in in_epoch:
                vectors = [envelope(x[i], keep) for x, _ in loaded]
                for pair, (j, k) in enumerate(PAIRS):
                    a, b = vectors[j], vectors[k]
                    # Linear correlation of one doubled trace gives all circular lags.
                    corr = signal.correlate(np.tile(b, 2), a, mode='valid', method='fft')[:-1]
                    # For the 2-point release check every stored position directly.
                    sums[pair] += corr[offsets[pair]]
                    checks = offsets[pair].flat if repeat else [1024*s+t for s,t in SPOTS]
                    for t in checks:
                        actual = np.einsum('i,i->', a, np.roll(b, -t))
                        peak_direct = max(peak_direct, abs(actual - corr[t]))
                        products += 1
                nblocks += 1
            ref = np.fromfile(path, dtype=record, count=1, offset=position*record.itemsize)[0]
            peak_stored = max(peak_stored, np.max(abs(ref - sums)))
            peak_f32 = max(peak_f32, np.max(abs(ref - sums.astype('f4'))))
            np.testing.assert_allclose(sums, ref, rtol=6.1e-8, atol=1.e-9)
        del loaded
        print(gps, len(usable), 'blocks verified', flush=True)
    assert seen == {int(r['gps']) for r in epochs if selected_date(r['date'])}
    assert peak_direct < 1.e-12
    print('epochs',len(seen),'blocks',nblocks,'profile entries',len(seen)*offsets.size,
          'direct products', products)
    print('max |direct - correlation|',peak_direct)
    print('max |independent double - stored float|',peak_stored)
    print('max |independent float - stored float|',peak_f32)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw', type=Path)
    split = parser.add_mutually_exclusive_group()
    split.add_argument('--all', action='store_true', help='include the held-out day')
    split.add_argument('--test-only', action='store_true', help='verify only the held-out day')
    split.add_argument('--fresh', action='store_true', help='5 and 6 April, broad line mask')
    split.add_argument('--repeat', action='store_true', help='7 and 8 April, fixed interpolation bracket')
    args = parser.parse_args()
    verify(args.raw, args.all, args.test_only, args.fresh, args.repeat)
