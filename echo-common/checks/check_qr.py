#!/usr/bin/env python3
"""Recompute CURBy's n=256 test from unmodified compressed records using NumPy.

One 16 x 16 correlation matrix per group, one mean Q per cyclic diagonal.
The random shifts use a different generator from the Java analysis.
"""
import argparse
import base64
import csv
import hashlib
import math
import zlib
from pathlib import Path

import numpy as np

N, GROUP, STOP = 256, 16, 15_000_000
USE = STOP // (N * GROUP) * (N * GROUP)


def read_pair(folder, row):
    body = (folder / ('rx' + row['round'] + '.data')).read_bytes()
    if hashlib.sha3_512(body).hexdigest() != row['data_sha3_512']:
        raise ValueError('Bad compressed data hash for round ' + row['round'])
    raw = zlib.decompress(base64.b64decode(body, validate=True))
    if hashlib.sha256(raw).hexdigest() != row['decompressed_sha256']:
        raise ValueError('Bad trial data hash for round ' + row['round'])
    if int(row['stopping_trials']) != STOP or len(raw) < STOP * 4:
        raise ValueError('Wrong sample length')
    # Only the setting fields, same row order for both sides.
    ab = np.frombuffer(raw, dtype=np.uint8).reshape(-1, 4)[:USE, :2]
    if ab.min() < 1 or ab.max() > 2:
        raise ValueError('Unexpected setting code')
    return ab


def scores(ab):
    x = ab.reshape(-1, GROUP, N, 2)
    out = np.empty((len(x), GROUP))
    i = np.arange(GROUP)
    j = (i[:, None] + i) % GROUP
    constant = 0
    for k in range(0, len(x), 128):
        pair = np.ascontiguousarray(x[k:k+128].transpose(3, 0, 1, 2), dtype=float)
        pair -= pair.mean(-1, keepdims=True)
        norm = np.linalg.norm(pair, axis=-1, keepdims=True)
        constant += int(np.count_nonzero((norm == 0).any(axis=0)))
        pair /= np.where(norm > 0, norm, 1.)
        q = (N - 1) * (pair[0] @ pair[1].swapaxes(-2, -1)) ** 2
        out[k:k+len(q)] = q[:, i, j].mean(axis=-1)
    return out, constant


def summarize(q, equal):
    delta = q[:, 0].mean() - q.mean()
    # Independent uniform draws from each group's full population of shifts.
    sd = np.sqrt(q.var(axis=1).sum()) / len(q)
    p = math.erfc(delta / (math.sqrt(2) * sd)) / 2 if sd > 0 else 1.
    return np.array([q[:, 0].mean(), q.mean(), delta, sd, p, equal / (len(q) * GROUP * N)])


def randomize(q, reps):
    rng = np.random.default_rng(270418)
    exceed = 0
    # Accumulate 128 replicates at a time, one shift per group and replicate.
    group = np.arange(len(q))
    observed = q[:, 0].sum()
    for i in range(0, reps, 128):
        shifts = rng.integers(GROUP, size=(min(128, reps-i), len(q)), dtype=np.uint8)
        exceed += int((q[group, shifts].sum(axis=1) >= observed).sum())
    return (1 + exceed) / (1 + reps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, help='Directory of rx<id>.data archives')
    parser.add_argument('rounds', type=Path, help='Pinned list of rounds and hashes')
    parser.add_argument('report', type=Path, nargs='?', help='Optional Java qr_rounds.csv')
    parser.add_argument('--reps', type=int, default=19_999, help='0 to skip Monte Carlo')
    args = parser.parse_args()
    tables, total, constant = [], 0, 0
    with args.rounds.open(encoding='utf-8') as manifest:
        records = list(csv.DictReader(manifest))
    if len({r['data_sha3_512'] for r in records}) != len(records):
        raise ValueError('Duplicate input')
    if args.report:
        with args.report.open(encoding='utf-8') as file:
            expected = {r['round']: r for r in csv.DictReader(file)
                        if int(r['n']) == N and r['inject'] == '0' and r['round'].isdigit()}
        if expected.keys() != {r['round'] for r in records}:
            raise ValueError('Mismatched round IDs')
    print('round,trials,constant,q0,q_all,delta,null_sd,p_normal,equal_fraction')
    for row in records:
        ab = read_pair(args.folder, row)
        same = int(np.count_nonzero(ab[:, 0] == ab[:, 1]))
        q, count = scores(ab)
        tables.append(q)
        total += same
        constant += count
        summary = summarize(q, same)
        if args.report:
            target = expected[row['round']]
            values = [float(target[key]) for key in ('matched_q', 'all_q', 'agreement')]
            if int(target['trials']) != len(ab):
                raise ValueError('Unexpected trial count in round ' + row['round'])
            np.testing.assert_allclose(summary[[0, 1, 5]], values, atol=1e-8, rtol=0,
                                       err_msg='round ' + row['round'])
        print(row['round'], len(ab), count, *summary, sep=',', flush=True)
    all_q = np.vstack(tables)
    print('all', USE * len(records), constant, *summarize(all_q, total), sep=',', flush=True)
    if args.reps > 0:
        print('independent Monte Carlo p =', randomize(all_q, args.reps))


if __name__ == '__main__':
    main()
