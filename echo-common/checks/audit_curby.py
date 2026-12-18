#!/usr/bin/env python3
"""Verify archived CURBy-Q round pairs. No bit or outcome comparisons."""
import argparse
import base64
import csv
import hashlib
import json
import sys
import zlib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


def utc(text):
    stamp = datetime.fromisoformat(text.replace('Z', '+00:00'))
    if stamp.utcoffset() != timezone.utc.utcoffset(stamp):
        raise ValueError('Timestamp is not UTC')
    return stamp


def check(test, message):
    if not test:
        raise ValueError(message)


def inspect(path):
    # Source record layout is documented in the aggregate extractor server.
    file = path.with_suffix('.data')
    stages = [stage['data']['content']['payload'] for stage in json.loads(path.read_bytes())]
    check([s['stage'] for s in stages] == ['request', 'precommit', 'randomness'], 'Incomplete round')
    rid = stages[0]['round']
    check(all(s['round'] == rid for s in stages), 'Mixed round IDs')
    check(path.name == 'rx' + str(rid), 'Check file name against round ID')
    marks = [s['timestamp'] for s in stages]
    ts = [utc(t) for t in marks]
    check(ts[0] < ts[1] < ts[2], 'CURBy stage timestamps out of order')
    # Hash is over the original ASCII body, before decoding and decompression.
    body = file.read_bytes()
    data_hash = hashlib.sha3_512(body).hexdigest()
    check(data_hash == stages[1]['dataHash'] == stages[2]['dataHash'], 'Incorrect data hash')
    stream = zlib.decompressobj()
    raw = stream.decompress(base64.b64decode(body, validate=True)) + stream.flush()
    check(stream.eof and not stream.unused_data and not stream.unconsumed_tail, 'Broken stream')
    a = np.frombuffer(raw, np.uint8).reshape(-1, 4)
    n = len(a)
    goal = int(stages[0]['parameters']['stoppingCriteria'])
    check(goal == 15000000, 'Unexpected stopping criterion')
    check(n >= goal > 0, 'Too few trials')
    for index, low in enumerate((1, 1, 0, 0)):
        column = a[:, index]
        check(column.min() == low and column.max() == low + 1, f'Range for field {index}')
    return dict(round=rid, metadata=path.name, data=file.name,
                request_utc=marks[0], precommit_utc=marks[1], publication_utc=marks[2],
                stopping_trials=goal, archived_trials=n, encoded_bytes=len(body),
                metadata_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                data_sha3_512=data_hash, decompressed_sha256=hashlib.sha256(raw).hexdigest())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('metadata', type=Path, nargs='+', help='Metadata paths rxN, each beside rxN.data')
    args = p.parse_args()
    records = sorted((inspect(path) for path in args.metadata), key=lambda row: row['round'])
    for field in ('round', 'data_sha3_512', 'decompressed_sha256'):
        check(len({row[field] for row in records}) == len(records), 'Duplicate ' + field)
    for left, right in zip(records, records[1:]):
        check(utc(left['request_utc']) < utc(right['request_utc']), 'Request order')
    csv_out = csv.DictWriter(sys.stdout, fieldnames=records[0].keys(), lineterminator='\n')
    csv_out.writeheader()
    csv_out.writerows(records)


if __name__ == '__main__':
    main()
