#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
root="${1:-/tmp/phase13}"
exact="${2:-checks/exact}"
python checks/train.py "$exact" 320000 512 1301 5 6
python checks/train.py "$exact" 64000 128 1302 2 16
python checks/train.py "$exact" 512000 128 1302 1 12
for n in 64000 512000; do
  python checks/train.py "$root" "$n" 128 1302 2 12 --rate 2
  python checks/train.py "$root/p3" "$n" 128 1302 2 12 --rate 3
done
