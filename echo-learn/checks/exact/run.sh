#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-5}"
export OPENBLAS_NUM_THREADS=1
python generate.py
if [ "$#" = 0 ]; then set -- 0 1 2; fi
for variant in "$@"; do
    case "$variant" in 0|1|2) ;; *) echo 'Expected 0, 1 or 2' >&2; exit 1 ;; esac
    g++ -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -fcx-limited-range -DCLASSICAL="$variant" branches.cpp -o branches
    ./branches
done
if [ "$*" = "0 1 2" ]; then
    python compare.py
    python verify_dense.py
fi
