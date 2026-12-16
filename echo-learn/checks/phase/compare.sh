#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
cd "${1:-phase13}"
g++ -std=c++17 -O3 -fopenmp -march=native -o compare "$src/compare.cpp"
exe=$PWD/compare
for d in . p3 p4 p5
do
  (cd "$d"; OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} "$exe")
done
OPENBLAS_NUM_THREADS=1 python "$src/classical.py"
sha256sum -c "$src/CLASSICAL.sha256"
