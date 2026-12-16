#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
mkdir -p "${1:-phase13}"
cd "${1:-phase13}"
for i in 2 3 4 5
do
  d=.
  if [[ $i != 2 ]]; then d=p$i; fi
  mkdir -p "$d"
  (
    cd "$d"
    case "$i" in
      2) limbs=1 ;;
      3|4) limbs=2 ;;
      5) limbs=3 ;;
    esac
    python "$src/plan.py" "0.$i"
    g++ -o sampler -std=c++17 -DLIMBS=$limbs -fopenmp -O3 -march=native -fno-math-errno -fcx-limited-range "$src/sampler.cpp"
    OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} ./sampler 320000 64000
  )
done
OPENBLAS_NUM_THREADS=1 python "$src/audit.py"
sha256sum -c "$src/SHA256SUMS"
