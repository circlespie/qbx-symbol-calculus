#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p outputs
g++ -O3 -std=c++17 engine.cpp -lmpfr -lgmp -o engine
for c in 2 1.25; do
  for r in .08 .04; do
    for p in 4 8; do
      python3 run.py --c "$c" --r "$r" --p "$p"
    done
  done
done
python3 analyze.py
