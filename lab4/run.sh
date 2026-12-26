#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -shared -fPIC spa.cpp -o spa.so
for seed in 401 402 403; do for db in 7 8 9; do echo "$seed $db"; done; done | xargs -n2 -P4 python simulate.py
python analyze.py
python check.py
python timing.py
