#!/bin/bash
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 -fPIC -shared spa.cpp -o spa.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for seed in 101 102 103 104; do for db in 4 6 8; do echo "$seed $db"; done; done | xargs -n2 -P4 python3 experiment.py
python3 analyze.py
python3 check.py
