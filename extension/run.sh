#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -shared -fPIC spa.cpp -o spa.so
for s in 601 602 603; do for j in stress array; do echo "$s $j"; done; done | xargs -n2 -P 4 python experiment.py
python audit.py
