#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -shared -fPIC spa.cpp -o spa.so
printf '%s\n' 501 502 503 504 505 | xargs -P 4 -I@ python simulate.py @ 8
python analyze.py
