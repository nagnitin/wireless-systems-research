#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
seq 701 730 | xargs -P 4 -I{} python experiment.py {} confirm
