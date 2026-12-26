#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python3 -B verify.py
python3 -B check.py
python3 -B simultaneous.py
