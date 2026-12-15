#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export WORKERS=${WORKERS:-8}
export OMP_NUM_THREADS=$WORKERS
export OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
run_sage(){
    if [[ -n "${SAGE_PYTHON:-}" ]]; then
        "$SAGE_PYTHON" -B "$@"
    else
        sage -python -B "$@"
    fi
}
run_sage -c 'import sys;sys.exit(0 if __debug__ else 1)'
"${CXX:-g++}" -std=c++17 -O3 -fopenmp check.cpp -o "$work/check" -lflint -lmpfr -lgmp
cp trial.tsv rank.tsv "$work/"
cd "$work"
run_sage "$src/nodes.py"
./check > quadrature.txt
cat quadrature.txt
run_sage "$src/enclose.py" quadrature.txt
