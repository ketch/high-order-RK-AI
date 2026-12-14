#!/bin/sh
set -eu
w=$(cd "$1" && pwd)
cd "$(dirname "$0")"/..
export PYTHONPATH=../round5:..:../../interior:../..
export INTERIOR_POLY="$w/p.so" QUOTIENT_LIB="$w/q.so" LAST_RESIDUE="$w/r.so" ROUND5_INTERP="$w/interp.so"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python3 iib/input.py > "$w/iib"
c++ -std=c++17 -O3 $(pkg-config --cflags flint) iib/sample.cpp $(pkg-config --libs flint) -o "$w/fast"
