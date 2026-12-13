#!/bin/bash
# Checker A: reruns of the author's scripts on a copy, and the checker's own scripts.
#   run_reruns.sh COPYDIR HALVESDIR PYTHON
# COPYDIR: a copy of ../../one_more/order14_gamma_p4 (with an empty logs/); HALVESDIR: a folder with halves.py of
# ../order14_lower_closed and its tmp/halves_*.json; PYTHON: a python3 with python-flint 0.9, sympy, mpmath.
# The B2g run takes about 2.5 h on one core; run it in parallel on another core if wanted.
set -e
C=$1; H=$2; P=$3; HERE=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$C"
/usr/bin/time -v $P p4run.py exact A,B1 > logs/exact_A_B1.txt 2> logs/exact_A_B1.time
/usr/bin/time -v $P p4run.py exact B2h > logs/exact_B2h.txt 2> logs/exact_B2h.time
/usr/bin/time -v $P p4run.py exact B2g > logs/exact_B2g.txt 2> logs/exact_B2g.time
$P p4run.py prime 1012993 > logs/prime_1012993.txt 2>&1
$P p4run.py prime 3000929 > logs/prime_3000929.txt 2>&1
$P orbit24.py > logs/orbit24.txt 2>&1
$P p4run.py exact none polys.pkl > logs/exact_polys.txt 2>&1
$P norms.py polys.pkl > logs/norms.txt 2>&1
$P controls.py "$H" > logs/controls.txt 2>&1
cd "$HERE"
$P test_exring.py "$C" > logs/test_exring.txt 2>&1
$P own_numeric.py > logs/own_numeric.txt 2>&1
$P instr_run.py "$C" prime 1012993 > logs/instr_prime.txt 2>&1
$P instr_run.py "$C" exact A,B1 > logs/instr_exact_A_B1.txt 2>&1
$P instr_run.py "$C" exact B2h > logs/instr_exact_B2h.txt 2>&1
