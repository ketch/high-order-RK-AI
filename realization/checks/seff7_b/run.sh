#!/bin/bash
# run.sh CORE NAME s p fam c2 nstarts seed maxnfev initscale   (workstation; one job per core)
core=$1; name=$2; shift 2
cd ~/rk_chk_seff7_b
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec taskset -c $core python3 search.py $1 $2 $3 $4 $5 $6 runs/$name $7 $8
