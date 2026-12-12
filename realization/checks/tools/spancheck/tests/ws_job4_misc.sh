#!/bin/bash
# workstation job 4: oddGBS files, certify18 (11,18) over Q(g), Zhang DIRK (10,11) and Moenius (9,13) in their towers,
# with independent brute force over the towers; prime-field runs
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16777216
echo "start $(date -u)"
D=../../../parallel/extrap_picard/methods
for f in $D/*oddgbs*_exact.txt; do
  p=$(basename $f | sed 's/^s[0-9]*_p\([0-9]*\)_.*/\1/')
  python3 spancheck.py $f $p --dims
  python3 spancheck.py $f $((p+1))
done > logs/oddgbs.log 2>&1
C=../../../../analysis/certify18/s18_p11_exact_lob18_k156A.txt  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
{ python3 spancheck.py $C 11 --dims; python3 spancheck.py $C 12; python3 spancheck.py $C 12 auto; } > logs/certify18.log 2>&1
Z=inputs/zhang_dirk_s11_p10_tower.txt
{ python3 spancheck.py $Z 10 --dims; python3 spancheck.py $Z 11; python3 spancheck.py $Z 11 auto;
  python3 spancheck.py $Z 10 --perturb 7 3 1/1000; } > logs/zhang_dirk_tower.log 2>&1
M=inputs/moenius_s13_p9_tower.txt
{ python3 spancheck.py $M 9 --dims; python3 spancheck.py $M 10; python3 spancheck.py $M 10 auto;
  python3 spancheck.py $M 9 --perturb 13 12 1/1000; } > logs/moenius_tower.log 2>&1
/usr/bin/time -v python3 tests/run_alg_brute.py $Z 11 > logs/zhang_dirk_tower_brute.log 2>&1
/usr/bin/time -v python3 tests/run_alg_brute.py $M 10 > logs/moenius_tower_brute.log 2>&1
echo "end $(date -u)"
