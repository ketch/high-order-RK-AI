#!/bin/bash
# Rerun of the tool's tests after the corrections of checks A and B (2026-12-12). Run from the tool folder:
#   bash tests/ws_rerun_corrections.sh PART      PART = 1 (tests, towers, oddGBS, pipe, s56 at 21), 2 (s58, s62 at 22), 3 (s56 at 22, s62 at 23)
# Writes logs/after_corrections/*.log (new names; the earlier logs are kept for comparison).
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 8388608
L=logs/after_corrections
mkdir -p $L
echo "start part $1 $(date -u)"
case "$1" in
1)
  python3 tests/run_bruteforce.py > $L/bruteforce_all.log 2>&1
  python3 tests/zhang_replay.py > $L/zhang_replay.log 2>&1
  for f in gauss3_tower_u_v gauss3_tower_planted; do
    python3 tests/run_alg_brute.py tests/inputs/$f.txt 7
  done > $L/tower_small_brute.log 2>&1
  C=../../../../analysis/certify18/s18_p11_exact_lob18_k156A.txt  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
  { python3 spancheck.py $C 11 --dims; python3 spancheck.py $C 12; python3 spancheck.py $C 12 auto; } > $L/certify18.log 2>&1
  Z=inputs/zhang_dirk_s11_p10_tower.txt
  { python3 spancheck.py $Z 10 --dims; python3 spancheck.py $Z 11; python3 spancheck.py $Z 11 auto;
    python3 spancheck.py $Z 10 --perturb 7 3 1/1000; } > $L/zhang_dirk_tower.log 2>&1
  M=inputs/moenius_s13_p9_tower.txt
  { python3 spancheck.py $M 9 --dims; python3 spancheck.py $M 10; python3 spancheck.py $M 10 auto;
    python3 spancheck.py $M 9 --perturb 13 12 1/1000; } > $L/moenius_tower.log 2>&1
  D=../../../parallel/extrap_picard/methods
  for f in $D/*oddgbs*_exact.txt; do
    p=$(basename $f | sed 's/^s[0-9]*_p\([0-9]*\)_.*/\1/')
    python3 spancheck.py $f $p --dims
    python3 spancheck.py $f $((p+1))
  done > $L/oddgbs.log 2>&1
  D=../../../parallel/high_order/methods
  for f in $D/s*_pipe_exact.txt; do
    p=$(basename $f | sed 's/^s[0-9]*_p\([0-9]*\)_.*/\1/')
    python3 spancheck.py $f $p --dims
    python3 spancheck.py $f $((p+1))
  done > $L/pipe_exact.log 2>&1
  # the cgpt_* lines below are NOT RERUNNABLE since 2026-12-12: the inputs inputs/cgpt_s58_p21_nf.txt, cgpt_s56_p21_nf.txt, cgpt_s62_p22_nf.txt (non-record methods) were removed and cannot be regenerated; see realization/cleanup/METHODS.md
  python3 spancheck.py inputs/cgpt_s56_p21_nf.txt 21 --dims > $L/cgpt_s56_p21_exact_P21.log 2>&1
  ;;
2)
  python3 spancheck.py inputs/cgpt_s58_p21_nf.txt 21 --dims > $L/cgpt_s58_p21_exact_P21.log 2>&1
  python3 spancheck.py inputs/cgpt_s58_p21_nf.txt 22 > $L/cgpt_s58_p21_exact_P22.log 2>&1
  python3 spancheck.py inputs/cgpt_s62_p22_nf.txt 22 --dims > $L/cgpt_s62_p22_exact_P22.log 2>&1
  ;;
3)
  python3 spancheck.py inputs/cgpt_s56_p21_nf.txt 22 > $L/cgpt_s56_p21_exact_P22.log 2>&1
  python3 spancheck.py inputs/cgpt_s62_p22_nf.txt 23 > $L/cgpt_s62_p22_exact_P23.log 2>&1
  ;;
esac
echo "end part $1 $(date -u)"
