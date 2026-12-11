#!/bin/bash
# usage: [SRC=singd OUT=certd ORD=dac|file] runcert.sh CORE TIMELIMIT_S NAME...   Groebner.jl change-matrix certificate over QQ (cert.jl), one at a time
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ~/rk_rkn_o7
core=$1; TL=$2; shift 2
SRC=${SRC:-sing}; OUT=${OUT:-cert}; mkdir -p $OUT
for nm in "$@"; do
  [ -s $OUT/$nm.cert ] && continue
  /usr/bin/grep -q -E "RESULT|CERT" $OUT/$nm.log 2>/dev/null && continue
  t0=$(date +%s)
  systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v timeout $TL ~/.juliaup/bin/julia --project=jlenv -t 1 cert.jl $SRC/$nm.sing $OUT/$nm ${ORD:-dac} > $OUT/$nm.log 2>&1
  rc=$?
  echo "$nm rc=$rc $(( $(date +%s) - t0 ))s $(date +%T) $(grep -h -E 'CERT|RESULT' $OUT/$nm.log | cut -c1-200) $(grep -h 'Maximum resident' $OUT/$nm.log | tr -s ' \t' ' ')" >> logs/${OUT}.log
done
