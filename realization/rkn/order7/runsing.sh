#!/bin/bash
# usage: runsing.sh CORE TIMELIMIT_S NAME...   Singular std over QQ (exact) on sing/NAME.sing
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ~/rk_rkn_o7
core=$1; TL=$2; shift 2
SG=~/rk_proofcheck/sing/bin/Singular
for nm in "$@"; do
  f=sing/$nm
  [ -s $f.res ] && continue
  cat > $f.run <<EOS
< "$f.sing";
option(redSB);
int t0 = rtimer;
ideal G = std(I);
int t1 = rtimer;
if (size(G) == 1 && G[1] == 1) { "RESULT $nm: std over QQ = <1> (EMPTY)"; }
else { "RESULT $nm: std over QQ has " + string(size(G)) + " elements, dim " + string(dim(G)) + " (NONEMPTY)"; }
"rtimer seconds: " + string(t1 - t0);
quit;
EOS
  t0=$(date +%s)
  systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v timeout $TL $SG -q --no-tty --ticks-per-sec=1 $f.run > $f.res 2>&1
  rc=$?
  echo "$nm rc=$rc $(( $(date +%s) - t0 ))s $(date +%T) $(grep -h RESULT $f.res) $(grep -h 'Maximum resident' $f.res | tr -s ' \t' ' ')" >> logs/sing.log
done
