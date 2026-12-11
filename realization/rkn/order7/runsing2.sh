#!/bin/bash
# usage: runsing2.sh CORE TIMELIMIT_S ALG NAME...  Singular ALG (std or slimgb) over QQ (exact), variables ordered d, a, c
# (degrevlex), on sing/NAME.sing; result in sing/NAME_ALG.res, summary in logs/sing2.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ~/rk_rkn_o7
core=$1; TL=$2; alg=$3; shift 3
SG=~/rk_proofcheck/sing/bin/Singular
for nm in "$@"; do
  f=sing/$nm
  [ -s ${f}_$alg.res ] && continue
  V=$(sed -n 2p $f.sing | sed 's/.*(\(.*\)), dp;/\1/' | tr ',' '\n')
  ORD=$( (echo "$V" | /usr/bin/grep '^d'; echo "$V" | /usr/bin/grep '^a'; echo "$V" | /usr/bin/grep '^c'; echo "$V" | /usr/bin/grep '^b') | paste -sd,)
  [ $(echo "$ORD" | tr ',' '\n' | wc -l) -eq $(echo "$V" | wc -l) ] || { echo "$nm: variable mismatch" >> logs/sing2.log; continue; }
  { echo "ring R = 0, ($ORD), dp;"; sed -n '3,$p' $f.sing
    echo "int t0 = rtimer; ideal G = $alg(I); int t1 = rtimer;"
    echo "if (size(G) == 1 && G[1] == 1) { \"RESULT $nm $alg: Groebner basis over QQ = <1> (EMPTY)\"; }"
    echo "else { \"RESULT $nm $alg: Groebner basis over QQ has \" + string(size(G)) + \" elements, dim \" + string(dim(std(G))) + \" (NONEMPTY)\"; }"
    echo "\"rtimer seconds: \" + string(t1 - t0); quit;"; } > ${f}_$alg.run
  t0=$(date +%s)
  systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v timeout $TL $SG -q --no-tty --ticks-per-sec=1 ${f}_$alg.run > ${f}_$alg.res 2>&1
  rc=$?
  echo "$nm $alg rc=$rc $(( $(date +%s) - t0 ))s $(date +%T) $(grep -h RESULT ${f}_$alg.res) $(grep -h 'Maximum resident' ${f}_$alg.res | tr -s ' \t' ' ')" >> logs/sing2.log
done
