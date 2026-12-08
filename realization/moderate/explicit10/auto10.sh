#!/bin/bash
# auto10.sh CORE SECONDS "NAME STAGES FIRST.json METHOD1" ...: waits for zeros in data/NAME.zeros.jsonl; for each new line hpr.jl, build12.py and both tests (as postl.sh). After one complete method for a NAME its later zeros are skipped. Detached, one core, 4 GB cap, PID recorded.
export core=$1 lim=$2; shift 2; printf '%s\n' "$@" > tmp/auto_$core.cfg; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 4000000
nohup setsid timeout $lim taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; while true; do while read -r name n first m1; do z=data/$name.zeros.jsonl; [ -s $z ] || continue; ls methods | grep -q "_${name}_" && continue
for l in $(seq 1 $(wc -l < $z)); do t=${name}_$l; [ -e logs/$t.hp0.log ] && continue; export RR=1.2; case $name in P*|p*) H=hpl.jl;; *) H=hpr.jl;; esac
for w in 0 1; do $JL $H $z $l data/$t.json $first $w > logs/$t.hp$w.log 2>&1 && break; done; [ -s data/$t.json ] || continue
p=$(python3 -c "import json; D=json.load(open(\"data/$t.json\")); print(D[\"K\"]+D[\"e\"]+3)"); f=erk${p}_${n}_$t; python3 -B build12.py data/$t.json $first $m1 methods/$f.txt $w > logs/$t.build.log 2>&1 || continue
python3 -B tools/series_test_own.py methods/$f.txt $n $p > logs/series_$f.log 2>&1; python3 -B tools/forest_random.py methods/$f.txt $n $p 7 110 > logs/forest_$f.log 2>&1; break; done; done < tmp/auto_$core.cfg; sleep 15; done' > logs/auto_$core.log 2>&1 < /dev/null &
echo "$! core $core auto10 $*" | tee -a pids.txt
