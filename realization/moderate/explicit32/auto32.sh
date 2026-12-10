#!/bin/bash
# auto32.sh: auto12.sh that also sets ESEL from names V32e1..V32e4 (redue.jl)
# auto12.sh CORE SECONDS CONFIG: like ../explicit10/auto10.sh; each line of CONFIG: NAME STAGES FIRST.json METHOD1 HP.jl RED. For every new zero in data/NAME.zeros.jsonl: high precision, tableau, both tests.
# After one complete method (both tests ran) for a NAME its later zeros are skipped. The config file is read again in every round. Detached, one core, 4 GB cap, PID recorded.
export core=$1 lim=$2 cfg=$3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 RR=1.2; ulimit -v 4000000
nohup setsid timeout $lim taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; while true; do while read -r name n first m1 hp red; do z=data/$name.zeros.jsonl; [ -s $z ] || continue
for l in $(seq 1 $(wc -l < $z)); do ls methods | grep -q "_${name}_" && break; t=${name}_$l; [ -e logs/$t.hp0.log ] && continue; export RED=$red ESEL=1; case $name in V32e[1-4]*|X33e[1-4]*) export ESEL=${name:4:1};; esac
for w in 0 1; do $JL $hp $z $l data/$t.json $first $w > logs/$t.hp$w.log 2>&1 < /dev/null && break; done; [ -s data/$t.json ] || continue
p=$(python3 -c "import json; D=json.load(open(\"data/$t.json\")); print(D[\"K\"]+D[\"e\"]+3)"); f=erk${p}_${n}_$t; python3 -B build12.py data/$t.json $first $m1 tmp/$f.txt $w > logs/$t.build.log 2>&1 < /dev/null || continue
python3 -B tools/series_test_own.py tmp/$f.txt $n $p > logs/series_$f.log 2>&1 < /dev/null && python3 -B tools/forest_random.py tmp/$f.txt $n $p 7 110 > logs/forest_$f.log 2>&1 < /dev/null && mv tmp/$f.txt methods/$f.txt; done; done < $cfg; sleep 10; done' > logs/auto_$core.log 2>&1 < /dev/null &
echo "$! core $core auto12 $*" | tee -a pids.txt
