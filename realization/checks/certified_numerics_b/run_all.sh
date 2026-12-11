#!/bin/bash
# run_all.sh (checker B): all computations of this check, one after the other, on ONE core (taskset 32),
# address space capped at 8 GB.  Launch detached:
#   cd ~/rk_chk_cn_b && nohup setsid taskset -c 32 bash run_all.sh > logs/run_all.out 2>&1 < /dev/null & echo $! > pid.txt
set -e
ulimit -v 8388608
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
SING=~/rk_proofcheck/sing/bin/Singular
PY=~/rk_o14branches/venv/bin/python
mkdir -p logs
P=536870909      # prime of the notes (below 2^29)
P2=1073741789    # a second prime (python side only; Singular chart runs use P)
echo "start $(date)"
/usr/bin/time -v $SING -q sat_warning.sing > logs/sat_warning.log 2> logs/sat_warning.time
/usr/bin/time -v $PY origin_check.py > logs/origin_check.log 2> logs/origin_check.time
for f in kindB_br1 kindA2_Ia kindA2_IIa; do
  /usr/bin/time -v $PY calib_check.py $f.sys $P 12 $SING > logs/calib_$f.log 2> logs/calib_$f.time
done
/usr/bin/time -v $PY calib_check.py kindB_br1.sys 32003 12 $SING > logs/calib_kindB_br1_32003.log 2> logs/calib_kindB_br1_32003.time
/usr/bin/time -v $SING -q lemma1_random.sing > logs/lemma1_random.log 2> logs/lemma1_random.time
echo "end $(date)"
