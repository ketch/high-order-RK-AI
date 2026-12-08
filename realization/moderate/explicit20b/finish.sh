#!/bin/bash
# finish.sh CORE ZEROS.jsonl LINE SECOND.json NAME: refine3.py, tree test of the first part, build_n.py, both tests. Summary: logs/fin_NAME.log.   PYTHON: interpreter
export core=$1 Z=$2 l=$3 S=$4 N=$5; [ -e logs/fin_$N.log ] && { echo exists; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1; ulimit -v 12000000; : ${PYTHON:?}
nohup setsid taskset -c $core timeout 9000 bash -c '
F=${S%.json}.first.json; $PYTHON -u refine3.py $Z $l data/$N.seed $F && $PYTHON -u first8s.py $F data/$N.seed && $PYTHON -u build_n.py $S $F:data/$N.seed methods/$N.txt && $PYTHON forest_random.py methods/$N.txt 47 20 1 110 && $PYTHON series_test_own.py methods/$N.txt 47 20; echo "JOB END $?"' > logs/fin_$N.log 2>&1 < /dev/null &
echo "$! core $core finish $*" | tee -a pids.txt
